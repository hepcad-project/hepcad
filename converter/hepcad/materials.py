# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The materials model of the explicit mode: definitions from any source, resolved to element mass fractions.

Pure Python, no OCC and no ROOT. Lengths are in cm, densities in g/cm3, atomic masses in g/mole, temperatures in K,
pressures in Pa, energies in eV. The readers fill a DefinitionSet, `require_valid` stops with every problem at once, and
`resolve` gives what the emitters write.

Radiation and interaction lengths come from the NIST dump: 1/(X0 rho) of a mixture is the mass-weighted sum over the
single-element entries, which reproduces Geant4's X0 within 1e-5 (docs/MATERIALS.md). A NIST material keeps its own numbers.
"""

import ast
import difflib
import json
import operator
import os
import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

FRACTION_TOLERANCE = 1e-3
FRACTION_LENIENT = 0.02
COMPARE_DENSITY = 1e-6
COMPARE_FRACTION = 1e-6
STATES = ("solid", "liquid", "gas")

# Units in the base of this module: g, cm, mole, K, Pa, eV.
UNITS = {
    "g": 1., "kg": 1e3, "mg": 1e-3, "cm": 1., "mm": 0.1, "m": 100., "cm3": 1., "mm3": 1e-3, "m3": 1e6,
    "mole": 1., "mol": 1., "K": 1., "kelvin": 1., "pascal": 1., "Pa": 1., "bar": 1e5, "mbar": 100.,
    "atmosphere": 101325., "atm": 101325., "eV": 1., "keV": 1e3, "MeV": 1e6, "GeV": 1e9,
    "pi": 3.141592653589793,
}
_BINARY = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv,
           ast.Pow: operator.pow}
_UNARY = {ast.UAdd: operator.pos, ast.USub: operator.neg}


def fold_name(name) -> str:
    """A name with case folded and without spaces, hyphens and underscores, for the library tables."""
    return re.sub(r"[\s_-]+", "", name).casefold()


def evaluate(text, constants=None):
    """A number from an arithmetic expression over numbers, constants and units; never Python's eval."""
    constants = constants or {}

    def walk(node):
        if isinstance(node, ast.Expression):
            return walk(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.Name):
            if node.id in constants:
                return float(constants[node.id])
            if node.id in UNITS:
                return UNITS[node.id]
            raise ValueError(f"unknown name '{node.id}'")
        if isinstance(node, ast.BinOp) and type(node.op) in _BINARY:
            return _BINARY[type(node.op)](walk(node.left), walk(node.right))
        if isinstance(node, ast.UnaryOp) and type(node.op) in _UNARY:
            return _UNARY[type(node.op)](walk(node.operand))
        raise ValueError("only numbers, names and + - * / ** ( ) are allowed")

    try:
        result = walk(ast.parse(str(text).strip(), mode="eval"))
    except (SyntaxError, ZeroDivisionError, OverflowError) as error:
        raise ValueError(str(error)) from error
    if isinstance(result, complex):
        raise ValueError(f"'{text}' is not a real number")
    return result


def quantity(value, unit=None, constants=None):
    """A value attribute and its optional unit attribute, in the module's base units."""
    number = evaluate(value, constants)
    return number * evaluate(unit) if unit else number


@dataclass(frozen=True)
class Element:
    symbol: str
    z: int
    a: float


@dataclass
class ElementFraction:
    symbol: str
    z: int
    a: float
    fraction: float


class NistDatabase:
    """The Geant4 NIST dump: composition, density, X0 and lambda of each name."""

    def __init__(self, records, path=""):
        self.records = records
        self.path = path
        self.elements: Dict[str, Element] = {}
        self.by_z: Dict[int, Element] = {}
        self._lengths: Dict[int, Tuple[float, float]] = {}
        for name, record in records.items():
            parts = record.get("elements") or []
            if len(parts) == 1 and name == "G4_" + parts[0]["symbol"]:
                entry = parts[0]
                element = Element(entry["symbol"], int(entry["Z"]), float(entry["A_g_mol"]))
                self.elements[element.symbol] = element
                self.by_z[element.z] = element
                self._lengths[element.z] = (record["radlen_cm"] * record["density_g_cm3"],
                                            record["intlen_cm"] * record["density_g_cm3"])
        self._lower = {name.lower(): name for name in records}

    @classmethod
    def load(cls, path):
        with open(path, encoding="utf-8") as handle:
            records = json.load(handle).get("materials", {})
        if not records:
            raise MaterialsError([Problem("database", os.path.basename(path), 0, "", "has no materials")])
        return cls(records, path)

    def has(self, name):
        return name in self.records

    def record(self, name):
        return self.records[name]

    def element(self, symbol):
        return self.elements.get(symbol)

    def element_by_z(self, z):
        return self.by_z.get(int(z))

    def case_insensitive(self, name):
        return self._lower.get(name.lower())

    def radlen(self, fractions, density):
        """Radiation length in cm of (Z, mass fraction) pairs at this density."""
        return 1. / (density * sum(w / self._lengths[int(z)][0] for z, w in fractions))

    def intlen(self, fractions, density):
        """Nuclear interaction length in cm, the same way."""
        return 1. / (density * sum(w / self._lengths[int(z)][1] for z, w in fractions))

    def closest(self, name):
        """A NIST name close to a free-text material name, for a message only; never used to pick a material."""
        exact = self.case_insensitive(name) or self.case_insensitive("G4_" + name)
        if exact:
            return exact
        tokens = {t for t in re.findall(r"[a-z0-9]+", name.lower()) if len(t) >= 3 and t.isalpha()}
        if not tokens:
            return None
        best = None
        for nist_name in self.records:
            words = set(re.findall(r"[a-z0-9]+", nist_name[3:].lower()))
            overlap = len(tokens & words)
            if overlap and (best is None or (overlap, -len(nist_name)) > best[0]):
                best = ((overlap, -len(nist_name)), nist_name)
        return best[1] if best else None


@dataclass
class Problem:
    kind: str
    file: str
    line: int
    name: str
    message: str
    detail: Optional[str] = None  # the undefined name, for the closing line of the message


class MaterialsError(Exception):
    """The explicit mode refuses the materials; the text lists every problem by file and line."""

    def __init__(self, problems, header=None):
        super().__init__("materials problems")
        self.problems = list(problems)
        self.header = header

    def __str__(self):
        return self.header if self.header else format_problems(self.problems)


def format_problems(problems):
    lines: List[str] = []
    files = []
    for problem in problems:
        if problem.file not in files:
            files.append(problem.file)
    for path in files:
        mine = [p for p in problems if p.file == path]
        lines.append(f"ERROR: {path} has problems:")
        lowercase = [p for p in mine if p.kind == "lowercase_d"]
        if lowercase:
            first = lowercase[0]
            lines.append(f"  {len(lowercase)} material{'s use' if len(lowercase) > 1 else ' uses'} lowercase <d> where "
                         f"GDML needs <D> (first: {first.name}, line {first.line}).")
            lines.append("     Geant4 and ROOT both read these as vacuum.")
        # What --gdml-lenient repairs comes first, what only a person can settle last.
        order = {"fractions_near": 0, "case_ref": 1, "undefined_ref": 3}
        for problem in sorted((p for p in mine if p.kind != "lowercase_d"), key=lambda p: order.get(p.kind, 2)):
            where = f"{problem.name} (line {problem.line})" if problem.name else f"line {problem.line}"
            lines.append(f"  {where}: {problem.message}")
    repairable = [p for p in problems if p.kind in ("lowercase_d", "fractions_near", "case_ref")]
    undefined = sorted({p.detail for p in problems if p.kind == "undefined_ref"})
    lines.append("")
    if repairable:
        lines.append("Add --gdml-lenient to accept lowercase <d>, case-only differences in a reference and fractions "
                     f"off by up to {FRACTION_LENIENT:.0%}, with one warning each.")
    for name in undefined:
        lines.append(f"{name} must be defined, for example in a table given with --materials-defs.")
    return "\n".join(lines).rstrip()


@dataclass
class Component:
    kind: str  # "fraction" of an element or material, or "atoms" of an element
    ref: object  # a name, or an Element when the reader already knows it
    n: float
    line: int


@dataclass
class Definition:
    name: str
    file: str
    line: int
    density: Optional[float] = None
    components: List[Component] = field(default_factory=list)
    exact: Optional[List[ElementFraction]] = None  # elements stated directly, as a TGeo header or a simple GDML material does
    state: Optional[str] = None
    temperature_K: Optional[float] = None
    pressure_Pa: Optional[float] = None
    mee_eV: Optional[float] = None  # only from a GDML that states <MEE>, and only copied to materials.gdml
    nist: Optional[str] = None  # this material *is* that NIST material
    medium: Optional[List[float]] = None  # the eight parameters, when the source states them
    medium_name: Optional[str] = None
    local_elements: Optional[Dict[str, Element]] = None  # None: every element symbol of the NIST dump, first
    lowercase_d_line: Optional[int] = None
    library: Optional[str] = None  # the --materials-library this entry comes from

    @property
    def origin(self):
        if self.library:
            return f"library {self.library}"
        return f"{os.path.basename(self.file)}:{self.line}" if self.line else os.path.basename(self.file)


@dataclass
class Resolved:
    name: str
    density: float
    elements: List[ElementFraction]
    radlen: float
    intlen: float
    origin: str
    nist: Optional[str] = None
    state: Optional[str] = None
    temperature_K: Optional[float] = None
    pressure_Pa: Optional[float] = None
    mee_eV: Optional[float] = None
    medium: Optional[List[float]] = None
    medium_name: Optional[str] = None
    medium_source: Optional[str] = None
    guessed: bool = False


class DefinitionSet:
    """What each material name means, from every --materials-defs source; a later source never silently wins."""

    def __init__(self, nist: NistDatabase, lenient: bool = False):
        self.nist = nist
        self.lenient = lenient
        self.definitions: Dict[str, Definition] = {}
        self.aliases: Dict[str, Tuple[str, str, int]] = {}
        self.bare: Dict[str, Tuple[str, str, int]] = {}  # an empty density and one name: another name for that material
        self.folded: Dict[str, Optional[str]] = {}  # with a library: fold_name -> the name it stands for, None if two
        self.duplicates: List[Tuple[Definition, Definition]] = []
        self.problems: List[Problem] = []  # found while reading
        self.warnings: List[str] = []
        self.notes: List[str] = []

    # --- filling

    def problem(self, kind, file, line, name, message, detail=None):
        self.problems.append(Problem(kind, file, line, name, message, detail))

    def add(self, definition: Definition):
        known = self.definitions.get(definition.name)
        if known is None:
            self.definitions[definition.name] = definition
            return
        if known.density is not None and definition.density is not None and \
                abs(known.density - definition.density) > COMPARE_DENSITY * max(known.density, definition.density):
            self.problem("conflict", definition.file, definition.line, definition.name,
                         f"density {definition.density:g} differs from {known.density:g} at {known.origin} "
                         f"(this is {definition.origin})")
        self.duplicates.append((known, definition))
        if known.density is None and definition.density is not None:
            # the one with a density speaks for the name; the composition is compared in validate
            self.definitions[definition.name] = definition
            definition, known = known, definition
        for attribute in ("medium", "medium_name", "state", "temperature_K", "pressure_Pa", "mee_eV"):
            if getattr(known, attribute) is None and getattr(definition, attribute) is not None:
                setattr(known, attribute, getattr(definition, attribute))

    def add_alias(self, alias, target, file, line):
        known = self.aliases.get(alias)
        if known is not None and known[0] != target:
            self.problem("conflict", file, line, alias,
                         f"is another name for {target} here and for {known[0]} at {os.path.basename(known[1])}:{known[2]}")
            return
        self.aliases[alias] = (target, file, line)

    def add_bare(self, name, target, file, line):
        self.bare[name] = (target, file, line)

    # --- lookups

    def names(self):
        return sorted(self.definitions)

    def _canonical(self, name):
        if name in self.definitions:
            return name
        if name in self.aliases:
            return self._canonical(self.aliases[name][0])
        return None

    def _reference(self, definition: Definition, ref: str):
        """(what, value) for a reference: element, material or nist; a case-only match reports through the third item."""
        if definition.local_elements is not None and ref in definition.local_elements:
            return "element", definition.local_elements[ref], None
        if definition.local_elements is None and self.nist.element(ref):
            return "element", self.nist.element(ref), None
        canonical = self._canonical(ref)
        if canonical:
            return "material", canonical, None
        if ref in self.bare:
            return "bare", ref, None
        if self.nist.has(ref):
            return "nist", ref, None
        if self.nist.element(ref):
            return "element", self.nist.element(ref), None
        lower = ref.lower()
        for name in list(self.definitions) + list(self.aliases):
            if name.lower() == lower:
                return "material", self._canonical(name), name
        match = self.nist.case_insensitive(ref)
        if match:
            return "nist", match, match
        return None, None, None

    def _closest_defined(self, ref):
        pool = list(self.definitions) + list(self.aliases) + list(self.nist.records)
        found = difflib.get_close_matches(ref, pool, n=1, cutoff=0.8)
        return found[0] if found else None

    # --- validation

    def validate(self) -> List[Problem]:
        """Every problem of every definition, each with its file and line; repairs under lenient become warnings."""
        self.warnings = []
        problems = list(self.problems)

        def add(kind, definition, line, message, detail=None):
            problems.append(Problem(kind, definition.file, line, definition.name, message, detail))

        for name, (target, file, line) in sorted(self.bare.items()):
            if self._canonical(target) is None and not self.nist.has(target):
                problems.append(Problem("undefined_ref", file, line, name, f"references {target}, which is defined nowhere", target))
        for alias, (target, file, line) in sorted(self.aliases.items()):
            if self._canonical(target) is None:
                problems.append(Problem("undefined_ref", file, line, alias, f"is an alias of {target}, which is defined nowhere", target))

        everyone = {id(d): d for d in self.definitions.values()}
        for pair in self.duplicates:
            everyone.update({id(d): d for d in pair})
        for definition in everyone.values():
            if definition.lowercase_d_line is not None:
                if self.lenient:
                    self.warnings.append(f"{definition.origin.split(':')[0]}:{definition.lowercase_d_line}: "
                                         f"{definition.name}: lowercase <d> read as <D>")
                else:
                    add("lowercase_d", definition, definition.lowercase_d_line, "lowercase <d>")
            self._check_components(definition, add)

        for definition in self.definitions.values():
            if definition.nist:
                continue
            if definition.density is None:
                add("no_density", definition, definition.line, "has no density")
            elif not definition.density > 0.:
                add("bad_density", definition, definition.line, f"has density {definition.density:g}, which must be above 0")
        problems.extend(self._cycle_problems())
        if not any(p.kind in ("cycle", "undefined_ref") for p in problems):
            problems.extend(self._conflict_problems())
            for definition in self.definitions.values():
                try:
                    if definition.density and definition.density > 0. and (definition.components or definition.exact):
                        self._resolved(definition)
                except KeyError as error:
                    add("unknown_element", definition, definition.line,
                        f"has Z = {error.args[0]}, which the NIST dump has no single-element entry for")
        return problems

    def _check_components(self, definition: Definition, add):
        if definition.nist:
            return
        if definition.exact:
            self._check_sum(definition, sum(e.fraction for e in definition.exact), add)
            return
        if not definition.components:
            add("no_composition", definition, definition.line, "has no composition")
            return
        kinds = {component.kind for component in definition.components}
        if len(kinds) > 1:
            add("mixed", definition, definition.line, "mixes mass fractions and atom counts")
        for component in definition.components:
            if not component.n > 0.:
                add("bad_fraction", definition, component.line, f"has a component with n = {component.n:g}")
            if isinstance(component.ref, Element):
                continue
            what, _, case_match = self._reference(definition, component.ref)
            if what is None:
                closest = self._closest_defined(component.ref)
                hint = f"; the closest defined name is {closest}" if closest else ""
                add("undefined_ref", definition, component.line,
                    f"references {component.ref}, which is defined nowhere{hint}", detail=component.ref)
            elif case_match:
                if self.lenient:
                    self.warnings.append(f"{definition.origin.split(':')[0]}:{component.line}: {definition.name}: "
                                         f"reference {component.ref} read as {case_match} (case differs)")
                else:
                    add("case_ref", definition, component.line,
                        f"references {component.ref}; closest is {case_match} (case differs)")
            elif component.kind == "atoms" and what == "material":
                add("bad_atoms", definition, component.line,
                    f"gives an atom count of {component.ref}, which is a material and not an element")
            elif component.kind == "atoms" and what == "nist" and \
                    len(self.nist.record(component.ref)["elements"]) != 1:
                add("bad_atoms", definition, component.line,
                    f"gives an atom count of {component.ref}, which is not a single element")
            elif component.kind == "atoms" and what == "bare":
                target = self.bare[component.ref][0]
                if self._canonical(target) or (self.nist.has(target) and len(self.nist.record(target)["elements"]) != 1):
                    add("bad_atoms", definition, component.line,
                        f"gives an atom count of {component.ref}, which is not a single element")
        if kinds == {"fraction"}:
            self._check_sum(definition, sum(component.n for component in definition.components), add)

    def _check_sum(self, definition, total, add):
        off = abs(total - 1.)
        if off > FRACTION_LENIENT:
            add("fractions_far", definition, definition.line, f"fractions sum to {total:.4f}")
        elif off > FRACTION_TOLERANCE:
            if self.lenient:
                self.warnings.append(f"{definition.origin}: {definition.name}: fractions sum to {total:.4f}, normalised")
            else:
                add("fractions_near", definition, definition.line, f"fractions sum to {total:.4f}")

    def _material_references(self, definition):
        for component in definition.components:
            if not isinstance(component.ref, Element):
                what, value, _ = self._reference(definition, component.ref)
                if what == "material":
                    yield value
                elif what == "bare":
                    target = self._canonical(self.bare[value][0])
                    if target:
                        yield target

    def _cycle_problems(self):
        problems: List[Problem] = []
        state: Dict[str, int] = {}

        def visit(name, path):
            state[name] = 1
            for child in self._material_references(self.definitions[name]):
                if state.get(child) == 1:
                    definition = self.definitions[name]
                    problems.append(Problem("cycle", definition.file, definition.line, name,
                                            "is part of a reference cycle: " + " -> ".join(path + [name, child])))
                elif child not in state:
                    visit(child, path + [name])
            state[name] = 2

        for name in sorted(self.definitions):
            if name not in state:
                visit(name, [])
        return problems

    def _conflict_problems(self):
        problems: List[Problem] = []
        for first, second in self.duplicates:
            try:
                a, b = self._flatten(first, ()), self._flatten(second, ())
            except KeyError:
                continue
            if set(a) != set(b) or any(abs(a[z].fraction - b[z].fraction) > COMPARE_FRACTION for z in a):
                problems.append(Problem("conflict", second.file, second.line, second.name,
                                        f"has a different composition from its definition at {first.origin} "
                                        f"(this is {second.origin})"))
        return problems

    def require_valid(self):
        problems = self.validate()
        if problems:
            raise MaterialsError(problems)

    # --- resolving

    def _flatten(self, definition: Definition, seen) -> Dict[int, ElementFraction]:
        """Element mass fractions by Z, normalised at each level; KeyError on an unresolved reference."""
        if definition.nist:
            return {int(e["Z"]): ElementFraction(e["symbol"], int(e["Z"]), float(e["A_g_mol"]), float(e["mass_fraction"]))
                    for e in self.nist.record(definition.nist)["elements"]}
        if definition.exact:
            total = sum(e.fraction for e in definition.exact)
            return {e.z: ElementFraction(e.symbol, e.z, e.a, e.fraction / total) for e in definition.exact}
        if definition.name in seen:
            raise KeyError(definition.name)
        out: Dict[int, ElementFraction] = {}

        def merge(element: ElementFraction, weight):
            if element.z in out:
                out[element.z].fraction += element.fraction * weight
            else:
                out[element.z] = ElementFraction(element.symbol, element.z, element.a, element.fraction * weight)

        atoms = definition.components and definition.components[0].kind == "atoms"
        parts = []
        for component in definition.components:
            what, value = "element", component.ref
            if not isinstance(component.ref, Element):
                what, value, _ = self._reference(definition, component.ref)
            if what == "element":
                parts.append((component, {value.z: ElementFraction(value.symbol, value.z, value.a, 1.)}))
            elif what == "nist":
                parts.append((component, self._flatten(Definition(name=value, file="", line=0, nist=value), ())))
            elif what == "material":
                parts.append((component, self._flatten(self.definitions[value], seen + (definition.name,))))
            elif what == "bare":
                parts.append((component, self._flatten(self._bare_definition(value), seen + (definition.name,))))
            else:
                raise KeyError(component.ref)
        if atoms:
            masses = [(component.n * next(iter(flat.values())).a, flat) for component, flat in parts]
            total = sum(mass for mass, _ in masses)
            for mass, flat in masses:
                for element in flat.values():
                    merge(element, mass / total)
        else:
            total = sum(component.n for component, _ in parts)
            for component, flat in parts:
                for element in flat.values():
                    merge(element, component.n / total)
        return out

    def _bare_definition(self, name) -> Definition:
        target, file, line = self.bare[name]
        canonical = self._canonical(target)
        if canonical:
            return self.definitions[canonical]
        return Definition(name=name, file=file, line=line, nist=target)

    def resolve(self, name) -> Optional[Resolved]:
        """What a name means: a definition, an alias, a NIST name; None if nothing."""
        canonical = self._canonical(name)
        if canonical:
            return self._resolved(self.definitions[canonical])
        if name in self.bare:
            return self._resolved(self._bare_definition(name))
        if self.nist.has(name):
            return self._resolved(Definition(name=name, file="nist", line=0, nist=name))
        spelling = self.library_spelling(name)
        return self.resolve(spelling) if spelling is not None else None

    def library_spelling(self, name) -> Optional[str]:
        """The name of folded that a name stands for when it is not written so, else None; resolve tries it last."""
        spelling = self.folded.get(fold_name(name))
        return spelling if spelling != name else None

    def _resolved(self, definition: Definition) -> Resolved:
        flat = list(self._flatten(definition, ()).values())
        if definition.nist:
            record = self.nist.record(definition.nist)
            origin = f"nist:{definition.nist}" if definition.file == "nist" else definition.origin
            return Resolved(name=definition.name, density=record["density_g_cm3"], elements=flat,
                            radlen=record["radlen_cm"], intlen=record["intlen_cm"], origin=origin, nist=definition.nist,
                            medium=definition.medium, medium_name=definition.medium_name)
        pairs = [(e.z, e.fraction) for e in flat]
        density = definition.density
        return Resolved(name=definition.name, density=density, elements=flat,
                        radlen=self.nist.radlen(pairs, density), intlen=self.nist.intlen(pairs, density),
                        origin=definition.origin, state=definition.state, temperature_K=definition.temperature_K,
                        pressure_Pa=definition.pressure_Pa, mee_eV=definition.mee_eV, medium=definition.medium,
                        medium_name=definition.medium_name)

    def same_composition(self) -> List[List[str]]:
        """Groups of defined names whose element fractions are the same, for the report."""
        groups: Dict[tuple, List[str]] = {}
        for name, definition in sorted(self.definitions.items()):
            if definition.library:
                continue  # the entries of a library differ from each other by construction
            try:
                flat = self._flatten(definition, ())
            except KeyError:
                continue
            key = tuple(sorted((z, round(e.fraction, 9)) for z, e in flat.items()))
            groups.setdefault(key, []).append(name)
        return [names for names in groups.values() if len(names) > 1]
