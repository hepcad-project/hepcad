# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Which material name each part gets, and the report that accounts for every part. Pure Python.

The ranks, highest first: --assign, --close-interior, --media-json, --assign-from-gdml, a BOM or parts table row,
the name the STEP file states for the part (--materials-from-step), --materials-default. Name matching looks at the
part and then up its parents, nearest first, except --close-interior and the STEP name, which look at the part itself.
Generated solids get their material from --close-interior only, so a rule aimed at their part cannot capture them.
"""

import math
import re
import shlex
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Tuple

from .materials import DefinitionSet, MaterialsError, Problem, Resolved
from .step_materials import is_generic

BOM_DENSITY_MIN, BOM_DENSITY_MAX = 0.01, 50.  # the BOM matcher's sanity range for mass over volume
APART_PERCENT = 10.  # the report flags a BOM-implied density further than this from the material's
STEP_APART_PERCENT = 2.  # the report warns when a STEP-stated density is further than this from the material's
NEIGHBOUR_FRACTION = 2e-2  # the report calls a defined and a NIST material neighbours within this mass fraction
PARAM_NAMES = ("isvol", "ifield", "fieldm", "tmaxfd", "stemax", "deemax", "epsil", "stmin")


@dataclass
class Part:
    id: str
    name: str
    chain: List[List[str]]  # names by level: the part itself, its parents, their parents
    generated_from: Optional[str] = None


@dataclass
class AssignRule:
    text: str
    regex: "re.Pattern"
    material: str
    used: bool = False

    @property
    def option(self):
        return f"--assign {self.text}={self.material}"


def parse_assign(text) -> AssignRule:
    pattern, separator, material = text.rpartition("=")
    if not separator or not pattern or not material:
        raise ValueError(f"--assign takes REGEX=MATERIAL, got {text!r}")
    try:
        return AssignRule(pattern, re.compile(pattern), material)
    except re.error as error:
        raise ValueError(f"--assign {text!r}: invalid regex: {error}") from error


def parse_medium(text) -> Tuple[str, List[float]]:
    """NAME=ifield,fieldm,tmaxfd,stemax,deemax,epsil,stmin, optionally with isvol first."""
    name, separator, values = text.rpartition("=")
    if not separator or not name:
        raise ValueError(f"--medium takes NAME=ifield,fieldm,tmaxfd,stemax,deemax,epsil,stmin, got {text!r}")
    try:
        numbers = [float(x) for x in values.split(",")]
    except ValueError as error:
        raise ValueError(f"--medium {text!r}: {error}") from error
    if len(numbers) == 7:
        numbers = [0.] + numbers
    if len(numbers) != 8:
        raise ValueError(f"--medium {text!r}: needs 7 values, or 8 with isvol first")
    return name, numbers


@dataclass
class Sources:
    rules: List[AssignRule] = field(default_factory=list)
    interiors: Dict[str, Tuple[str, str]] = field(default_factory=dict)  # generated part id -> material, rule text
    media_parts: Dict[str, str] = field(default_factory=dict)
    gdml_volumes: Dict[str, object] = field(default_factory=dict)
    rows: List[object] = field(default_factory=list)
    default: Optional[str] = None
    step: Optional[Dict[str, object]] = None  # part id -> StepMaterial, with --materials-from-step


@dataclass
class Assignment:
    part: Part
    material: str
    assigned_by: str
    matched_name: str
    overrides: List[Tuple[str, str]] = field(default_factory=list)
    from_default: bool = False
    row: Optional[object] = None
    table_present: bool = False


def _via(name, part, label):
    return label if name == part.name else f"{label} (via {name})"


def _problem(kind, name, message):
    return Problem(kind, "", 0, name, message)


class _Conflict:
    """Two names at one level of the walk lead to different materials."""

    def __init__(self, part, first, second):
        self.message = f"{part.name}: its parents disagree: {first[0]} says {first[1]} and {second[0]} says {second[1]}"


def _walk(part, lookup):
    """The first level of the chain with a hit; lookup(name) gives (label, material, extra) or None."""
    for level in part.chain:
        hits = []
        for name in level:
            found = lookup(name)
            if found is not None:
                hits.append((name, found))
        if not hits:
            continue
        materials = {found[1] for _, found in hits}
        if len(materials) > 1:
            first, second = hits[0], next(h for h in hits if h[1][1] != hits[0][1][1])
            return _Conflict(part, (first[0], first[1][1]), (second[0], second[1][1]))
        return hits[0]
    return None


class Table:
    def __init__(self, rows):
        self.rows = rows
        self.by_number: Dict[str, List[object]] = {}
        self.by_name: Dict[str, List[object]] = {}
        for row in rows:
            if row.part_number:
                self.by_number.setdefault(row.part_number, []).append(row)
            if row.name:
                self.by_name.setdefault(row.name, []).append(row)

    def exact(self, name):
        return self.by_number.get(name) or self.by_name.get(name)

    def in_name(self, name):
        """Rows whose part number occurs in the name, the longest part number first."""
        numbers = sorted((n for n in self.by_number if n and n in name), key=len, reverse=True)
        return self.by_number[numbers[0]] if numbers else None


def assign(parts: List[Part], sources: Sources, strict: bool = True):
    """One assignment per part; strict stops on what is missing or wrong, otherwise gives (assignments, missing, problems)."""
    table = Table(sources.rows)
    out: List[Assignment] = []
    problems: List[Problem] = []
    missing: List[Tuple[Part, str]] = []

    def row_candidate(part):
        def lookup(name):
            rows = table.exact(name)
            return (rows, rows[0].material, None) if rows else None
        hit = _walk(part, lookup)
        suffix = None
        if hit is None:
            rows = table.in_name(part.name)
            if rows:
                hit, suffix = (part.name, (rows, rows[0].material, None)), " (part number in name)"
        if hit is None or isinstance(hit, _Conflict):
            return hit
        name, (rows, material, _) = hit
        distinct = sorted({row.material for row in rows})
        if len(distinct) > 1:
            lines = ", ".join(f"row {row.line} = {row.material}" for row in rows)
            problems.append(_problem("ambiguous", part.name, f"{part.name}: the table disagrees with itself: {lines}"))
            return None
        row = rows[0]
        label = f"{row.source}:row {row.line}"
        label = label + suffix if suffix else _via(name, part, label)
        return label, material, name, row

    for part in parts:
        if part.generated_from is not None:
            if part.id in sources.interiors:
                material, rule = sources.interiors[part.id]
                out.append(Assignment(part, material, f"--close-interior {rule}", part.name, table_present=False))
            else:
                missing.append((part, f"generated from {part.generated_from} and no --close-interior names it"))
            continue

        candidates = []  # (label, material, matched name), highest rank first
        conflicts = []

        def rule_lookup(name):
            for rule in sources.rules:
                if rule.regex.search(name):
                    return (rule, rule.material, None)
            return None

        hit = _walk(part, rule_lookup)
        if isinstance(hit, _Conflict):
            conflicts.append(hit)
        elif hit is not None:
            name, (rule, material, _) = hit
            label = f"--assign {rule.text}" if name == part.name else f"--assign {rule.text} (via {name})"
            candidates.append((label, material, name))
        # A rule counts as matching wherever it matches, also when a nearer rule won this part.
        for rule in sources.rules:
            if not rule.used and any(rule.regex.search(name) for level in part.chain for name in level):
                rule.used = True

        def media_lookup(name):
            return ("media", sources.media_parts[name], None) if name in sources.media_parts else None

        hit = _walk(part, media_lookup)
        if isinstance(hit, _Conflict):
            conflicts += [] if candidates else [hit]
        elif hit is not None:
            candidates.append((_via(hit[0], part, "--media-json"), hit[1][1], hit[0]))

        def gdml_lookup(name):
            return ("gdml", sources.gdml_volumes[name].material, None) if name in sources.gdml_volumes else None

        hit = _walk(part, gdml_lookup)
        if isinstance(hit, _Conflict):
            conflicts += [] if candidates else [hit]
        elif hit is not None:
            candidates.append((f"gdml:{hit[0]}", hit[1][1], hit[0]))

        stated = (sources.step or {}).get(part.id)
        row = None
        row_hit = row_candidate(part)
        if isinstance(row_hit, _Conflict):
            conflicts += [] if candidates else [row_hit]
        elif row_hit is not None:
            label, material, matched, row = row_hit
            if material:
                candidates.append((label, material, matched))
            elif not candidates and not sources.default and stated is None:
                missing.append((part, f"{row.source} row {row.line} gives no material"
                                + ("" if sources.step is None else ", and the STEP file states none")))
                continue
        if stated is not None:
            candidates.append(("step", stated.name, part.name))

        if conflicts:
            problems.extend(_problem("ambiguous", part.name, c.message) for c in conflicts)
            continue
        if not candidates:
            if sources.default:
                out.append(Assignment(part, sources.default, "--materials-default", part.name, from_default=True,
                                      row=row, table_present=bool(sources.rows)))
                continue
            why = _no_row(sources.rows)
            missing.append((part, why if sources.step is None else why + ", and the STEP file states none"))
            continue
        label, material, matched = candidates[0]
        out.append(Assignment(part, material, label, matched, [(c[0], c[1]) for c in candidates[1:] if c[1] != material],
                              row=row, table_present=bool(sources.rows)))

    for rule in sources.rules:
        if not rule.used:
            problems.append(_problem("no_match", rule.text, f"{rule.option} matches no part"))
    if not strict:
        return out, missing, problems
    if missing or problems:
        raise MaterialsError(problems, _assign_message(missing, problems))
    return out


def _no_row(rows):
    if not rows:
        return "nothing names it"
    return "no BOM row" if any(row.source == "bom" for row in rows) else "no row in the parts table"


def _assign_message(missing, problems):
    lines = []
    if missing:
        width = max(len(part.name) for part, _ in missing)
        count = len(missing)
        lines.append(f"ERROR: {count} part{' has' if count == 1 else 's have'} no material:")
        for name, why in dict.fromkeys((part.name, why) for part, why in missing):
            hint = shlex.quote(f"^{re.escape(name)}$=<MATERIAL>")
            lines.append(f"  {name:<{width}}  {why}. Add:  --assign {hint}")
        lines.append(f"  {'':<{width}}  or, if unnamed parts should be empty:  --materials-default G4_Galactic")
    if problems:
        if missing:
            lines.append("")
        lines.append(f"ERROR: {len(problems)} assignment problem{'' if len(problems) == 1 else 's'}:")
        lines.extend(f"  {problem.message}" for problem in problems)
    return "\n".join(lines)


def resolve_names(assignments: List[Assignment], defs: DefinitionSet,
                  guess: Optional[Callable[[str], Optional[Tuple[str, float]]]] = None,
                  map_only: Optional[Dict[str, str]] = None,
                  family: Optional[Callable[[str], Optional[str]]] = None) -> Dict[str, Resolved]:
    """Requested name -> what it means; every name without a definition stops, together, with its family's candidates
    or its closest NIST name.

    map_only: name -> a GDML given to --assign-from-gdml but not to --materials-defs, which named it.
    family: name -> the candidates of the material family it names, as text, or None. A family name is never guessed.
    """
    map_only = map_only or {}
    resolved: Dict[str, Resolved] = {}
    canonical: Dict[str, Resolved] = {}
    unknown: List[str] = []
    from_step = {a.material for a in assignments if a.assigned_by == "step"}
    hints: Dict[str, Optional[str]] = {}
    for name in sorted({a.material for a in assignments}, key=str.lower):
        found = defs.resolve(name)
        if found is None:
            hints[name] = family(name) if family is not None else None
            result = guess(name) if guess is not None and hints[name] is None else None
            if result is not None:
                nist_name, score = result
                found = defs.resolve(nist_name)
                found.name = name
                found.guessed = True
                found.origin = f"guess:{nist_name} score {score:.2f}"
        if found is None:
            unknown.append(name)
            continue
        resolved[name] = canonical.setdefault(found.name, found)
    if unknown:
        width = max(len(name) for name in unknown)
        count = len(unknown)
        lines = [f"ERROR: {count} material name{' has' if count == 1 else 's have'} no definition:"]
        for name in unknown:
            hint = hints[name]
            if hint is not None:
                why = f"the STEP file states it, and it {hint}" if name in from_step else f"it {hint}"
            else:
                closest = defs.nist.closest(name)
                why = f"no such NIST material; closest is {closest} (not used unless named)" if closest \
                    else "no such NIST material"
                if name in from_step:
                    why += ("; the STEP file states it: define it with --materials-defs, or name another with --assign"
                            " or --assign-from-gdml")
                elif not closest:
                    why += "; define it with --materials-defs"
            if name in map_only:
                why += (f"; --assign-from-gdml {map_only[name]} names it but is not read for definitions: "
                        "pass it as --materials-defs too if its <materials> are meant")
            lines.append(f"  {name:<{width}}  {why}")
        raise MaterialsError([_problem("no_definition", name, name) for name in unknown], "\n".join(lines))
    return resolved


def apply_media(resolved: Dict[str, Resolved], options: Dict[str, List[float]], in_field, defs=None):
    """Set each material's eight parameters: --medium NAME, the source's own, --medium default, --in-field, nothing."""
    default = options.get("default")
    named: Dict[str, Tuple[str, List[float]]] = {}
    unknown = []
    for name, params in options.items():
        if name == "default":
            continue
        found = resolved.get(name)
        if found is None and defs is not None:
            found = defs.resolve(name)
        if found is None:
            unknown.append(name)
        else:
            named[found.name] = (name, params)
    if unknown:
        lines = [f"--medium {name}: no such material" for name in unknown]
        raise MaterialsError([_problem("no_definition", n, n) for n in unknown], "ERROR: " + "\nERROR: ".join(lines))
    for material in {id(m): m for m in resolved.values()}.values():
        if material.name in named:
            label, params = named[material.name]
            material.medium, material.medium_source = list(params), f"--medium {label}"
        elif material.medium is not None:
            material.medium_source = "source"
        elif default is not None:
            material.medium, material.medium_source = list(default), "--medium default"
        elif in_field is not None:
            material.medium_source = "--in-field"
        else:
            material.medium_source = "none"


def _bom_density(assignment: Assignment, volumes, mass_unit):
    row = assignment.row
    volume = volumes.get(assignment.part.id)
    if row is None or not volume or volume <= 0. or row.mass is None or math.isnan(row.mass):
        return None
    density = row.mass * (1000. if (mass_unit or "kg").lower() == "kg" else 1.) / volume
    return density if BOM_DENSITY_MIN < density < BOM_DENSITY_MAX else None


def _ordered(assignments):
    """Each generated solid straight after the part it came from."""
    generated: Dict[str, List[Assignment]] = {}
    plain = []
    for assignment in assignments:
        source = assignment.part.generated_from
        if source is None:
            plain.append(assignment)
        else:
            generated.setdefault(source, []).append(assignment)
    out = []
    for assignment in plain:
        out.append(assignment)
        out.extend(generated.pop(assignment.part.id, []))
    for rest in generated.values():
        out.extend(rest)
    return out


def _step_density(assignment, material, step, warnings):
    """The STEP file's density of the part and how far it is from its material's, in %; a warning beyond the tolerance."""
    stated = step.get(assignment.part.id)
    if stated is None or stated.density_g_cm3 is None or is_generic(stated.name) or not material.density > 0.:
        return None, None
    percent = round(100. * abs(stated.density_g_cm3 - material.density) / material.density, 1)
    if percent <= STEP_APART_PERCENT:
        return stated.density_g_cm3, None
    warnings.append(f"{assignment.part.name}: the STEP file states {stated.density_g_cm3:g} g/cm3 for {stated.name}, "
                    f"{percent:.1f} % from {material.name} at {material.density:g} g/cm3")
    return stated.density_g_cm3, percent


def build_report(assignments, resolved, defs: DefinitionSet, volumes, mass_unit="kg", step=None):
    """The report as data: one row per leaf, in the order of the printed table.

    step: part id -> StepMaterial, with --materials-from-step; each row then carries the STEP density, and a density
    more than STEP_APART_PERCENT from the material's is a warning (Generic, Inventor's placeholder, is not compared).
    """
    rows = []
    step_warnings = []
    for assignment in _ordered(assignments):
        material = resolved[assignment.material]
        bom = _bom_density(assignment, volumes, mass_unit)
        apart = None
        if bom is not None and material.density > 0.:
            percent = 100. * abs(bom - material.density) / material.density
            if percent > APART_PERCENT:
                apart = int(round(percent))
        overrides = []
        for label, other in assignment.overrides:
            meaning = resolved.get(other) or defs.resolve(other)
            if meaning is None or meaning.name != material.name:
                overrides.append({"by": label, "material": other})
        no_row = assignment.table_present and assignment.row is None
        rows.append({"id": assignment.part.id, "part": assignment.part.name, "material": material.name,
                     "assigned_by": assignment.assigned_by, "matched_name": assignment.matched_name,
                     "defined_by": material.origin, "density_g_cm3": material.density,
                     "bom_density_g_cm3": bom, "bom_row": "no row" if no_row else None,
                     "density_apart_percent": apart, "overrides": overrides,
                     "from_default": assignment.from_default, "guessed": bool(material.guessed)})
        if step is not None:
            rows[-1]["step_density_g_cm3"], rows[-1]["step_density_apart_percent"] = \
                _step_density(assignment, material, step, step_warnings)
    materials = []
    for material in sorted({m.name: m for m in resolved.values()}.values(), key=lambda m: m.name.lower()):
        materials.append({"name": material.name, "defined_by": material.origin, "nist": material.nist,
                          "density_g_cm3": material.density, "radlen_cm": material.radlen, "intlen_cm": material.intlen,
                          "state": material.state, "medium": material.medium,
                          "medium_source": material.medium_source, "medium_name": material.medium_name,
                          "elements": [{"symbol": e.symbol, "Z": e.z, "A_g_mol": e.a, "mass_fraction": e.fraction}
                                       for e in material.elements]})
    notes = list(defs.notes)
    for material in sorted({m.name: m for m in resolved.values()}.values(), key=lambda m: m.name.lower()):
        if material.mee_eV:
            notes.append(f"{material.name}: the stated <MEE> of {material.mee_eV:g} eV is in materials.gdml only; geom.C and "
                         "scene.json do not carry it")
    return {"summary": {"parts": len(rows), "from_default": sum(r["from_default"] for r in rows),
                        "guessed": sum(r["guessed"] for r in rows)},
            "parts": rows, "materials": materials, "same_composition": defs.same_composition(),
            "nist_neighbours": _nist_neighbours(resolved, defs), "warnings": list(defs.warnings) + list(dict.fromkeys(step_warnings)),
            "notes": notes}


def _neighbour(nist_name, defined: Resolved, defs):
    record = defs.nist.record(nist_name)
    theirs = {int(e["Z"]): float(e["mass_fraction"]) for e in record["elements"]}
    ours = {e.z: e.fraction for e in defined.elements}
    largest = max(abs(ours.get(z, 0.) - theirs.get(z, 0.)) for z in set(ours) | set(theirs))
    return {"nist": nist_name, "defined": defined.name, "defined_by": defined.origin,
            "density_nist_g_cm3": record["density_g_cm3"], "density_defined_g_cm3": defined.density,
            "largest_fraction_difference": largest}


def _nist_neighbours(resolved, defs):
    """Pairs a person may want to look at: a used NIST material next to a defined one of the same makeup, and the reverse."""
    out = {}
    used = {m.name: m for m in resolved.values()}
    for material in used.values():
        if material.nist and not material.guessed:
            for name in defs.names():
                if defs.definitions[name].library and name not in used:
                    continue
                other = defs.resolve(name)
                if other is None or other.nist:
                    continue
                entry = _neighbour(material.nist, other, defs)
                if entry["largest_fraction_difference"] < NEIGHBOUR_FRACTION:
                    out[(entry["nist"], entry["defined"])] = entry
        elif not material.nist:
            closest = defs.nist.closest(material.name)
            if closest:
                entry = _neighbour(closest, material, defs)
                if entry["largest_fraction_difference"] < NEIGHBOUR_FRACTION:
                    out[(entry["nist"], entry["defined"])] = entry
    return [out[key] for key in sorted(out)]


def _density_text(value):
    if value >= 0.01:
        return f"{value:.2f}"
    return f"{value:.3g}"


def format_report(report) -> str:
    summary = report["summary"]
    lines = [f"Materials: {summary['parts']} parts, {summary['from_default']} from default, {summary['guessed']} guessed", ""]
    table = [("part", "material", "assigned by", "defined by", "g/cm3", "BOM g/cm3", "")]
    for row in report["parts"]:
        bom = "-" if row["bom_density_g_cm3"] is None else _density_text(row["bom_density_g_cm3"])
        if row["bom_row"]:
            bom = row["bom_row"]
        notes = []
        if row["density_apart_percent"] is not None:
            notes.append(f"<- {row['density_apart_percent']} % apart")
        if row["from_default"]:
            notes.append("from default")
        if row["guessed"]:
            notes.append("GUESSED")
        if row.get("step_density_apart_percent") is not None:
            notes.append(f"<- STEP {_density_text(row['step_density_g_cm3'])}, {row['step_density_apart_percent']:g} % apart")
        notes.extend(f"(overrides {o['by']} = {o['material']})" for o in row["overrides"])
        table.append((row["part"], row["material"], row["assigned_by"], row["defined_by"],
                      _density_text(row["density_g_cm3"]), bom, "  ".join(notes)))
    widths = [max(len(row[i]) for row in table) for i in range(6)]
    for row in table:
        lines.append("  ".join(f"{row[i]:<{widths[i]}}" for i in range(6)).rstrip() + ("  " + row[6] if row[6] else ""))
    for warning in report["warnings"]:
        lines.append(f"WARNING: {warning}")
    for note in report["notes"]:
        lines.append(f"NOTE: {note}")
    for group in report["same_composition"]:
        lines.append(f"NOTE: {' and '.join(group)} have the same mass fractions")
    for entry in report["nist_neighbours"]:
        lines.append(f"NOTE: {entry['defined']} ({entry['defined_by']}, {entry['density_defined_g_cm3']:.6g} g/cm3) and "
                     f"{entry['nist']} ({entry['density_nist_g_cm3']:.6g} g/cm3) are kept apart; largest fraction "
                     f"difference {entry['largest_fraction_difference']:.2g}")
    return "\n".join(lines)


def build_parts(leaf_ids, names, placements, generated) -> List[Part]:
    """One Part per leaf with its names by level, walking the placement edges up; generated solids follow their part."""
    parents: Dict[str, List[str]] = {}
    for placement in placements:
        parents.setdefault(placement[1], []).append(placement[0])

    def name_of(key):
        return names.get(key) or key

    parts = {}
    for lid in leaf_ids:
        source = generated.get(lid)
        start = source if source is not None else lid
        own = name_of(lid)
        chain = [[own]]
        seen_names = {own}
        seen_ids = {lid, start}
        level = [start]
        while level:
            above = []
            for key in level:
                for parent in parents.get(key, []):
                    if parent not in seen_ids:
                        seen_ids.add(parent)
                        above.append(parent)
            names_here = []
            for key in above:
                candidate = name_of(key)
                if candidate not in seen_names:
                    seen_names.add(candidate)
                    names_here.append(candidate)
            if names_here:
                chain.append(names_here)
            level = above
        parts[lid] = Part(id=lid, name=own, chain=chain, generated_from=source)
    plain = [lid for lid in leaf_ids if lid not in generated]
    out = []
    for lid in plain:
        out.append(parts[lid])
        out.extend(parts[g] for g in leaf_ids if generated.get(g) == lid)
    return out
