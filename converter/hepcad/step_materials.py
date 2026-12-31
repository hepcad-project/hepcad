# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The material name and density that a STEP file states for each part, read through XCAF.

The converter reads them only with --materials-from-step. A name is carried exactly as stated and no composition is
guessed. OCCT's reader gives densities in g/cm3, but it converts only the length unit and ignores a prefix on the
gram, so a density whose unit is not grams per cubic metre, centimetre or millimetre is not carried.
"""

import re
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple

GENERIC = "Generic"  # Inventor's placeholder material, at 1 g/cm3
REPORT_NAME = "step_materials.json"


@dataclass(frozen=True)
class StepMaterial:
    name: str
    density_g_cm3: Optional[float]  # None when the file states none, or states it in a unit that is not read


def is_generic(name: str) -> bool:
    return name.strip().casefold() == GENERIC.casefold()


def base_entry(key: str) -> str:
    """The XCAF label entry of a leaf key: without a body suffix (#b1), a clip path (@r1/...) or @pruned."""
    return re.split(r"[@#]", key, maxsplit=1)[0]


def densities(by_part: Dict[str, StepMaterial]) -> Dict[str, Optional[float]]:
    """Each name's density where every part of that name states the same one, else None."""
    stated: Dict[str, set] = {}
    for material in by_part.values():
        stated.setdefault(material.name, set()).add(material.density_g_cm3)
    return {name: next(iter(values)) if len(values) == 1 else None for name, values in sorted(stated.items())}


# --- the density unit, from the text of the file

_DENSITY_ITEM = re.compile(r"MEASURE_REPRESENTATION_ITEM\s*\(\s*'([^']*density[^']*)'\s*,\s*[A-Z_]+\s*\(\s*[^)]*\)\s*,"
                           r"\s*#(\d+)\s*\)", re.IGNORECASE)
_LENGTH_PREFIXES = {"$": "m", ".CENTI.": "cm", ".MILLI.": "mm"}


_STATEMENT = re.compile(r"#(\d+)\s*=\s*((?:[^;']|'(?:[^']|'')*')*);")


def _references(statement: str) -> List[int]:
    return [int(n) for n in re.findall(r"#(\d+)", statement)]


class _Entities:
    """The statements that some numbered entities reach, read in one pass over the file per level of reference."""

    def __init__(self, text: str, roots: Iterable[int], depth: int = 6):
        self.statements: Dict[int, str] = {}
        wanted = set(roots)
        for _ in range(depth):
            if not wanted:
                break
            found = {}
            for match in _STATEMENT.finditer(text):
                number = int(match.group(1))
                if number in wanted:
                    found[number] = " ".join(match.group(2).split())
                    if len(found) == len(wanted):
                        break
            self.statements.update(found)
            wanted = {n for statement in found.values() for n in _references(statement)} - set(self.statements)

    def __getitem__(self, number: int) -> str:
        return self.statements.get(number, "")


def _mass_is_gram(entities: _Entities, statement: str) -> bool:
    if re.search(r"SI_UNIT\s*\(\s*\$\s*,\s*\.GRAM\.\s*\)", statement):
        return True
    based = re.search(r"CONVERSION_BASED_UNIT\s*\(\s*'[^']*'\s*,\s*#(\d+)\s*\)", statement)
    if not based:
        return False
    measure = re.search(r"MASS_MEASURE\s*\(\s*([-+0-9.Ee]+)\s*\)\s*,\s*#(\d+)", entities[int(based.group(1))])
    if not measure:
        return False
    unit = entities[int(measure.group(2))]
    factor = float(measure.group(1))
    return (re.search(r"SI_UNIT\s*\(\s*\.KILO\.\s*,\s*\.GRAM\.\s*\)", unit) is not None and factor == 1.e-3) or \
        (re.search(r"SI_UNIT\s*\(\s*\$\s*,\s*\.GRAM\.\s*\)", unit) is not None and factor == 1.)


def _density_unit(entities: _Entities, number: int) -> Optional[str]:
    """'g/cm3' and the like for a unit OCCT reads correctly, else None."""
    elements = [entities[n] for n in _references(entities[number])] if "DERIVED_UNIT" in entities[number] else []
    mass = length = None
    for element in elements:
        parsed = re.match(r"DERIVED_UNIT_ELEMENT\s*\(\s*#(\d+)\s*,\s*([-+0-9.Ee]+)\s*\)", element)
        if not parsed:
            return None
        unit, exponent = entities[int(parsed.group(1))], float(parsed.group(2))
        if "MASS_UNIT" in unit and exponent == 1. and _mass_is_gram(entities, unit):
            mass = "g"
        elif "LENGTH_UNIT" in unit and exponent == -3.:
            si = re.search(r"SI_UNIT\s*\(\s*(\$|\.[A-Z]+\.)\s*,\s*\.METRE\.\s*\)", unit)
            length = _LENGTH_PREFIXES.get(si.group(1)) if si else None
        else:
            return None
    return f"{mass}/{length}3" if len(elements) == 2 and mass and length else None


def _si_name(statement: str) -> str:
    si = re.search(r"SI_UNIT\s*\(\s*(\$|\.([A-Z]+)\.)\s*,\s*\.([A-Z]+)\.\s*\)", statement)
    return ((si.group(2) or "") + si.group(3)).lower() if si else "?"


def _describe(entities: _Entities, number: int) -> str:
    """A unit as text, such as "gram (0.001 kilogram)^1 centimetre^-3"."""
    parts = []
    for reference in _references(entities[number]):
        parsed = re.match(r"DERIVED_UNIT_ELEMENT\s*\(\s*#(\d+)\s*,\s*([-+0-9.Ee]+)\s*\)", entities[reference])
        if not parsed:
            continue
        unit = entities[int(parsed.group(1))]
        based = re.search(r"CONVERSION_BASED_UNIT\s*\(\s*'([^']*)'\s*,\s*#(\d+)", unit)
        if based:
            measure = entities[int(based.group(2))]
            factor = re.search(r"MEASURE\s*\(\s*([-+0-9.Ee]+)\s*\)\s*,\s*#(\d+)", measure)
            name = based.group(1) + (f" ({float(factor.group(1)):g} {_si_name(entities[int(factor.group(2))])})"
                                     if factor else "")
        else:
            name = _si_name(unit)
        parts.append(f"{name}^{float(parsed.group(2)):g}")
    return " ".join(parts) or f"#{number}"


def density_unit_problem(path: str) -> Optional[str]:
    """None when every density of the file is in grams per cubic metre, centimetre or millimetre, else why not."""
    with open(path, encoding="latin-1") as handle:
        text = handle.read()
    units = {int(item.group(2)) for item in _DENSITY_ITEM.finditer(text)}
    if not units:
        return None
    entities = _Entities(text, units)
    unread = sorted(unit for unit in units if _density_unit(entities, unit) is None)
    if not unread:
        return None
    return (f"the file states {len(unread)} density unit(s) that are not grams per cubic metre, centimetre or "
            f"millimetre, for example #{unread[0]} ({_describe(entities, unread[0])}); no density is carried")


# --- the names and densities, through XCAF; needs pythonOCC

def _material_on(label) -> Optional[StepMaterial]:
    from OCC.Core.TDataStd import TDataStd_TreeNode, Handle_TDataStd_TreeNode_DownCast
    from OCC.Core.XCAFDoc import XCAFDoc_MaterialTool, xcafdoc
    attribute = label.FindAttribute(xcafdoc.MaterialRefGUID(), TDataStd_TreeNode())
    node = Handle_TDataStd_TreeNode_DownCast(attribute) if attribute is not None else None
    if node is None or not node.HasFather():
        return None
    found, name, _description, density, _density_name, _value_type = XCAFDoc_MaterialTool.GetMaterial(
        node.Father().Label())
    if not found or not name.strip():
        return None
    return StepMaterial(name, float(density) if density > 0. else None)


def read(shape_tool, step_path: str, leaf_keys: Iterable[str], shapes: Dict[str, object]) -> \
        Tuple[Dict[str, StepMaterial], List[str]]:
    """The STEP material of each leaf, and notes on what could not be carried.

    A leaf takes the material on its definition's label. A STEP file states a material per part, and OCCT puts some
    on the label of the part's first solid instead: a leaf whose definition's label has none takes the material of its
    own body's sub-shape label, else the one material of all its sub-shape labels, and none when they disagree. `shapes` is the
    converter's leaf key -> unclipped shape.
    """
    from OCC.Core.TDF import TDF_Label, TDF_LabelSequence, TDF_Tool
    notes: List[str] = []
    problem = density_unit_problem(step_path)
    if problem:
        notes.append(problem)
    out: Dict[str, StepMaterial] = {}
    stated_below: Dict[str, list] = {}  # base entry -> (sub-shape, material) of its sub-shape labels
    for key in leaf_keys:
        label = TDF_Label()
        TDF_Tool.Label(shape_tool.BaseLabel().Data(), base_entry(key), label, False)
        if label.IsNull():
            continue
        material = _material_on(label)
        if material is None:
            entry = base_entry(key)
            if entry not in stated_below:
                subs = TDF_LabelSequence()
                shape_tool.GetSubShapes(label, subs)
                stated_below[entry] = [(shape_tool.GetShape(subs.Value(i)), _material_on(subs.Value(i)))
                                       for i in range(1, subs.Length() + 1)]
            found = stated_below[entry]
            own = shapes.get(key)
            mine = {m for shape, m in found if m is not None and own is not None and shape.IsPartner(own)}
            distinct = mine or {m for _, m in found if m is not None}
            if len(distinct) == 1:
                material = distinct.pop()
            elif distinct:
                notes.append(f"{key}: its sub-shapes state {len(distinct)} different materials; none is carried")
        if material is not None:
            out[key] = material if problem is None else StepMaterial(material.name, None)
    return out, notes


# --- the report

def report(by_part: Dict[str, StepMaterial], leaf_ids: Iterable[str], names: Dict[str, str],
           notes: Iterable[str] = ()) -> dict:
    """Every STEP material name with its parts and density, and the parts that say Generic or state nothing.

    A part is one XCAF definition; its bodies, the solids, are counted apart.
    """
    leaf_ids = list(leaf_ids)
    entries = list(dict.fromkeys(base_entry(key) for key in leaf_ids))

    def part_names(keys):
        return sorted({names.get(key) or base_entry(key) for key in keys}, key=str.lower)

    def parts_of(keys):
        return len({base_entry(key) for key in keys})

    agreed = densities(by_part)
    materials = []
    for name in sorted(agreed, key=str.lower):
        keys = [key for key in leaf_ids if key in by_part and by_part[key].name == name]
        stated = sorted({by_part[key].density_g_cm3 for key in keys}, key=lambda d: (d is None, d or 0.))
        materials.append({"name": name, "density_g_cm3": agreed[name], "densities_g_cm3": stated,
                          "parts": parts_of(keys), "solids": len(keys), "part_names": part_names(keys),
                          "generic": is_generic(name)})
    generic = [key for key in leaf_ids if key in by_part and is_generic(by_part[key].name)]
    without = [key for key in leaf_ids if key not in by_part]
    return {"summary": {"parts": len(entries), "solids": len(leaf_ids),
                        "stating": parts_of(key for key in leaf_ids if key in by_part), "names": len(materials),
                        "generic": parts_of(generic), "without_material": parts_of(without)},
            "materials": materials, "generic": part_names(generic), "without_material": part_names(without),
            "notes": list(notes)}


def _density(value) -> str:
    return "-" if value is None else f"{value:.2f}" if value >= 0.01 else f"{value:.3g}"


def format_report(data: dict) -> str:
    summary = data["summary"]
    lines = [f"STEP materials: {summary['stating']} of {summary['parts']} parts ({summary['solids']} solids) state "
             f"one of {summary['names']} names; \"{GENERIC}\" on {summary['generic']}, nothing on "
             f"{summary['without_material']}", ""]
    table = [("material", "g/cm3", "parts", "part names", "")]
    for material in data["materials"]:
        flags = [f"{GENERIC}: Inventor's placeholder at 1 g/cm3, not a material"] if material["generic"] else []
        if material["density_g_cm3"] is None and len(material["densities_g_cm3"]) > 1:
            flags.append("its parts state " + ", ".join(_density(d) for d in material["densities_g_cm3"]))
        flag = "<- " + "; ".join(flags) if flags else ""
        table.append((material["name"], _density(material["density_g_cm3"]), str(material["parts"]),
                      ", ".join(material["part_names"]), flag))
    if data["without_material"]:
        table.append(("(none)", "-", str(summary["without_material"]), ", ".join(data["without_material"]),
                      "<- no material"))
    widths = [max(len(row[i]) for row in table) for i in range(4)]
    for row in table:
        lines.append("  ".join(f"{row[i]:<{widths[i]}}" for i in range(4)).rstrip() + ("  " + row[4] if row[4] else ""))
    return "\n".join(lines)
