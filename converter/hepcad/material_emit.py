# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""What the explicit mode writes from one resolved model: the materials block of geom.C, materials.gdml, the manifest records."""

import re
from typing import Dict, List
from xml.sax.saxutils import quoteattr

from .material_assign import PARAM_NAMES

GDML_PREFIX = "CAD_"
TGEO_PASCAL = 6241.509074460763  # TGeoUnit::pascal; TGeoMaterial keeps pressure in that unit
ATOMIC_MASS_WARNING = 1e-3
_STATE = {"solid": "kMatStateSolid", "liquid": "kMatStateLiquid", "gas": "kMatStateGas"}


def _n(value) -> str:
    """The shortest text that reads back as the same double."""
    text = repr(float(value))
    return text[:-2] if text.endswith(".0") else text


def _unique(resolved) -> List:
    """Each material once, however many names lead to it, ordered by name."""
    return sorted({m.name: m for m in resolved.values()}.values(), key=lambda m: m.name.lower())


def _cpp_names(materials) -> Dict[str, str]:
    out: Dict[str, str] = {}
    taken = set()
    for material in materials:
        base = re.sub(r"\W", "_", material.name)
        safe, k = base, 2
        while safe in taken:
            safe, k = f"{base}_{k}", k + 1
        taken.add(safe)
        out[material.name] = safe
    return out


def _literal(text):
    return text.replace("\\", "\\\\").replace('"', '\\"')


def emit_tgeo(resolved, in_field=None):
    """The block of build(): materials by composition, their negative SetRadLen, media with eight parameters."""
    materials = _unique(resolved)
    safe = _cpp_names(materials)
    cpp: List[str] = []
    arrays: Dict[tuple, str] = {}
    for material in materials:
        if material.medium is not None and tuple(material.medium) not in arrays:
            name = f"mediumParams{len(arrays) + 1}"
            arrays[tuple(material.medium)] = name
            cpp.append(f"  Double_t {name}[8] = {{{', '.join(f'{_n(p)}' for p in material.medium)}}};")
    if arrays:
        cpp.append("")
    uses_field = in_field is not None and any(getattr(m, "medium_source", None) == "--in-field" for m in materials)
    if uses_field:
        cpp.append("  // Field tracking parameters from the live field; the seeds are that query's own fallback.")
        cpp.append(f"  int   cad_ifield = {int(in_field[0])};")
        cpp.append(f"  float cad_fieldm = {float(in_field[1]):.17g};")
        cpp.append("  cadFieldTrackingParams(cad_ifield, cad_fieldm);")
        cpp.append("")
    variables: Dict[str, str] = {}
    for number, material in enumerate(materials, start=1):
        s = safe[material.name]
        mat, med, literal = f"mat_{s}", f"med_{s}", _literal(material.name)
        cpp.append(f"  // {material.name}  [{material.origin}]")
        if len(material.elements) == 1:
            element = material.elements[0]
            cpp.append(f'  TGeoMaterial *{mat} = new TGeoMaterial("{literal}", {_n(element.a)}, {element.z}., {_n(material.density)});')
        else:
            cpp.append(f'  TGeoMixture *{mat} = new TGeoMixture("{literal}", {len(material.elements)}, {_n(material.density)});')
            for index, element in enumerate(material.elements):
                cpp.append(f"  {mat}->DefineElement({index}, {_n(element.a)}, {element.z}., {_n(element.fraction)});")
        if material.state:
            cpp.append(f"  {mat}->SetState(TGeoMaterial::{_STATE[material.state]});")
        if material.temperature_K:
            cpp.append(f"  {mat}->SetTemperature({_n(material.temperature_K)});")
        if material.pressure_Pa:
            cpp.append(f"  {mat}->SetPressure({_n(material.pressure_Pa * TGEO_PASCAL)});")
        cpp.append(f"  {mat}->SetRadLen({_n(-material.radlen)}, {_n(-material.intlen)});")
        if material.medium is not None:
            cpp.append(f'  TGeoMedium *{med} = new TGeoMedium("{literal}", {number}, {mat}, {arrays[tuple(material.medium)]});')
        else:
            cpp.append(f'  TGeoMedium *{med} = new TGeoMedium("{literal}", {number}, {mat});')
            if uses_field and material.medium_source == "--in-field":
                for index, key in enumerate(PARAM_NAMES):
                    if key == "ifield":
                        cpp.append(f"  {med}->SetParam({index}, cad_ifield);   // ifield, from the live field")
                    elif key == "fieldm":
                        cpp.append(f"  {med}->SetParam({index}, cad_fieldm);   // fieldm, from the live field")
                    else:
                        cpp.append(f"  {med}->SetParam({index}, 0);   // {key} (transport default)")
        cpp.append("")
        variables[material.name] = med
    for name, material in resolved.items():
        variables[name] = variables[material.name]
    return "\n".join(cpp), variables


def gdml_names(names) -> Dict[str, str]:
    """The name of each material in materials.gdml: the CAD_ prefix, and characters every GDML reader takes."""
    out: Dict[str, str] = {}
    taken = set()
    for name in names:
        base = GDML_PREFIX + re.sub(r"[^\w.+-]", "_", name)
        safe, k = base, 2
        while safe in taken:
            safe, k = f"{base}_{k}", k + 1
        taken.add(safe)
        out[name] = safe
    return out


def write_gdml(path, resolved, warn=None) -> Dict[str, str]:
    """materials.gdml: every element spelled out, no G4_* reference. Returns material name -> its name in the file."""
    materials = _unique(resolved)
    names = gdml_names([m.name for m in materials])
    elements: Dict[int, tuple] = {}
    for material in materials:
        for element in material.elements:
            known = elements.setdefault(element.z, (element.symbol, element.a, material.name))
            if abs(known[1] - element.a) > ATOMIC_MASS_WARNING * known[1] and warn is not None:
                warn(f"{material.name}: element {element.symbol} has A = {element.a:g}, but materials.gdml holds one A per "
                     f"element and writes {known[1]:g} from {known[2]}; geom.C and scene.json keep {element.a:g}")
    lines = ['<?xml version="1.0"?>',
             "<!-- Written by the converter. In a DD4hep compact file include DDDetectors/compact/elements.xml first: -->",
             "<!-- DD4hep's element table then knows every Z and crashes otherwise. All names carry the CAD_ prefix,   -->",
             "<!-- so that a material of the same name in another file cannot silently take the place of ours.         -->",
             "<materials>"]
    for z in sorted(elements):
        symbol, a, _ = elements[z]
        lines.append(f'  <element name={quoteattr(GDML_PREFIX + symbol)} formula={quoteattr(symbol)} Z="{z}"><atom unit="g/mole" value="{_n(a)}"/></element>')
    for material in materials:
        state = f' state="{material.state}"' if material.state else ""
        lines.append(f"  <!-- {material.name.replace('--', '- -')}  [{material.origin.replace('--', '- -')}] -->")
        lines.append(f"  <material name={quoteattr(names[material.name])}{state}>")
        if material.temperature_K:
            lines.append(f'    <T unit="K" value="{_n(material.temperature_K)}"/>')
        if material.pressure_Pa:
            lines.append(f'    <P unit="pascal" value="{_n(material.pressure_Pa)}"/>')
        if material.mee_eV:
            lines.append(f'    <MEE unit="eV" value="{_n(material.mee_eV)}"/>')
        lines.append(f'    <D unit="g/cm3" value="{_n(material.density)}"/>')
        for element in material.elements:
            lines.append(f'    <fraction n="{_n(element.fraction)}" ref={quoteattr(GDML_PREFIX + elements[element.z][0])}/>')
        lines.append("  </material>")
    lines.append("</materials>")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    out = dict(names)
    for name, material in resolved.items():
        out[name] = names[material.name]
    return out


def scene_records(resolved) -> List[dict]:
    """The manifest's materials, with the optional fields of the explicit mode."""
    materials = _unique(resolved)
    names = gdml_names([m.name for m in materials])
    records = []
    for material in materials:
        record = {"name": material.name, "resolved": True, "nist": material.nist,
                  "density_g_cm3": material.density, "radlen_cm": material.radlen, "intlen_cm": material.intlen,
                  "note": "guessed" if material.guessed else "",
                  "elements": [{"symbol": e.symbol, "Z": e.z, "A_g_mol": e.a, "mass_fraction": e.fraction}
                               for e in material.elements],
                  "origin": material.origin, "compact_name": names[material.name]}
        for key, value in (("state", material.state), ("temperature_K", material.temperature_K),
                           ("pressure_Pa", material.pressure_Pa)):
            if value:
                record[key] = value
        if material.medium is not None:
            record["medium"] = dict(zip(PARAM_NAMES, material.medium))
        if getattr(material, "medium_source", None):
            record["medium_source"] = material.medium_source
        records.append(record)
    return records
