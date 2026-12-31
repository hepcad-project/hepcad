# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Writes standard.gdml and standard_reference.csv from the recipes below: python3 make_standard.py, in this folder.

The recipes are the source of the library: edit them here and rerun, never the GDML by hand. The reference values are
computed from the recipes, not from the GDML, so that a GDML that drifts from them fails the tests. The element values
come from the Geant4 NIST dump of the converter and from pdg_elements.csv, transcribed from the PDG tables.
"""
import csv, json, os, sys

# name, standard, source, density g/cm3, state, kind ("mass" element fractions in %, "atoms" counts, "mix" of
# (fraction, formula-or-element dict)), composition, MEE eV or None
ENTRIES = [
 ("AA6061", "ASTM B209, UNS A96061", "Aluminum Association, International Alloy Designations (Teal Sheets): Si 0.40-0.8, Cu 0.15-0.40, Mg 0.8-1.2, Cr 0.04-0.35",
  2.70, "solid", "mass", {"Si": 0.60, "Cu": 0.275, "Mg": 1.0, "Cr": 0.195}, None),
 ("AA6082", "EN 573-3, EN AW-6082", "EN 573-3: Si 0.7-1.3, Mn 0.40-1.0, Mg 0.6-1.2",
  2.70, "solid", "mass", {"Si": 1.0, "Mn": 0.70, "Mg": 0.90}, None),
 ("AA7075", "ASTM B209, UNS A97075", "Aluminum Association Teal Sheets: Zn 5.1-6.1, Mg 2.1-2.9, Cu 1.2-2.0, Cr 0.18-0.28",
  2.81, "solid", "mass", {"Zn": 5.6, "Mg": 2.5, "Cu": 1.6, "Cr": 0.23}, None),
 ("AA5083", "ASTM B209, UNS A95083", "Aluminum Association Teal Sheets: Mg 4.0-4.9, Mn 0.40-1.0, Cr 0.05-0.25",
  2.66, "solid", "mass", {"Mg": 4.45, "Mn": 0.70, "Cr": 0.15}, None),
 ("AlBeMet162", "Materion AlBeMet AM162", "Materion AlBeMet AM162 datasheet: 62 % Be and 38 % Al by mass, 2.071 g/cm3",
  2.071, "solid", "mass", {"Be": 62.0, "Al": 38.0}, None),
 ("AISI304", "ASTM A240, UNS S30400 (EN 1.4301)", "ASTM A240: Cr 17.5-19.5, Ni 8.0-10.5; density 8.00 from ASM Handbook vol. 1",
  8.00, "solid", "mass", {"Cr": 18.5, "Ni": 9.25}, None),
 ("AISI304L", "ASTM A240, UNS S30403 (EN 1.4307, 1.4306)", "ASTM A240: Cr 17.5-19.5, Ni 8.0-12.0; density 8.00 from ASM Handbook vol. 1",
  8.00, "solid", "mass", {"Cr": 18.5, "Ni": 10.0}, None),
 ("AISI316L", "ASTM A240, UNS S31603 (EN 1.4404)", "ASTM A240: Cr 16.0-18.0, Ni 10.0-14.0, Mo 2.00-3.00; density 8.00 from ASM Handbook vol. 1",
  8.00, "solid", "mass", {"Cr": 17.0, "Ni": 12.0, "Mo": 2.5}, None),
 ("AISI440C", "ASTM A276, UNS S44004 (EN 1.4125)", "ASTM A276: C 0.95-1.20, Cr 16.0-18.0; density 7.75 (0.280 lb/in3) as in common datasheets such as AK Steel's",
  7.75, "solid", "mass", {"C": 1.075, "Cr": 17.0}, None),
 ("S235JR", "EN 10025-2", "EN 10025-2 states only maxima (C 0.17, Mn 1.40, ...), so the nominal composition is iron; density 7.85 from EN 10025-1",
  7.85, "solid", "mass", {}, None),
 ("Cu_OFE", "ASTM B170 grade 1, UNS C10100 (EN CW009A)", "ASTM B170: Cu 99.99 min; density 8.94 from the Copper Development Association",
  8.94, "solid", "mass", {}, None),
 ("CuCrZr", "EN 12163 CW106C, UNS C18150", "EN 12163: Cr 0.5-1.2, Zr 0.03-0.3; density 8.89 from the Copper Development Association (C18150)",
  8.89, "solid", "mass", {"Cr": 0.85, "Zr": 0.165}, None),
 ("Brass_CW614N", "EN 12164 CW614N (CuZn39Pb3)", "EN 12164: Cu 57.0-59.0, Pb 2.5-3.5, Zn balance; density 8.47 from the Deutsches Kupferinstitut datasheet",
  8.47, "solid", "mass", {"Cu": 58.0, "Pb": 3.0}, None),
 ("Ti6Al4V", "ASTM B265 grade 5, UNS R56400", "ASTM B265: Al 5.5-6.75, V 3.5-4.5; density 4.43 from ASM Handbook vol. 2",
  4.43, "solid", "mass", {"Al": 6.125, "V": 4.0}, None),
 ("Ti_Grade2", "ASTM B265 grade 2, UNS R50400", "ASTM B265 states only maxima for grade 2, so the nominal composition is titanium; density 4.51 from ASM Handbook vol. 2",
  4.51, "solid", "mass", {}, None),
 ("W_pure", "ASTM B760", "ASTM B760: W 99.95 min; density 19.25 from ASTM B760's nominal value",
  19.25, "solid", "mass", {}, None),
 ("WHA_95W", "ASTM B777 class 3", "ASTM B777 class 3: W 95 nominal, density 17.9-18.1; the binder Ni:Fe 7:3 is the common choice, not fixed by the standard",
  18.0, "solid", "mass", {"Ni": 3.5, "Fe": 1.5}, None),
 ("Be_S200F", "Materion S-200F", "Materion S-200F datasheet: Be 98.5 min, BeO 1.5 max; density 1.85",
  1.85, "solid", "mass", {}, None),
 ("Inconel718", "ASTM B637, UNS N07718", "ASTM B637: Ni 50.0-55.0, Cr 17.0-21.0, Nb 4.75-5.50, Mo 2.80-3.30, Ti 0.65-1.15, Al 0.20-0.80, Fe balance; density 8.19 from Special Metals",
  8.19, "solid", "mass", {"Ni": 52.5, "Cr": 19.0, "Nb": 5.125, "Mo": 3.05, "Ti": 0.90, "Al": 0.50}, None),
 ("Invar36", "ASTM F1684, UNS K93603", "ASTM F1684: Ni 36 nominal; density 8.05 from ASM Handbook vol. 2",
  8.05, "solid", "mass", {"Ni": 36.0}, None),
 ("Kapton", "DuPont Kapton HN, PMDA-ODA", "C22H10N2O5 at 1.42 g/cm3, as in the DuPont datasheet; mean excitation energy 79.6 eV as Geant4's G4_KAPTON",
  1.42, "solid", "atoms", {"C": 22, "H": 10, "N": 2, "O": 5}, 79.6),
 ("PEEK", "Victrex PEEK 450G", "C19H12O3 at 1.30 g/cm3, as in the Victrex 450G datasheet",
  1.30, "solid", "atoms", {"C": 19, "H": 12, "O": 3}, None),
 ("PTFE", "ASTM D4894", "C2F4 at 2.20 g/cm3, the upper end of ASTM D4894's range and Geant4's G4_TEFLON",
  2.20, "solid", "atoms", {"C": 2, "F": 4}, 99.1),
 ("Epoxy_DGEBA", "bisphenol A diglycidyl ether resin", "C21H24O4 at 1.20 g/cm3, an uncured DGEBA resin as the matrix of G10, FR4 and CFRP; the hardener is not included",
  1.20, "solid", "atoms", {"C": 21, "H": 24, "O": 4}, None),
 ("G10", "NEMA LI 1 grade G-10", "60 % E-glass and 40 % Epoxy_DGEBA by mass; the E-glass is a typical one within the ranges of ASTM D578 (SiO2 55, CaO 22, Al2O3 14, B2O3 8, MgO 1); density 1.80 as PDG's G10",
  1.80, "solid", "mix", [(0.60, "EGLASS"), (0.40, "EPOXY")], None),
 ("FR4", "NEMA LI 1 grade FR-4", "G10 with 7.5 % bromine by mass of the laminate, taken from the resin (PDG: FR4 has 7-8 % bromide): 60 % E-glass, 32.5 % Epoxy_DGEBA, 7.5 % Br; density 1.85",
  1.85, "solid", "mix", [(0.60, "EGLASS"), (0.325, "EPOXY"), (0.075, {"Br": 1})], None),
 ("CFRP", "carbon fibre and epoxy, 60 % fibre by volume", "Typical aerospace laminate, not a standard: carbon fibre at 1.80 g/cm3 and Epoxy_DGEBA at 1.20, 60:40 by volume, so 69.2 % fibre by mass and 1.56 g/cm3",
  1.56, "solid", "mix", [(1.08 / 1.56, {"C": 1}), (0.48 / 1.56, "EPOXY")], None),
 ("Air", "dry air near sea level", "The composition and density of Geant4's G4_AIR (NIST), with its mean excitation energy 85.7 eV",
  0.00120479, "gas", "mass", {"C": 0.0124, "N": 75.5268, "O": 23.1781, "Ar": 1.2827}, 85.7),
 ("Water", "liquid water", "H2O at 1.0 g/cm3 with the mean excitation energy 78 eV, as Geant4's G4_WATER",
  1.0, "liquid", "atoms", {"H": 2, "O": 1}, 78.0),
]
BASE = {"AA6061": "Al", "AA6082": "Al", "AA7075": "Al", "AA5083": "Al", "AISI304": "Fe", "AISI304L": "Fe", "AISI316L": "Fe",
        "AISI440C": "Fe", "S235JR": "Fe", "Cu_OFE": "Cu", "CuCrZr": "Cu", "Brass_CW614N": "Zn", "Ti6Al4V": "Ti",
        "Ti_Grade2": "Ti", "W_pure": "W", "WHA_95W": "W", "Be_S200F": "Be", "Inconel718": "Fe", "Invar36": "Fe"}
EGLASS = [(55, {"Si": 1, "O": 2}), (22, {"Ca": 1, "O": 1}), (14, {"Al": 2, "O": 3}), (8, {"B": 2, "O": 3}), (1, {"Mg": 1, "O": 1})]
EPOXY = {"C": 21, "H": 24, "O": 4}

HERE = os.path.dirname(os.path.abspath(__file__))
nist = json.load(open(os.path.join(HERE, "..", "g4_nist_database", "G4_NIST_DB.json")))["materials"]
with open(os.path.join(HERE, "pdg_elements.csv")) as handle:
    PDG = {row["symbol"]: (float(row["X0_g_cm2"]), float(row["lambda_g_cm2"]))
           for row in csv.DictReader(line for line in handle if not line.startswith("#"))}
NIST_REF = {"Air": "G4_AIR", "Water": "G4_WATER", "Kapton": "G4_KAPTON", "PTFE": "G4_TEFLON", "Cu_OFE": "G4_Cu",
            "W_pure": "G4_W", "Be_S200F": "G4_Be", "Ti_Grade2": "G4_Ti", "S235JR": "G4_Fe"}
A, LAMBDA = {}, {}
for name, rec in nist.items():
    els = rec.get("elements") or []
    if len(els) == 1 and name == "G4_" + els[0]["symbol"]:
        A[els[0]["symbol"]] = (int(els[0]["Z"]), float(els[0]["A_g_mol"]))
        LAMBDA[els[0]["symbol"]] = rec["intlen_cm"] * rec["density_g_cm3"]

def by_mass(formula):
    total = sum(n * A[e][1] for e, n in formula.items())
    return {e: n * A[e][1] / total for e, n in formula.items()}

def add(out, fractions, weight):
    for e, w in fractions.items():
        out[e] = out.get(e, 0.) + w * weight

def mix(parts):
    out = {}
    for weight, part in parts:
        if part == "EGLASS":
            glass = {}
            for w, f in EGLASS:
                add(glass, by_mass(f), w / 100.)
            add(out, glass, weight)
        elif part == "EPOXY":
            add(out, by_mass(EPOXY), weight)
        else:
            add(out, by_mass(part), weight)
    return out

used, materials, exact = set(), [], {}
for name, std, source, density, state, kind, comp, mee in ENTRIES:
    if kind == "mass":
        fr = {e: v / 100. for e, v in comp.items()}
        if name in BASE:
            fr[BASE[name]] = 1. - sum(fr.values())
        body = [("fraction", e, f"{w:.6g}") for e, w in sorted(fr.items(), key=lambda x: -x[1])]
    elif kind == "atoms":
        fr = by_mass(comp)
        body = [("composite", e, str(n)) for e, n in comp.items()]
    else:
        fr = mix(comp)
        body = [("fraction", e, f"{w:.6g}") for e, w in sorted(fr.items(), key=lambda x: -x[1])]
    exact[name] = (density, fr)
    used.update(e for _, e, _ in body)
    materials.append((name, std, source, density, state, body, mee))

lines = ['<?xml version="1.0" encoding="UTF-8"?>',
         '<!-- Copyright (C) CERN',
         '     SPDX-License-Identifier: Apache-2.0',
         '',
         '     The standard materials library of hepcad-convert, chosen with its option materials-library standard.',
         '     Each material is the nominal composition of the standard it names: the midpoint of each range the standard',
         '     gives, with elements that have only a maximum left out and the base element taking the balance. Mass',
         '     fractions are rounded to six digits. The densities are nominal values from the source named for each.',
         '     These are documented approximations: a part made of a specific heat or batch may differ. A definition of',
         '     your own, given with the option materials-defs, overrides an entry; the report names the entry each part got.',
         '     The aliases of the CAD spellings are in standard_aliases.csv, the validation references and their',
         '     tolerances in standard_reference.csv; make_standard.py writes this file and that one from its recipes.',
         '     Element A values are Geant4 NIST values. Geant4 and ROOT load the file as it is, with a world box;',
         '     ROOT\'s own GDML reader then computes X0 by its own formula, up to 2.3 % below these values, whereas',
         '     the converter writes them into geom.C. -->',
         '<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"',
         '      xsi:noNamespaceSchemaLocation="http://service-spi.web.cern.ch/service-spi/app/releases/GDML/schema/gdml.xsd">',
         '  <materials>']
for e in sorted(used, key=lambda e: A[e][0]):
    z, a = A[e]
    lines.append(f'    <element name="{e}" formula="{e}" Z="{z}"><atom unit="g/mole" value="{a:.6g}"/></element>')
for name, std, source, density, state, body, mee in materials:
    lines.append('')
    lines.append(f'    <!-- {name}: {std}. {source} -->')
    lines.append(f'    <material name="{name}" state="{state}">')
    if mee:
        lines.append(f'      <MEE unit="eV" value="{mee:g}"/>')
    lines.append(f'      <D unit="g/cm3" value="{density:.8g}"/>')
    for tag, e, n in body:
        lines.append(f'      <{tag} n="{n}" ref="{e}"/>')
    lines.append('    </material>')
lines += ['  </materials>', '  <solids>', '    <box name="WorldBox" x="1" y="1" z="1" lunit="m"/>', '  </solids>',
          '  <structure>', '    <volume name="World"><materialref ref="Air"/><solidref ref="WorldBox"/></volume>',
          '  </structure>', '  <setup name="Default" version="1.0"><world ref="World"/></setup>', '</gdml>', '']
with open(os.path.join(HERE, "standard.gdml"), "w") as handle:
    handle.write("\n".join(lines))

out = ["# Copyright (C) CERN", "# SPDX-License-Identifier: Apache-2.0",
       "# The validation references of standard.gdml, written by make_standard.py from its recipes, not from the GDML.",
       "# The converter tests and the Geant4 test geant4.MaterialsLibrary compare the density, X0 and lambda_I that the",
       "# converter, ROOT (from geom.C) and Geant4 (from standard.gdml) build for each entry with these values.",
       "# density_g_cm3: the nominal density of the entry's source; every build must give it within 1e-6.",
       "# reference nist:<name>: the entry is that Geant4 NIST material in composition, and x0_g_cm2 and lambda_g_cm2 are its",
       "#   values; tolerance 0.1 %.",
       "# reference pdg: x0_g_cm2 is the mixture rule 1/X0 = sum w_i/X0_i over the PDG element values of pdg_elements.csv,",
       "#   tolerance 0.2 %, since Geant4's element X0 agree with PDG's within 0.05 %. lambda_g_cm2 is the same rule over",
       "#   Geant4's own element lambda_I, tolerance 0.1 %: Geant4's interaction-length model differs from PDG's tables by",
       "#   element, from -33 % for H to +3.8 % for Pb, so a PDG lambda_I could only check the model, not the composition.",
       "entry,density_g_cm3,reference,x0_g_cm2,x0_tolerance_percent,lambda_g_cm2,lambda_tolerance_percent"]
for name, std, source, density, state, body, mee in materials:
    density, fr = exact[name]
    if name in NIST_REF:
        rec = nist[NIST_REF[name]]
        out.append(f"{name},{density:.8g},nist:{NIST_REF[name]},{rec['radlen_cm'] * rec['density_g_cm3']:.6g},0.1,"
                   f"{rec['intlen_cm'] * rec['density_g_cm3']:.6g},0.1")
    else:
        x0 = 1. / sum(w / PDG[e][0] for e, w in fr.items())
        lam = 1. / sum(w / LAMBDA[e] for e, w in fr.items())
        out.append(f"{name},{density:.8g},pdg,{x0:.6g},0.2,{lam:.6g},0.1")
with open(os.path.join(HERE, "standard_reference.csv"), "w") as handle:
    handle.write("\n".join(out) + "\n")
print(len(materials), "materials,", len(used), "elements")
