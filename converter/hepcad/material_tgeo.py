# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""A TGeo C++ file as a source of materials and media: it runs in a process of its own and its media are read back."""

import json
import os
import re
import subprocess
import sys

from .materials import Definition, ElementFraction, MaterialsError, Problem

TIMEOUT_S = 300
_SOURCE = re.compile(r"^(.*?\.(?:h|hh|hpp|C|cc|cxx|cpp))(?::(.*))?$")
_MARKER = "HEPCAD_MATERIALS_JSON "

# Runs in the subprocess; a second TGeoManager in the converter's own process would delete its geometry.
_SCRIPT = r"""
import json, os, sys
header, function = sys.argv[1], sys.argv[2]
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kWarning
ROOT.gSystem.ResetSignal(ROOT.kSigSegmentationViolation)
manager = ROOT.TGeoManager("hepcad_materials", "")
ROOT.gInterpreter.AddIncludePath(os.path.dirname(os.path.abspath(header)))
if not ROOT.gInterpreter.Declare('#include "%s"' % header):
    sys.exit(3)
target = ROOT
for part in function.split("::"):
    target = getattr(target, part, None)
    if target is None:
        sys.exit(4)
target()
states = {1: "solid", 2: "liquid", 3: "gas"}
reference = ROOT.TGeoMaterial("hepcad_reference", 1., 1., 1.)
out = {"materials": {}, "media": [], "default_temperature_K": reference.GetTemperature(),
       "default_pressure_Pa": reference.GetPressure() / 6241.509074460763}
for material in ROOT.gGeoManager.GetListOfMaterials():
    if material.GetName() == "hepcad_reference":
        continue
    if material.IsMixture():
        n = material.GetNelements()
        elements = [{"Z": material.GetZmixt()[i], "A": material.GetAmixt()[i], "W": material.GetWmixt()[i]} for i in range(n)]
    else:
        elements = [{"Z": material.GetZ(), "A": material.GetA(), "W": 1.}]
    out["materials"][material.GetName()] = {
        "density": material.GetDensity(), "elements": elements, "state": states.get(int(material.GetState())),
        "temperature_K": material.GetTemperature(), "pressure_Pa": material.GetPressure() / 6241.509074460763}
for medium in ROOT.gGeoManager.GetListOfMedia():
    out["media"].append({"name": medium.GetName(), "material": medium.GetMaterial().GetName(),
                         "params": [medium.GetParam(i) for i in range(8)]})
print("HEPCAD_MATERIALS_JSON " + json.dumps(out), flush=True)
os._exit(0)
"""


def split_spec(spec):
    """(file, function) for a C++ source given as file.h:function; None for anything else."""
    match = _SOURCE.match(spec)
    if match is None:
        return None
    return match.group(1), match.group(2) or ""


def _stop(path, message):
    return MaterialsError([Problem("unreadable", path, 0, "", message)], f"ERROR: {path}: {message}")


def _tail(text, lines=8):
    return "\n    ".join(text.strip().splitlines()[-lines:])


def read_definitions(path, function, defs):
    """Add the materials and media a function creates to a DefinitionSet."""
    if not function:
        raise _stop(path, "a C++ file needs its function: FILE:FUNCTION")
    if not os.path.isfile(path):
        raise _stop(path, "no such file")
    try:
        result = subprocess.run([sys.executable, "-c", _SCRIPT, path, function], capture_output=True, text=True,
                                timeout=TIMEOUT_S)
    except subprocess.TimeoutExpired:
        raise _stop(path, f"{function}() did not finish within {TIMEOUT_S} s") from None
    line = next((l for l in result.stdout.splitlines() if l.startswith(_MARKER)), None)
    if result.returncode == 3:
        raise _stop(path, f"does not compile:\n    {_tail(result.stderr)}")
    if result.returncode == 4:
        raise _stop(path, f"has no function '{function}'")
    if result.returncode != 0 or line is None:
        raise _stop(path, f"{function}() failed with exit code {result.returncode}:\n    {_tail(result.stderr)}")
    data = json.loads(line[len(_MARKER):])
    if not data["materials"]:
        raise _stop(path, f"{function}() defined no material (does it need something that is not there?)")
    origin = f"{path}:{function}"
    media = {}
    for medium in data["media"]:
        media.setdefault(medium["material"], []).append(medium)
    for name, record in data["materials"].items():
        elements = []
        for element in record["elements"]:
            known = defs.nist.element_by_z(int(round(element["Z"])))
            symbol = known.symbol if known else f"Z{int(element['Z'])}"
            elements.append(ElementFraction(symbol, int(round(element["Z"])), element["A"], element["W"]))
        # TGeo keeps no flag for what was set, so only a value that differs from its default is known to be stated.
        temperature, pressure = record["temperature_K"], record["pressure_Pa"]
        definition = Definition(name=name, file=origin, line=0, density=record["density"], exact=elements, state=record["state"],
                                temperature_K=temperature if temperature != data["default_temperature_K"] else None,
                                pressure_Pa=pressure if pressure != data["default_pressure_Pa"] else None)
        own = media.get(name, [])
        if own:
            definition.medium, definition.medium_name = own[0]["params"], own[0]["name"]
            if any(m["params"] != own[0]["params"] for m in own):
                defs.notes.append(f"{os.path.basename(origin)}: {name} has media with different parameters; "
                                  f"{own[0]['name']} is used")
        defs.add(definition)
        for medium in own:
            if medium["name"] != name:
                defs.add_alias(medium["name"], name, origin, 0)
