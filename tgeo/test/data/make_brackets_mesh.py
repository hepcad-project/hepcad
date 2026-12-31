# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Writes the meshed bracket assembly of tgeo.ConvertedMacro: make_brackets_mesh.py <output folder>.

The assembly of examples/models/make_brackets.py, converted with --mesh, so that every part is a HEPCadTessellated.
The folder gets geom.C.in, which is geom.C with its own folder written as @FOLDER@, scene.json and the facets files.
Needs pythonOCC and ROOT, as the converter does.
"""

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
OPTIONS = ["--mesh", "--jobs", "1"]


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hepcad_brackets_mesh") as temporary:
        step, folder = os.path.join(temporary, "brackets.step"), os.path.join(temporary, "converted")
        subprocess.run([sys.executable, REPO / "examples" / "models" / "make_brackets.py", step], check=True,
                       capture_output=True, timeout=300)
        subprocess.run([sys.executable, REPO / "converter" / "hepcad" / "convert.py", step, "--output-folder", folder,
                        *OPTIONS], check=True, capture_output=True, timeout=900)
        macro = Path(folder, "geom.C").read_text()
        (out / "geom.C.in").write_text(macro.replace(folder, "@FOLDER@"))
        written = {"geom.C.in"}
        for name in sorted(os.listdir(folder)):
            if name == "scene.json" or name.startswith("facets_"):
                shutil.copyfile(os.path.join(folder, name), out / name)
                written.add(name)
                print(name)
    stale = sorted(set(os.listdir(out)) - written)
    if stale:
        sys.exit(f"{out} holds files the converter no longer writes; remove them: {' '.join(stale)}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__.splitlines()[0])
    main(Path(sys.argv[1]))
