# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The meshed bracket assembly of tgeo.ConvertedMacro is what the converter writes today, and plain ROOT builds it."""

import filecmp
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import OCC  # noqa: F401
    HAVE_OCC = True
except ImportError:
    HAVE_OCC = False

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
FIXTURE = os.path.join(REPO, "tgeo", "test", "data", "brackets-mesh")
MAKE_FIXTURE = os.path.join(REPO, "tgeo", "test", "data", "make_brackets_mesh.py")
CHECK = os.path.join(REPO, "tgeo", "test", "checkConvertedMacro.C")


def _without_facets(macro):
    """A macro with the facet count of each mesh left out."""
    return re.sub(r'(HEPCadTessellated\("[^"]*", )[0-9]+\)', r"\1N)", macro)


@unittest.skipUnless(HAVE_OCC, "needs pythonOCC")
class ConvertedMacro(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory(prefix="hepcad_converted_macro")
        cls.fresh = os.path.join(cls.temporary.name, "brackets-mesh")
        made = subprocess.run([sys.executable, MAKE_FIXTURE, cls.fresh], capture_output=True, text=True, timeout=1200)
        if made.returncode != 0:
            raise RuntimeError(f"{MAKE_FIXTURE} failed:\n{made.stdout[-2000:]}{made.stderr[-3000:]}")

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def test_the_fixture_is_what_the_converter_writes(self):
        again = f"regenerate the fixture: python3 {MAKE_FIXTURE} {FIXTURE}"
        self.assertEqual(sorted(os.listdir(self.fresh)), sorted(os.listdir(FIXTURE)), again)
        # scene.json names the converter's sources by checksum, which every change of them moves
        fresh, kept = (json.loads(Path(f, "scene.json").read_text()) for f in (self.fresh, FIXTURE))
        if fresh["converter"]["libraries"] == kept["converter"]["libraries"]:
            differ = [n for n in os.listdir(self.fresh) if n != "scene.json"
                      and not filecmp.cmp(os.path.join(self.fresh, n), os.path.join(FIXTURE, n), shallow=False)]
            self.assertEqual(differ, [], again)
            return self._same_scene(fresh, kept, again)
        # another pythonOCC meshes otherwise: the macro and the manifest without the facets
        macro = [_without_facets(Path(f, "geom.C.in").read_text()) for f in (self.fresh, FIXTURE)]
        self.assertEqual(macro[0], macro[1], again)
        for scene in (fresh, kept):
            for solid in scene["solids"]:
                solid.pop("triangles", None)
                solid.pop("files", None)
        self._same_scene(fresh, kept, again)

    def _same_scene(self, fresh, kept, again):
        for key in set(fresh) | set(kept):
            if key != "converter":
                self.assertEqual(fresh.get(key), kept.get(key), f"scene.json differs in {key}; {again}")

    def test_plain_root_builds_the_macro_with_every_facet(self):
        from hepcad import runtime
        root = shutil.which("root")
        try:
            prefix = runtime.prefix()
        except RuntimeError as error:
            self.skipTest(f"needs the HEPCad runtime: {error}")
        if root is None:
            self.skipTest("needs ROOT's root")
        folder = os.path.join(self.temporary.name, "relocated")
        shutil.copytree(self.fresh, folder)
        Path(folder, "geom.C").write_text(Path(folder, "geom.C.in").read_text().replace("@FOLDER@", folder))
        libraries = [str(prefix / d) for d in ("lib64", "lib")] + [os.environ.get("LD_LIBRARY_PATH", "")]
        includes = [str(prefix / "include"), os.environ.get("ROOT_INCLUDE_PATH", "")]
        environment = dict(os.environ, HEPCAD_ROOT=str(prefix), LD_LIBRARY_PATH=os.pathsep.join(libraries),
                           ROOT_INCLUDE_PATH=os.pathsep.join(includes))
        result = subprocess.run([root, "-l", "-b", "-q", f'{CHECK}("{folder}")'], capture_output=True, text=True,
                                timeout=600, env=environment)
        output = result.stdout + result.stderr
        self.assertIn("converted macro ok: 5 meshes", output, output[-3000:])
        # the converter's environment may hold another library whose rootmaps still name the old classes
        faults = [line for line in output.splitlines()
                  if re.search("Error|Warning|FAIL", line) and "<TInterpreter::ReadRootmapFile>" not in line]
        self.assertEqual(faults, [])


if __name__ == "__main__":
    unittest.main()
