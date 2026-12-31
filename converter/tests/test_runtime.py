# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Where the converter finds the HEPCad runtime: its own installation, HEPCAD_ROOT, or a package config on CMAKE_PREFIX_PATH."""

import io
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from hepcad import runtime  # noqa: E402


class Runtime(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.TemporaryDirectory()
        self.top = Path(self.root.name)

    def tearDown(self):
        self.root.cleanup()

    def installation(self, name, libdir="lib64", config=False):
        """A stand-in installation: an empty library file, and the package config if asked."""
        prefix = self.top / name
        (prefix / libdir).mkdir(parents=True)
        (prefix / libdir / runtime.LIBRARY).touch()
        if config:
            (prefix / libdir / "cmake" / "HEPCad").mkdir(parents=True)
            (prefix / libdir / "cmake" / "HEPCad" / "HEPCadConfig.cmake").touch()
        return prefix

    def environment(self, **values):
        clean = {key: value for key, value in os.environ.items() if key not in ("HEPCAD_ROOT", "CMAKE_PREFIX_PATH")}
        return mock.patch.dict(os.environ, {**clean, **values}, clear=True)

    def installed_package(self, prefix, layout):
        """runtime.py as installed under `prefix` by CMake ("python") or pip ("site-packages")."""
        package = prefix / ("python/hepcad" if layout == "python" else "lib/python3.10/site-packages/hepcad")
        package.mkdir(parents=True)
        return mock.patch.object(runtime, "__file__", str(package / "runtime.py"))

    def test_an_installed_converter_uses_its_own_installation(self):
        for layout in ("python", "site-packages"):
            prefix = self.installation(f"installed-{layout}")
            other = self.installation(f"other-{layout}")
            with self.environment(HEPCAD_ROOT=str(other)), self.installed_package(prefix, layout), \
                    mock.patch("sys.stderr", new_callable=io.StringIO) as note:
                self.assertEqual(runtime.prefix(), prefix)
            self.assertIn("uses its own runtime", note.getvalue())

    def test_a_source_tree_takes_hepcad_root_first(self):
        prefix = self.installation("given", libdir="lib")
        self.installation("configured", config=True)
        with self.environment(HEPCAD_ROOT=str(prefix), CMAKE_PREFIX_PATH=str(self.top / "configured")):
            self.assertEqual(runtime.prefix(), prefix)

    def test_a_hepcad_root_without_the_library_is_an_error(self):
        with self.environment(HEPCAD_ROOT=str(self.top)):
            with self.assertRaisesRegex(RuntimeError, "holds no lib"):
                runtime.prefix()

    def test_the_package_config_on_the_prefix_path_is_found(self):
        prefix = self.installation("configured", config=True)
        with self.environment(CMAKE_PREFIX_PATH=os.pathsep.join([str(self.top / "empty"), str(prefix)])):
            self.assertEqual(runtime.prefix(), prefix)

    def test_a_folder_above_the_source_tree_is_not_taken_for_an_installation(self):
        # a checkout at <prefix>/src/HEPCad/converter/hepcad, under an installation
        prefix = self.installation("usr")
        package = prefix / "src" / "HEPCad" / "converter" / "hepcad"
        package.mkdir(parents=True)
        with self.environment(), mock.patch.object(runtime, "__file__", str(package / "runtime.py")):
            with self.assertRaisesRegex(RuntimeError, "set HEPCAD_ROOT"):
                runtime.prefix()

    @unittest.skipUnless(shutil.which("cmake"), "needs cmake")
    def test_the_converter_installed_alone_takes_hepcad_root(self):
        source = Path(__file__).resolve().parents[1]
        install = self.top / "alone"
        for command in (["cmake", "-S", str(source), "-B", str(self.top / "build"), f"-DCMAKE_INSTALL_PREFIX={install}"],
                        ["cmake", "--install", str(self.top / "build")]):
            result = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertNotIn("Warning", result.stderr)
        self.assertTrue(os.access(install / "bin" / "hepcad-convert", os.X_OK))
        self.assertTrue((install / "python" / "hepcad" / "VERSION").is_file())
        self.assertTrue((install / "python" / "hepcad" / "PRERELEASE").is_file())
        self.assertFalse((install / "lib").exists() or (install / "lib64").exists())
        prefix = self.installation("runtime", libdir="lib")
        with self.environment(HEPCAD_ROOT=str(prefix)), \
                mock.patch.object(runtime, "__file__", str(install / "python" / "hepcad" / "runtime.py")):
            self.assertEqual(runtime.prefix(), prefix)

    def test_nothing_found_says_what_to_set(self):
        with self.environment(CMAKE_PREFIX_PATH=str(self.top)):
            with self.assertRaisesRegex(RuntimeError, "set HEPCAD_ROOT"):
                runtime.prefix()


if __name__ == "__main__":
    unittest.main()
