# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Where the converter finds the aliBuild area that holds pythonOCC."""

import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from hepcad import occ_env  # noqa: E402


class ArchRoot(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.TemporaryDirectory()
        self.work = Path(self.root.name)

    def tearDown(self):
        self.root.cleanup()

    def architecture(self, name):
        (self.work / name / "pythonOCC" / "latest").mkdir(parents=True)
        return self.work / name

    def environment(self, **values):
        keys = ("HEPCAD_ROOT", "ALIBUILD_WORK_DIR", "ALIBUILD_ARCH_ROOT")
        clean = {key: value for key, value in os.environ.items() if key not in keys}
        return mock.patch.dict(os.environ, {**clean, **values}, clear=True)

    def test_hepcad_root_does_not_name_the_alibuild_area(self):
        arch = self.architecture("slc9_x86-64")
        with self.environment(HEPCAD_ROOT=str(arch / "HEPCad" / "latest")):
            self.assertIsNone(occ_env.arch_root())

    def test_no_variable_set(self):
        with self.environment():
            self.assertIsNone(occ_env.arch_root())

    def test_a_work_dir_without_pythonocc(self):
        (self.work / "slc9_x86-64").mkdir()
        with self.environment(ALIBUILD_WORK_DIR=str(self.work)):
            self.assertIsNone(occ_env.arch_root())

    def test_the_one_architecture_under_the_work_dir(self):
        arch = self.architecture("slc9_x86-64")
        with self.environment(ALIBUILD_WORK_DIR=str(self.work)):
            self.assertEqual(occ_env.arch_root(), arch)

    def test_several_architectures_are_an_error(self):
        self.architecture("slc9_x86-64")
        self.architecture("slc9_aarch64")
        with self.environment(ALIBUILD_WORK_DIR=str(self.work)), self.assertRaises(SystemExit):
            occ_env.arch_root()

    def test_the_arch_root_wins(self):
        self.architecture("slc9_x86-64")
        self.architecture("slc9_aarch64")
        with self.environment(ALIBUILD_WORK_DIR=str(self.work), ALIBUILD_ARCH_ROOT="/elsewhere"):
            self.assertEqual(occ_env.arch_root(), Path("/elsewhere"))


if __name__ == "__main__":
    unittest.main()
