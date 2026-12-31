# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The hybrid preparation, which the converter leaves to the runtime, and the wrapper that runs it in a checkout."""

import io
import os
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from hepcad import cli, prepare  # noqa: E402

CHECKOUT = os.path.realpath(os.path.join(os.path.dirname(__file__), "..", ".."))
# runs the hepcad-hybrid-prepare of a checkout's build in the Key4hep environment
WRAPPER = os.path.join(CHECKOUT, "scripts", "hybrid-prepare.sh")


class Prepare(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.TemporaryDirectory()
        self.folder = os.path.join(self.root.name, "out")
        os.mkdir(self.folder)

    def tearDown(self):
        self.root.cleanup()

    def test_a_folder_without_a_per_face_mesh_needs_no_preparation(self):
        self.assertFalse(prepare.needs_preparation(self.folder))
        open(os.path.join(self.folder, "hybridmesh_a_1.bin"), "w").close()
        self.assertTrue(prepare.needs_preparation(self.folder))

    def test_the_hint_names_the_tool_and_the_folder(self):
        self.assertIn(f"hepcad-hybrid-prepare {self.folder}", prepare.hint(self.folder))

    def test_the_converter_has_no_preparation_option(self):
        parser = cli.build_parser()
        with self.assertRaises(SystemExit), mock.patch("sys.stderr", new_callable=io.StringIO) as error:
            parser.parse_args(["x.stp", "--hybrid-prepare", "off"])
        self.assertIn("unrecognized arguments: --hybrid-prepare off", error.getvalue())

    def wrapper(self, top, source, tool=True, through_link=False):
        """Runs scripts/hybrid-prepare.sh with HEPCAD_TOP at a top folder whose build is a stand-in made from `source`,
        or through the top's link to the checkout without HEPCAD_TOP."""
        os.makedirs(os.path.join(top, "build", "bin"), exist_ok=True)
        # a checkout of another name than HEPCad, reached through a link
        link = os.path.join(top, "library-checkout")
        if not os.path.lexists(link):
            os.symlink(CHECKOUT, link)
        with open(os.path.join(top, "build", "CMakeCache.txt"), "w") as handle:
            handle.write(f"CMAKE_HOME_DIRECTORY:INTERNAL={source}\n")
        if tool:
            path = os.path.join(top, "build", "bin", "hepcad-hybrid-prepare")
            with open(path, "w") as handle:
                handle.write('#!/bin/bash\necho "$@ marker=${MARKER:-unset}"\n')
            os.chmod(path, 0o755)
        env = {k: v for k, v in os.environ.items() if k != "HEPCAD_TOP"} if through_link else dict(os.environ, HEPCAD_TOP=top)
        wrapper = os.path.join(link, "scripts", "hybrid-prepare.sh") if through_link else WRAPPER
        return subprocess.run([wrapper, "folder", "--jobs", "2"], capture_output=True, text=True,
                              env=dict(env, MARKER="leaked"), timeout=300)

    @unittest.skipUnless(os.path.isdir("/cvmfs/sw.hsf.org/key4hep"), "needs the Key4hep release of scripts/env.sh")
    def test_the_wrapper_runs_this_checkouts_tool_in_a_clean_environment(self):
        res = self.wrapper(os.path.join(self.root.name, "top"), CHECKOUT)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertEqual(res.stdout.strip(), "folder --jobs 2 marker=unset")

    @unittest.skipUnless(os.path.isdir("/cvmfs/sw.hsf.org/key4hep"), "needs the Key4hep release of scripts/env.sh")
    def test_the_wrapper_reached_through_a_link_finds_the_build_beside_the_link(self):
        res = self.wrapper(os.path.join(self.root.name, "linked"), CHECKOUT, through_link=True)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertEqual(res.stdout.strip(), "folder --jobs 2 marker=unset")

    def test_the_wrapper_refuses_a_build_of_another_checkout_or_none(self):
        res = self.wrapper(os.path.join(self.root.name, "other"), self.root.name)
        self.assertEqual(res.returncode, 127)
        self.assertIn("holds no hepcad-hybrid-prepare", res.stderr)
        res = self.wrapper(os.path.join(self.root.name, "none"), CHECKOUT, tool=False)
        self.assertEqual(res.returncode, 127)


if __name__ == "__main__":
    unittest.main()
