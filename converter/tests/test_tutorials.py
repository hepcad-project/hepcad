# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The material tutorials in docs/tutorials/materials: their converter steps, run as the pages show them."""

import contextlib
import importlib.util
import io
import os
import re
import tempfile
import unittest

try:
    import OCC  # noqa: F401
    HAVE_OCC = True
except ImportError:
    HAVE_OCC = False

HERE = os.path.dirname(os.path.abspath(__file__))
FOLDER = os.path.join(os.path.dirname(os.path.dirname(HERE)), "docs", "tutorials", "materials")
_spec = importlib.util.spec_from_file_location("run_tutorials", os.path.join(FOLDER, "run_tutorials.py"))
run_tutorials = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(run_tutorials)


class Pages(unittest.TestCase):
    def test_every_output_block_follows_a_command(self):
        for page in run_tutorials.pages():
            with open(page, encoding="utf-8") as handle:
                shown = len(re.findall(r"^```text$", handle.read(), re.M))
            checked = sum(block.expected is not None for block in run_tutorials.blocks(page))
            self.assertEqual(shown, checked, f"{os.path.basename(page)}: an output block with no command before it")

    def test_the_index_names_every_page(self):
        with open(os.path.join(FOLDER, "README.md"), encoding="utf-8") as handle:
            linked = set(re.findall(r"\]\(([\w-]+\.md)\)", handle.read()))
        self.assertEqual(linked, {os.path.basename(page) for page in run_tutorials.pages()})

    def test_matching(self):
        output = "a  b\nnoise\n\nc d e\nf\n"
        self.assertIsNone(run_tutorials.missing("a b\n...\nc d e\nf\n", output))
        self.assertIsNone(run_tutorials.missing("noise\nc d ...\n", output))
        self.assertEqual(run_tutorials.missing("a b\nc d e\n", output), "c d e", "lines that follow each other")
        self.assertEqual(run_tutorials.missing("c d\n", output), "c d", "a whole line")
        self.assertEqual(run_tutorials.missing("c d e\na b\n", output), "a b", "in order")

    def test_a_page_with_a_wrong_block_stops(self):
        with tempfile.TemporaryDirectory() as folder:
            for text, why in (("```bash runtme\nls\n```\n", "unknown word"), ("```csv\na\n```\n", "only bash"),
                              ("```text\na\n```\n", "no command"), ("```bash\nls\n```\n```text\n```\n", "empty")):
                page = os.path.join(folder, "9-page.md")
                with open(page, "w") as handle:
                    handle.write(text)
                with self.assertRaisesRegex(run_tutorials.PageError, why):
                    run_tutorials.blocks(page)


@unittest.skipUnless(HAVE_OCC, "needs pythonOCC")
class ConverterSteps(unittest.TestCase):
    def test_the_converter_steps_give_the_output_the_pages_show(self):
        with tempfile.TemporaryDirectory(prefix="hepcad_tutorials") as folder:
            printed = io.StringIO()
            with contextlib.redirect_stdout(printed):
                code = run_tutorials.main(["--work", os.path.join(folder, "work"), "--only", "convert", "--jobs", "4"])
        self.assertEqual(code, 0, printed.getvalue())
