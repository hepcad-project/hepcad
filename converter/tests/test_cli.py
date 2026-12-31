# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The converter's options and the materials mode they select, through the real parser and without pythonOCC."""

import contextlib
import io
import os
import signal
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hepcad import cli, material_channel, workers  # noqa: E402

EXPLICIT_MODE_ARGUMENTS = {
    "materials_defs": ["--materials-defs", "m.csv"],
    "materials_library": ["--materials-library", "standard"],
    "assign": ["--assign", "A=G4_Si"],
    "assign_from_gdml": ["--assign-from-gdml", "g.gdml"],
    "materials_default": ["--materials-default", "G4_Galactic"],
    "medium": ["--medium", "default=2,10,-20,-0.01,-0.3,0.1,-0.8"],
    "gdml_lenient": ["--gdml-lenient"],
    "allow_guessed_materials": ["--allow-guessed-materials"],
    "materials_init": ["--materials-init", "start"],
}


def parse(*argv):
    return cli.build_parser().parse_args(["model.step", *argv])


class Defaults(unittest.TestCase):
    def test_mesh_prec_is_the_linear_deflection_and_mesh_angular_the_angular_one(self):
        args = cli.build_parser().parse_args(["x.step", "--mesh", "--mesh-prec", "0.25"])
        self.assertEqual(cli.mesh_parameters(args), {"do_meshing": True, "lin_defl": 0.25, "ang_defl": 0.5})
        args = cli.build_parser().parse_args(["x.step", "--mesh-angular", "1.5"])
        self.assertEqual(cli.mesh_parameters(args), {"do_meshing": False, "lin_defl": 0.1, "ang_defl": 1.5})
        for bad in (["--mesh-angular", "0"], ["--mesh-prec", "-1"], ["--mesh-angular", "inf"], ["--mesh-prec", "x"]):
            with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
                cli.build_parser().parse_args(["x.step"] + bad)
            self.assertIn(bad[0], err.getvalue())

    def test_jobs_defaults_to_the_available_cores_and_takes_a_positive_number(self):
        self.assertIsNone(cli.build_parser().parse_args(["x.step"]).jobs)
        self.assertEqual(cli.build_parser().parse_args(["x.step", "-j", "3"]).jobs, 3)
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            cli.build_parser().parse_args(["x.step", "--jobs", "0"])
        self.assertEqual(workers.worker_count(None, 10 ** 6), len(os.sched_getaffinity(0)))
        self.assertEqual(workers.worker_count(None, 2), min(2, len(os.sched_getaffinity(0))))
        self.assertEqual(workers.worker_count(5, 3), 3)
        self.assertEqual(workers.worker_count(5, 0), 1)

    def test_numpy_runs_in_one_blas_thread_once_limited(self):
        import numpy  # noqa: F401 -- loads the BLAS to be limited, as the converter does before any pool
        from threadpoolctl import threadpool_info
        workers.limit_blas_threads()
        try:
            blas = [pool for pool in threadpool_info() if pool["user_api"] == "blas"]
            self.assertTrue(blas and all(pool["num_threads"] == 1 for pool in blas))
        finally:
            workers._LIMITS.restore_original_limits()
            workers._LIMITS = None

    def test_workers_return_every_result_and_a_dead_worker_raises(self):
        got = {}
        workers.run_unordered(_square, range(20), 3, lambda done, result: got.update([result]))
        self.assertEqual(got, {i: i * i for i in range(20)})
        from concurrent.futures.process import BrokenProcessPool
        with self.assertRaises(BrokenProcessPool):
            workers.run_unordered(_die_at_seven, range(20), 3, lambda done, result: None)

    def test_an_error_drops_the_items_not_yet_started(self):
        import tempfile
        import time

        def stop(done, result):
            raise RuntimeError("stop")
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(RuntimeError):
                workers.run_unordered(_mark_and_sleep, [(folder, i) for i in range(30)], 3, stop)
            time.sleep(2)  # what was running or queued finishes
            self.assertLess(len(os.listdir(folder)), 15)

    def test_every_explicit_option_is_a_parser_option_with_a_false_default(self):
        args = parse()
        self.assertEqual(set(EXPLICIT_MODE_ARGUMENTS), set(material_channel.EXPLICIT_MODE_OPTIONS))
        for option in material_channel.EXPLICIT_MODE_OPTIONS:
            self.assertTrue(hasattr(args, option), option)
            self.assertFalse(getattr(args, option), option)
        self.assertFalse(material_channel.selects_explicit_mode(args))

    def test_the_bom_matcher_options_stay_in_the_bom_matcher(self):
        args = parse("--materials-csv", "bom.csv", "--media-json", "m.json", "--g4-nist-json", "n.json",
                     "--close-interior", "Pipe=WATER", "--in-field")
        self.assertEqual(args.materials_csv, "bom.csv")
        self.assertFalse(material_channel.selects_explicit_mode(args))

    def test_materials_from_step_selects_neither_mode(self):
        self.assertFalse(parse().materials_from_step)
        args = parse("--materials-from-step")
        self.assertTrue(args.materials_from_step)
        self.assertFalse(material_channel.selects_explicit_mode(args))

    def test_each_explicit_option_selects_the_explicit_mode(self):
        for option, argv in EXPLICIT_MODE_ARGUMENTS.items():
            self.assertTrue(material_channel.selects_explicit_mode(parse("--materials-csv", "bom.csv", *argv)), option)


class Abbreviations(unittest.TestCase):
    def test_materials_is_the_bom_flag_as_on_main(self):
        for argv in (["--materials", "bom.csv"], ["--materials=bom.csv"]):
            args = parse(*argv)
            self.assertEqual(args.materials_csv, "bom.csv", argv)
            self.assertFalse(material_channel.selects_explicit_mode(args), argv)

    def test_the_matcher_options_parse_and_are_hidden(self):
        knobs = ("--mat-min-score", "--mat-ambiguity-delta", "--mat-w-token", "--mat-w-density",
                 "--mat-max-log-density-diff", "--mat-compound-penalty")
        text = cli.build_parser().format_help()
        for option in knobs:
            self.assertNotIn(option, text)
            args = parse(option, "0.5")
            self.assertEqual(getattr(args, option[2:].replace("-", "_")), 0.5)

    def test_the_alias_is_hidden(self):
        self.assertNotIn("--materials ", cli.build_parser().format_help().replace("--materials-", ""))

    def test_abbreviations_that_worked_on_main_and_stay_unique(self):
        args = parse("--materials-c", "bom.csv", "--media", "m.json", "--bom", "g", "--g4", "n.json", "--close", "P=W")
        self.assertEqual((args.materials_csv, args.media_json, args.bom_mass_unit, args.g4_nist_json, args.close_interior),
                         ("bom.csv", "m.json", "g", "n.json", ["P=W"]))

    def test_a_new_prefix_is_still_ambiguous_and_says_so(self):
        with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
            parse("--materials-d", "x")
        self.assertIn("ambiguous", err.getvalue())


def _square(i):
    return i, i * i


def _mark_and_sleep(item):
    import time
    folder, i = item
    open(os.path.join(folder, str(i)), "w").close()
    time.sleep(0.3)
    return i


def _die_at_seven(i):
    if i == 7:
        os.kill(os.getpid(), signal.SIGKILL)
    return i


if __name__ == "__main__":
    unittest.main()
