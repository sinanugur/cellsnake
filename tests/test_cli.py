"""Tests for the user-facing Python interface. No R or network required."""

import io
import json
import os
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

import cellsnake
from cellsnake.command_line import main, parse_args


class CommandLineTests(unittest.TestCase):
    def test_help_and_version_without_runtime(self):
        with patch.dict(os.environ, {"PATH": ""}):
            for argv, text in [([], "cellsnake run data/"), (["run", "--help"], "--integrate"),
                               (["--version"], cellsnake.__version__)]:
                with self.subTest(argv=argv), redirect_stdout(io.StringIO()) as output:
                    with self.assertRaises(SystemExit) as result:
                        main(argv)
                    self.assertEqual(result.exception.code, 0)
                    self.assertIn(text, output.getvalue())
            with redirect_stderr(io.StringIO()) as error:
                self.assertEqual(main(["doctor"]), 1)
                self.assertIn("Rscript", error.getvalue())

    def test_saved_settings_are_not_overridden(self):
        self.assertEqual(parse_args(["run", "-o", "study"]), {"command": "run", "outdir": "study"})
        self.assertEqual(parse_args(["config", "--diff", "A", "B"])["diff"], ["A", "B"])
        self.assertEqual(parse_args(["run", "--independent"])["mode"], "independent")
        self.assertEqual(parse_args(["cache", "clean", "--dry-run"])["action"], "clean")

    def test_annotation(self):
        self.assertEqual(parse_args(["refs"]), {"command": "refs", "action": "list"})
        self.assertEqual(parse_args(["refs", "download", "human"])["reference"], "human")
        self.assertEqual(parse_args(["run", "--no-annotation"])["annotation"], "none")
        self.assertEqual(parse_args(["run", "--offline", "--tissue", "pbmc", "--reference", "monaco"]),
                         dict(command="run", offline=True, tissue="pbmc", reference="monaco"))
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            parse_args(["run", "--annotation", "singler", "--no-annotation"])

    def test_annotation_overrides(self):
        self.assertEqual(parse_args(["annotate", "-n", "pbmc", "--sample", "D1", "--labels", "edits.tsv"]),
                         dict(command="annotate", name="pbmc", sample="D1", labels="edits.tsv"))
        self.assertTrue(parse_args(["annotate", "--clear"])["clear"])
        self.assertEqual(parse_args(["run", "--annotation", "markers", "--marker-panel", "panel.tsv"])["marker-panel"],
                         "panel.tsv")
        for args in (["annotate"], ["annotate", "--clear", "--labels", "a.tsv"]):
            with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                parse_args(args)

    def test_invalid_options(self):
        for argv in (["run", "--joint", "--independent"], ["run", "--res", "1"],
                     ["run", "--all-analyses", "-n", "A"], ["plot"], ["cache", "clear"],
                     ["export", "--resolution", "1"], ["config", "--diff", "only"]):
            with self.subTest(argv=argv), redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                parse_args(argv)

    def test_only_options_cross_the_r_boundary(self):
        source = "data/A 'quoted' $sample & B.rds"
        with patch("shutil.which", return_value="/R home/Rscript"), patch("os.execv") as execute:
            main(["run", source, "-o", "project 1", "-j", "2", "--no-export", "--min-counts", "0"])
        executable, args = execute.call_args.args
        self.assertEqual(args[:2], [executable, "--vanilla"])
        self.assertEqual(Path(args[2]), Path(cellsnake.__file__).parent / "R" / "engine.R")
        self.assertEqual(json.loads(args[3]), dict(command="run", input=source, outdir="project 1",
                                                   cores="2", **{"no-export": True, "min-counts": "0"}))
        self.assertEqual(len(args), 4)


if __name__ == "__main__":
    unittest.main()
