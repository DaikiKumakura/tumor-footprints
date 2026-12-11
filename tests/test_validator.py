import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from tumor_footprints_validator import audit

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples"


class ValidatorTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory(prefix="score audit ")
        self.addCleanup(self.temp.cleanup)
        self.paths = {}
        for name in ("weights", "expression", "groups"):
            path = Path(self.temp.name) / (name + ".tsv")
            path.write_bytes((EX / (name + ".tsv")).read_bytes())
            self.paths[name] = path

    def compute(self, fit="fit", eval="eval", minimum=1.0):
        return audit(*(self.paths[n] for n in ("weights", "expression", "groups")), fit, eval, minimum)

    def rewrite(self, kind, before, after):
        p = self.paths[kind]
        p.write_text(p.read_text(encoding="utf-8").replace(before, after), encoding="utf-8")

    def test_golden(self):
        report = self.compute()
        self.assertEqual(2.0, report["comparison_minus_control"])
        self.assertEqual({"control": 2, "comparison": 2}, report["sample_counts"])
        self.assertEqual(1.0, report["coverage"]["weight_mass_fraction"])
        self.assertEqual({k: hashlib.sha256(v.read_bytes()).hexdigest() for k, v in self.paths.items()},
                         report["input_sha256"])
        self.assertNotIn("Q1", json.dumps(report))

    def test_bad_sample(self):
        self.rewrite("groups", "Q1", "QX")
        with self.assertRaisesRegex(ValueError, "sample IDs"):
            self.compute()

    def test_duplicate_feature(self):
        self.rewrite("weights", "F3", "F2")
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.compute()

    def test_nonfinite(self):
        self.rewrite("expression", "F3\t4", "F3\tNaN")
        with self.assertRaisesRegex(ValueError, "non-finite"):
            self.compute()

    def test_insufficient_coverage_and_override(self):
        self.rewrite("expression", "F3", "UNMATCHED")
        with self.assertRaisesRegex(ValueError, "coverage"):
            self.compute()
        self.assertEqual(.75, self.compute(minimum=.75)["coverage"]["weight_mass_fraction"])

    def test_same_cohort_label(self):
        with self.assertRaisesRegex(ValueError, "cohort labels"):
            self.compute(fit="same", eval=" SAME ")

    def test_wrong_column_count(self):
        self.rewrite("weights", "F3\t1", "F3\t1\tspare")
        with self.assertRaisesRegex(ValueError, "column count"):
            self.compute()

    def test_cli_exit_and_no_stdout(self):
        args = [sys.executable, "-I", str(ROOT / "tumor_footprints_validator.py"),
                "--fit-cohort", "fit", "--evaluation-cohort", "evaluation"]
        for k, v in self.paths.items():
            args += ["--" + k, str(v)]
        a = subprocess.run(args, cwd=self.temp.name, capture_output=True, check=True)
        b = subprocess.run(args, cwd=self.temp.name, capture_output=True, check=True)
        self.assertEqual(a.stdout, b.stdout)
        self.assertEqual(2.0, json.loads(a.stdout)["comparison_minus_control"])
        self.rewrite("groups", "Q1", "QX")
        bad = subprocess.run(args, cwd=self.temp.name, capture_output=True)
        self.assertEqual(2, bad.returncode)
        self.assertEqual(b"", bad.stdout)

    def test_cli_full_coverage_requires_every_nonzero_feature(self):
        args = [sys.executable, "-I", str(ROOT / "tumor_footprints_validator.py"),
                "--fit-cohort", "fit", "--evaluation-cohort", "evaluation"]
        for k, v in self.paths.items():
            args += ["--" + k, str(v)]
        weights = self.paths["weights"]
        original = weights.read_bytes().rstrip(b"\r\n")
        for coefficient in (b"1e-16", b"-1e-16"):
            weights.write_bytes(original + b"\nABSENT\t" + coefficient + b"\n")
            for option in ([], ["--min-coverage", "1"]):
                with self.subTest(coefficient=coefficient, option=option):
                    result = subprocess.run(args + option, cwd=self.temp.name, capture_output=True)
                    self.assertEqual(2, result.returncode)
                    self.assertEqual(b"", result.stdout)
                    self.assertIn(b"matched 3 of 4", result.stderr)
                    self.assertNotIn(b"ABSENT", result.stderr)

        partial = subprocess.run(args + ["--min-coverage", "0.9"],
                                 cwd=self.temp.name, capture_output=True, check=True)
        coverage = json.loads(partial.stdout)["coverage"]
        self.assertEqual(3, coverage["matched_features"])
        self.assertEqual(4, coverage["nonzero_weights"])
        self.assertEqual(1.0, coverage["weight_mass_fraction"])

        weights.write_bytes(original + b"\nABSENT\t-0.0\n")
        full = subprocess.run(args, cwd=self.temp.name, capture_output=True, check=True)
        report = json.loads(full.stdout)
        self.assertEqual(3, report["coverage"]["matched_features"])
        self.assertEqual(3, report["coverage"]["nonzero_weights"])
        self.assertEqual(2.0, report["comparison_minus_control"])

    def test_cli_errors_do_not_echo_sample_path_or_cell_value(self):
        args = [sys.executable, "-I", str(ROOT / "tumor_footprints_validator.py"),
                "--fit-cohort", "fit", "--evaluation-cohort", "evaluation"]
        for k, v in self.paths.items():
            args += ["--" + k, str(v)]
        sentinel = "DO_NOT_PRINT_EXAMPLE_IDENTIFIER"
        self.rewrite("expression", "F3\t4", "F3\t" + sentinel)
        bad = subprocess.run(args, capture_output=True)
        self.assertEqual(2, bad.returncode)
        self.assertEqual(b"", bad.stdout)
        self.assertIn(b"invalid numeric value", bad.stderr)
        self.assertNotIn(sentinel.encode(), bad.stderr)

        args[args.index("--expression") + 1] = str(Path(self.temp.name) / sentinel)
        missing = subprocess.run(args, capture_output=True)
        self.assertEqual(2, missing.returncode)
        self.assertEqual(b"", missing.stdout)
        self.assertIn(b"cannot read an input TSV", missing.stderr)
        self.assertNotIn(sentinel.encode(), missing.stderr)

    def test_invalid_utf8(self):
        self.paths["groups"].write_bytes(b"sample\tgroup\n\xff\tcontrol\n")
        with self.assertRaisesRegex(ValueError, "valid UTF-8"):
            self.compute()
