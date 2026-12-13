"""Synthetic GRCh38 array screens and gate exit behavior."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from sex_check import LIMITS, run


class SexCheckTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.raw = self.root / "export.txt"

    def export(self, x_het, y_called, y_rows=100):
        with self.raw.open("w") as handle:
            handle.write("# rsid\tchromosome\tposition\tgenotype\n")
            for chrom, start, calls in [
                ("22", 100, ["AG"] * 600 + ["AA"] * 1400 + ["ID", "AAA"]),
                ("X", 3_000_000, ["CT"] * x_het + ["G"] * (500 - x_het)),
                ("X", 10_001, ["AG"] * 49), ("X", 156_030_895, ["CT"]),
                ("Y", 3_000_000, ["A"] * y_called + ["--"] * (y_rows - y_called)),
                ("Y", 56_887_903, ["GG"] * 10), ("MT", 500, ["CG"]),
            ]:
                for i, gt in enumerate(calls, start):
                    handle.write(f"rs{chrom}_{i}\t{chrom}\t{i}\t{gt}\n")

    def test_xy_counts_and_par_exclusion(self):
        self.export(1, 100)
        s = run(self.raw, "male", "fail", outdir=self.root)
        self.assertEqual(s["counts"], dict(autosomal_called=2000, autosomal_het=600,
                         x_nonpar_assayed=500, x_nonpar_called=500, x_nonpar_het=1,
                         x_nonpar_haploid_calls=499, x_par_rows_excluded=50,
                         y_nonpar_assayed=100, y_nonpar_called=100))
        self.assertEqual((s["autosomal_het_fraction"], s["x_nonpar_het_fraction"],
                          s["x_het_ratio"], s["y_call_rate"]), (0.3, 0.002, 0.006667, 1))
        self.assertEqual((s["inferred"], s["status"], s["downstream_sex"]), ("XY", "pass", "male"))
        self.assertEqual(json.loads((self.root / "sex_check.json").read_text()), s)

    def test_patterns_and_inclusive_cutoffs(self):
        for x, y, expected, pattern, status, downstream in [
            (125, 0, "female", "XX", "pass", "female"),
            (45, 10, "unknown", "XX", "pass", "female"),
            (15, 50, "male", "XY", "pass", "male"),
            (125, 100, "male", "possible_XXY", "mismatch", "male"),
            (0, 0, "unknown", "possible_45X", "pass", "unknown"),
            (0, 25, "female", "indeterminate", "mismatch", "female"),
            (30, 100, "unknown", "indeterminate", "pass", "unknown"),
        ]:
            with self.subTest(x=x, y=y):
                self.export(x, y)
                s = run(self.raw, expected, "fail", outdir=self.root)
                self.assertEqual((s["inferred"], s["status"], s["downstream_sex"]),
                                 (pattern, status, downstream))

    def test_unavailable_metrics(self):
        self.raw.write_text("r1\t1\t1\tAA\nr2\tX\t3000000\tID\nr3\tY\t57217415\tG\n")
        s = run(self.raw, "unknown", "warn", outdir=self.root)
        self.assertEqual(s["counts"]["x_nonpar_assayed"], 1)
        self.assertEqual(s["autosomal_het_fraction"], 0)
        self.assertEqual([s[k] for k in ("x_nonpar_het_fraction", "x_het_ratio", "y_call_rate")],
                         [None, None, None])
        self.assertEqual((s["x_state"], s["y_state"], s["inferred"]),
                         ("unknown", "not_assayed", "indeterminate"))

    def test_cli_gate(self):
        self.export(1, 100)
        for mode, code, status in [("fail", 2, "mismatch"), ("warn", 0, "mismatch_warned")]:
            with self.subTest(mode=mode):
                out = self.root / mode
                result = subprocess.run([sys.executable, str(Path(__file__).with_name("sex_check.py").resolve()),
                                         "--genotypes", str(self.raw), "--expected-sex", "female",
                                         "--mode", mode, "--prefix", "screen", "--outdir", str(out),
                                         "--role", "child", "--y-present", "0.9"],
                                        capture_output=True, text=True, cwd=self.root)
                self.assertEqual(result.returncode, code, result.stderr)
                self.assertEqual(result.stderr, "SEX_CHECK (child): genotype pattern XY is not compatible "
                                 "with expected sex female; set sex_check = 'warn' to continue\n" if code else "")
                s = json.loads((out / "screen.json").read_text())
                self.assertEqual((s["role"], s["mode"], s["status"], s["downstream_sex"]),
                                 ("child", mode, status, "male"))
                self.assertEqual(s["thresholds"]["y_present"], 0.9)
                report = (out / "screen.md").read_text()
                for value in ("# Genotype sex check (automated)", "child", status, "y_present=0.9", LIMITS):
                    self.assertIn(value, report)


if __name__ == "__main__":
    unittest.main()
