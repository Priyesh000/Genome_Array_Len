"""PharmCAT v3.4.0 fixture and imputed-position regression tests."""

import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from pharmcat_report import run, vcf_records

FIXTURES = Path(__file__).resolve().parents[1] / "tests/fixtures/pharmcat"


class PharmcatReportTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def test_smoke_fixture_cli(self):
        missing = FIXTURES / "smoke.missing_pgx_var.vcf"
        subprocess.run([sys.executable, Path(__file__).with_name("pharmcat_report.py"),
                        "--report-tsv", FIXTURES / "smoke.report.tsv", "--match-json", FIXTURES / "smoke.match.json",
                        "--missing-vcf", missing, "--input-vcf", FIXTURES / "smoke.vcf",
                        "--outdir", self.root], check=True)
        base = self.root / "pharmcat_genotyped_summary"
        with base.with_suffix(".tsv").open() as handle:
            genes = {r["gene"]: r for r in csv.DictReader(handle, delimiter="\t")}
        row = genes["CYP2C19"]
        self.assertEqual(row["call_status"], "no_call")
        self.assertEqual(row["positions_assessed"], "3")
        self.assertGreater(int(row["missing_positions"]), 15)
        self.assertEqual(len(row["missing_rsids"].split(", ")), 15)
        self.assertIn("rs28399504", row["missing_rsids"])
        self.assertEqual(genes["CYP2D6"]["call_status"], "not_called_by_design")
        self.assertEqual(genes["ABCG2"]["call_status"], "no_call")
        totals = json.loads(base.with_suffix(".json").read_text())["totals"]
        self.assertEqual(totals["missing_positions"], sum(not s.startswith("#") for s in missing.read_text().splitlines()))
        self.assertEqual(totals["pharmcat_version"], "PharmCAT 3.4.0")
        self.assertEqual(totals["warnings"], 0)
        md = base.with_suffix(".md").read_text()
        self.assertLess(md.index("> **CYP2D6 was not called.**"), md.index("\n|"))
        self.assertNotIn("## Imputed positions", md)

    def test_vcf_compression_detected_by_content(self):
        record = "chr1\t21\t.\tA\tG\t.\tPASS\tIMPUTED;DR2=0.93"
        data = (record + "\n").encode()
        for name, content in (("input.vcf.bgz", gzip.compress(data)),
                              ("input.vcf", gzip.compress(data)), ("plain.vcf.gz", data)):
            with self.subTest(name=name):
                path = self.root / name
                path.write_bytes(content)
                self.assertEqual(list(vcf_records(path)), [record.split("\t")])

    def test_ambiguous_and_imputed(self):
        report = self.root / "test.report.tsv"
        report.write_text("PharmCAT 3.4.0\nGene\tSource Diplotype\tPhenotype\tActivity Score\n"
                          "TEST\t*1/*2 OR *3/*4\tP1 / P2\t1 / 2\nSECOND\t*1/*1\tP1\t2\n")
        match = self.root / "test.match.json"
        match.write_text(json.dumps({"results": [dict(gene="TEST", chromosome="chr1",
            variants=[{"position": p} for p in (21, 22, 23)], uncallableHaplotypes=["*5"],
            matchData={"missingPositions": [{"position": 24}]})]}))
        vcf = self.root / "input.vcf"
        vcf.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                       "chr1\t21\t.\tA\tG\t.\tPASS\tIMPUTED;DR2=0.93\n"
                       "chr2\t22\t.\tA\tG\t.\tPASS\tIMPUTED\n"
                       "chr1\t23\t.\tA\tG\t.\tPASS\tNOT_IMPUTED\n")
        missing = self.root / "missing.vcf"
        missing.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        warnings = self.root / "warnings.txt"
        warnings.write_text("one\n  \ntwo\n")
        summary = run(report, match, missing, vcf, self.root, "imputed", warnings)
        row = next(r for r in summary["genes"] if r["gene"] == "TEST")
        self.assertEqual(row["call_status"], "ambiguous")
        self.assertEqual(row["imputed_positions_used"], "chr1:21")
        self.assertEqual(row["missing_rsids"], "chr1:24")
        self.assertEqual(row["uncallable_haplotypes"], "*5")
        for field in ("genes_ambiguous", "genes_called", "imputed_positions_used"):
            self.assertEqual(summary["totals"][field], 1)
        self.assertEqual(summary["totals"]["warnings"], 2)
        md = (self.root / "pharmcat_imputed_summary.md").read_text()
        self.assertIn("These positions were imputed (DR2 >= threshold), not measured.", md)
        self.assertIn("| TEST | chr1:21 |", md)


if __name__ == "__main__":
    unittest.main()
