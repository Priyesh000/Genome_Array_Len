"""Regression tests for the rare-call frequency check."""

import gzip
import json
from pathlib import Path
import tempfile
import unittest

from rare_call_qc import region, run

GNOMAD_HEADER = ("chrom\tpos\tref\talt\tstatus\tfilter\tAC_joint\tAN_joint\tAF_joint\tnhomalt_joint\t"
                 "AC_joint_XY\tAN_joint_XY\tAF_joint_XY\tgrpmax_joint\n")
MATCH_HEADER = "chrom\tpos\tref\talt\tgt\tGENEINFO\tcategories\tclinvar_variation_id\n"


class RareCallQcTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def test_calibration_local_het_and_hemizygous_x(self):
        raw = ["# rsid\tchromosome\tposition\tgenotype\n"]
        # 300 flanking chr1 markers, every other one heterozygous (het fraction 0.5)
        raw += [f"rs{i}\t1\t{1_000_000 + i * 1000}\t{'AG' if i % 2 else 'AA'}\n" for i in range(300)]
        raw += ["rsRare\t1\t1150500\tTT\n",      # rare allele called 1/1
                "rsCommon\t1\t1150700\tCG\n",    # common allele, heterozygous
                "rsX\tX\t12000000\tTT\n",        # male hemizygous rare allele
                "rsXhet\tX\t20000000\tAG\n"]     # impossible het on male non-PAR X
        (self.root / "raw.txt").write_text("".join(raw))
        rows = ["chr1\t1150500\tC\tT\tfound\tPASS\t2\t1600000\t1.25e-06\t0\t1\t800000\t1.25e-06\tnfe",
                "chr1\t1150700\tC\tG\tfound\tPASS\t480000\t1600000\t0.3\t43000\t240000\t800000\t0.3\tnfe",
                "chrX\t12000000\t.\t.\tabsent\t.\t.\t.\t.\t.\t.\t.\t.\t.",
                "chrX\t20000000\tA\tG\tfound\tPASS\t10\t1200000\t8e-06\t0\t2\t400000\t5e-06\tnfe"]
        with gzip.open(self.root / "gnomad.tsv.gz", "wt") as handle:
            handle.write("# test\n" + GNOMAD_HEADER + "\n".join(rows) + "\n")
        (self.root / "matches.tsv").write_text(
            MATCH_HEADER
            + "chr1\t1150500\tC\tT\t1/1\tGENE1:1\tpathogenic\t1\n"
            + "chrX\t12000000\tC\tT\t1/1\tGENEX:1\tpathogenic\t2\n")

        summary = run(self.root / "raw.txt", self.root / "gnomad.tsv.gz", self.root / "matches.tsv",
                      self.root, "male")

        bins = {b["af_bin"]: b for b in summary["calibration"]["diploid"]}
        self.assertEqual(bins["[0, 1e-05)"]["observed_hom"], 1)
        self.assertLess(bins["[0, 1e-05)"]["expected_carriers"], 0.001)
        self.assertEqual(bins["[0.2, 0.5)"]["observed_carriers"], 1)
        self.assertAlmostEqual(bins["[0.2, 0.5)"]["expected_hom_given_carried"], 0.3 / 1.7, places=3)
        self.assertEqual(summary["calibration"]["male_nonpar_heterozygous_calls_skipped"], 1)

        sites = {s["gene"]: s for s in summary["plp_sites"]}
        self.assertGreater(sites["GENE1"]["local_het_fraction"], 0.4)
        self.assertLess(sites["GENE1"]["het_free_span_kb"], 5)
        self.assertEqual(sites["GENEX"]["copy_model"], "hemizygous")
        self.assertEqual(sites["GENEX"]["gnomad_status"], "absent")
        self.assertIsNone(sites["GENEX"]["local_het_fraction"])
        self.assertTrue((self.root / "rare_call_qc.md").read_text().startswith("# Rare-call"))
        json.loads((self.root / "rare_call_qc.json").read_text())

    def test_empty_match_table_and_reference_mismatch(self):
        (self.root / "raw.txt").write_text("rs1\t1\t10\tAG\n")
        with gzip.open(self.root / "gnomad.tsv.gz", "wt") as handle:
            handle.write(GNOMAD_HEADER + "chr1\t10\tC\tG\tfound\tPASS\t1\t100\t0.01\t0\t1\t50\t0.02\t.\n")
        matches = self.root / "matches.tsv"
        args = self.root / "raw.txt", self.root / "gnomad.tsv.gz", matches, self.root, "unknown"
        matches.write_text(MATCH_HEADER)
        self.assertEqual(run(*args)["plp_sites"], [])
        lines = (self.root / "rare_call_qc_sites.tsv").read_text().splitlines()
        self.assertEqual(len(lines), 1)
        self.assertIn("gnomad_af", lines[0])
        matches.write_text(MATCH_HEADER + "chr1\t10\tA\tG\t0/1\tTEST:1\tbenign\t1\n")
        with self.assertRaisesRegex(ValueError, "REF mismatch"):
            run(*args)

    def test_par_and_sex_models(self):
        self.assertEqual(region("chrX", 100_000, "male"), "diploid")
        self.assertEqual(region("chrX", 12_000_000, "male"), "hemizygous")
        self.assertEqual(region("chrX", 12_000_000, "female"), "diploid")
        self.assertEqual(region("chrX", 12_000_000, "unknown"), "unknown")


if __name__ == "__main__":
    unittest.main()
