"""Offline end-to-end tests for the parent-child comparison."""

import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).with_name("trio_analysis.py").resolve()
VCF = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
MATCH = "chrom pos ref alt gt alt_dosage GENEINFO categories".split()
PAIR = "gene chromosome status position_1 ref_1 alt_1 position_2 ref_2 alt_2".split()


class TrioTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.samples = {p: [] for p in ("child", "mother", "father")}
        self.matches, self.pairs = [], []

    def site(self, chrom, pos, child, mother, father):
        for name, gt in zip(self.samples, (child, mother, father)):
            if gt is None:
                continue
            # Write alleles in encounter order so different samples can have different indices.
            alts = list(dict.fromkeys(b for b in gt if b != "A"))
            indices = "/".join(str(["A", *alts].index(b)) for b in gt)
            self.samples[name].append(f"{chrom}\t{pos}\t.\tA\t{','.join(alts) or '.'}\t.\t.\t.\tGT\t{indices}\n")

    def match(self, chrom, pos, alt="G", gt="1/1", dosage=2):
        self.matches.append((chrom, pos, "A", alt, gt, dosage, "GENE:1", "likely_pathogenic|risk"))

    def pair(self, p1, p2):
        self.pairs.append(("GENE", "chr1", "unphased_candidate", p1, "A", "G", p2, "A", "G"))

    def analyze(self, parents=("mother", "father"), sex="male"):
        args = [sys.executable, str(SCRIPT), "--child-sex", sex, "--outdir", "out",
                "--matches", "matches.tsv", "--compound-hets", "pairs.tsv"]
        for p in ("child", *parents):
            (self.root / f"{p}.vcf").write_text(VCF + "".join(self.samples[p]))
            args += [f"--{p}-vcf", f"{p}.vcf"]
        for name, header, rows in (("matches", MATCH, self.matches), ("pairs", PAIR, self.pairs)):
            with (self.root / f"{name}.tsv").open("w", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerows([header, *rows])
        result = subprocess.run(args, cwd=self.root, capture_output=True, text=True)
        if not parents:
            self.assertEqual(result.returncode, 2)
            self.assertIn("at least one parent", result.stderr)
            return
        self.assertEqual(result.returncode, 0, result.stderr)
        self.report = (self.root / "out/trio_qc.md").read_text()
        return json.loads((self.root / "out/trio_qc.json").read_text())

    def rows(self, name):
        with (self.root / "out" / f"trio_{name}.tsv").open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_consistency_denominators_alt_order_and_de_novo(self):
        for i in range(100):
            self.site("chr1", i + 1, "CG", "GC", "GG")
        self.site("chr2", 1, "CG", "AG", "AA")  # C alone absent
        self.match("chr2", 1, "C", "1/2", 1)
        self.match("chr2", 1, "G", "1/2", 1)
        self.site("chr2", 2, "GG", None, "GG")
        s = self.analyze()
        self.assertEqual(s["mendelian"]["relationship_check"], "consistent")
        self.assertEqual(s["mendelian"]["overall"], dict(sites_compared=101, errors=1, rate=1/101))
        self.assertEqual(s["mendelian"]["per_parent"]["father"]["sites_compared"], 102)
        self.assertEqual(s["de_novo"]["count"], 1)
        self.assertEqual(s["de_novo"]["rate"], 1/101)
        self.assertEqual(s["de_novo"]["plp_matches"], [dict(gene="GENE", chrom="chr2", pos=1, alt="C")])
        self.assertIn("files are consistent with belonging together", self.report)

    def test_unrelated_parent_and_trio_only_error(self):
        self.site("chr1", 1, "GG", "GG", "AA")
        self.site("chr1", 2, "AG", "AA", "AA")  # shares A with both, impossible transmission
        m = self.analyze()["mendelian"]
        self.assertEqual(m["relationship_check"], "not_consistent")
        self.assertEqual([m["per_parent"][p]["errors"] for p in ("mother", "father")], [0, 1])
        self.assertEqual(m["overall"]["errors"], 2)
        self.assertIn("This tool does not assess family relationships.", self.report)

    def test_plp_parental_support_and_inheritance_models(self):
        for chrom, pos, kid, m, f in [
            ("chr1", 1, "GG", "AG", "GG"), ("chr1", 2, "GG", "AG", "AA"),
            ("chr1", 3, "GG", None, "GG"), ("chrX", 2781479, "GG", "AG", "AA"),
            ("chrX", 2781480, "G", "AG", None), ("chrY", 10000, "G", None, "G"),
        ]:
            self.site(chrom, pos, kid, m, f)
            self.match(chrom, pos, gt="1" if len(kid) == 1 else "1/1", dosage=len(kid))
        self.analyze()
        rows = self.rows("plp_homozygous")
        self.assertEqual([r["classification"] for r in rows], [
            "supported_by_both_parents", "not_supported", "undetermined", "not_supported",
            "supported_maternal", "supported_paternal"])
        self.assertIn("father", rows[1]["note"])
        self.assertEqual(rows[2]["mother_carries"], "not_called")
        self.assertEqual(self.analyze(("father",))["mode"], "duo_father")
        self.assertEqual(self.rows("plp_homozygous")[4]["classification"], "undetermined")
        self.analyze(sex="female")
        self.assertEqual(self.rows("plp_homozygous")[4]["classification"], "undetermined")

    def test_phase_and_duo_limits(self):
        for pos, kid, m, f in [(1, "AG", "GG", "AA"), (2, "AG", "AA", "GG"),
                               (3, "AG", "AG", "AA"), (4, "AG", "AG", "AG"),
                               (5, "GG", "GG", None), (6, "AG", "GG", "GG")]:
            self.site("chr1", pos, kid, m, f)
        for pos in range(2, 7):
            self.pair(1, pos)
        self.match("chr1", 5)
        self.analyze()
        rows = self.rows("compound_het_phase")
        self.assertEqual([r["phase"] for r in rows], ["trans", "cis", "undetermined", "undetermined", "undetermined"])
        self.assertEqual([r["origin_2"] for r in rows],
                         ["paternal", "maternal", "undetermined", "child_genotype_mismatch", "undetermined"])
        s = self.analyze(("mother",))
        self.assertEqual(s["mode"], "duo_mother")
        self.assertIsNone(s["de_novo"]["count"])
        self.assertEqual(s["mendelian"]["overall"], s["mendelian"]["per_parent"]["mother"])
        self.assertEqual(self.rows("compound_het_phase")[0]["phase"], "trans")
        self.assertEqual(self.rows("compound_het_phase")[0]["origin_2"], "paternal")
        self.assertEqual(self.rows("plp_homozygous")[0]["father_carries"], "no_file")
        self.assertEqual(self.rows("plp_homozygous")[0]["classification"], "consistent_with_available_parent")

    def test_clustered_exclusions_and_subtype(self):
        for kid, hint in [("GG", "isodisomy_like"), ("CG", "heterodisomy_or_mixed")]:
            with self.subTest(kid=kid):
                self.samples = {p: [] for p in self.samples}
                for i in range(20):
                    self.site("chr2", 20-i, kid, "CG", "AA")
                    self.site("chr1", i+1, "AA", "AA", "AA")
                self.site("chrX", 10000, "GG", "AG", "AA")
                s = self.analyze(sex="female")
                rows = s["upd_by_chromosome"]
                self.assertEqual(len(rows), 23)
                flag = rows[1]
                self.assertEqual(flag["father_informative"], 20)
                self.assertEqual(flag["father_exclusions"], 20)
                self.assertEqual((flag["father_first_exclusion"], flag["father_last_exclusion"]), (1, 20))
                self.assertEqual(flag["father_background_rate"], 1/21)
                self.assertTrue(flag["father_flag"])
                self.assertFalse(flag["mother_flag"])
                self.assertEqual(flag["father_subtype_hint"], hint)
                self.assertEqual(self.rows("upd_by_chromosome")[1]["father_subtype_hint"], hint)
                self.assertIn("UPD(2) from the mother", self.report)

    def test_upd_asymmetry_and_duo_background(self):
        for i in range(10):
            self.site("chr1", i+1, "GG", "AA", "AA")
            self.site("chr2", i+1, "AA", "AA", "AA")
        trio = self.analyze()["upd_by_chromosome"][0]
        self.assertFalse(trio["mother_flag"])
        self.assertFalse(trio["father_flag"])
        duo = self.analyze(("father",))["upd_by_chromosome"][0]
        self.assertTrue(duo["father_flag"])
        self.assertEqual(duo["father_subtype_hint"], "insufficient_sites")
        self.assertNotIn("mother_exclusions", duo)

    def test_no_overlap_and_no_background(self):
        self.site("chr1", 1, "GG", "AA", None)
        s = self.analyze()
        self.assertIsNone(s["mendelian"]["overall"]["rate"])
        self.assertIsNone(s["upd_by_chromosome"][0]["mother_background_rate"])
        self.assertFalse(s["upd_by_chromosome"][0]["mother_flag"])
        self.assertEqual(self.analyze(("father",))["mendelian"]["relationship_check"], "insufficient_data")

    def test_requires_parent(self):
        self.analyze(())


if __name__ == "__main__":
    unittest.main()
