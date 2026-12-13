"""Synthetic screening-rule and report tests."""

import csv
import json
from pathlib import Path
import tempfile
import unittest

from acmg_sf_tag import run

TABLE = "gene category disease mim_disorder inheritance reporting_rule rule_note sf_version_added".split()
FIELDS = "input_id chrom pos ref alt gt alt_dosage GENEINFO categories clinvar_variation_id CLNSIG review_stars MC".split()
MEETS = "meets_rule_on_array_genotype"
SINGLE = "single_heterozygous_not_reportable"


class AcmgTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(dir=".")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.acmg = self.root / "list.tsv"
        self.matches = self.root / "matches.tsv"
        rules = {"A": "all_plp", "B": "biallelic", "C": "biallelic", "D": "biallelic",
                 "X1": "xl_hemi_het_hom", "X2": "xl_hemi_hom_or_two_het", "H": "specific_variant",
                 "T": "truncating_only", "L": "lmna_cardiac_evidence"}
        with self.acmg.open("w", newline="") as handle:
            handle.write("# synthetic v1\n# other comment\n")
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(TABLE)
            for gene, rule in rules.items():
                inh = "XL" if gene.startswith("X") else "AR" if gene in "BCDH" else "AD"
                note = "ClinVar VariationID 123 or ClinVar VariationID 567" if gene == "H" else ""
                writer.writerow([gene, "other", "test", "0", inh, rule, note, "v1"])
        self.rows = []

    def add(self, genes, pos=1, gt="0/1", cat="pathogenic", vid="1", mc=".", alt="G"):
        chrom = "chrX" if genes.startswith("X") else "chr1"
        self.rows.append(["rs" + str(pos), chrom, str(pos), "A", alt, gt, "2" if gt == "1/1" else "1",
                          "|".join(g + ":7" for g in genes.split("|")), cat, vid, "test|sig", "2", mc])

    def report(self, sex):
        with self.matches.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerows([FIELDS] + self.rows)
        original = self.matches.read_bytes()
        run(self.matches, self.acmg, sex, self.root)
        self.assertEqual(self.matches.read_bytes(), original)
        with (self.root / "clinvar_matches.acmg_sf.tsv").open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            self.assertEqual(reader.fieldnames, FIELDS + ["acmg_sf_gene", "acmg_category", "acmg_inheritance",
                                                         "acmg_reporting_rule", "acmg_screen_status"])
            rows = list(reader)
        self.assertEqual([[row[f] for f in FIELDS] for row in rows], self.rows)
        return rows

    def test_rules_and_summary(self):
        self.add("Z|A|B", cat="risk|likely_pathogenic")
        self.add("B", 2)
        self.add("C", gt="1/1")
        self.add("D", gt="1/2")
        self.add("D", gt="1/2", alt="T")
        self.add("D", 2, cat="benign")
        self.add("X1", 4000000)
        self.add("H", vid="567", gt="1/1")
        self.add("H", vid="123")
        self.add("H", vid="12", gt="1/1")
        for term in ("stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant"):
            self.add("T", mc="SO:1|missense_variant,SO:2|" + term)
        self.add("T", mc="SO:1|missense_variant")
        self.add("L")
        self.add("Z")
        rows = self.report("female")
        self.assertEqual([r["acmg_screen_status"] for r in rows],
                         [MEETS, "two_plp_variants_phase_unknown", "homozygous", SINGLE, SINGLE, "not_plp",
                          MEETS, MEETS, SINGLE, "variant_not_reportable"] + [MEETS] * 4
                         + ["variant_type_not_reportable", "needs_cardiac_evidence_review", ""])
        self.assertEqual(rows[0]["acmg_sf_gene"], "A|B")
        self.assertEqual(rows[0]["acmg_reporting_rule"], "all_plp|biallelic")
        self.assertEqual(list(rows[-1].values())[len(FIELDS):], [""] * 5)
        summary = json.loads((self.root / "acmg_sf_summary.json").read_text())
        self.assertEqual((summary["list_version"], summary["list_gene_count"]), ("synthetic v1", 9))
        self.assertEqual(summary["matched_genes"], sorted("A B C D X1 H T L".split()))
        self.assertEqual(summary["plp_row_count"], 15)
        self.assertEqual(summary["counts_by_status"][MEETS], 7)
        self.assertEqual(len(summary["plp_rows"]), 15)
        self.assertIn(r"test\|sig", (self.root / "acmg_sf_summary.md").read_text())

    def test_x_two_variant_rule(self):
        self.add("X2", 2781480, gt="1")
        self.assertEqual(self.report("male")[0]["acmg_screen_status"], "hemizygous")
        self.assertEqual(self.report("unknown")[0]["acmg_screen_status"], "needs_sex")
        self.rows.clear()
        self.add("X2", 2781479)
        self.assertEqual(self.report("male")[0]["acmg_screen_status"], SINGLE)
        self.assertEqual(self.report("female")[0]["acmg_screen_status"], SINGLE)
        self.add("X2", 15000000)
        self.assertEqual([r["acmg_screen_status"] for r in self.report("female")], [MEETS, MEETS])
        self.rows.clear()
        self.add("X2", 15000000, gt="1/1")
        self.assertEqual(self.report("female")[0]["acmg_screen_status"], MEETS)

    def test_empty_matches_and_unknown_rule(self):
        self.assertEqual(self.report("unknown"), [])
        self.acmg.write_text(self.acmg.read_text().replace("all_plp", "unexpected_rule"))
        with self.assertRaisesRegex(ValueError, "unexpected_rule"):
            self.report("unknown")


if __name__ == "__main__":
    unittest.main()
