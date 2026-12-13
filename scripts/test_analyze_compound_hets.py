"""Regression tests for compound heterozygosity screening."""

import csv
from pathlib import Path
import tempfile
import unittest

from analyze_compound_hets import screen


class CompoundHetTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.records = []
        self.annotations = []

    def record(self, position, gt, *, chromosome="chr1", alternatives="G",
               phase_set=None, gene="GENE:1", category="uncertain", duplicates=0):
        fmt, cell = ("GT", gt) if phase_set is None else ("GT:PS", f"{gt}:{phase_set}")
        self.records.append(f"{chromosome}\t{position}\trs{position}\tA\t{alternatives}\t.\t.\t.\t{fmt}\t{cell}\n")
        tokens = gt.replace("|", "/").split("/")
        for index, alt in enumerate(alternatives.split(","), 1):
            row = {
                "chrom": chromosome, "pos": position, "ref": "A", "alt": alt,
                "gt": gt, "alt_dosage": tokens.count(str(index)), "GENEINFO": gene,
                "CLNDN": "Example_condition", "categories": category,
                "clinvar_variation_id": str(position), "review_stars": "1",
                "clinvar_url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{position}/",
            }
            self.annotations.extend([row] * (1 + duplicates))

    def run_screen(self):
        vcf = self.root / "genotypes.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n##reference=GRCh38\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
            + "".join(self.records),
            encoding="utf-8",
        )
        tsv = self.root / "clinvar.tsv"
        with tsv.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, delimiter="\t", fieldnames=list(self.annotations[0]))
            writer.writeheader()
            writer.writerows(self.annotations)
        return screen(tsv, vcf)

    def test_distinct_heterozygous_loci_and_duplicate_annotations(self):
        self.record(1, "0/1", category="pathogenic", duplicates=2)
        self.record(2, "0/1", category="conflicting")
        self.record(3, "1/1", category="likely_pathogenic")
        self.record(4, "0/1", category="risk|benign")
        self.record(5, "0/1", chromosome="chrX")
        pairs, summary = self.run_screen()
        self.assertEqual(len(pairs), 1)
        pair = pairs[0]
        self.assertEqual((pair["position_1"], pair["position_2"]), (1, 2))
        self.assertEqual(pair["status"], "unphased_candidate")
        self.assertEqual(pair["phase"], "unknown")
        self.assertEqual(summary["primary_candidate_genes"], ["GENE"])
        self.assertEqual(summary["counts"]["non_autosomal_rows"], 1)
        self.assertEqual(summary["counts"]["not_diploid_heterozygous_for_alt_rows"], 1)

    def test_two_alt_alleles_at_one_locus_do_not_make_a_pair(self):
        self.record(1, "1/2", alternatives="C,G")
        pairs, summary = self.run_screen()
        self.assertEqual(pairs, [])
        self.assertEqual(summary["counts"]["heterozygous_eligible_rows"], 2)

    def test_phase_requires_shared_explicit_phase_set(self):
        self.record(1, "0|1", phase_set=100)
        self.record(2, "0|1", phase_set=100)
        self.record(3, "1|0", phase_set=100)
        self.record(4, "0|1", phase_set=200)
        self.record(5, "1|0")
        pairs, _ = self.run_screen()
        status = {(pair["position_1"], pair["position_2"]): pair["status"] for pair in pairs}
        self.assertEqual(status[(1, 2)], "cis_excluded")
        self.assertEqual(status[(1, 3)], "phased_trans_candidate")
        self.assertEqual(status[(1, 4)], "unphased_candidate")
        self.assertEqual(status[(1, 5)], "unphased_candidate")

    def test_shared_overlap_is_flagged_without_primary_gene_assignments(self):
        self.record(1, "0/1", category="pathogenic", gene="GENE:1|NEIGHBOR:2")
        self.record(2, "0/1", category="likely_pathogenic")
        pairs, summary = self.run_screen()
        self.assertEqual(len(pairs), 1)
        self.assertEqual(pairs[0]["status"], "overlapping_gene_annotation")
        self.assertEqual(summary["primary_candidate_genes"], [])


if __name__ == "__main__":
    unittest.main()
