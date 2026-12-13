import csv
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from scripts.annotate_clinvar import annotate


CORE_HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
HEADER = "##fileformat=VCFv4.2\n##reference=GRCh38\n"


def sample(position, ref, alt, gt, chrom="chr1"):
    return f"{chrom}\t{position}\trs42\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n"


def clinvar(position, variation_id, ref, alt, info, chrom="1"):
    return f"{chrom}\t{position}\t{variation_id}\t{ref}\t{alt}\t.\t.\t{info}\n"


class ClinVarAnnotationTest(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.input_path = self.root / "sample.vcf"
        self.clinvar_path = self.root / "clinvar.vcf.gz"
        self.out_dir = self.root / "output"

    def run_annotation(self, sample_rows, clinvar_rows):
        self.input_path.write_text(HEADER + CORE_HEADER + "\tFORMAT\tSAMPLE\n" + sample_rows)
        with gzip.open(self.clinvar_path, "wt") as stream:
            stream.write(HEADER + "##fileDate=2026-11-15\n" + CORE_HEADER + "\n" + clinvar_rows)
        annotate(self.input_path, self.clinvar_path, self.out_dir, "GRCh38")

    def match_rows(self):
        with (self.out_dir / "clinvar_matches.tsv").open() as stream:
            return {row["clinvar_variation_id"]: row for row in csv.DictReader(stream, delimiter="\t")}

    def test_uses_called_alt_and_reference_instead_of_rsid(self):
        self.run_annotation(
            sample(100, "A", "C,G", "0|2")
            + sample(101, "T", "A", "0/0")
            + sample(102, "T", "A", "./.")
            + sample(103, "C", "A,G", "1/2")
            + sample(104, "A", "AG", "1/1")
            + sample(200, "G", "C", "1", "chrM"),
            clinvar(100, 1, "A", "G", "CLNSIG=Pathogenic;GENEINFO=ONE:1|TWO:2;"
                   "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;RS=999")
            + clinvar(100, 2, "A", "C", "CLNSIG=Pathogenic;RS=42")
            + clinvar(100, 3, "C", "G", "CLNSIG=Pathogenic;RS=42")
            + clinvar(101, 4, "T", "A", "CLNSIG=Pathogenic;RS=42")
            + clinvar(102, 5, "T", "A", "CLNSIG=Pathogenic;RS=42")
            + clinvar(103, 6, "C", "A", "CLNSIG=Likely_pathogenic;GENEINFO=ONE:1")
            + clinvar(103, 7, "C", "G", "CLNSIG=Benign")
            + clinvar(104, 8, "A", "AG", "CLNSIG=Pathogenic")
            + clinvar(200, 9, "G", "C", "CLNSIG=Likely_benign", "MT"),
        )
        rows = self.match_rows()
        self.assertEqual(set(rows), {"1", "6", "7", "9"})
        self.assertEqual(rows["1"]["review_stars"], "2")
        self.assertEqual(rows["1"]["gt"], "0|2")
        self.assertEqual(rows["1"]["alt_dosage"], "1")
        annotated = (self.out_dir / "annotated.vcf").read_text()
        self.assertIn("CV_ALT=A,G;CV_VARIATION_ID=6,7", annotated)
        self.assertIn("CV_CLNREVSTAT=criteria_provided%2C_multiple_submitters%2C_no_conflicts", annotated)
        self.assertIn(sample(101, "T", "A", "0/0"), annotated)
        summary = json.loads((self.out_dir / "clinvar_summary.json").read_text())
        self.assertEqual(summary["matched_alleles"], 4)
        self.assertEqual(summary["matched_loci"], 3)
        self.assertEqual(summary["clinvar_release"], "2026-11-15")
        with (self.out_dir / "clinvar_gene_summary.tsv").open() as stream:
            genes = {row["gene"]: row for row in csv.DictReader(stream, delimiter="\t")}
        self.assertEqual(genes["ONE"]["matched_alleles"], "2")
        self.assertEqual(genes["TWO"]["pathogenic"], "1")

    def test_never_promotes_included_conflicting_or_low_penetrance_assertions(self):
        signatures = [
            ("CLNSIGINCL=700:Pathogenic;CLNDNINCL=Example", "included_only"),
            ("CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic(4)", "conflicting"),
            ("CLNSIG=Pathogenic,_low_penetrance", "risk"),
            ("SCI=Tier_II_-_Potential", "somatic_only"),
            ("CLNSIG=Uncertain_significance", "uncertain"),
            ("CLNSIG=drug_response|risk_factor", "risk|drug_response"),
            ("CLNSIG=VUS-high", "uncertain"),
            ("CLNSIG=Conflicting_classifications_of_pathogenicity|drug_response", "conflicting|drug_response"),
            ("CLNSIG=protective", "risk"),
        ]
        self.run_annotation(
            "".join(sample(i, "A", "G", "1/1") for i in range(1, len(signatures) + 1)),
            "".join(clinvar(i, i, "A", "G", info) for i, (info, _) in enumerate(signatures, 1)),
        )
        rows = self.match_rows()
        self.assertEqual(rows["1"]["CLNSIGINCL"], "700:Pathogenic")
        self.assertEqual(rows["2"]["CLNSIGCONF"], "Pathogenic(4)")
        for index, (_, category) in enumerate(signatures, 1):
            self.assertEqual(rows[str(index)]["categories"], category)
        report = (self.out_dir / "clinvar_report.md").read_text()
        self.assertIn("No called alternate SNP alleles matched these classifications", report)

    def test_rejects_assembly_mismatch(self):
        self.input_path.write_text(HEADER + CORE_HEADER + "\tFORMAT\tSAMPLE\n")
        with gzip.open(self.clinvar_path, "wt") as stream:
            stream.write(HEADER.replace("GRCh38", "GRCh37") + CORE_HEADER + "\n")
        with self.assertRaisesRegex(ValueError, "header names GRCh37"):
            annotate(self.input_path, self.clinvar_path, self.out_dir, "GRCh38")
        self.assertFalse(self.out_dir.exists())


if __name__ == "__main__":
    unittest.main()
