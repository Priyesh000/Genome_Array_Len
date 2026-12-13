"""Check coordinate coverage against a hand-counted local VCF."""

import csv
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from assay_coverage import run


class CoverageTest(unittest.TestCase):
    def test_coverage_reports(self):
        with tempfile.TemporaryDirectory(dir=".") as tmp:
            root = Path(tmp)
            raw, matches, sf, evidence = [root / f for f in ("raw.txt", "matches.tsv", "sf.tsv", "e.json")]
            raw.write_text("# rsid\tchromosome\tposition\tgenotype\n"
                           "rs1\t1\t10\tAA\nrs2\t1\t20\t--\nrs3\t1\t40\tID\n"
                           "rs4\tX\t10\tT\nrs5\tX\t10\t--\nrs6\t1\t50\tDD\n")
            matches.write_text("GENEINFO\tcategories\nA:1|B:2\trisk|likely_pathogenic\nZ:5\tbenign\n")
            sf.write_text("# test\ngene\tcategory\nA\tother\nEMPTY\tother\n")
            evidence.write_text('{"B": null, "N": {}}')
            records = [
                ("1", 10, "A", "T", "Pathogenic|other", "A:1|B:2", "single_nucleotide_variant"),
                ("1", 20, "G", "A", "Likely_pathogenic", "A:1", "single_nucleotide_variant"),
                ("1", 30, "A", "C", "Pathogenic/Likely_pathogenic", "A:1", "single_nucleotide_variant"),
                ("1", 40, "AT", "A", "Pathogenic", "A:1", "Deletion"),
                ("1", 10, "G", "C", "Conflicting_classifications_of_pathogenicity|Pathogenic", "B:2", "single_nucleotide_variant"),
                ("1", 10, "A", "G", "Benign", "A:1", "single_nucleotide_variant"),
                ("X", 10, "C", "G", "Pathogenic", "B:2", "single_nucleotide_variant"),
                ("1", 50, "A", "C", "Pathogenic", "N:3", "single_nucleotide_variant"),
                ("1", 10, "A", "G,T", "Pathogenic", "N:3", "single_nucleotide_variant"),
                ("1", 10, "A", "C", "Pathogenic", "Z:5", "single_nucleotide_variant"),
            ]
            vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            for chrom, pos, ref, alt, sig, info, kind in records:
                vcf += f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\tCLNSIG={sig};GENEINFO={info};CLNVC={kind}\n"
            plain, gz = root / "test.vcf", root / "test.vcf.gz"
            plain.write_text(vcf)
            with gzip.open(gz, "wt") as handle:
                handle.write(vcf)
            context = root / "context.txt"
            context.write_text("Synthetic context.\n")
            for path, replacement in ((gz, None), (plain, context)):
                run(path, raw, matches, sf, evidence, root, replacement)
                with (root / "assay_coverage.tsv").open() as handle:
                    rows = list(csv.reader(handle, delimiter="\t"))
                self.assertEqual(rows[0], "gene gene_sets plp_snv_total plp_snv_at_chip_positions "
                                 "plp_snv_at_chip_pct plp_snv_called plp_non_snv_total plp_all_total "
                                 "pct_of_all_plp_at_chip".split())
                self.assertEqual(rows[1:], [
                    ["A", "plp_match,acmg_sf", "3", "2", "66.7", "1", "1", "4", "50.0"],
                    ["B", "plp_match,neurodevelopment", "2", "2", "100.0", "2", "0", "2", "100.0"],
                    ["EMPTY", "acmg_sf", "0", "0", "", "0", "0", "0", ""],
                    ["N", "neurodevelopment", "1", "1", "100.0", "0", "1", "2", "50.0"],
                ])
                data = json.loads((root / "assay_coverage.json").read_text())
                self.assertEqual(data["set_totals"]["plp_match"]["plp_all_total"], 5)
                self.assertEqual(data["set_totals"]["plp_match"]["pct_of_all_plp_at_chip"], 60.0)
                self.assertEqual([r["gene"] for r in data["genes"]], ["A", "B", "EMPTY", "N"])
                md = (root / "assay_coverage.md").read_text()
                self.assertTrue(md.startswith("# What this array did and did not test (automated)\n"))
                self.assertEqual(md.count("\n- "), 7)
                self.assertTrue(md.endswith("\n\n" + ("Synthetic context." if replacement else "CLINICAL_CONTEXT") + "\n"))


if __name__ == "__main__":
    unittest.main()
