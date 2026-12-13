"""Run with python3 -m unittest discover -s scripts -p test_convert_to_vcf.py."""

import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from convert_to_vcf import convert


class ConvertTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.source = root / "source.txt"
        self.fasta = root / "ref.fa"
        self.index = root / "ref.fa.fai"
        self.vcf = root / "output.vcf"
        self.qc = root / "qc.json"
        self.fasta.write_bytes(b">1\r\nACGT\r\nANGT\r\n>MT\r\nCTGA\r\n")
        self.index.write_text("1\t8\t4\t4\t6\nMT\t4\t21\t4\t6\n")
        lengths = patch.dict("convert_to_vcf.GRCH38_LENGTHS", {"chr1": 8, "chrM": 4})
        lengths.start()
        self.addCleanup(lengths.stop)

    def run_converter(self):
        convert(self.source, self.fasta, self.index, self.vcf, self.qc, "SAMPLE")

    def test_deterministic_reference_backed_variants_and_qc(self):
        self.source.write_text(
            "# rsid\tchromosome\tposition\tgenotype\n"
            "rsMT\tMT\t2\tA\n"
            "rsA\tchr1\t4\tCG\n"
            "rsB\t1\t4\tgc\n"
            "rsIndel\t1\t4\tDI\n"
            "rsMissing\t1\t1\t#N/A\n"
            "rsNoCall\t1\t1\t--\n"
            "rsReference\t1\t1\tAA\n"
            "rsVariant\t1\t2\tct\n"
            "rsConflictA\t1\t3\tAG\n"
            "rsConflictB\t1\t3\tGG\n"
            "rsAmbiguous\t1\t6\tGG\n"
            "rsOutside\t1\t9\tAA\n"
            "rsOther\tXY\t1\tAA\n"
            "rsUnsupported\t1\t7\tA/G\n"
            "invalid row\n"
        )
        self.run_converter()
        self.assertEqual(self.vcf.read_bytes(), (
            b"##fileformat=VCFv4.2\n##reference=GRCh38\n"
            b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Unphased genotype">\n'
            b"##contig=<ID=chr1,length=8>\n##contig=<ID=chrM,length=4>\n"
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
            b"chr1\t2\trsVariant\tC\tT\t.\t.\t.\tGT\t0/1\n"
            b"chr1\t4\trsA;rsB\tT\tC,G\t.\t.\t.\tGT\t1/2\n"
            b"chrM\t2\trsMT\tT\tA\t.\t.\t.\tGT\t1\n"
        ))
        qc = json.loads(self.qc.read_text())
        self.assertEqual(qc["counts"], {
            "input_records": 15,
            "malformed_records": 1,
            "unsupported_contig_records": 1,
            "out_of_bounds_records": 1,
            "no_call_records": 2,
            "unsupported_indel_records": 1,
            "unsupported_genotype_records": 1,
            "ambiguous_reference_records": 1,
            "duplicate_records": 1,
            "conflicting_duplicate_records": 2,
            "reference_records": 1,
            "variant_records": 3,
            "multiallelic_variant_records": 1,
        })
        self.assertEqual(qc["called_ploidy_by_chromosome"], {"chr1": {"2": 3}, "chrM": {"1": 1}})

    def test_include_ref_preserves_ploidy_and_counts(self):
        self.source.write_text("rs1\t1\t1\tAA\nrs2\tMT\t2\tT\nrs3\t1\t3\tGA\n")
        self.run_converter()
        qc = self.qc.read_bytes()
        convert(self.source, self.fasta, self.index, self.vcf, self.qc, "SAMPLE", include_ref=True)
        self.assertEqual(self.qc.read_bytes(), qc)
        self.assertEqual(self.vcf.read_text().splitlines()[-3:], [
            "chr1\t1\trs1\tA\t.\t.\t.\t.\tGT\t0/0",
            "chr1\t3\trs3\tG\tA\t.\t.\t.\tGT\t0/1",
            "chrM\t2\trs2\tT\t.\t.\t.\t.\tGT\t0",
        ])

    def test_fails_on_wrong_reference_build(self):
        self.index.write_text("1\t7\t4\t4\t6\n")
        self.source.write_text("rs1\t1\t1\tAT\n")
        with self.assertRaisesRegex(ValueError, "GRCh38 requires 8"):
            self.run_converter()
        self.assertFalse(self.vcf.exists())
        self.assertFalse(self.qc.exists())

    def test_fails_if_called_contig_is_absent(self):
        self.source.write_text("rs1\tX\t1\tAT\n")
        with self.assertRaisesRegex(ValueError, "missing input contigs: chrX"):
            self.run_converter()

    def test_keeps_previous_output_when_index_points_past_reference(self):
        self.index.write_text("1\t8\t99\t4\t6\n")
        self.source.write_text("rs1\t1\t1\tAT\n")
        self.vcf.write_text("previous VCF")
        self.qc.write_text("previous QC")
        with self.assertRaisesRegex(ValueError, "Invalid FASTA base at chr1:1"):
            self.run_converter()
        self.assertEqual(self.vcf.read_text(), "previous VCF")
        self.assertEqual(self.qc.read_text(), "previous QC")


if __name__ == "__main__":
    unittest.main()
