"""Synthetic offline tests for ROH screening and cytoband retrieval."""

import csv
import gzip
import hashlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import fetch_cytoband
import roh_upd


class RohTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(dir=".")
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.bands = self.root / "bands.txt"
        self.bands.write_text("chr1\t0\t40000000\tp1\tgneg\n")
        self.imprinted = self.root / "imprinted.tsv"
        self.imprinted.write_text("# synthetic\nregion\tchrom\tband_prefixes\tloci_dmrs\tupd_types_in_source\n")
        self.matches = self.root / "matches.tsv"
        self.matches.write_text("chrom\tpos\tref\talt\tgt\tGENEINFO\tcategories\n")

    def screen(self, rows, *options):
        raw = self.root / "raw.txt"
        raw.write_text("# rsid\tchromosome\tposition\tgenotype\n" + "".join(
            f"rs{i}\t{chrom}\t{pos}\t{gt}\n" for i, (chrom, pos, gt) in enumerate(rows)))
        roh_upd.main(["--genotypes", str(raw), "--cytoband", str(self.bands), "--matches", str(self.matches),
                      "--imprinted", str(self.imprinted), "--outdir", str(self.root), *options])
        with (self.root / "roh_segments.tsv").open() as handle:
            self.segments = list(csv.DictReader(handle, delimiter="\t"))
        return json.loads((self.root / "roh_upd.json").read_text())

    def test_window_votes(self):
        rows = [(1, i, "AG" if i in (3, 8, 9, 10) else "AA") for i in range(1, 16)]
        self.screen(rows, "--window-snp", "3", "--window-threshold", "0.5", "--min-snp", "1", "--min-kb", "0")
        self.assertEqual([(s["start"], s["end"], s["n_het"]) for s in self.segments],
                         [("1", "7", "1"), ("11", "15", "0")])

    def test_mask_gap_duplicates_and_missing(self):
        self.bands.write_text("chr1\t0\t10\tp1\tgneg\nchr1\t10\t20\tp2\tacen\nchr1\t20\t2000\tq1\tgneg\n")
        rows = [(1, i, "AA") for i in (2, 3, 3, 3, 4, 10, 11, 20, 21, 22, 23, 1024, 1025)]
        rows += [(1, 1, "A"), (1, 3, "TT"), (1, 3, "AA"), (1, 5, "DI"), (1, 1026, "--"),
                 (1, 22, "AG"), (1, 4, "AG"), (1, 6, "AG"), (1, 6, "GA")]
        summary = self.screen(rows, "--window-snp", "2", "--min-snp", "2", "--min-kb", "0", "--max-gap-kb", "1")
        self.assertEqual(summary["masked_autosome_length_bp"], 1990)
        self.assertEqual([(s["start"], s["end"], s["n_markers"], s["n_missing"], s["n_het"])
                          for s in self.segments],
                         [("2", "10", "6", "3", "1"), ("21", "23", "3", "1", "0"),
                          ("1024", "1025", "2", "0", "0")])
        self.assertEqual([s["start_band"] for s in self.segments], ["p1", "q1", "q1"])

    def test_density_and_called_minimum(self):
        rows = [(1, 1 + i * 100_000, "AA") for i in range(100)]
        dense = [(1, 20_000_001 + i * 20_000, "AA") for i in range(100)]
        self.screen(rows + dense)
        self.assertEqual([s["length_mb"] for s in self.segments], ["1.980"])
        self.screen(dense + [(1, dense[10][1], "--")])
        self.assertEqual(self.segments, [])

    def test_votes_need_full_window_and_correct_edge_denominator(self):
        rows = [(1, i, "AA" if i <= 4 else "AG") for i in range(1, 8)]
        opts = ["--window-snp", "4", "--window-het", "0", "--min-kb", "0", "--min-snp", "1"]
        self.screen(rows, *opts, "--window-threshold", "0.5")
        self.assertEqual([(s["start"], s["end"]) for s in self.segments], [("1", "2")])
        self.screen(rows[:3], *opts, "--window-threshold", "0")
        self.assertEqual(self.segments, [])

    def test_flag_regions_matches_and_f_roh(self):
        self.bands = self.root / "bands.txt.gz"
        with gzip.open(self.bands, "wt") as handle:
            handle.write("chr1\t0\t10000000\tp1\tgneg\nchr1\t10000000\t26000000\tq11.1\tgneg\n"
                         "chr1\t26000000\t30000000\tq12\tgneg\nchr1\t30000000\t35000000\tq21\tgneg\n"
                         "chr1\t35000000\t40000000\tq22\tgvar\nchr2\t0\t40000000\tp1\tgneg\n")
        with self.imprinted.open("a") as handle:
            handle.write("Q\tchr1\tq11,q12\tDMR-A\tboth\nWhole\t1\t*\tDMR-B\tboth\n"
                         "Distal\tchr1\tq21\tDMR-C\tboth\n")
        with self.matches.open("a") as handle:
            handle.write("chr1\t25000000\tA\tT\t1/1\tONE:1|TWO:2\trisk|likely_pathogenic\n"
                         "chr1\t25000001\tA\tT\t0/1\tB:2\tpathogenic\nchrX\t1\tA\tT\t1\tC:3\tpathogenic\n"
                         "chr1\t1\tA\tT\t0/1\tD:4\tbenign\n")

        def markers(chrom, mb):
            return [(chrom, p, "AA") for p in range(1, mb * 1_000_000, 40_000)] + [(chrom, mb * 1_000_000, "AA")]

        summary = self.screen(markers(2, 6) + markers(1, 25))
        self.assertEqual(summary["masked_autosome_length_bp"], 75_000_000)
        self.assertEqual(summary["f_roh"], round(31 / 75, 6))
        self.assertEqual(summary["totals"], dict(count_ge_min=2, mb_ge_min=31, count_ge_long=2, mb_ge_long=31))
        regions = summary["flagged_chromosomes"]["chr1"]
        self.assertEqual([(r["start"], r["end"], r["in_roh"]) for r in regions],
                         [(10_000_001, 30_000_000, True), (1, 40_000_000, True), (30_000_001, 35_000_000, False)])
        self.assertEqual(self.segments[0]["imprinted_regions"], "Q|Whole")
        self.assertEqual(self.segments[0]["plp_matches_inside"], "1")
        self.assertEqual(summary["plp_in_roh"], [dict(gene="ONE", chrom="chr1", pos=25_000_000, ref="A",
                         alt="T", gt="1/1", segment="chr1:1-25000000", segment_mb=25)])
        self.assertEqual(summary["plp_not_in_roh"], 1)
        report = (self.root / "roh_upd.md").read_text()
        for phrase in ["Imprinted regions on this chromosome (Eggermann et al. 2023, Table 1)",
                       "DMR-A", "## Limits", *roh_upd.CAVEATS]:
            self.assertIn(phrase, report)
        for first, second in [(19, 0), (25, 25), (25, 30)]:
            rows = markers(1, first) + (markers(2, second) if second else [])
            self.assertFalse(self.screen(rows)["per_chromosome"]["chr1"]["isodisomy_flag"])

    def test_relationship_class(self):
        for fraction, label in [(1/4, "parent-child or full siblings"), (1/16, "first cousins"),
                                (1/60, "second cousins"), (1/128, "second cousins"), (1/200, "no_sign")]:
            self.assertEqual(roh_upd.relationship_class(fraction)["label"], label)

    @patch("urllib.request.urlopen")
    def test_fetch(self, urlopen):
        output = self.root / "ref" / "bands.gz"
        alt_row = b"chr10_GL383545v1_alt\t0\t179254\t\tgneg\n"
        payload = gzip.compress(b"chr1\t0\t10\tp1\tgneg\n" + alt_row)
        digest = hashlib.sha256(payload).hexdigest()
        urlopen.side_effect = lambda *a, **kw: io.BytesIO(payload)
        self.assertEqual(fetch_cytoband.fetch(output, digest), digest)
        self.assertEqual(output.read_bytes(), payload)
        self.assertEqual(roh_upd.read_bands(output), {"chr1": [(1, 10, "p1", "gneg")]})
        self.assertEqual(Path(str(output) + ".sha256").read_text(), f"{digest}  bands.gz\n")
        source = json.loads(Path(str(output) + ".source.json").read_text())
        self.assertEqual((source["url"], source["sha256"], source["size_bytes"]),
                         (fetch_cytoband.URL, digest, len(payload)))
        payload = gzip.compress(b"chr2\t0\t10\tp1\tgneg\n")
        with self.assertRaisesRegex(ValueError, "Expected SHA-256"):
            fetch_cytoband.fetch(output, digest, force=True)
        with self.assertRaisesRegex(ValueError, "Existing output differs"):
            fetch_cytoband.fetch(output)
        self.assertEqual(hashlib.sha256(output.read_bytes()).hexdigest(), digest)
        fetch_cytoband.fetch(output, force=True)
        self.assertEqual(output.read_bytes(), payload)
        for payload in [b"plain text", gzip.compress(b""), gzip.compress(b"chr1\t0\t10\tp1\n")]:
            with self.assertRaises((OSError, ValueError)):
                fetch_cytoband.fetch(output, force=True)
        payload = gzip.compress(alt_row)
        with self.assertRaisesRegex(ValueError, "No primary-chromosome rows"):
            fetch_cytoband.fetch(output, force=True)
        for row in [b"chr22\t0\t10\t\tgneg", b"chrX\t0\t10\t\tgneg", b"chrY\t0\t10\t\tgneg",
                    b"chrUn_test\t0\t10\t\t", b"chrUn_test\t-1\t10\t\tgneg",
                    b"chrUn_test\t10\t10\t\tgneg", b"chrUn_test\t0\t10\tgneg"]:
            with self.subTest(row=row), self.assertRaises(ValueError):
                payload = gzip.compress(b"chr1\t0\t10\tp1\tgneg\n" + row + b"\n")
                fetch_cytoband.fetch(output, force=True)


if __name__ == "__main__":
    unittest.main()
