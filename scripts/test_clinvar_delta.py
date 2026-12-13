"""Synthetic regression tests for release comparison and staged ClinVar downloads."""

import csv
import gzip
import hashlib
import io
import json
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import clinvar_delta as delta
import fetch_clinvar as fetcher


def match(pos, **fields):
    row = dict(chrom="chr2", pos=pos, ref="A", alt="G", gt="0/1", input_id="rsTest",
               categories="benign", CLNSIG="Benign", review_stars="1", CLNREVSTAT="single",
               clinvar_variation_id="7", GENEINFO="OLD:1", clinvar_url="https://example.invalid/7")
    return dict(row, **fields)


class DeltaTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def write_matches(self, name, rows):
        path = self.root / name
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, match(1), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        return path

    def compare(self, previous, current, *options):
        args = ["clinvar_delta.py", "--previous", str(self.write_matches("prev.tsv", previous)),
                "--current", str(self.write_matches("cur.tsv", current)), "--outdir", str(self.root)]
        with patch.object(sys, "argv", args + list(options)):
            delta.main()
        with (self.root / "clinvar_delta.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        return (rows, json.loads((self.root / "clinvar_delta.json").read_text()),
                (self.root / "clinvar_delta.md").read_text())

    def test_release_changes(self):
        old = [match(3, categories="likely_pathogenic"), match(7), match(7),
               match(7, CLNSIG="Risk_factor", categories="risk", review_stars=""),
               match(1, chrom="chr10", review_stars="3"), match(9)]
        new = [match(7, CLNSIG="Pathogenic", categories="pathogenic|risk", gt="1/1",
                     review_stars="2", GENEINFO="NEW:2|SECOND:3"),
               match(9, clinvar_variation_id="99", CLNREVSTAT="updated"),
               match(1, chrom="chr10"), match(4, categories="pathogenic")]
        a, b = self.root / "a.json", self.root / "b.json"
        a.write_text('{"clinvar_release":"old"}')
        b.write_text('{"clinvar_release":"new"}')
        options = ["--previous-summary", str(a), "--current-summary", str(b)]
        rows, s, md = self.compare(old, new, *options)
        self.assertEqual((s["previous_rows"], s["current_rows"]), (6, 4))
        self.assertEqual((s["previous_label"], s["current_label"]), ("old", "new"))
        self.assertEqual(s["change_counts"], dict(reclassified=1, genotype_changed=1,
                         review_change=2, new_match=1, dropped_match=1))
        self.assertEqual(s["metadata_change_counts"], {"CLNREVSTAT": 1, "clinvar_variation_id": 1})
        self.assertEqual([r["change_type"] for r in rows],
                         ["dropped_match", "genotype_changed", "new_match", "reclassified",
                          "review_change", "review_change"])
        self.assertEqual([r["review_direction"] for r in rows], ["", "", "", "", "up", "down"])
        self.assertEqual([r["pos"] for r in s["plp_gained"]], [4, 7])
        self.assertEqual([r["pos"] for r in s["plp_lost"]], [3])
        self.assertEqual(s["category_transitions"], {"benign|risk": {"pathogenic|risk": 1}})
        self.assertEqual(rows[3]["prev_clnsig"], "Benign|Risk_factor")
        self.assertEqual(rows[3]["prev_review_stars"], "|1")
        self.assertEqual((rows[3]["gene"], rows[3]["gt"], rows[0]["gene"]), ("NEW", "1/1", "OLD"))
        self.assertIn("different genotype inputs", s["warnings"][0])
        self.assertIn(s["warnings"][0], md)
        self.assertIn("benign\\|risk", md)
        _, s, md = self.compare([], [], *options, "--previous-label", "A", "--current-label", "B")
        self.assertIn("Previous: A  Current: B", md)
        self.assertFalse(s["warnings"])

    def test_category_order_natural_order_and_large_table(self):
        same = match(1000, categories="risk|benign")
        old = [match(i) for i in range(1, 201)] + [same]
        new = [match(i, CLNSIG="updated") for i in range(1, 201)] + [dict(same, categories="benign|risk")]
        new.extend(match(300, chrom=c) for c in ("chrM", "chrY", "chrX", "chr10", "chr2"))
        rows, s, md = self.compare(old, new)
        self.assertEqual(s["previous_label"], "unknown")
        self.assertEqual(s["change_counts"]["reclassified"], 200)
        self.assertIn("chr2:199 A>G", md)
        self.assertEqual([r["chrom"] for r in rows[:5]], ["chr2", "chr10", "chrX", "chrY", "chrM"])
        old.append(match(201))
        new.append(match(201, categories="likely_pathogenic"))
        _, _, md = self.compare(old, new)
        self.assertIn("1 P/LP-involved alleles of 201", md)
        self.assertNotIn("chr2:199 A>G", md)
        self.assertIn("chr2:201 A>G", md)


class FetchTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.out = Path(directory.name)
        self.url = "https://example.invalid/test.gz"
        self.vcf = gzip.compress(b"##fileformat=VCFv4.2\n##fileDate=2026-11-15\n#CHROM\n")
        self.name = "clinvar_20261115.vcf.gz"

    def invoke(self, md5=None):
        digest = hashlib.md5(self.vcf).hexdigest()
        checksum = digest.upper() if md5 is None else md5
        payload = {".md5": f"{checksum}  /server/ignored.gz\n".encode(), "": self.vcf, ".tbi": b"index"}
        def response(url):
            return io.BytesIO(payload[url.removeprefix(self.url)])
        with patch("urllib.request.urlopen", side_effect=response) as mock, patch.object(
                sys, "argv", ["fetch_clinvar.py", "--outdir", str(self.out), "--url", self.url]):
            with redirect_stdout(io.StringIO()) as output:
                fetcher.main()
            self.assertEqual([call.args[0] for call in mock.call_args_list],
                             [self.url + suffix for suffix in (".md5", "", ".tbi")])
        return output.getvalue()

    def test_install_and_identical_rerun(self):
        for date_text in ("2026-11-15", "20261115"):
            self.vcf = gzip.compress(f"##fileDate={date_text}\n#CHROM\n".encode())
            output = self.invoke()
            paths = [self.out / (self.name + suffix) for suffix in ("", ".tbi", ".md5")]
            self.assertEqual(output.splitlines(), ["Release 20261115", *map(str, paths)])
            self.assertEqual(paths[0].read_bytes(), self.vcf)
            self.assertEqual(paths[1].read_bytes(), b"index")
            self.assertEqual(paths[2].read_text(), f"{hashlib.md5(self.vcf).hexdigest()}  {self.name}\n")
            before = [p.stat().st_ino for p in paths]
            self.invoke()
            self.assertEqual(before, [p.stat().st_ino for p in paths])
            for p in paths:
                p.unlink()

    def test_mismatch_and_invalid_checksum(self):
        for checksum in ("0" * 32, "bad", ""):
            with self.assertRaises(SystemExit) as exc, redirect_stderr(io.StringIO()):
                self.invoke(checksum)
            self.assertNotEqual(exc.exception.code, 0)
            self.assertEqual(list(self.out.iterdir()), [])

    def test_conflicting_sidecar(self):
        target = self.out / (self.name + ".tbi")
        target.write_bytes(b"existing")
        with self.assertRaises(SystemExit) as exc, redirect_stderr(io.StringIO()):
            self.invoke()
        self.assertNotEqual(exc.exception.code, 0)
        self.assertEqual(list(self.out.iterdir()), [target])
        self.assertEqual(target.read_bytes(), b"existing")


if __name__ == "__main__":
    unittest.main()
