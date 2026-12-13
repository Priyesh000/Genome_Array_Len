"""Offline synthetic tests for preparing and using a regional imputation panel."""
from contextlib import redirect_stdout
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, patch
import zipfile

import fetch_imputation_panel as fetch
import impute_regions as impute

HEADER = ("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsynthetic\n")


def record(pos, alt="G", gt="0/1", info=".", chrom="chr1", fmt="GT"):
    return f"{chrom}\t{pos}\trs{pos}\tA\t{alt}\t.\tPASS\t{info}\t{fmt}\t{gt}\n"


class ImputationTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()

    def test_pharmcat_gene_name(self):
        bed = self.root / "regions.bed"
        bed.write_text("chr1\t97078587\t97883768\tPX=DPYD\n")
        self.assertEqual(fetch.regions_from_bed(bed, 0), [
            dict(chrom="chr1", start=97078587, end=97883768, genes=["DPYD"])])

    def test_public_fetch(self):
        bed = self.root / "regions.bed"
        bed.write_text("chr1\t2100\t2200\tB\nchr1\t99\t101\tA\nchr1\t4200\t4300\tC\n"
                       "chrX\t5\t9\tX\nchrY\t7\t9\tY\nchrM\t3\t9\tM\n")
        regions = fetch.regions_from_bed(bed, 1)
        self.assertEqual(regions, [dict(chrom="chr1", start=0, end=3200, genes=["A", "B"]),
                                   dict(chrom="chr1", start=3200, end=5300, genes=["C"])])
        archive = io.BytesIO()
        map_name = "plink.chr1.GRCh38.map"
        with zipfile.ZipFile(archive, "w") as z:
            z.writestr("chr_in_chrom_field/plink.chrchr1.GRCh38.map", "chr1 . 0 1\n")
            z.writestr(f"no_chr_in_chrom_field/{map_name}", "1 . 0 1\n")
            z.writestr("no_chr_in_chrom_field/plink.chr2.GRCh38.map", "2 . 0 1\n")
        source = MagicMock()
        source.fetch.return_value = [SimpleNamespace(ref=r, alts=a) for r, a in
                                     [("A", ("G",)), ("A", ("G", "C")), ("A", ("AT",)),
                                      ("AC", ("G",)), ("N", ("A",)), ("A", None)]]
        dest = MagicMock()

        def variant_file(path, mode=None, header=None):
            if mode is None:
                self.assertEqual(path, fetch.PANEL.format(chrom="chr1"))
                obj = source
            else:
                self.assertEqual(mode, "wz")
                self.assertIs(header, source.header)
                Path(path).write_bytes(b"synthetic slice")
                obj = dest
            obj.__enter__.return_value = obj
            return obj

        def index(path, preset, force):
            self.assertEqual((preset, force), ("vcf", True))
            Path(path + ".tbi").write_bytes(b"synthetic index")

        out = self.root / "panel"
        pysam = SimpleNamespace(__version__="synthetic", VariantFile=variant_file, tabix_index=index)
        downloads = {fetch.JAR_URL: b"synthetic jar", fetch.MAP_URL: archive.getvalue()}
        with patch.dict(sys.modules, pysam=pysam), patch("urllib.request.urlopen",
                side_effect=lambda url: io.BytesIO(downloads[url])) as urlopen, redirect_stdout(io.StringIO()):
            fetch.run(bed, 1, out)
            with self.assertRaises(FileExistsError):
                fetch.run(bed, 1, out)
            self.assertEqual(urlopen.call_count, 2)
            self.assertEqual(dest.write.call_count, 2)
            self.assertEqual([c.args for c in source.fetch.call_args_list],
                             [("chr1", 0, 3200), ("chr1", 3200, 5300)])
            (out / fetch.JAR).write_bytes(b"old")
            fetch.run(bed, 1, out, force=True)
        data = json.loads((out / "panel_manifest.json").read_text())
        self.assertEqual([r["records"] for r in data["regions"]], [1, 1])
        self.assertEqual(data["sha256"], {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                                          for p in out.iterdir() if p.suffix != ".json"})
        self.assertFalse((out / "plink.chr2.GRCh38.map").exists())
        self.assertEqual((out / map_name).read_text(), "1 . 0 1\n")
        self.assertEqual((out / fetch.JAR).read_bytes(), downloads[fetch.JAR_URL])

    def test_missing_map_lists_archive_members(self):
        bed = self.root / "regions.bed"
        bed.write_text("chr10\t0\t1\tA\n")
        archive = io.BytesIO()
        members = ["chr_in_chrom_field/plink.chrchr10.GRCh38.map",
                   "no_chr_in_chrom_field/plink.chr1.GRCh38.map"]
        with zipfile.ZipFile(archive, "w") as z:
            for member in members:
                z.writestr(member, "")
        with patch.dict(sys.modules, pysam=MagicMock()), patch("urllib.request.urlopen",
                side_effect=[io.BytesIO(b"jar"), io.BytesIO(archive.getvalue())]):
            with self.assertRaises(ValueError) as error:
                fetch.run(bed, 0, self.root / "panel")
        self.assertIn("no_chr_in_chrom_field/plink.chr10.GRCh38.map", str(error.exception))
        for member in members:
            self.assertIn(member, str(error.exception))

    def test_local_imputation(self):
        r = dict(chrom="chr1", start=9, end=50, genes=["A"])
        (self.root / "panel_manifest.json").write_text(json.dumps(dict(
            regions=[r], beagle_version="5.5", panel="synthetic")))
        (self.root / "plink.chr1.GRCh38.map").write_text("1 . 0 10\n1 . 1 50\n")
        with gzip.open(self.root / "panel.chr1_9_50.vcf.gz", "wt") as handle:
            handle.write(HEADER + "".join(record(pos, info=f"AF={af}") for pos, af in
                         [(10, .1), (15, .2), (20, .001), (30, .01), (40, .05), (41, .001),
                          (42, .2), (43, .999), (50, .005)]))
            handle.write(record(44, gt="./."))
        original = [record(1, chrom="chrX"), record(9), record(10, ".", "0/0"), record(15),
                    record(20, "T"), record(23)]
        target = self.root / "input.vcf"
        target.write_text(HEADER + "".join(original))
        output = self.root / "out"
        results = [record(pos, gt=sample, info=info, fmt="GT:DS:GP") for pos, sample, info in [
            (10, "0|0:0:1,0,0", "."),
            (15, "0|1:1:0,1,0", "."),
            (20, "1|1:1.95:0,0.05,0.95", "IMP;DR2=0.00"),
            (30, "0|0:0.01:0.99,0.01,0", "IMP;DR2=0.00"),
            (40, "1|0:1.01:0.01,0.97,0.02", "IMP;DR2=1.00"),
            (41, "0|0:0.001:0.999,0.001,0", "IMP;DR2=0.00;AF=0.2"),
            (42, "0|0:0.001:0.999,0.001,0", "IMP;DR2=0.00;AF=0.001"),
            (43, "1|1:1.999:0,0.001,0.999", "IMP;DR2=0.00"),
            (44, "0|0:0.001:0.999,0.001,0", "IMP;DR2=0.00;AF=0.2"),
            (50, "1|0:1:0.1,0.80,0.1", "IMP;DR2=1.00"),
        ]]
        beagle_header = HEADER.replace("#CHROM",
            '##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">\n'
            '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype probabilities">\n#CHROM')

        def beagle(cmd, cwd, check):
            self.assertTrue(check)
            self.assertTrue(cwd.is_relative_to(output))
            self.assertIn("chrom=chr1:10-50", cmd)
            args = dict(s.split("=", 1) for s in cmd if "=" in s)
            self.assertEqual(args["gp"], "true")
            self.assertEqual(Path(args["map"]).read_text().split()[0], "chr1")
            self.assertEqual(Path(args["gt"]).read_text(), HEADER + record(10, gt="0/0") + record(15))
            with gzip.open(args["out"] + ".vcf.gz", "wt") as handle:
                handle.write(beagle_header + "".join(reversed(results)))

        with patch("subprocess.run", side_effect=beagle) as java:
            impute.run(target, self.root, self.root / "fake.jar", output)
        java.assert_called_once()
        merged = (output / "pharmcat_input.vcf").read_text().splitlines(keepends=True)
        self.assertEqual([l for l in merged if not l.startswith("#")],
                         original[1:] + [record(30, gt="0/0", info="IMPUTED;GP=0.990;DR2=0.00"),
                                         record(40, gt="0/1", info="IMPUTED;GP=0.970;DR2=1.00"),
                                         record(42, gt="0/0", info="IMPUTED;GP=0.999;DR2=0.00"), original[0]])
        self.assertIn("##INFO=<ID=GP,Number=1,Type=Float", "".join(merged))
        self.assertIn("##INFO=<ID=IMPUTED,", "".join(merged))
        union = (output / "imputed.vcf").read_text()
        self.assertIn(impute.NOTE, union)
        self.assertEqual(union.split(HEADER.splitlines()[-1] + "\n")[1], "".join(results))
        summary = json.loads((output / "imputation_summary.json").read_text())
        self.assertEqual(summary["min_gp"], .95)
        self.assertEqual(summary["min_af"], .01)
        counts, = summary["regions"]
        self.assertEqual([counts[k] for k in ("target_records", "conformed", "dropped", "target_only",
                                              "imputed", "imputed_passing_gp", "imputed_excluded_rare")],
                         [4, 2, 1, 1, 8, 7, 2])
        self.assertEqual(list(counts["dr2_bins"].values()), [6, 0, 2, 0])
        self.assertEqual([b["count"] for b in counts["panel_af_bins"].values()], [3, 1, 3, 1])
        rare = counts["panel_af_bins"]["<0.01"]
        self.assertAlmostEqual(rare["mean_dr2"], 1 / 3)
        self.assertAlmostEqual(rare["mean_max_gp"], (.95 + .999 + .8) / 3)
        self.assertEqual(rare["gp_bins"], {"<0.9": 1, "0.9-<0.95": 0, ">=0.95": 2, "unknown": 0})
        self.assertEqual(counts["gp_bins"], {"<0.9": 1, "0.9-<0.95": 0, ">=0.95": 7, "unknown": 0})
        report = (output / "imputation_summary.md").read_text()
        self.assertIn(impute.WARNING, report)
        self.assertIn("Imputed calls at variants with panel minor allele frequency below 0.01 "
                      "are not passed to PharmCAT: they impute poorly and their absence must stay visible as missing.",
                      report)


if __name__ == "__main__":
    unittest.main()
