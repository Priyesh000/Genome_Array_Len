"""Offline tests of the PharmCAT setup CLI."""
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import setup_pharmcat as pc


class SetupTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.dest = self.root / "pharmcat-3.4.0"
        self.env = self.root / "pharmcat-env"
        self.fetch = self.mock("urllib.request.urlopen")
        self.run = self.mock("subprocess.run")
        self.run.side_effect = self.command

    def mock(self, name):
        p = patch("setup_pharmcat." + name)
        self.addCleanup(p.stop)
        return p.start()

    def archive(self, extra=(), valid=True):
        data = io.BytesIO()
        with tarfile.open(fileobj=data, mode="w:gz") as tar:
            for name in (*pc.FILES, *extra):
                info = tarfile.TarInfo(name)
                info.size = 1
                tar.addfile(info, io.BytesIO(b"x"))
        payload = data.getvalue()
        if valid:
            p = patch.object(pc, "SHA256", hashlib.sha256(payload).hexdigest())
            self.addCleanup(p.stop)
            p.start()
        self.fetch.return_value = io.BytesIO(payload)

    def test_mismatch(self):
        self.archive(valid=False)
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
            pc.install_release(self.dest, False)
        self.assertEqual(list(self.root.iterdir()), [])

    def test_traversal(self):
        self.archive(("../escape",))
        with self.assertRaises(tarfile.FilterError):
            pc.install_release(self.dest, False)
        self.assertEqual(list(self.root.iterdir()), [])

    def test_versions(self):
        pc.check_tool("bcftools 1.22", "bcftools")
        with self.assertRaisesRegex(ValueError, "1.18"):
            pc.check_tool("bcftools 1.17", "bcftools")

    def command(self, cmd, **kwargs):
        self.assertTrue(kwargs["check"])
        if cmd[0] == "mock-conda":
            self.assertEqual(cmd, ["mock-conda", "create", "-y", "-p", str(self.env),
                                   "--override-channels", "-c", "conda-forge", "-c", "bioconda",
                                   "python=3.12", "bcftools>=1.18", "htslib>=1.18", "samtools>=1.18",
                                   "pandas>=2.3.3", "colorama>=0.4.6", "packaging>=24.1"])
            self.env.mkdir()
            return
        self.assertEqual(cmd[:3], ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"])
        tool, *args = cmd[3:]
        name = Path(tool).name
        output = ""
        if args in (["--version"], ["-version"]):
            output = {"java": 'openjdk version "21.0.1"', "bgzip": "bgzip (htslib) 1.22",
                      "bcftools": "bcftools 1.22", "python3": "Python 3.12.1"}[name]
        elif name == "bgzip":
            self.assertEqual(args, ["-@", "4", "-c", str(self.root / "source.fa")])
            kwargs["stdout"].write(b"synthetic reference")
        elif name == "samtools":
            self.assertEqual(args[0], "faidx")
            Path(args[1] + ".fai").write_text("chr1\t248956422\n" + "".join(
                f"chr{c}\t1\n" for c in (*range(2, 23), "X", "Y")))
            Path(args[1] + ".gzi").write_bytes(bytes(8))
        elif args != ["-c", "import pandas, colorama, packaging"]:
            self.assertEqual(tool, str(self.env / "bin/python3"))
            env = kwargs["env"]
            self.assertEqual(env["PATH"].split(":")[0], str(self.env / "bin"))
            for key in ("bgzip", "bcftools"):
                self.assertEqual(env[key.upper() + "_PATH"], str(self.env / "bin" / key))
            if args[0] == "-c":
                (self.dest / "prepared.fixture").write_bytes(b"prepared")
                self.assertIn("pcat.prep_pharmcat_positions", args[1])
                self.assertEqual(args[2:], list(map(str, (self.dest, self.dest / pc.POSITIONS,
                                                          self.dest / "reference.fna.bgz"))))
            else:
                self.assertEqual(args[0], str(self.dest / "pharmcat_pipeline"))
                self.assertEqual(Path(args[1]).read_text(), pc.VCF)
                out = Path(args[3])
                out.mkdir()
                for kind in ("report", "match", "phenotype"):
                    (out / f"smoke.{kind}.json").write_text("{}")
        return subprocess.CompletedProcess(cmd, 0, stdout=output)

    def test_setup_reuse_and_check(self):
        self.archive()
        source = self.root / "source.fa"
        source.write_text(">chr1\nA\n")
        args = ["--prefix", str(self.root), "--reference-fasta", str(source), "--conda", "mock-conda"]
        keep = self.root / "retained"
        with redirect_stdout(io.StringIO()):
            pc.main(args + ["--keep-smoke", str(keep)])
        self.fetch.assert_called_once_with(pc.URL, timeout=120)
        for name in pc.FILES:
            self.assertTrue((self.dest / name).is_file())
        for name in pc.WRAPPERS:
            self.assertTrue((self.dest / name).stat().st_mode & 0o111)
        self.assertEqual(len(list(keep.glob("*/out/smoke.*.json"))), 3)
        record = json.loads((self.dest / "SETUP.json").read_text())
        expected = dict(version="3.4.0", tarball_url=pc.URL, tarball_sha256=pc.SHA256,
                        java_version='openjdk version "21.0.1"', bcftools_version="bcftools 1.22",
                        python_version="Python 3.12.1", reference_source=str(source), conda_env=str(self.env),
                        reference_sha256=hashlib.sha256(b"synthetic reference").hexdigest(),
                        reference_size=19, network_denied_steps=["prep", "smoke"])
        self.assertEqual({k: record[k] for k in expected}, expected)
        self.assertTrue(record["retrieved_utc"].endswith("+00:00"))
        for flags, n_calls in (([], 5), (["--check"], 6)):
            self.run.reset_mock()
            with redirect_stdout(io.StringIO()):
                pc.main(args + flags)
            self.assertEqual(self.run.call_count, n_calls)
            if flags:
                cmd = self.run.call_args.args[0]
                self.assertIn(str(self.dest / "pharmcat_pipeline"), cmd)
        (self.dest / "prepared.fixture").unlink()
        with redirect_stdout(io.StringIO()):
            pc.main(args)
        self.assertTrue((self.dest / "prepared.fixture").is_file())
        self.assertEqual(self.fetch.call_count, 1)

    def test_smoke_requires_all_outputs(self):
        self.run.side_effect = None
        with self.assertRaisesRegex(ValueError, "Missing smoke test result"):
            pc.smoke(self.root, self.dest, self.env / "bin", {})


if __name__ == "__main__":
    unittest.main()
