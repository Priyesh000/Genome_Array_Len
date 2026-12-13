import contextlib
import io
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ai"))
import review
import providers
import sandbox


class Privacy(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "conversion_qc.json").write_text(json.dumps(dict(
            reference_build="GRCh38", sample_id="SECRET", counts=dict(input_records=45673))))
        (self.root / "clinvar_summary.json").write_text(json.dumps(dict(
            assembly="GRCh38", matched_alleles=4, carried_snp_alleles=2031, header="SECRET")))
        (self.root / "clinvar_matches.tsv").write_text(
            "GENEINFO\tclinvar_variation_id\tgt\nTEST:123\t456\tSECRET\nBAD INSTRUCTIONS\t0;cat\tSECRET\n")

    def cli(self, *args):
        with patch.object(sys, "argv", ["review", str(self.root), "--model", "demo", *args]), \
                contextlib.redirect_stdout(io.StringIO()) as output, contextlib.redirect_stderr(io.StringIO()):
            review.main()
            return output.getvalue()

    @patch.object(sandbox, "model_digest", return_value="a" * 64)
    def test_projection(self, _digest):
        preview = self.cli().split("Sensitive preview")[0]
        for forbidden in ("SECRET", "TEST", "456", "2031", str(self.root)):
            self.assertNotIn(forbidden, preview)
        self.assertIn("<10", preview)
        self.assertIn("TEST", self.cli("--gene-row", "1"))
        self.assertNotIn("456", self.cli("--gene-row", "1").split("Sensitive preview")[0])
        self.assertIn("456", self.cli("--variant-row", "1"))
        for option in ("--gene-row", "--variant-row"):
            with self.assertRaises(ValueError):
                self.cli(option, "2")
        for invalid in (-1, True, 1.1, "SECRET"):
            with self.assertRaises(ValueError):
                review.bucket(invalid)

    @patch.object(providers, "send", return_value="draft")
    def test_approval(self, send):
        args = ["--provider", "gemini"]
        digest = re.search(r"--approve (\w+)", self.cli(*args))[1]
        for extra in ([], ["--allow-external", "--variant-row", "1"],
                      ["--allow-external", "--role", "research"], ["--allow-external", "--model", "other"]):
            with self.assertRaises(SystemExit):
                self.cli(*args, "--approve", digest, *extra)
        send.assert_not_called()
        self.cli(*args, "--approve", digest, "--allow-external")
        send.assert_called_once()
        with self.assertRaises(FileExistsError):
            self.cli(*args, "--approve", digest, "--allow-external")
        send.assert_called_once()

    @patch.object(providers.http.client, "HTTPSConnection")
    def test_adapters(self, https):
        response = https.return_value.getresponse.return_value
        response.status = 200
        for name, data in [
            ("gemini", {"candidates": [{"content": {"parts": [{"text": "ok"}]}}]}),
            ("openai", {"output": [{"type": "message", "content": [{"type": "output_text", "text": "ok"}]}]}),
            ("anthropic", {"content": [{"type": "text", "text": "ok"}]})]:
            response.read.return_value = json.dumps(data).encode()
            with patch.dict(os.environ, {providers.KEYS[name]: "canary"}):
                target = providers.request(name, "demo", "test")
                self.assertEqual(providers.send(name, target), "ok")
                self.assertNotIn("canary", str(target))
        with self.assertRaises(ValueError):
            providers.request("gemini", "../other", "test")

    def test_worker(self):
        args = sandbox.command(["docker"], "probe", "image")
        for value in ("--network=none", "--read-only", "--cap-drop=ALL", "--security-opt=no-new-privileges",
                      "--user=65534:65534", "--pull=never", "--log-driver=none"):
            self.assertIn(value, args)
        self.assertFalse(any(a.startswith(("--mount", "-v", "--volume")) for a in args))
        with self.assertRaises(ValueError):
            sandbox.infer("latest", "test")
