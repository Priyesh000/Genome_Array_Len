"""Preview first. Approve one immutable request at a time."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import sys

import providers
import research
import sandbox

ROLES = {
    "research": "Write exactly two short questions a reviewer should ask about the reference release and array coverage. Questions only.",
    "analysis": "Explain in two short sentences why grouped counts cannot establish an exact match rate or assess call accuracy. No calculations.",
    "report": "Write a two-sentence plain-language summary. Mention the range of matched alleles and explain that a database match alone cannot diagnose a condition.",
}
INSTRUCTIONS = """This is a research-only GRCh38 SNP array summary. All counts are ranges.
A value below ten can be zero. A match means a called allele was found in ClinVar.
No speculation about quality, disease, family or identity. No recommendations or invented facts.
"""


def read_json(path):
    with path.open("rb") as handle:
        raw = handle.read(262145)
    if len(raw) > 262144:
        raise ValueError
    return json.loads(raw)


def bucket(n):
    if type(n) is not int or not 0 <= n <= 100_000_000:
        raise ValueError
    if n < 10:
        return "<10"
    low = 10 ** (len(str(n)) - 1)
    return f"{low}-{10 * low - 1}"


def evidence(root, gene_row, variant_row):
    summary = read_json(root / "clinvar_summary.json")
    qc = read_json(root / "conversion_qc.json")
    if summary["assembly"] != "GRCh38" or qc["reference_build"] != "GRCh38":
        raise ValueError
    counts = qc["counts"]
    result = {k: bucket(counts.get(k, 0)) for k in ("no_call_records", "malformed_records")}
    result["input_records"] = bucket(counts["input_records"])
    for key in ("matched_alleles", "carried_snp_alleles"):
        result[key] = bucket(summary[key])
    if gene_row is None and variant_row is None:
        return result
    number = gene_row if gene_row is not None else variant_row
    with (root / "clinvar_matches.tsv").open() as handle:
        row = next(row for i, row in enumerate(csv.DictReader(handle, delimiter="\t"), 1) if i == number)
    if gene_row is not None:
        symbol = row["GENEINFO"].partition(":")[0]
        if "|" in row["GENEINFO"] or not re.fullmatch("[A-Z][A-Z0-9-]{0,23}", symbol):
            raise ValueError
        result["reviewed_gene"] = symbol
    else:
        identifier = row["clinvar_variation_id"]
        if not re.fullmatch("[1-9][0-9]{0,8}", identifier):
            raise ValueError
        result["reviewed_clinvar_variation_id"] = int(identifier)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--role", choices=ROLES, default="analysis")
    parser.add_argument("--provider", choices=["local", *providers.KEYS], default="local")
    parser.add_argument("--model", required=True, help="Local Docker image ID or provider model ID")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--gene-row", type=int)
    group.add_argument("--variant-row", type=int)
    parser.add_argument("--approve", help="Digest from preview")
    parser.add_argument("--allow-external", action="store_true")
    parser.add_argument("--live-research", action="store_true", help="Allow the local model to search approved scientific indexes")
    args = parser.parse_args()
    if args.live_research and (args.provider != "local" or args.allow_external):
        parser.error("Live research requires local inference with no external AI provider")
    payload = evidence(args.results, args.gene_row, args.variant_row)
    prompt = INSTRUCTIONS + json.dumps(payload, sort_keys=True) + "\n" + ROLES[args.role] + " Maximum 60 words."
    local = args.provider == "local"
    target = prompt if local else providers.request(args.provider, args.model, prompt)
    request = dict(provider=args.provider, model=args.model, role=args.role, request=target)
    if local:
        request["gguf_sha256"] = sandbox.model_digest()
    if args.live_research:
        request["research_policy"] = research.policy()
    preview = json.dumps(request, indent=2, sort_keys=True)
    digest = hashlib.sha256(preview.encode()).hexdigest()
    if not args.approve:
        print(preview)
        print("Sensitive preview. To run add --approve", digest,
              "" if local else "--allow-external (sends to a third party)")
        return
    if args.approve != digest or (not local and not args.allow_external):
        parser.error("Preview again and approve the exact request. Remote use requires --allow-external.")
    output = args.results / f"draft-{args.role}-{args.provider}-{digest[:12]}.json"
    def infer(message):
        return sandbox.infer(args.model, message, request["gguf_sha256"])

    extra = {}
    if args.live_research:
        if output.exists():
            parser.error("Draft already exists")
        results = research.lookup(infer, args.role)
        prompt = research.grounded_prompt(prompt, results)
        extra["literature"] = results
        extra["inference_prompt"] = prompt
    with output.open("x") as handle:
        text = infer(prompt) if local else providers.send(args.provider, target)
        if not text.strip() or len(text.encode()) > sandbox.LIMIT:
            raise ValueError
        json.dump(dict(status="Unverified AI draft for human review", digest=digest,
                       **request, **extra, draft=text), handle, indent=2)
    print("Private draft saved as", output.name)


if __name__ == "__main__":
    os.umask(0o077)
    try:
        main()
    except Exception as exc:
        sys.exit(f"Review failed ({type(exc).__name__}). Check results, selected row, model and runtime.")
