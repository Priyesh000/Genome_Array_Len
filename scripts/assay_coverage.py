#!/usr/bin/env python3
"""Count local ClinVar P/LP records at array positions for three gene sets."""

import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path

BASES = {"A", "C", "G", "T"}
METRICS = ["plp_snv_total", "plp_snv_at_chip_positions", "plp_snv_at_chip_pct", "plp_snv_called",
           "plp_non_snv_total", "plp_all_total", "pct_of_all_plp_at_chip"]
LIMITS = [
    "copy-number variants and microdeletions/duplications (for example 16p11.2, 22q11.2, 15q11-q13 duplication), "
    "because the export has no log R ratio or B allele frequency",
    "the FMR1 CGG repeat (Fragile X) and other repeat expansions",
    "most insertions and deletions",
    "structural variants such as inversions and translocations",
    "mosaicism",
    "methylation and imprinting defects",
    "heterodisomic uniparental disomy",
]


def symbols(value):
    return {s.split(":")[0] for s in value.split("|")} - {"", "."}


def read_sets(matches, acmg, evidence):
    plp = set()
    with open(matches, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if {"pathogenic", "likely_pathogenic"}.intersection(row["categories"].split("|")):
                plp.update(symbols(row["GENEINFO"]))
    with open(acmg, encoding="utf-8") as handle:
        sf = {row["gene"] for row in csv.DictReader((s for s in handle if not s.startswith("#")), delimiter="\t")}
    with open(evidence, encoding="utf-8") as handle:
        neuro = set(json.load(handle).keys())
    return {"plp_match": plp, "acmg_sf": sf, "neurodevelopment": neuro}


def read_chip(path):
    chip = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            _, chrom, pos, gt = line.rstrip("\r\n").split("\t")
            key = chrom, int(pos)
            chip[key] = chip.get(key, False) or (len(gt) in (1, 2) and all(c in BASES for c in gt))
    return chip


def metrics(counts):
    snv, on_chip, called, other = (counts[k] for k in ("snv", "on_chip", "called", "other"))
    total = snv + other
    return dict(zip(METRICS, (snv, on_chip, round(100 * on_chip / snv, 1) if snv else "", called, other,
                              total, round(100 * on_chip / total, 1) if total else "")))


def run(clinvar, genotypes, matches, acmg, evidence, outdir, context_file=None):
    sets = read_sets(matches, acmg, evidence)
    membership = {g: [s for s in sets if g in sets[s]] for g in set.union(*sets.values())}
    genes = {g: Counter() for g in sorted(membership)}
    totals = {s: Counter() for s in sets}
    chip = read_chip(genotypes)
    opener = gzip.open if str(clinvar).endswith(".gz") else open
    with opener(clinvar, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, _, raw = line.rstrip("\r\n").split("\t")[:8]
            info = dict(field.split("=", 1) for field in raw.split(";") if "=" in field)
            if info.get("CLNSIG", "").split("|")[0] not in {
                    "Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}:
                continue
            hits = symbols(info.get("GENEINFO", "")) & genes.keys()
            if not hits:
                continue
            if info.get("CLNVC") == "single_nucleotide_variant" and ref in BASES and alt in BASES:
                delta = {"snv": 1}
                # ponytail: coordinate overlap cannot identify the allele targeted by a probe.
                key = chrom, int(pos)
                if key in chip:
                    delta.update(on_chip=1, called=int(chip[key]))
            else:
                delta = {"other": 1}
            for gene in hits:
                genes[gene].update(delta)
            for name in {s for g in hits for s in membership[g]}:
                totals[name].update(delta)

    rows = [dict(gene=g, gene_sets=",".join(membership[g]), **metrics(c)) for g, c in genes.items()]
    summary = {"set_totals": {s: metrics(c) for s, c in totals.items()}, "genes": rows}
    context = Path(context_file).read_text(encoding="utf-8").rstrip("\n") if context_file else "CLINICAL_CONTEXT"
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    with (outdir / "assay_coverage.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, ["gene", "gene_sets"] + METRICS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    (outdir / "assay_coverage.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    lines = ["# What this array did and did not test (automated)", "",
             "A position on the chip does not prove the chip assays the specific ClinVar allele.", "",
             "Counts refer to ClinVar pathogenic or likely pathogenic (P/LP) records. "
             "Both percentages use the number of SNV records at chip positions as the numerator."]
    for name in sets:
        lines += ["", f"## {name}", "", "| Gene | P/LP SNVs | At chip positions | % of SNVs | Called | "
                  "P/LP non-SNVs | All P/LP | % of all P/LP |", "|" + "---|" * 8]
        for row in rows:
            if row["gene"] in sets[name]:
                lines.append("| " + " | ".join(str(row[f]) for f in ["gene"] + METRICS) + " |")
    lines += ["", "## What array genotype data cannot see", ""] + ["- " + item for item in LIMITS]
    lines += ["", "## Clinical testing context", "", context, ""]
    (outdir / "assay_coverage.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("clinvar", "genotypes", "matches", "acmg", "evidence"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--context-file")
    parser.add_argument("--outdir", default=".")
    run(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
