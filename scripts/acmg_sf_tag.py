#!/usr/bin/env python3
"""Tag ClinVar matches with ACMG SF array screening rules."""

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

PAR_X = ((10_001, 2_781_479), (155_701_383, 156_030_895))  # GRCh38
RULES = {"all_plp", "biallelic", "xl_hemi_het_hom", "xl_hemi_hom_or_two_het",
         "specific_variant", "truncating_only", "lmna_cardiac_evidence"}
TRUNCATING = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant"}
TAGS = ["acmg_sf_gene", "acmg_category", "acmg_inheritance", "acmg_reporting_rule", "acmg_screen_status"]
DETAILS = ["gene", "chrom", "pos", "ref", "alt", "gt", "CLNSIG", "review_stars", "rule", "status"]
MEETS = "meets_rule_on_array_genotype"
SINGLE = "single_heterozygous_not_reportable"
LIMIT = ("ACMG SF reporting rules were written for clinical exome and genome sequencing. "
         "Here they are applied to array genotypes as screening tags only. Rare array calls have a high "
         "false-positive rate, so every tagged call needs orthogonal clinical confirmation before any use. "
         "A single heterozygous variant in a gene with a two-variant rule is not a reportable secondary finding.")


def read_list(path):
    genes = {}
    with open(path, encoding="utf-8") as handle:
        line = handle.readline()
        version = line[1:].strip() if line.startswith("#") else ""
        while line.startswith("#"):
            line = handle.readline()
        fields = line.rstrip("\r\n").split("\t")
        for entry in csv.DictReader(handle, fieldnames=fields, delimiter="\t"):
            if entry["reporting_rule"] not in RULES:
                raise ValueError(f"Unknown reporting rule for {entry['gene']}: {entry['reporting_rule']}")
            genes[entry["gene"]] = entry
    return version, genes


def screen(row, entry, positions, sex):
    rule = entry["reporting_rule"]
    hom = row["alt_dosage"] == "2"
    if rule in {"all_plp", "xl_hemi_het_hom"}:
        return MEETS
    if rule == "truncating_only":
        consequences = re.split(r"[,|]", row["MC"])
        return MEETS if TRUNCATING.intersection(consequences) else "variant_type_not_reportable"
    if rule == "lmna_cardiac_evidence":
        return "needs_cardiac_evidence_review"
    if rule == "specific_variant":
        allowed = re.findall(r"\bClinVar VariationID\s+(\d+)\b", entry["rule_note"])
        if row["clinvar_variation_id"] not in allowed:
            return "variant_not_reportable"
        return MEETS if hom else SINGLE
    if rule == "biallelic":
        if hom:
            return "homozygous"
        # ponytail: distinct loci suggest a pair, but the array cannot establish phase.
        return "two_plp_variants_phase_unknown" if len(positions) >= 2 else SINGLE
    if rule == "xl_hemi_hom_or_two_het":
        pos = int(row["pos"])
        if sex == "unknown":
            return "needs_sex"
        if sex == "male" and row["chrom"] == "chrX" and not any(a <= pos <= b for a, b in PAR_X):
            return "hemizygous"
        return MEETS if hom or len(positions) >= 2 else SINGLE
    raise ValueError(f"Unknown reporting rule: {rule}")


def run(matches, acmg, sex, outdir):
    version, genes = read_list(acmg)
    with open(matches, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames
        rows = list(reader)

    positions = defaultdict(set)
    tagged = []
    matched = set()
    for row in rows:
        symbols = dict.fromkeys(s.split(":")[0] for s in row["GENEINFO"].split("|"))
        hits = [s for s in symbols if s in genes]
        matched.update(hits)
        plp = bool({"pathogenic", "likely_pathogenic"}.intersection(row["categories"].split("|")))
        tagged.append((hits, plp))
        if plp:
            for gene in hits:
                positions[gene].add((row["chrom"], int(row["pos"])))

    counts = Counter()
    details = []
    for row, (hits, plp) in zip(rows, tagged):
        if not hits:
            continue
        gene = hits[0]
        rule = genes[gene]["reporting_rule"]
        status = screen(row, genes[gene], positions[gene], sex) if plp else "not_plp"
        row[TAGS[0]] = "|".join(hits)
        for field, source in zip(TAGS[1:4], ("category", "inheritance", "reporting_rule")):
            row[field] = "|".join(genes[s][source] for s in hits)
        row[TAGS[4]] = status
        counts[status] += 1
        if plp:
            details.append(dict(gene=gene, **{f: row[f] for f in DETAILS[1:-2]}, rule=rule, status=status))

    summary = dict(list_version=version, list_gene_count=len(genes), matched_genes=sorted(matched),
                   plp_row_count=len(details), counts_by_status=counts, plp_rows=details)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    tsv, js, md = (outdir / f for f in ("clinvar_matches.acmg_sf.tsv", "acmg_sf_summary.json", "acmg_sf_summary.md"))
    for output in (tsv, js, md):
        if output.exists() and any(output.samefile(path) for path in (matches, acmg)):
            raise ValueError(f"Output aliases an input: {output}")
    with tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields + TAGS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    js.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    lines = ["# ACMG SF v3.3 screening tags (automated)", "", LIMIT, "", "## P/LP tagged rows", "",
             "| " + " | ".join(DETAILS) + " |", "|" + "---|" * len(DETAILS)]
    for row in details:
        lines.append("| " + " | ".join(row[f].replace("|", r"\|") for f in DETAILS) + " |")
    lines += ["", "## Counts by status", "", "| Status | Rows |", "| --- | ---: |"]
    lines.extend(f"| {status} | {count} |" for status, count in sorted(counts.items()))
    md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matches", required=True)
    parser.add_argument("--acmg", required=True)
    parser.add_argument("--sex", choices=("male", "female", "unknown"), required=True)
    parser.add_argument("--outdir", default=".")
    run(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
