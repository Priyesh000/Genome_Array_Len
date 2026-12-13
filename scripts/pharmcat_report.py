#!/usr/bin/env python3
"""Summarize PharmCAT calls, missing evidence and imputed positions by gene."""

import argparse
import csv
import gzip
import json
from pathlib import Path

CYP2D6_NOTE = ("> **CYP2D6 was not called.** CYP2D6 results depend on gene deletions, duplications "
               "and hybrid genes that SNP-array genotypes cannot detect, and PharmCAT advises against "
               "calling CYP2D6 from VCF data. CYP2D6 guides dosing of medicines used in child psychiatry, "
               "for example atomoxetine (CPIC guideline, PMID 30801677) and several SSRIs "
               "(CPIC guideline, PMID 37032427), so it needs a dedicated clinical test.")
LIMITS = ("These calls come from array genotypes. PharmCAT treats positions absent from the input as "
          "missing, not as reference, so genes with missing positions may be miscalled or left uncalled. "
          "Results are for research only and need confirmation by a clinical pharmacogenomic test "
          "before any prescribing decision.")


def vcf_records(path):
    with open(path, "rb") as source:
        opener = gzip.open if source.read(2) == b"\x1f\x8b" else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#") and line.strip():
                yield line.rstrip("\n").split("\t")


def position(chrom, pos):
    return f"chr{chrom.removeprefix('chr')}:{pos}"


def gene_row(gene, call, match, imputed):
    diplotype = call.get("Source Diplotype", "")
    if gene == "CYP2D6" and not call:
        status = "not_called_by_design"
    elif not diplotype or diplotype == "no call":
        status = "no_call"
    elif " OR " in diplotype:
        status = "ambiguous"
    else:
        status = "called"
    variants = match.get("variants", [])
    chrom = match.get("chromosome")
    assessed = {position(v.get("chromosome") or chrom, v["position"]) for v in variants}
    missing = match.get("matchData", {}).get("missingPositions", [])
    # ponytail: cap displayed missing identifiers at 15 while counting every position.
    ids = [v.get("rsid") or position(v.get("chromosome") or chrom, v["position"]) for v in missing[:15]]
    return dict(gene=gene, call_status=status, diplotype=diplotype, phenotype=call.get("Phenotype", ""),
                activity_score=call.get("Activity Score", ""), positions_assessed=len(variants),
                missing_positions=len(missing), missing_rsids=", ".join(ids),
                uncallable_haplotypes=", ".join(match.get("uncallableHaplotypes", [])),
                imputed_positions_used=", ".join(sorted(assessed & imputed)))


def table(rows, fields):
    def cells(values):
        return "| " + " | ".join(str(v).replace("|", r"\|").replace("*", r"\*") for v in values) + " |"
    return [cells(f.replace("_", " ").capitalize() for f in fields), cells("---" for _ in fields),
            *(cells(row[f] for f in fields) for row in rows)]


def markdown(label, genes):
    called = [g for g in genes if g["call_status"] == "called"]
    other = [g for g in genes if g["call_status"] != "called"]
    fields = ["gene", "diplotype", "phenotype", "activity_score"]
    lines = [f"# PharmCAT pharmacogenomic calls ({label}, automated, research use only)", "",
             CYP2D6_NOTE, "", LIMITS, "", "## Called genes", "",
             *table(called, fields + ["missing_positions"]), "", "## Ambiguous and uncalled genes", "",
             *table(other, ["gene", "call_status", *fields[1:], "missing_positions", "missing_rsids",
                            "uncallable_haplotypes"])]
    used = [g for g in genes if g["imputed_positions_used"]]
    if used:
        lines += ["", "## Imputed positions used", "",
                  "These positions were imputed (DR2 >= threshold), not measured.", "",
                  *table(used, ["gene", "imputed_positions_used"])]
    return "\n".join(lines) + "\n"


def run(report_tsv, match_json, missing_vcf, input_vcf, outdir, label="genotyped", warnings=None):
    with open(report_tsv, encoding="utf-8", newline="") as handle:
        version = next(handle).strip()
        calls = {row["Gene"]: row for row in csv.DictReader(handle, delimiter="\t")}
    matches = {m["gene"]: m for m in json.loads(Path(match_json).read_text())["results"]}
    imputed = {position(r[0], r[1]) for r in vcf_records(input_vcf) if "IMPUTED" in r[7].split(";")}
    genes = [gene_row(g, calls.get(g, {}), matches.get(g, {}), imputed)
             for g in sorted(calls.keys() | matches.keys() | {"CYP2D6"})]
    totals = {f"genes_{s}": sum(g["call_status"] == s for g in genes)
              for s in ("called", "ambiguous", "no_call", "not_called_by_design")}
    totals.update(pharmcat_version=version, missing_positions=sum(1 for _ in vcf_records(missing_vcf)),
                  warnings=sum(bool(s.strip()) for s in Path(warnings).read_text().splitlines()) if warnings else 0,
                  imputed_positions_used=len({p for g in genes for p in g["imputed_positions_used"].split(", ") if p}))
    base = Path(outdir) / f"pharmcat_{label}_summary"
    base.parent.mkdir(parents=True, exist_ok=True)
    with base.with_suffix(".tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, genes[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(genes)
    summary = dict(label=label, totals=totals, genes=genes)
    base.with_suffix(".json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    base.with_suffix(".md").write_text(markdown(label, genes), encoding="utf-8")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("report-tsv", "match-json", "missing-vcf", "input-vcf"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--warnings", type=Path)
    parser.add_argument("--label", default="genotyped")
    parser.add_argument("--outdir", type=Path, default=Path("."))
    run(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
