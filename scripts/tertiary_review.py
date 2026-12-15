#!/usr/bin/env python3
"""Rank exact GRCh38 ClinVar matches and assemble an offline review of the array evidence."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

TIERS = ("P/LP", "conflicting", "uncertain", "risk", "drug_response", "other",
         "included_only", "somatic_only", "benign")
P_LP = {"pathogenic", "likely_pathogenic"}
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM", "chrMT"]
VARIANT_FIELDS = (
    "rank priority_group tier review_stars review_flags genes panel_genes chrom pos ref alt input_id gt alt_dosage "
    "copy_model categories clinvar_variation_id CLNSIG CLNREVSTAT CLNSIGCONF CLNDN MC clinvar_url "
    "gnomad_status gnomad_filter gnomad_af gnomad_nhomalt gnomad_af_xy palindromic roh_intervals "
    "pair_statuses acmg_sf_gene acmg_inheritance acmg_screen_status"
).split()
GENE_FIELDS = (
    "rank priority_group gene tier review_stars panel lead_variant_rank lead_allele lead_review_flags "
    "lead_gene_count matched_alleles plp_alleles conflicting_alleles uncertain_alleles "
    "pair_statuses plp_snv_called plp_snv_total pct_of_all_plp_at_chip"
).split()


def read_table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def key(row):
    return row["chrom"], int(row["pos"]), row["ref"], row["alt"]


def allele(row):
    return "{chrom}:{pos} {ref}>{alt}".format(**row)


def joined(values):
    return "|".join(sorted(set(values) - {"", "."}))


def tier_for(categories):
    if "conflicting" in categories or (categories & P_LP and categories & {"benign", "uncertain"}):
        return "conflicting"
    if categories & P_LP:
        return "P/LP"
    return next((t for t in TIERS if t in categories), "other")


def priority(row):
    stars = row["review_stars"]
    return (TIERS.index(row["tier"]), -int(stars) if stars else 1,
            not (row["genes"] and "|" not in row["genes"]))


def variant_order(row):
    chrom, pos, ref, alt = key(row)
    return (*priority(row), not row["panel_genes"], CHROMS.index(chrom), pos, ref, alt)


def review_flags(row):
    flags = []
    if row["tier"] == "P/LP":
        flags.append("confirm_array_call")
    if "|" in row["genes"]:
        flags.append("multiple_genes")
    if row["palindromic"] == "True":
        flags.append("check_strand")
    if row["copy_model"] == "unknown":
        flags.append("unknown_copy_model")
    if row["gnomad_status"] != "found":
        flags.append("gnomad_" + row["gnomad_status"])
    elif row["gnomad_filter"] != "PASS":
        flags.append("gnomad_filtered")
    elif row["gnomad_af"] in ("", "."):
        flags.append("missing_frequency")
    elif (row["copy_model"] == "diploid" and row["alt_dosage"] == "2"
          and row["gnomad_nhomalt"] == "0" and float(row["gnomad_af"]) < 0.001):
        flags.append("rare_diploid_no_reference_homozygotes")
    return joined(flags)


def rank_variants(matches, sites, panel, intervals, pairs):
    groups = defaultdict(list)
    for record in matches:
        groups[key(record)].append(record)
    qc = {}
    for site in sites:
        if key(site) in qc:
            raise ValueError("Duplicate allele in rare-call QC")
        qc[key(site)] = site
    if groups.keys() != qc.keys():
        raise ValueError("ClinVar and rare-call QC allele sets differ")

    variants = []
    for locus, records in groups.items():
        chrom, pos, ref, alt = locus
        site = qc[locus]
        dosage = records[0]["alt_dosage"]
        if any(r["gt"] != site["gt"] or r["alt_dosage"] != dosage for r in records):
            raise ValueError("Inconsistent genotype for matched allele")
        genes = {g.partition(":")[0] for r in records for g in r["GENEINFO"].split("|")} - {"", "."}
        categories = {c for r in records for c in r["categories"].split("|")}
        tier = tier_for(categories)
        # Never transfer review stars from another assertion to a mixed classification.
        stars = [int(r["review_stars"]) for r in records
                 if tier_for(set(r["categories"].split("|"))) == tier
                 and r["review_stars"] not in ("", ".")]
        row = {k: site[k] for k in ("copy_model", "palindromic", "gnomad_status", "gnomad_filter",
                                    "gnomad_af", "gnomad_nhomalt", "gnomad_af_xy")}
        if chrom in ("chrM", "chrMT"):
            row["copy_model"] = "unknown"
        row.update(chrom=chrom, pos=pos, ref=ref, alt=alt, gt=site["gt"], alt_dosage=dosage,
                   tier=tier, review_stars=str(max(stars)) if stars else "",
                   genes=joined(genes), panel_genes=joined(genes & panel), categories=joined(categories),
                   roh_intervals=joined(f"{start}-{end}" for start, end in intervals.get(chrom, [])
                                        if start <= pos <= end),
                   pair_statuses=joined(pairs.get(locus, [])))
        for field in ("input_id", "clinvar_variation_id", "CLNSIG", "CLNREVSTAT", "CLNSIGCONF",
                      "CLNDN", "MC", "clinvar_url", "acmg_sf_gene", "acmg_inheritance", "acmg_screen_status"):
            row[field] = joined(r[field] for r in records)
        row["review_flags"] = review_flags(row)
        variants.append(row)
    variants.sort(key=variant_order)
    groups_by_priority = {}
    for index, row in enumerate(variants, 1):
        row["rank"] = index
        criteria = (*priority(row), bool(row["panel_genes"]))
        row["priority_group"] = groups_by_priority.setdefault(criteria, len(groups_by_priority) + 1)
    return variants


def rank_genes(variants, coverage, panel, gene_pairs):
    by_gene = defaultdict(list)
    for row in variants:
        for gene in row["genes"].split("|"):
            if gene:
                by_gene[gene].append(row)
    # Each gene competes on its best allele. Extra probes never add points.
    genes = []

    def gene_order(gene):
        return (*priority(by_gene[gene][0]), gene not in panel)

    groups_by_priority = {}
    for gene in sorted(by_gene, key=lambda g: (*gene_order(g), g)):
        rows = by_gene[gene]
        lead = rows[0]
        counts = Counter(r["tier"] for r in rows)
        entry = dict(rank=len(genes) + 1, gene=gene, tier=lead["tier"], review_stars=lead["review_stars"],
                     panel=gene in panel, lead_variant_rank=lead["rank"], lead_allele=allele(lead),
                     lead_review_flags=lead["review_flags"], lead_gene_count=len(lead["genes"].split("|")),
                     matched_alleles=len(rows), plp_alleles=counts["P/LP"],
                     conflicting_alleles=counts["conflicting"], uncertain_alleles=counts["uncertain"],
                     pair_statuses=joined(gene_pairs.get(gene, [])))
        for field in ("plp_snv_called", "plp_snv_total", "pct_of_all_plp_at_chip"):
            entry[field] = coverage.get(gene, {}).get(field, "")
        entry["priority_group"] = groups_by_priority.setdefault(gene_order(gene), len(groups_by_priority) + 1)
        genes.append(entry)
    return genes


def markdown(summary, variants, genes):
    plp = [r for r in variants if r["tier"] == "P/LP"]
    lines = [
        "# Array evidence review", "",
        f"**{len(variants):,} distinct ClinVar alleles · {len(genes):,} annotated genes · "
        f"{len(plp):,} pathogenic or likely pathogenic (P/LP) matches**", "",
        "Ranks set a research review order. They give no estimate of personal risk or phenotype fit. "
        "Panel membership, ACMG screening tags and shared gene annotations cannot confirm a finding. "
        "An untested or unmatched allele cannot be ruled out.", "",
        "## Check call quality first", "",
        "Rare array calls can be false positives. Verify the probe, strand and original call, then "
        "seek independent clinical confirmation before using a finding in care. "
        "[Array validation study](https://pubmed.ncbi.nlm.nih.gov/33589468/)", "",
    ]
    bins = summary["rare_diploid_bins"]
    if bins:
        observed = sum(b["observed_hom"] for b in bins)
        expected = sum(b["expected_hom_given_carried"] for b in bins)
        lines += [f"Across tested diploid sites with gnomAD PASS frequency below 0.1%, "
                  f"**{observed:,} alternate homozygotes** were observed versus **{expected:,.3f} expected** "
                  "among carried alleles. This comparison uses rounded frequency-bin estimates under "
                  "Hardy–Weinberg assumptions. Population differences and call errors can affect it. "
                  "See [rare-call QC](rare_call_qc.md) for the full calibration.", ""]
    else:
        lines += ["No eligible rare diploid frequency bins were available for calibration.", ""]
    flags = summary["plp_flags"]
    lines += [
        f"Among P/LP matches, **{flags.get('rare_diploid_no_reference_homozygotes', 0)}** are "
        "diploid alternate homozygote calls at PASS alleles below 0.1% frequency with zero "
        "homozygotes in the reference table. "
        f"**{flags.get('gnomad_filtered', 0)}** have filtered frequency records and "
        f"**{flags.get('gnomad_absent', 0)}** are absent from the queried reference sites. "
        "These checks flag records for review and cannot validate or invalidate an individual call.", "",
        f"Of {len(plp)} P/LP matches, {summary['plp_diploid_alt_pairs']} are encoded with two alternate copies "
        f"under the diploid model and {summary['plp_hemizygous']} use the hemizygous model. "
        f"{summary['plp_in_roh']} overlap a reported run of homozygosity. "
        "Missing and filtered frequencies never increase priority.", "",
        "## Ranked genes", "",
        "Rows in the same group have equal review priority. Row numbers only locate entries in each table.", "",
        "The table shows up to ten genes with P/LP, conflicting or uncertain annotations. "
        "Coverage counts P/LP single-nucleotide records at called positions over all such records in the gene. "
        "Position overlap does not establish probe sensitivity. A dash means unavailable.", "",
        "| Group | Gene | Lead variant row | Tier | Panel | Called / total |",
        "| ---: | --- | ---: | --- | --- | ---: |",
    ]
    shortlist = [g for g in genes if g["tier"] in TIERS[:3]][:10]
    if not shortlist:
        lines.append("| — | No matching genes | — | — | — | — |")
    for g in shortlist:
        coverage = f"{g['plp_snv_called']} / {g['plp_snv_total']}" if g["plp_snv_total"] != "" else "—"
        lines.append(f"| {g['priority_group']} | {g['gene']} | {g['lead_variant_rank']} | {g['tier']} | "
                     f"{'yes' if g['panel'] else 'no'} | {coverage} |")
    lines += ["", "## P/LP calls for verification", "",
              "Stars describe [ClinVar review status](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/). "
              "Multiple listed genes share an annotation. Disease attribution is unresolved. "
              "GT is the exported genotype encoding. AF is global allele frequency and hom is the "
              "reference homozygote count. ROH denotes a run of homozygosity.", ""]
    if plp:
        lines += ["| Row | Group | Gene annotations | GRCh38 allele | GT | Copy model | Stars | gnomAD | In ROH |",
                  "| ---: | ---: | --- | --- | --- | --- | ---: | --- | --- |"]
        for r in plp:
            freq = r["gnomad_status"]
            if freq == "found":
                freq = r["gnomad_filter"] + " AF " + r["gnomad_af"]
                if r["copy_model"] == "diploid":
                    freq += ", hom " + r["gnomad_nhomalt"]
            lines.append(f"| {r['rank']} | {r['priority_group']} | {r['genes'].replace('|', ', ') or '—'} | {allele(r)} | "
                         f"{r['gt']} | {r['copy_model']} | {r['review_stars'] or '—'} | {freq} | "
                         f"{'yes' if r['roh_intervals'] else '—'} |")
    else:
        lines.append("No P/LP matches in the input.")
    lines += ["", "## Same-gene pairs", "",
              "Pairs are from the single-sample screen. Unknown phase leaves inheritance unresolved. "
              "See [pair details](compound_het_candidates.tsv) and, if run, the separate family analysis.", ""]
    for status, count in sorted(summary["pair_statuses"].items()):
        names = ", ".join(g["gene"] for g in genes if status in g["pair_statuses"].split("|"))
        lines.append(f"- {status.replace('_', ' ')} ({count}) — {names}")
    if not summary["pair_statuses"]:
        lines.append("No pairs in the screen.")
    lines += ["", "## How to read the full tables", "",
              "The [variant table](ranked_variants.tsv) orders exact alleles by the groups below, "
              "then higher review stars, a single gene annotation, supplied panel membership and genomic order. "
              "The [gene table](ranked_genes.tsv) uses the best allele per gene, breaking ties by "
              "that gene's panel membership and symbol. Extra matches add no weight. "
              "Frequency, pair, coverage and ROH data are context only.", ""]
    lines.extend(f"- {t.replace('_', ' ')} ({summary['tiers'][t]:,})" for t in TIERS if t in summary["tiers"])
    return "\n".join(lines) + "\n"


def rare_bin(record):
    # Earlier supplemental runs only stored the formatted interval.
    if "af_upper" in record:
        return record["af_upper"] <= 0.001
    return float(record["af_bin"].split(",")[1].rstrip(")]")) <= 0.001


def run(source, outdir):
    coverage = {r["gene"]: r for r in read_table(source / "assay_coverage.tsv")}
    panel = {g for g, row in coverage.items() if "neurodevelopment" in row["gene_sets"].split(",")}
    intervals = defaultdict(list)
    for r in read_table(source / "roh_segments.tsv"):
        intervals[r["chrom"]].append((int(r["start"]), int(r["end"])))
    pairs, gene_pairs, statuses = defaultdict(set), defaultdict(set), Counter()
    for r in read_table(source / "compound_het_candidates.tsv"):
        statuses[r["status"]] += 1
        gene_pairs[r["gene"]].add(r["status"])
        for n in ("1", "2"):
            locus = (r["chromosome"], int(r["position_" + n]), r["ref_" + n], r["alt_" + n])
            pairs[locus].add(r["gene"] + ":" + r["status"])

    variants = rank_variants(read_table(source / "clinvar_matches.acmg_sf.tsv"),
                             read_table(source / "rare_call_qc_sites.tsv"), panel, intervals, pairs)
    genes = rank_genes(variants, coverage, panel, gene_pairs)
    qc = json.loads((source / "rare_call_qc.json").read_text(encoding="utf-8"))
    plp = [r for r in variants if r["tier"] == "P/LP"]
    summary = dict(
        ranked_variants=len(variants), ranked_genes=len(genes), tiers=Counter(r["tier"] for r in variants),
        panel_genes_matched=sum(g["panel"] for g in genes),
        unassigned_variants=sum(not r["genes"] for r in variants),
        multiple_gene_variants=sum("|" in r["genes"] for r in variants),
        plp_diploid_alt_pairs=sum(r["copy_model"] == "diploid" and r["alt_dosage"] == "2" for r in plp),
        plp_hemizygous=sum(r["copy_model"] == "hemizygous" for r in plp),
        plp_in_roh=sum(bool(r["roh_intervals"]) for r in plp),
        plp_flags=Counter(f for r in plp for f in r["review_flags"].split("|")),
        pair_statuses=statuses,
        rare_diploid_bins=[b for b in qc["calibration"]["diploid"] if rare_bin(b)],
    )
    outdir.mkdir(parents=True, exist_ok=True)
    write_table(outdir / "ranked_variants.tsv", VARIANT_FIELDS, variants)
    write_table(outdir / "ranked_genes.tsv", GENE_FIELDS, genes)
    (outdir / "tertiary_review.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    (outdir / "tertiary_review.md").write_text(markdown(summary, variants, genes), encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("."), help="Supplemental results directory")
    parser.add_argument("--outdir", type=Path, default=Path("."))
    run(**vars(parser.parse_args()))
