#!/usr/bin/env python3
"""Compare two offline GRCh38 ClinVar match tables by carried allele."""

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

COMPARED = ("CLNSIG", "categories", "review_stars", "CLNREVSTAT", "clinvar_variation_id", "gt")
TYPES = ("reclassified", "review_change", "new_match", "dropped_match", "genotype_changed")
FIELDS = ("change_type chrom pos ref alt gene input_id gt prev_clnsig cur_clnsig prev_categories "
          "cur_categories prev_review_stars cur_review_stars review_direction plp_involved clinvar_url").split()
CHROMS = {f"chr{name}": i for i, name in enumerate([*range(1, 23), "X", "Y", "M", "MT"])}
PLP = {"likely_pathogenic", "pathogenic"}


def read_matches(path):
    groups = {}
    count = 0
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {*COMPARED, "chrom", "pos", "ref", "alt", "GENEINFO", "input_id", "clinvar_url"}
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        for row in reader:
            count += 1
            key = row["chrom"], int(row["pos"]), row["ref"], row["alt"]
            if key not in groups:
                groups[key] = {field: set() for field in COMPARED}
            group = groups[key]
            for field in COMPARED:
                values = row[field].split("|") if field == "categories" else [row[field]]
                group[field].update(values)
            for field, value in (("gene", row["GENEINFO"].split("|")[0].split(":")[0]),
                                 ("input_id", row["input_id"]), ("clinvar_url", row["clinvar_url"])):
                if value and value != ".":
                    group.setdefault(field, value)
    for group in groups.values():
        for field in COMPARED:
            group[field] = "|".join(sorted(group[field]))
    return groups, count


def release(label, summary):
    if label is not None:
        return label
    if summary:
        return json.loads(Path(summary).read_text(encoding="utf-8")).get("clinvar_release") or "unknown"
    return "unknown"


def stars(value):
    # ponytail: compare strongest ratings first, with missing below zero.
    return sorted((int(s) if s else -1 for s in value.split("|")), reverse=True)


def compare(previous, current, summary):
    rows = []
    matrix = defaultdict(Counter)
    metadata = dict.fromkeys(("CLNREVSTAT", "clinvar_variation_id"), 0)
    for key in sorted(previous.keys() | current.keys(),
                      key=lambda k: (CHROMS[k[0]], *k[1:])):
        old, new = previous.get(key, {}), current.get(key, {})
        site = dict(zip(("chrom", "pos", "ref", "alt"), key))
        for field in ("gene", "input_id", "clinvar_url"):
            site[field] = new.get(field) or old.get(field, "")
        row = dict(site, gt=(new or old)["gt"], review_direction="")
        for field in ("CLNSIG", "categories", "review_stars"):
            row["prev_" + field.lower()] = old.get(field, "")
            row["cur_" + field.lower()] = new.get(field, "")
        was_plp = bool(PLP.intersection(row["prev_categories"].split("|")))
        is_plp = bool(PLP.intersection(row["cur_categories"].split("|")))
        row["plp_involved"] = "yes" if was_plp or is_plp else "no"
        if was_plp != is_plp:
            summary["plp_gained" if is_plp else "plp_lost"].append(site)

        changes = []
        if not old or not new:
            changes.append("new_match" if new else "dropped_match")
        else:
            for field in metadata:
                metadata[field] += old[field] != new[field]
            if old["CLNSIG"] != new["CLNSIG"] or old["categories"] != new["categories"]:
                changes.append("reclassified")
                matrix[old["categories"]][new["categories"]] += 1
            if old["review_stars"] != new["review_stars"]:
                changes.append("review_change")
            if old["gt"] != new["gt"]:
                changes.append("genotype_changed")
        for change in changes:
            direction = ""
            if change == "review_change":
                direction = "up" if stars(new["review_stars"]) > stars(old["review_stars"]) else "down"
            rows.append(dict(row, change_type=change, review_direction=direction))

    rows.sort(key=lambda r: (r["plp_involved"] != "yes", r["change_type"]))
    counts = Counter(r["change_type"] for r in rows)
    summary.update(change_counts={t: counts[t] for t in TYPES}, category_transitions=matrix,
                   metadata_change_counts=metadata, warnings=[])
    if counts["genotype_changed"]:
        summary["warnings"].append(f"Genotypes differ at {counts['genotype_changed']} shared allele(s). "
                                   "The two files may come from different genotype inputs.")
    return rows


def allele(row):
    return f"{row['chrom']}:{row['pos']} {row['ref']}>{row['alt']}"


def table_row(*cells):
    return "| " + " | ".join(str(c).replace("|", r"\|") for c in cells) + " |"


def markdown(summary, rows):
    lines = ["# ClinVar release comparison (automated)", "",
             f"Previous: {summary['previous_label']}  Current: {summary['current_label']}", "",
             f"Match rows: {summary['previous_rows']} previous, {summary['current_rows']} current.", ""]
    lines.extend(f"- {t}: {n}" for t, n in summary["change_counts"].items())
    lines += ["", "## P/LP gained or lost", "",
              f"{len(summary['plp_gained'])} gained, {len(summary['plp_lost'])} lost.", "",
              "| Change | Allele | Gene |", "| --- | --- | --- |"]
    for change in ("gained", "lost"):
        lines.extend(table_row(change, allele(r), r["gene"]) for r in summary["plp_" + change])
    reclassified = [r for r in rows if r["change_type"] == "reclassified"]
    lines += ["", "## Reclassifications", ""]
    if len(reclassified) > 200:
        total = len(reclassified)
        reclassified = [r for r in reclassified if r["plp_involved"] == "yes"]
        lines += [f"Showing {len(reclassified)} P/LP-involved alleles of {total} reclassifications.", ""]
    lines += ["| Allele | Gene | Previous CLNSIG | Current CLNSIG | Previous categories | Current categories |",
              "| --- | --- | --- | --- | --- | --- |"]
    lines.extend(table_row(allele(r), r["gene"], r["prev_clnsig"], r["cur_clnsig"],
                           r["prev_categories"], r["cur_categories"]) for r in reclassified)
    directions = Counter(r["review_direction"] for r in rows)
    lines += ["", f"Review changes: {directions['up']} up, {directions['down']} down.", ""]
    for warning in summary["warnings"]:
        lines += [f"**Warning:** {warning}", ""]
    lines += ["Reclassifications reflect changes in ClinVar submissions; they do not change the array "
              "genotype, which still needs clinical confirmation.", ""]
    return "\n".join(lines)


def run(previous, current, outdir, previous_summary=None, current_summary=None,
        previous_label=None, current_label=None):
    old, n_old = read_matches(previous)
    new, n_new = read_matches(current)
    summary = dict(previous_label=release(previous_label, previous_summary),
                   current_label=release(current_label, current_summary),
                   previous_rows=n_old, current_rows=n_new, plp_gained=[], plp_lost=[])
    rows = compare(old, new, summary)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    with (out / "clinvar_delta.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    (out / "clinvar_delta.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    (out / "clinvar_delta.md").write_text(markdown(summary, rows), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for side in ("previous", "current"):
        parser.add_argument("--" + side, required=True)
        parser.add_argument("--" + side + "-summary")
        parser.add_argument("--" + side + "-label")
    parser.add_argument("--outdir", default=".")
    run(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
