"""Filter by an operator-provided panel and sort by ClinVar review stars."""
import argparse
import csv
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("matches", "evidence", "outdir"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    panel = json.loads(args.evidence.read_text())
    if not isinstance(panel, dict):
        parser.error("Expected a JSON object keyed by gene symbol")
    rows = []
    scanned = 0
    with args.matches.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = ["gene", *reader.fieldnames]
        for row in reader:
            scanned += 1
            genes = {part.partition(":")[0] for part in row["GENEINFO"].split("|")}
            for gene in sorted(genes.intersection(panel)):
                rows.append(dict(row, gene=gene))
    rows.sort(key=lambda r: (-int(r["review_stars"] or 0), r["gene"], r["chrom"], int(r["pos"])))
    args.outdir.mkdir(exist_ok=True, parents=True)
    with (args.outdir / "neurodevelopment_ranked_variants.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(matched_rows_scanned=scanned, ranked_rows=len(rows), genes_considered=sorted(panel),
                   ordering="ClinVar review stars, not personal risk or causality")
    (args.outdir / "neurodevelopment_ranking_summary.json").write_text(json.dumps(summary) + "\n")


if __name__ == "__main__":
    main()
