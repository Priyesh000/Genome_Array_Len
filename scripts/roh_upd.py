#!/usr/bin/env python3
"""Screen autosomal SNP-array calls for runs of homozygosity and possible isodisomy."""

import argparse
import csv
import gzip
import json
import math
from bisect import bisect_right
from collections import defaultdict
from itertools import accumulate, groupby
from pathlib import Path

AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
MASK = {"acen", "gvar", "stalk"}
MB = 1_000_000
FIELDS = ("chrom start end length_mb n_markers n_het n_missing start_band end_band "
          "imprinted_regions plp_matches_inside").split()
CAVEATS = [
    "The export has no intensity data (log R ratio or B allele frequency), so a run of homozygosity caused by a deletion cannot be told apart from copy-neutral homozygosity or isodisomy.",
    "Heterodisomy (two different homologs from one parent) keeps heterozygosity and is invisible to this screen.",
    "An isodisomy flag is a screening hint, not a finding. Parental genotypes or methylation testing are needed to assess uniparental disomy.",
]


def relationship_class(f_roh):
    if f_roh < 1 / 128:
        return dict(label="no_sign", class_f=None, note="no sign of parental relatedness at this resolution")
    classes = [(1/4, "parent-child or full siblings"),
               (1/8, "second-degree relatives, e.g. half-siblings, uncle-niece or double first cousins"),
               (1/16, "first cousins"), (1/32, "first cousins once removed"), (1/64, "second cousins")]
    fraction, label = min(classes, key=lambda pair: abs(math.log2(f_roh / pair[0])))
    return dict(label=label, class_f=fraction,
                note=f"F_ROH is closest to the value expected for the offspring of {label}")


def read_bands(path):
    bands = defaultdict(list)
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for chrom, start, end, name, stain in csv.reader(handle, delimiter="\t"):
            if chrom in AUTOSOMES:
                bands[chrom].append((int(start) + 1, int(end), name, stain))
    for rows in bands.values():
        rows.sort()
    return bands


def read_regions(path, bands):
    regions = defaultdict(list)
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader((s for s in handle if not s.startswith("#")), delimiter="\t"):
            chrom = "chr" + row["chrom"].removeprefix("chr")
            if chrom not in AUTOSOMES:
                continue
            prefixes = tuple(p.strip() for p in row["band_prefixes"].split(","))
            # ponytail: use the outer band span, even for disjoint prefixes.
            hits = [b for b in bands.get(chrom, ()) if "*" in prefixes or b[2].startswith(prefixes)]
            if not hits:
                raise ValueError(f"No bands for {row['region']} on {chrom}")
            regions[chrom].append(dict(region=row["region"], start=min(b[0] for b in hits),
                                       end=max(b[1] for b in hits), loci_dmrs=row["loci_dmrs"],
                                       upd_types_in_source=row["upd_types_in_source"], in_roh=False))
    return regions


def read_calls(path):
    calls = defaultdict(dict)
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            _, number, pos, gt = line.rstrip("\r\n").split("\t")
            chrom = "chr" + number
            if chrom in AUTOSOMES:
                pos = int(pos)
                gt = "".join(sorted(gt)) if len(gt) == 2 and set(gt) <= set("ACGT") else ""
                previous = calls[chrom].setdefault(pos, gt)
                if gt != previous:
                    calls[chrom][pos] = ""
    return calls


def candidate_runs(block, args):
    n, width = len(block), args.window_snp
    if n < width:
        return
    hits = [0] * (n + 1)
    het = missing = 0
    for i, (_, state) in enumerate(block):
        het += state == "het"
        missing += state == "missing"
        if i >= width:
            old = block[i - width][1]
            het -= old == "het"
            missing -= old == "missing"
        if i + 1 >= width and het <= args.window_het and missing <= args.window_missing:
            hits[i + 1 - width] += 1
            hits[i + 1] -= 1
    run = []
    for i, good in enumerate(accumulate(hits[:-1])):
        windows = min(i, n - width) - max(0, i - width + 1) + 1
        candidate = good / windows >= args.window_threshold
        if run and (not candidate or block[i][0] - run[-1][0] > args.max_gap_kb * 1000):
            yield run
            run = []
        if candidate:
            run.append(block[i])
    if run:
        yield run


def segments(chrom, calls, bands, regions, args):
    ends = [b[1] for b in bands]
    masks = [b for b in bands if b[3] in MASK]
    mask_ends = [b[1] for b in masks]
    def band_at(pos):
        band = bands[bisect_right(ends, pos - 1)]
        return band[2] if band[0] <= pos else "."

    for index, positions in groupby(sorted(calls), key=lambda pos: bisect_right(mask_ends, pos - 1)):
        block = []
        for pos in positions:
            if pos < 1 or pos > ends[-1]:
                raise ValueError(f"Position outside cytoband reference: {chrom}:{pos}")
            if index < len(masks) and pos >= masks[index][0]:
                continue
            gt = calls[pos]
            state = "missing" if not gt else "het" if gt[0] != gt[1] else "hom"
            block.append((pos, state))
        for run in candidate_runs(block, args):
            while run and run[-1][1] == "missing":
                run.pop()
            first = next((i for i, (_, state) in enumerate(run) if state != "missing"), len(run))
            run = run[first:]
            if not run:
                continue
            start, end = run[0][0], run[-1][0]
            bp = end - start + 1
            missing = sum(s == "missing" for _, s in run)
            if (len(run) - missing < args.min_snp or bp < args.min_kb * 1000
                    or bp > args.max_kb_per_snp * 1000 * len(run)):
                continue
            overlaps = []
            for region in regions:
                if start <= region["end"] and end >= region["start"]:
                    overlaps.append(region["region"])
                    region["in_roh"] = True

            yield dict(chrom=chrom, start=start, end=end, bp=bp, length_mb=bp / MB,
                       n_markers=len(run), n_het=sum(s == "het" for _, s in run), n_missing=missing,
                       start_band=band_at(start), end_band=band_at(end),
                       imprinted_regions="|".join(overlaps), plp_matches_inside=0)


def match_sites(path, by_chrom):
    starts = {c: [s["start"] for s in rows] for c, rows in by_chrom.items()}
    inside, outside = [], 0
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            chrom = row["chrom"]
            if chrom not in AUTOSOMES or not {"pathogenic", "likely_pathogenic"}.intersection(row["categories"].split("|")):
                continue
            pos = int(row["pos"])
            i = bisect_right(starts.get(chrom, ()), pos) - 1
            if i < 0 or pos > by_chrom[chrom][i]["end"]:
                outside += 1
                continue
            seg = by_chrom[chrom][i]
            seg["plp_matches_inside"] += 1
            inside.append(dict(gene=row["GENEINFO"].split("|")[0].split(":")[0], chrom=chrom, pos=pos,
                               ref=row["ref"], alt=row["alt"], gt=row["gt"],
                               segment=f"{chrom}:{seg['start']}-{seg['end']}", segment_mb=seg["length_mb"]))
    return inside, outside


def markdown(summary, long_segments):
    p, totals = summary["params"], summary["totals"]
    lines = ["# Runs of homozygosity and isodisomy screen (automated)", "",
             f"At ≥ {p['min_kb']:g} kb, {totals['count_ge_min']} segments total {totals['mb_ge_min']:.3f} Mb. "
             f"At ≥ {p['long_mb']:g} Mb, {totals['count_ge_long']} segments total {totals['mb_ge_long']:.3f} Mb.",
             "", f"F_ROH = {summary['f_roh']:.6f}. {summary['relationship_class']['note']}.",
             "Population endogamy or founder effects also raise ROH, and one sample cannot tell these apart."]

    def table(title, headings, rows):
        lines.extend(["", title, "", "| " + " | ".join(headings) + " |",
                      "| " + " | ".join("---" for _ in headings) + " |"])
        for row in rows:
            lines.append("| " + " | ".join(str(cell).replace("|", "\\|") for cell in row) + " |")

    table("## Chromosomes with long segments",
          ("Chromosome", f"Mb ≥ {p['min_kb']:g} kb", f"Mb ≥ {p['long_mb']:g} Mb", "Longest (Mb)", "Flag"),
          ((c, f"{s['total_mb_ge_min']:.3f}", f"{s['total_mb_ge_long']:.3f}", f"{s['longest_mb']:.3f}",
            "yes" if s["isodisomy_flag"] else "no") for c, s in summary["per_chromosome"].items()
           if s["total_mb_ge_long"]))
    lines.extend(["", "## Flagged chromosomes"])
    if not summary["flagged_chromosomes"]:
        lines.extend(["", "None."])
    for c, regions in summary["flagged_chromosomes"].items():
        lines.extend(["", f"### {c}"])
        table("Imprinted regions on this chromosome (Eggermann et al. 2023, Table 1)",
              ("Region", "GRCh38 span", "Loci / DMRs", "In ROH"),
              ((r["region"], f"{c}:{r['start']}-{r['end']}", r["loci_dmrs"],
                "yes" if r["in_roh"] else "no") for r in regions))
    table(f"## Segments ≥ {p['long_mb']:g} Mb", ("Chromosome", "Start", "End", "Mb", "Markers", "Imprinted regions"),
          ((s["chrom"], s["start"], s["end"], f"{s['length_mb']:.3f}", s["n_markers"], s["imprinted_regions"])
           for s in long_segments))
    table("## Pathogenic/likely pathogenic matches in ROH", ("Gene", "Allele", "GT", "Segment", "Segment (Mb)"),
          ((r["gene"], f"{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']}", r["gt"], r["segment"],
            f"{r['segment_mb']:.3f}") for r in summary["plp_in_roh"]))
    lines.extend(["", f"Autosomal P/LP matches outside ROH: {summary['plp_not_in_roh']}.", "", "## Limits", ""])
    return "\n".join(lines + ["- " + text for text in CAVEATS]) + "\n"


def run(args):
    bands = read_bands(args.cytoband)
    regions = read_regions(args.imprinted, bands)
    calls = read_calls(args.genotypes)
    missing_ref = calls.keys() - bands.keys()
    if missing_ref:
        raise ValueError("Missing cytobands for " + ", ".join(sorted(missing_ref)))
    length = sum(rows[-1][1] - sum(end - start + 1 for start, end, _, stain in rows if stain in MASK)
                 for rows in bands.values())
    if length <= 0:
        raise ValueError("No unmasked autosomal reference length")
    by_chrom = {c: list(segments(c, calls[c], bands[c], regions[c], args)) for c in AUTOSOMES if c in bands}
    sites, outside = match_sites(args.matches, by_chrom)
    all_segments = [s for rows in by_chrom.values() for s in rows]
    long_segments = [s for s in all_segments if s["bp"] >= args.long_mb * MB]
    long_bp = sum(s["bp"] for s in long_segments)
    f_roh = long_bp / length
    per_chrom, flagged = {}, {}
    for c, rows in by_chrom.items():
        bp = sum(s["bp"] for s in rows if s["bp"] >= args.long_mb * MB)
        flag = bp >= args.isodisomy_min_mb * MB and bp > args.isodisomy_fraction * long_bp
        per_chrom[c] = dict(total_mb_ge_min=sum(s["bp"] for s in rows) / MB, total_mb_ge_long=bp / MB,
                            longest_mb=max((s["length_mb"] for s in rows), default=0), isodisomy_flag=flag)
        if flag:
            flagged[c] = regions[c]
    params = {k: v for k, v in vars(args).items() if k not in ("genotypes", "cytoband", "imprinted", "matches", "outdir")}
    summary = dict(params=params, masked_autosome_length_bp=length,
                   totals=dict(count_ge_min=len(all_segments), mb_ge_min=sum(s["bp"] for s in all_segments) / MB,
                               count_ge_long=len(long_segments), mb_ge_long=long_bp / MB),
                   f_roh=round(f_roh, 6), relationship_class=relationship_class(f_roh),
                   per_chromosome=per_chrom, flagged_chromosomes=flagged, plp_in_roh=sites,
                   plp_not_in_roh=outside, caveats=CAVEATS)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    with (out / "roh_segments.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(dict(s, length_mb=f"{s['length_mb']:.3f}") for s in all_segments)
    (out / "roh_upd.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    (out / "roh_upd.md").write_text(markdown(summary, long_segments), encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    for key in ("genotypes", "cytoband", "imprinted", "matches"):
        parser.add_argument("--" + key, required=True)
    parser.add_argument("--outdir", default=".")
    for name, default, help_text in [
        ("window-snp", 50, "Window size (PLINK --homozyg-window-snp)"),
        ("window-het", 1, "Allowed heterozygotes (PLINK --homozyg-window-het)"),
        ("window-missing", 5, "Allowed missing calls (PLINK --homozyg-window-missing)"),
        ("window-threshold", 0.05, "Minimum passing fraction (PLINK --homozyg-window-threshold)"),
        ("min-snp", 100, "Minimum called markers (PLINK --homozyg-snp)"),
        ("min-kb", 1000., "Minimum segment kb (PLINK --homozyg-kb)"),
        ("max-gap-kb", 1000., "Maximum consecutive marker gap in kb (PLINK --homozyg-gap)"),
        ("max-kb-per-snp", 50., "Maximum kb per marker (PLINK --homozyg-density)"),
        ("long-mb", 5., "Minimum Mb for long ROH"),
        ("isodisomy-min-mb", 20., "Minimum long ROH Mb for an isodisomy flag"),
        ("isodisomy-fraction", 0.5, "Chromosome must exceed this fraction of genome-wide long ROH")]:
        parser.add_argument("--" + name, type=type(default), default=default, help=help_text)
    args = parser.parse_args(argv)
    for key, value in vars(args).items():
        if isinstance(value, (int, float)) and (not math.isfinite(value) or value < 0):
            parser.error(f"{key} must be finite and nonnegative")
    if args.window_snp < 1 or args.min_snp < 1 or max(args.window_threshold, args.isodisomy_fraction) > 1:
        parser.error("Marker counts must be positive and fractions must be in [0, 1]")
    run(args)


if __name__ == "__main__":
    main()
