#!/usr/bin/env python3
"""Check rare chip calls against gnomAD population frequencies.

Three tests, all local (gnomAD frequencies are pre-fetched by fetch_gnomad_af.py):

1. Frequency calibration. For every gnomAD PASS allele at a tested chip position,
   compare carried and homozygous counts with Hardy-Weinberg expectation from the
   gnomAD joint allele frequency. In a male, non-PAR X/Y alleles are hemizygous,
   so the expected carrier probability is the XY allele frequency and `1/1` is
   the normal encoding of a single copy.
2. Local heterozygosity around each pathogenic/likely pathogenic (P/LP) match.
   A true homozygous rare allele usually lies in a long run of homozygosity.
3. Per-site gnomAD counts (including homozygote counts) for every exact ClinVar match.

Forward-strand genotype letters are assumed, as in the conversion step.
"""

import argparse
import bisect
import csv
import gzip
import json
import statistics
from collections import defaultdict
from pathlib import Path

PAR_X = ((10_001, 2_781_479), (155_701_383, 156_030_895))  # GRCh38
BINS = (0, 1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.5, 1.000001)
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
WINDOW = 2_000_000


def region(chrom, pos, sex):
    if chrom not in ("chrX", "chrY"):
        return "diploid"
    if chrom == "chrX" and any(a <= pos <= b for a, b in PAR_X):
        return "diploid"  # pseudoautosomal: two copies in both sexes
    if sex == "female" and chrom == "chrX":
        return "diploid"
    return "hemizygous" if sex == "male" else "unknown"


def read_calls(path):
    calls = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            _, chrom, pos, gt = line.rstrip("\n").split("\t")
            if len(gt) == 2 and set(gt) <= set("ACGT") and chrom != "MT":
                calls[(f"chr{chrom}", int(pos))] = gt
    return calls


def read_gnomad(path):
    alleles, status = {}, {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        rows = csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t")
        for row in rows:
            key = (row["chrom"], int(row["pos"]))
            status.setdefault(key, row["status"])
            if row["status"] == "found":
                status[key] = "found"
                alleles[key + (row["alt"],)] = row
    return alleles, status


def num(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def bin_label(p):
    for lo, hi in zip(BINS, BINS[1:]):
        if lo <= p < hi:
            return f"[{lo:g}, {min(hi, 1):g}{']' if hi > 1 else ')'}"


def calibration(calls, alleles, sex):
    diploid = defaultdict(lambda: dict(alleles=0, expected_carriers=0.0, observed_carriers=0,
                                       expected_hom_given_carried=0.0, observed_hom=0))
    hemi = defaultdict(lambda: dict(alleles=0, expected_carriers=0.0, observed_carriers=0))
    male_x_het = 0
    for (chrom, pos, alt), row in alleles.items():
        gt = calls.get((chrom, pos))
        if gt is None or row["filter"] != "PASS":
            continue
        kind = region(chrom, pos, sex)
        if kind == "hemizygous":
            if gt[0] != gt[1]:
                male_x_het += 1
                continue
            p = num(row["AF_joint_XY"]) if (num(row["AN_joint_XY"]) or 0) > 0 else num(row["AF_joint"])
            if p is None:
                continue
            b = hemi[bin_label(p)]
            b["alleles"] += 1
            b["expected_carriers"] += p
            b["observed_carriers"] += alt in gt
        elif kind == "diploid":
            p = num(row["AF_joint"])
            if p is None:
                continue
            copies = gt.count(alt)
            b = diploid[bin_label(p)]
            b["alleles"] += 1
            b["expected_carriers"] += 1 - (1 - p) ** 2
            b["observed_carriers"] += copies > 0
            if copies:
                b["expected_hom_given_carried"] += p / (2 - p)
            b["observed_hom"] += copies == 2
    order = {bin_label((lo + hi) / 2): min(hi, 1) for lo, hi in zip(BINS, BINS[1:])}
    tidy = lambda d: [dict(af_bin=k, af_upper=order[k], **{f: round(v, 3) if isinstance(v, float) else v
                                        for f, v in d[k].items()}) for k in order if k in d]
    return {"diploid": tidy(diploid), "hemizygous": tidy(hemi),
            "male_nonpar_heterozygous_calls_skipped": male_x_het}


def het_index(calls):
    by_chrom = defaultdict(list)
    for (chrom, pos), gt in calls.items():
        by_chrom[chrom].append((pos, gt[0] != gt[1]))
    for rows in by_chrom.values():
        rows.sort()
    return by_chrom


def baseline(index):
    fractions = []
    for chrom in (f"chr{n}" for n in range(1, 23)):
        windows = defaultdict(lambda: [0, 0])
        for pos, het in index.get(chrom, []):
            w = windows[pos // (2 * WINDOW)]
            w[0] += het
            w[1] += 1
        fractions += [h / n for h, n in windows.values() if n >= 200]
    fractions.sort()
    if not fractions:
        return {}
    return {"window_bp": 2 * WINDOW, "windows": len(fractions),
            "median_het_fraction": round(statistics.median(fractions), 4),
            "p05_het_fraction": round(fractions[len(fractions) // 20], 4),
            "min_het_fraction": round(fractions[0], 4)}


def local_het(index, chrom, pos):
    rows = index.get(chrom, [])
    positions = [p for p, _ in rows]
    lo, hi = bisect.bisect_left(positions, pos - WINDOW), bisect.bisect_right(positions, pos + WINDOW)
    window = rows[lo:hi]
    i = bisect.bisect_left(positions, pos)
    left = i - 1
    while left >= 0 and not rows[left][1]:
        left -= 1
    right = i + 1 if i < len(rows) and rows[i][0] == pos else i
    while right < len(rows) and not rows[right][1]:
        right += 1
    span = (rows[right][0] - rows[left][0]) if left >= 0 and right < len(rows) else None
    return {"local_het_fraction": round(sum(h for _, h in window) / len(window), 4) if window else None,
            "local_markers": len(window),
            "het_free_span_kb": round(span / 1000, 1) if span is not None else None,
            "het_free_markers": right - left - 1}


def site_rows(matches_path, calls, alleles, status, index, sex):
    rows, seen = [], set()
    with open(matches_path, encoding="utf-8") as handle:
        for m in csv.DictReader(handle, delimiter="\t"):
            key = (m["chrom"], int(m["pos"]), m["alt"])
            if key in seen:
                continue
            seen.add(key)
            g = alleles.get(key, {})
            if g and g["ref"] != m["ref"]:
                raise ValueError("gnomAD REF mismatch for a matched allele")
            kind = region(m["chrom"], int(m["pos"]), sex)
            categories = set(m["categories"].split("|"))
            row = {
                "gene": m["GENEINFO"].split(":")[0], "chrom": m["chrom"], "pos": m["pos"],
                "ref": m["ref"], "alt": m["alt"], "gt": m["gt"], "categories": m["categories"],
                "plp": bool(categories & {"pathogenic", "likely_pathogenic"}),
                "clinvar_variation_id": m["clinvar_variation_id"], "copy_model": kind,
                "palindromic": COMPLEMENT.get(m["ref"]) == m["alt"],
                "gnomad_status": "found" if g else status.get(key[:2], "not_queried").replace(
                    "found", "other_allele_only"),
                "gnomad_filter": g.get("filter", "."), "gnomad_ac": g.get("AC_joint", "."),
                "gnomad_an": g.get("AN_joint", "."), "gnomad_af": g.get("AF_joint", "."),
                "gnomad_nhomalt": g.get("nhomalt_joint", "."), "gnomad_af_xy": g.get("AF_joint_XY", "."),
            }
            if row["plp"]:
                row.update(local_het(index, m["chrom"], int(m["pos"])) if kind == "diploid" else
                           {"local_het_fraction": None, "local_markers": None,
                            "het_free_span_kb": None, "het_free_markers": None})
            rows.append(row)
    return rows


def fmt(value, spec):
    return "." if value is None else format(value, spec)


def write_markdown(path, summary):
    cal, plp = summary["calibration"], summary["plp_sites"]
    lines = [
        "# Rare-call frequency check (automated)",
        "",
        f"gnomAD v4.1 joint frequencies; sex used for X/Y copy number: {summary['sex']}. "
        "Expected values assume Hardy-Weinberg proportions at the gnomAD global allele frequency; "
        "ancestry differences shift them modestly, not by orders of magnitude.",
        "",
        "## Diploid sites (autosomes and X pseudoautosomal regions), gnomAD PASS alleles",
        "",
        "| gnomAD AF | Alleles tested | Expected carriers | Observed carriers | Observed `1/1` | "
        "Expected `1/1` among observed carriers |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    lines += [f"| {b['af_bin']} | {b['alleles']:,} | {b['expected_carriers']:,.1f} | "
              f"{b['observed_carriers']:,} | {b['observed_hom']:,} | {b['expected_hom_given_carried']:,.2f} |"
              for b in cal["diploid"]]
    if cal["hemizygous"]:
        lines += ["", "## Hemizygous sites (male non-PAR X/Y), gnomAD XY frequency", "",
                  "| gnomAD AF (XY) | Alleles tested | Expected carriers | Observed carriers |",
                  "| --- | ---: | ---: | ---: |"]
        lines += [f"| {b['af_bin']} | {b['alleles']:,} | {b['expected_carriers']:,.1f} | "
                  f"{b['observed_carriers']:,} |" for b in cal["hemizygous"]]
    base = summary["heterozygosity_baseline"]
    lines += ["", "## Pathogenic/likely pathogenic matches", "",
              f"Genome-wide autosomal heterozygosity in {base.get('window_bp', 0) // 1_000_000} Mb windows: "
              f"median {base.get('median_het_fraction')}, 5th percentile {base.get('p05_het_fraction')}.",
              "",
              "| Gene | Allele | GT | gnomAD AC / AN | gnomAD homozygotes | Filter | "
              "Local het (±2 Mb) | Het-free span (kb) | A/T or C/G |",
              "| --- | --- | --- | ---: | ---: | --- | ---: | ---: | --- |"]
    for s in plp:
        acan = f"{s['gnomad_ac']} / {s['gnomad_an']}" if s["gnomad_status"] == "found" else s["gnomad_status"]
        lines.append(f"| {s['gene']} | {s['chrom']}:{s['pos']} {s['ref']}>{s['alt']} | {s['gt']} | {acan} | "
                     f"{s['gnomad_nhomalt']} | {s['gnomad_filter']} | {fmt(s['local_het_fraction'], '.3f')} | "
                     f"{fmt(s['het_free_span_kb'], ',.0f')} | {'yes' if s['palindromic'] else 'no'} |")
    lines += ["", "Interpretation limits: this tests whether the call pattern is consistent with population "
              "frequencies; it does not prove any single call wrong or right. Clinical confirmation by an "
              "orthogonal assay remains necessary for any candidate considered relevant to care.", ""]
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def run(genotypes, gnomad, matches, outdir, sex):
    outdir = Path(outdir)
    calls = read_calls(genotypes)
    alleles, status = read_gnomad(gnomad)
    index = het_index(calls)
    sites = site_rows(matches, calls, alleles, status, index, sex)
    summary = {
        "sex": sex,
        "gnomad_positions_queried": len(status),
        "gnomad_positions_with_snv": sum(v == "found" for v in status.values()),
        "gnomad_positions_failed": sum(v == "error" for v in status.values()),
        "calibration": calibration(calls, alleles, sex),
        "heterozygosity_baseline": baseline(index),
        "plp_sites": [s for s in sites if s["plp"]],
    }
    with open(outdir / "rare_call_qc_sites.tsv", "w", encoding="utf-8", newline="") as handle:
        fields = ("gene chrom pos ref alt gt categories plp clinvar_variation_id copy_model palindromic "
                  "gnomad_status gnomad_filter gnomad_ac gnomad_an gnomad_af gnomad_nhomalt gnomad_af_xy").split()
        writer = csv.DictWriter(handle, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(sites)
    (outdir / "rare_call_qc.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_markdown(outdir / "rare_call_qc.md", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genotypes", required=True)
    parser.add_argument("--gnomad", required=True)
    parser.add_argument("--matches", required=True)
    parser.add_argument("--sex", choices=("male", "female", "unknown"), default="unknown")
    parser.add_argument("--outdir", default=".")
    args = parser.parse_args()
    run(args.genotypes, args.gnomad, args.matches, args.outdir, args.sex)


if __name__ == "__main__":
    main()
