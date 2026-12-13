#!/usr/bin/env python3
"""Screen a GRCh38 array export for compatibility with the expected sex."""

import argparse
import json
from pathlib import Path
import sys

PAR_X = ((10_001, 2_781_479), (155_701_383, 156_030_895))  # GRCh38
PAR_Y = ((10_001, 2_781_479), (56_887_903, 57_217_415))
AUTOSOMES = {str(n) for n in range(1, 23)}
PATTERNS = {("present", "one"): "XY", ("absent", "two_or_more"): "XX",
            ("present", "two_or_more"): "possible_XXY", ("absent", "one"): "possible_45X"}
LIMITS = ("This is a screen of array genotypes only. It does not determine a karyotype. "
          "Sex-chromosome mosaicism, structural X/Y variants and low-level aneuploidy are not excluded. "
          "A 'possible' pattern is a prompt for clinical review, not a finding.")


def count_rows(path):
    counts = dict(autosomal_called=0, autosomal_het=0, x_nonpar_assayed=0, x_nonpar_called=0,
                  x_nonpar_het=0, x_nonpar_haploid_calls=0, x_par_rows_excluded=0,
                  y_nonpar_assayed=0, y_nonpar_called=0)
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            _, chrom, pos, gt = line.rstrip("\n").split("\t")
            # ponytail: count each array row once, without deduplicating probe positions.
            called = len(gt) in (1, 2) and all(base in "ACGT" for base in gt)
            het = called and gt[0] != gt[-1]
            if chrom in AUTOSOMES:
                counts["autosomal_called"] += called
                counts["autosomal_het"] += het
            elif chrom in ("X", "Y"):
                position = int(pos)
                if any(lo <= position <= hi for lo, hi in (PAR_X if chrom == "X" else PAR_Y)):
                    counts["x_par_rows_excluded"] += chrom == "X"
                    continue
                if chrom == "X":
                    counts["x_nonpar_assayed"] += 1
                    counts["x_nonpar_called"] += called
                    counts["x_nonpar_het"] += het
                    counts["x_nonpar_haploid_calls"] += called and len(gt) == 1
                else:
                    counts["y_nonpar_assayed"] += 1
                    counts["y_nonpar_called"] += called
    return counts


def fraction(n, d):
    return n / d if d else None


def run(genotypes, expected_sex, mode, role="sample", prefix="sex_check", outdir=".",
        y_present=0.5, y_absent=0.1, x_low=0.1, x_high=0.3):
    counts = count_rows(genotypes)
    auto = fraction(counts["autosomal_het"], counts["autosomal_called"])
    x = fraction(counts["x_nonpar_het"], counts["x_nonpar_called"])
    # Divide the two fractions before rounding, using their integer counts.
    ratio = fraction(counts["x_nonpar_het"] * counts["autosomal_called"],
                     counts["x_nonpar_called"] * counts["autosomal_het"])
    y = fraction(counts["y_nonpar_called"], counts["y_nonpar_assayed"])
    if y is None:
        y_state = "not_assayed"
    elif y >= y_present:
        y_state = "present"
    elif y <= y_absent:
        y_state = "absent"
    else:
        y_state = "ambiguous"
    if ratio is None:
        x_state = "unknown"
    elif ratio <= x_low:
        x_state = "one"
    elif ratio >= x_high:
        x_state = "two_or_more"
    else:
        x_state = "ambiguous"

    inferred = PATTERNS.get((y_state, x_state), "indeterminate")
    inferred_sex = {"XY": "male", "XX": "female"}.get(inferred)
    status = "pass"
    if expected_sex != "unknown" and expected_sex != inferred_sex:
        status = "mismatch" if mode == "fail" else "mismatch_warned"
    thresholds = dict(y_present=y_present, y_absent=y_absent, x_low=x_low, x_high=x_high)
    metrics = dict(autosomal_het_fraction=auto, x_nonpar_het_fraction=x, x_het_ratio=ratio, y_call_rate=y)
    metrics = {k: round(v, 6) if v is not None else None for k, v in metrics.items()}
    summary = dict(role=role, expected_sex=expected_sex, mode=mode, thresholds=thresholds,
                   counts=counts, **metrics, y_state=y_state, x_state=x_state, inferred=inferred,
                   status=status, downstream_sex=inferred_sex or expected_sex)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / f"{prefix}.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    lines = ["# Genotype sex check (automated)", "",
             f"Role: {role}. Expected sex: {expected_sex}. Gate mode: {mode}.",
             f"Inferred pattern: {inferred} (X: {x_state}, Y: {y_state}). "
             f"Status: {status}. Downstream sex: {summary['downstream_sex']}.", "",
             "| Metric | Value |", "| --- | ---: |"]
    lines += [f"| {k.replace('_', ' ')} | {v if v is not None else 'N/A'} |" for k, v in (counts | metrics).items()]
    lines += ["", "Thresholds: " + ", ".join(f"{k}={v}" for k, v in thresholds.items()), "", LIMITS, ""]
    (outdir / f"{prefix}.md").write_text("\n".join(lines), encoding="utf-8")
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genotypes", required=True)
    parser.add_argument("--expected-sex", choices=("male", "female", "unknown"), required=True)
    parser.add_argument("--mode", choices=("fail", "warn"), required=True)
    parser.add_argument("--role", default="sample")
    parser.add_argument("--prefix", default="sex_check")
    parser.add_argument("--outdir", default=".")
    parser.add_argument("--y-present", type=float, default=0.5)
    parser.add_argument("--y-absent", type=float, default=0.1)
    parser.add_argument("--x-low", type=float, default=0.1)
    parser.add_argument("--x-high", type=float, default=0.3)
    summary = run(**vars(parser.parse_args(argv)))
    if summary["status"] == "mismatch":
        print(f"SEX_CHECK ({summary['role']}): genotype pattern {summary['inferred']} is not compatible "
              f"with expected sex {summary['expected_sex']}; set sex_check = 'warn' to continue", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
