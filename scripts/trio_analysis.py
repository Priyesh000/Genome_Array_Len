#!/usr/bin/env python3
"""Compare a child's GRCh38 SNP-array calls with one or both parents offline."""

import argparse
import csv
import json
import math
from collections import Counter
from functools import lru_cache
from pathlib import Path

AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
PAR_X = ((10_001, 2_781_479), (155_701_383, 156_030_895))  # GRCh38
PARENTS = ("mother", "father")
ORIGIN = {"mother": "maternal", "father": "paternal"}
PLP_FIELDS = "gene chrom pos ref alt child_gt mother_carries father_carries classification note".split()
PHASE_FIELDS = "gene chromosome position_1 alt_1 origin_1 position_2 alt_2 origin_2 phase".split()
CONSISTENT = ("The error rate is in the range expected for genotyping error between a parent and child, "
              "so the files are consistent with belonging together.")
INCONSISTENT = ("The error rate is higher than expected for files from the stated family members. "
                "The files may be mismatched or mislabelled; check the inputs. "
                "This tool does not assess family relationships.")
PRIVACY = "Parental data is as private as the child's; outputs keep parental information to aggregates and to the child's flagged sites."
DE_NOVO = "On genotyping arrays most apparent de novo calls are genotyping errors."


@lru_cache(maxsize=256)
def bases(ref, alt, gt):
    alleles = [ref] if alt == "." else [ref, *alt.split(",")]
    return tuple(alleles[int(i)] for i in gt.split("/"))


def read_vcf(path):
    # ponytail: single-sample, GT-only, unphased converter output.
    calls = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                chrom, pos, _, ref, alt, _, _, _, _, gt = line.split()
                calls[chrom, int(pos)] = bases(ref, alt, gt)
    return calls


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def rate(n, total):
    return n / total if total else None


def autosomal_checks(child, parents, plp, threshold):
    errors, compared = Counter(), Counter()
    novel_sites, hits = 0, []
    trio = len(parents) == 2
    for key, gt in child.items():
        if key[0] not in AUTOSOMES:
            continue
        for name, calls in parents.items():
            if key in calls:
                compared[name] += 1
                errors[name] += all(base not in calls[key] for base in gt)
        if trio and key in parents["mother"] and key in parents["father"]:
            m, f = parents["mother"][key], parents["father"][key]
            compared["overall"] += 1
            errors["overall"] += not (len(gt) == 2 and (
                (gt[0] in m and gt[1] in f) or (gt[1] in m and gt[0] in f)))
            novel = set(gt).difference(m, f)
            if novel:
                novel_sites += 1
                for alt in sorted(novel):
                    if key + (alt,) in plp:
                        hits.append(dict(gene=plp[key + (alt,)], chrom=key[0], pos=key[1], alt=alt))
    overall = "overall" if trio else next(iter(parents))
    stats = {name: dict(sites_compared=compared[name], errors=errors[name],
                        rate=rate(errors[name], compared[name])) for name in (["overall", *parents] if trio else parents)}
    rates = [s["rate"] for s in stats.values()]
    check = "consistent"
    if any(r is not None and r > threshold for r in rates):
        check = "not_consistent"
    elif None in rates:
        check = "insufficient_data"
    return (dict(overall=stats[overall], per_parent={p: stats[p] for p in parents}, relationship_check=check),
            dict(assessed=trio, sites_compared=compared["overall"], count=novel_sites if trio else None,
                 rate=rate(novel_sites, compared["overall"]), plp_matches=hits))


def homozygous(row, child, parents, sex):
    chrom, pos, alt = row["chrom"], int(row["pos"]), row["alt"]
    key = chrom, pos
    carries = {}
    for p in PARENTS:
        if p not in parents or key not in parents[p]:
            carries[p] = "no_file" if p not in parents else "not_called"
        else:
            carries[p] = "yes" if alt in parents[p][key] else "no"
    needed = list(parents)
    single = None
    if sex == "male" and chrom == "chrX" and not any(lo <= pos <= hi for lo, hi in PAR_X):
        single = "mother"
    elif sex == "male" and chrom == "chrY":
        single = "father"
    if single:
        needed = [single]
    lacking = [p for p in needed if carries[p] == "no"]
    classification, note = "undetermined", ""
    if key not in child or set(child[key]) != {alt}:
        note = "Child call absent or inconsistent with the matched ALT."
    elif not single and chrom not in (*AUTOSOMES, "chrX"):
        note = "Outside the assessed inheritance models."
    elif lacking:
        classification = f"not_supported_{single}_lacks_allele" if single else "not_supported"
        note = (", ".join(lacking) + " — parent lacks the allele: possible array artefact, "
                "a deletion on the other homolog, or uniparental disomy")
    elif all(carries[p] == "yes" for p in needed):
        if single:
            classification = "supported_" + ORIGIN[single]
        else:
            classification = "supported_by_both_parents" if len(parents) == 2 else "consistent_with_available_parent"
    else:
        note = "Required parental call unavailable."
    return dict(gene=gene(row), chrom=chrom, pos=pos, ref=row["ref"], alt=alt, child_gt=row["gt"],
                mother_carries=carries["mother"], father_carries=carries["father"],
                classification=classification, note=note)


def gene(row):
    return "|".join(entry.split(":")[0] for entry in row["GENEINFO"].split("|"))


def phase_pair(row, child, parents):
    result = {field: row[field] for field in PHASE_FIELDS if field in row}
    for i in (1, 2):
        key = row["chromosome"], int(row[f"position_{i}"])
        ref, alt = row[f"ref_{i}"], row[f"alt_{i}"]
        if ref == alt or set(child.get(key, ())) != {ref, alt}:
            origin = "child_genotype_mismatch"
        else:
            m, f = (parents.get(p, {}).get(key) for p in PARENTS)
            maternal = (m is None or alt in m) and (f is None or ref in f)
            paternal = (f is None or alt in f) and (m is None or ref in m)
            origin = "undetermined"
            if maternal != paternal:
                origin = "maternal" if maternal else "paternal"
        result[f"origin_{i}"] = origin
    a, b = result["origin_1"], result["origin_2"]
    result["phase"] = ("cis" if a == b else "trans") if {a, b} <= {"maternal", "paternal"} else "undetermined"
    return result


def upd_rows(child, parents, sex, minimum, fold):
    chroms = AUTOSOMES + (("chrX",) if sex == "female" else ())
    rows = {c: {"chromosome": c} for c in chroms}
    heterozygosity = {}
    for p, calls in parents.items():
        stats = {c: dict(informative=0, exclusions=0, first_exclusion=None, last_exclusion=None) for c in chroms}
        het_sites, child_hets = Counter(), Counter()
        for (chrom, pos), gt in calls.items():
            kid = child.get((chrom, pos))
            if chrom not in stats or kid is None:
                continue
            if len(set(gt)) > 1:
                het_sites[chrom] += 1
                child_hets[chrom] += len(set(kid)) > 1
                continue
            if len(gt) != 2:  # A haploid call is not homozygous.
                continue
            s = stats[chrom]
            s["informative"] += 1
            if gt[0] not in kid:
                s["exclusions"] += 1
                s["first_exclusion"] = min(s["first_exclusion"] or pos, pos)
                s["last_exclusion"] = max(s["last_exclusion"] or pos, pos)
        total = sum(s["informative"] for s in stats.values())
        excluded = sum(s["exclusions"] for s in stats.values())
        for c, s in stats.items():
            s["rate"] = rate(s["exclusions"], s["informative"])
            s["background_rate"] = rate(excluded - s["exclusions"], total - s["informative"])
            rows[c].update({f"{p}_{k}": v for k, v in s.items()})
            heterozygosity[c, p] = het_sites[c], child_hets[c]
    for c, row in rows.items():
        for p in parents:
            other = "father" if p == "mother" else "mother"
            n, r, bg = (row[f"{p}_{k}"] for k in ("exclusions", "rate", "background_rate"))
            flag = (n >= minimum and r is not None and bg is not None and r >= fold * bg and
                    (other not in parents or n >= fold * (row[f"{other}_exclusions"] + 1)))
            row[f"{p}_flag"] = flag
            hint = None
            if flag:
                sites, hets = heterozygosity.get((c, other), (0, 0))
                if sites < 20:
                    hint = "insufficient_sites"
                elif hets / sites < 0.1:
                    hint = "isodisomy_like"
                elif hets / sites >= 0.3:
                    hint = "heterodisomy_or_mixed"
                else:
                    hint = "mixed"
            row[f"{p}_subtype_hint"] = hint
    return list(rows.values())


def breakdown(rows, field):
    return dict(Counter(row[field] for row in rows))


def counts_text(counts):
    return ", ".join(f"{k} ({v})" for k, v in sorted(counts.items())) or "No candidates"


def write_report(path, s):
    mendel, novel = s["mendelian"], s["de_novo"]
    duo = s["mode"] != "trio"
    lines = ["# Parent-child genotype comparison (automated)", "", PRIVACY, "",
             f"Mode: {s['mode']}. Research screening only.", "", "## 1. Mendelian consistency", "",
             "| Comparison | Sites compared | Errors | Error rate |", "| --- | ---: | ---: | ---: |"]
    for name, stats in {"overall": mendel["overall"], **mendel["per_parent"]}.items():
        r = stats["rate"]
        display = "unavailable" if r is None else f"{r:.2%}"
        lines.append(f"| {name} | {stats['sites_compared']} | {stats['errors']} | {display} |")
    lines += ["", {"consistent": CONSISTENT, "not_consistent": INCONSISTENT,
                  "insufficient_data": "Insufficient overlapping autosomal calls to assess consistency."}
              [mendel["relationship_check"]]]
    if duo:
        lines.append("Only allele sharing with the available parent could be assessed.")
    lines += ["", "## 2. Child homozygous P/LP calls", "", counts_text(s["plp_homozygous"]) + ".",
              "See `trio_plp_homozygous.tsv` for allele support and possible explanations."]
    if duo:
        lines.append("Support from the missing parent could not be assessed.")
    lines += ["", "## 3. Compound-het phasing", "", counts_text(s["compound_het_phase"]) + ".",
              "See `trio_compound_het_phase.tsv` for the origins compatible with the calls."]
    if duo:
        lines.append("The missing parent's contribution could only be inferred where the available call distinguishes origins.")
    lines += ["", "## 4. Uniparental disomy (UPD) evidence", "",
              "See `trio_upd_by_chromosome.tsv` for exclusions and chromosome-specific backgrounds."]
    flags = 0
    for row in s["upd_by_chromosome"]:
        for p in mendel["per_parent"]:
            if row[f"{p}_flag"]:
                other = "father" if p == "mother" else "mother"
                lines.append(f"- {row['chromosome']}: exclusions from the {p} suggest possible "
                             f"UPD({row['chromosome'][3:]}) from the {other} or a deletion on the {p}'s homolog. "
                             f"Subtype hint: {row[f'{p}_subtype_hint']}.")
                flags += 1
    if not flags:
        lines.append("No chromosome met the flag criteria.")
    if duo:
        lines.append("Exclusion asymmetry between parents and the subtype hint could not be assessed.")
    lines += ["", "## 5. De novo candidates", "", DE_NOVO, ""]
    if duo:
        lines.append("De novo candidates could not be assessed without both parents.")
    else:
        r = novel["rate"]
        display = "unavailable" if r is None else f"{r:.2%}"
        lines.append(f"{novel['count']} candidate sites among {novel['sites_compared']} compared (rate {display}).")
        lines.append(f"P/LP alleles among these candidates: {len(novel['plp_matches'])}.")
        for hit in novel["plp_matches"]:
            lines.append(f"- {hit['gene']} {hit['chrom']}:{hit['pos']} ALT {hit['alt']}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--child-vcf", required=True)
    parser.add_argument("--mother-vcf")
    parser.add_argument("--father-vcf")
    parser.add_argument("--child-sex", choices=("male", "female"), required=True)
    parser.add_argument("--matches", required=True)
    parser.add_argument("--compound-hets", required=True)
    parser.add_argument("--outdir", type=Path, default=Path("."))
    parser.add_argument("--max-error-rate", type=float, default=0.01)
    parser.add_argument("--upd-min-exclusions", type=int, default=10)
    parser.add_argument("--upd-fold", type=float, default=5)
    args = parser.parse_args()
    if not (args.mother_vcf or args.father_vcf):
        parser.error("at least one parent VCF is required")
    if not 0 <= args.max_error_rate <= 1:
        parser.error("--max-error-rate must be between 0 and 1")
    if args.upd_min_exclusions < 0 or not math.isfinite(args.upd_fold) or args.upd_fold < 0:
        parser.error("--upd-min-exclusions and --upd-fold must be nonnegative and finite")
    child = read_vcf(args.child_vcf)
    parents = {p: read_vcf(path) for p, path in zip(PARENTS, (args.mother_vcf, args.father_vcf)) if path}
    plp, hom = {}, []
    for row in read_tsv(args.matches):
        if {"pathogenic", "likely_pathogenic"}.intersection(row["categories"].split("|")):
            plp[row["chrom"], int(row["pos"]), row["alt"]] = gene(row)
            if row["alt_dosage"] == "2" or row["gt"] == "1":
                hom.append(homozygous(row, child, parents, args.child_sex))
    pairs = [phase_pair(row, child, parents) for row in read_tsv(args.compound_hets)
             if row["status"] == "unphased_candidate"]
    mendel, novel = autosomal_checks(child, parents, plp, args.max_error_rate)
    upd = upd_rows(child, parents, args.child_sex, args.upd_min_exclusions, args.upd_fold)
    summary = dict(mode="trio" if len(parents) == 2 else "duo_" + next(iter(parents)),
                   parameters=dict(child_sex=args.child_sex, max_error_rate=args.max_error_rate,
                                   upd_min_exclusions=args.upd_min_exclusions, upd_fold=args.upd_fold),
                   mendelian=mendel, plp_homozygous=breakdown(hom, "classification"),
                   compound_het_phase=breakdown(pairs, "phase"), upd_by_chromosome=upd, de_novo=novel)
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / "trio_plp_homozygous.tsv", PLP_FIELDS, hom)
    write_tsv(out / "trio_compound_het_phase.tsv", PHASE_FIELDS, pairs)
    write_tsv(out / "trio_upd_by_chromosome.tsv", upd[0].keys(), upd)
    (out / "trio_qc.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_report(out / "trio_qc.md", summary)


if __name__ == "__main__":
    main()
