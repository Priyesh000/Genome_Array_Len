#!/usr/bin/env python3
"""Impute autosomal PharmCAT regions locally from a prepared GRCh38 panel."""
import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path
import subprocess
import tempfile

CONTIGS = [f"chr{n}" for n in range(1, 23)] + ["chrX", "chrY", "chrM"]
DR_BINS = ("<0.3", "0.3-<0.8", ">=0.8", "unknown")
GP_BINS = ("<0.9", "0.9-<0.95", ">=0.95", "unknown")
DR_LABEL = "DR2 (not informative with a single target sample)"
AF_BINS = ("<0.01", "0.01-<0.05", ">=0.05", "unknown")
NOTE = ("Imputed calls (INFO IMP) are statistical estimates; DR2 is the estimated squared "
        "correlation with the true genotype")
WARNING = ("Imputed genotypes are statistical estimates from a reference panel, not measurements. "
           "Rare variants (allele frequency below 1%) impute poorly and must not be used clinically. "
           "Imputed calls passed to PharmCAT are labelled IMPUTED and need confirmation by a clinical test.")


def info_fields(field):
    return {key: value for key, _, value in (item.partition("=") for item in field.split(";"))}


def probability(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if 0 <= value <= 1 else None


def bin_label(value, low, high, labels):
    if value is None:
        return "unknown"
    if value < low:
        return labels[0]
    if value < high:
        return labels[1]
    return labels[2]


def panel_sites(path):
    sites = defaultdict(dict)
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, _, info, fmt, samples = line.rstrip("\n").split("\t", 9)
            fields = info_fields(info)
            af = probability(fields.get("AF"))
            if af is None and fields.get("AN", ".").isdigit() and int(fields["AN"]) > 0:
                ac = fields.get("AC", ".")
                if ac.isdigit():
                    af = probability(int(ac) / int(fields["AN"]))
            if af is None:
                index = fmt.split(":").index("GT")
                counts = [0, 0]
                for sample in samples.split("\t"):
                    gt = sample.split(":")[index]
                    for allele in gt.replace("|", "/").split("/"):
                        if allele in ("0", "1"):
                            counts[int(allele)] += 1
                if sum(counts):
                    af = counts[1] / sum(counts)
            sites[(chrom, int(pos))][(ref, alt)] = af
    return sites


def location(line):
    chrom, pos, _ = line.split("\t", 2)
    return CONTIGS.index(chrom), int(pos)


def read_vcf(handle):
    headers, rows = [], []
    for line in handle:
        if line.startswith("#"):
            headers.append(line.rstrip("\n"))
        else:
            rows.append(line.rstrip("\n"))
    if not headers or not headers[-1].startswith("#CHROM\t") or len(headers[-1].split("\t")) != 10:
        raise ValueError("Expected a single-sample VCF")
    return headers, rows


def write_vcf(path, headers, rows):
    with path.open("w") as handle:
        for line in headers:
            handle.write(line + "\n")
        for line in sorted(rows, key=location):
            handle.write(line + "\n")


def conform(rows, sites, counts):
    conformed = []
    for line in rows:
        row = line.split("\t")
        alleles = sites.get((row[0], int(row[1])))
        if not alleles:
            counts["target_only"] += 1
            continue
        # ponytail: forward strand only. Drop allele mismatches without flipping.
        for ref, alt in alleles:
            if ref == row[3] and row[4] in (".", alt):
                row[4] = alt
                conformed.append("\t".join(row))
                break
        else:
            counts["dropped"] += 1
    counts["conformed"] = len(conformed)
    return conformed


def posterior_call(fmt, sample):
    fields = dict(zip(fmt.split(":"), sample.split(":")))
    probs = [probability(p) for p in fields.get("GP", "").split(",")]
    if len(probs) != 3 or None in probs:
        return None, None
    gp = max(probs)
    return gp, ("0/0", "0/1", "1/1")[probs.index(gp)]


def summarize_calls(rows, sites, target_positions, min_gp, min_af, counts, additions):
    dr_bins = dict.fromkeys(DR_BINS, 0)
    gp_bins = dict.fromkeys(GP_BINS, 0)
    af_bins = {label: dict(count=0, scored=0, mean_dr2=None, mean_max_gp=None,
                           gp_bins=dict.fromkeys(GP_BINS, 0)) for label in AF_BINS}
    gp_sums = dict.fromkeys(AF_BINS, 0.0)
    sums = dict.fromkeys(AF_BINS, 0.0)
    for line in rows:
        row = line.split("\t")
        info = info_fields(row[7])
        if "IMP" not in info:
            continue
        counts["imputed"] += 1
        dr = probability(info.get("DR2"))
        key = row[0], int(row[1])
        af = sites.get(key, {}).get((row[3], row[4]))
        dr_bins[bin_label(dr, .3, .8, DR_BINS)] += 1
        label = bin_label(af, .01, .05, AF_BINS)
        bucket = af_bins[label]
        bucket["count"] += 1
        if dr is not None:
            bucket["scored"] += 1
            sums[label] += dr
        gp, gt = posterior_call(row[8], row[9])
        gp_label = bin_label(gp, .9, .95, GP_BINS)
        gp_bins[gp_label] += 1
        bucket["gp_bins"][gp_label] += 1
        if gp is None:
            continue
        gp_sums[label] += gp
        if gp < min_gp:
            continue
        counts["imputed_passing_gp"] += 1
        if key in target_positions or af is None:
            continue
        # MAF >= min_af requires both alleles to meet the threshold.
        if not min_af <= af <= 1 - min_af:
            counts["imputed_excluded_rare"] += 1
            continue
        dr_text = info["DR2"] if dr is not None else "."
        row[7:] = [f"IMPUTED;GP={gp:.3f};DR2={dr_text}", "GT", gt]
        additions.append("\t".join(row))
    for label, bucket in af_bins.items():
        if bucket["scored"]:
            bucket["mean_dr2"] = sums[label] / bucket["scored"]
        scored = bucket["count"] - bucket["gp_bins"]["unknown"]
        if scored:
            bucket["mean_max_gp"] = gp_sums[label] / scored
    scored = counts["imputed"] - gp_bins["unknown"]
    counts.update(dr2_bins=dr_bins, gp_bins=gp_bins, panel_af_bins=af_bins,
                  mean_max_gp=sum(gp_sums.values()) / scored if scored else None)


def write_report(path, summary):
    lines = ["# Regional imputation", "", WARNING, "",
             "With one sample, Beagle's DR2 reflects only that sample's dosage (0 for homozygous, "
             "1 for heterozygous calls), so calls are filtered on the genotype posterior probability instead.", "",
             f"Imputed calls at variants with panel minor allele frequency below {summary['min_af']} "
             "are not passed to PharmCAT: they impute poorly and their absence must stay visible as missing.", "",
             f"Max GP threshold for PharmCAT additions: {summary['min_gp']}", ""]
    for r in summary["regions"]:
        lines += [f"## {r['region']} ({', '.join(r['genes'])})", "",
                  "| Target | Conformed | Allele mismatch | Target only | Imputed | Passing GP | Excluded for low panel MAF |",
                  "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
                  "| {target_records} | {conformed} | {dropped} | {target_only} | {imputed} | {imputed_passing_gp} | "
                  "{imputed_excluded_rare} |".format(**r),
                  "", f"| {DR_LABEL} | Imputed markers |", "| --- | ---: |"]
        lines += [f"| {k} | {v} |" for k, v in r["dr2_bins"].items()]
        lines += ["", "| Max GP | Imputed markers |", "| --- | ---: |"]
        lines += [f"| {k} | {v} |" for k, v in r["gp_bins"].items()]
        mean_gp = r["mean_max_gp"]
        lines += ["", f"Mean max GP: {format(mean_gp, '.4f') if mean_gp is not None else '.'}", "",
                  "| Panel AF | Imputed markers | Mean DR2 | Mean max GP | " + " | ".join(GP_BINS) + " |",
                  "| --- |" + " ---: |" * (3 + len(GP_BINS))]
        for label, bucket in r["panel_af_bins"].items():
            mean = bucket["mean_dr2"]
            gp = bucket["mean_max_gp"]
            bins = " | ".join(str(bucket["gp_bins"][key]) for key in GP_BINS)
            lines.append(f"| {label} | {bucket['count']} | {format(mean, '.4f') if mean is not None else '.'} | "
                         f"{format(gp, '.4f') if gp is not None else '.'} | {bins} |")
        lines.append("")
    path.write_text("\n".join(lines))


def run(target, panel_dir, beagle, outdir, min_gp=.95, threads=2, java="java", min_af=.01):
    if not 0 <= min_gp <= 1 or threads < 1:
        raise ValueError("Specify max GP in [0,1] and at least one thread")
    if not 0 <= min_af <= .5:
        raise ValueError("Specify panel minor allele frequency in [0,0.5]")
    manifest = json.loads((panel_dir / "panel_manifest.json").read_text())
    with target.open() as handle:
        headers, original = read_vcf(handle)
    by_chrom = defaultdict(list)
    positions = set()
    for line in original:
        chrom, pos, _ = line.split("\t", 2)
        by_chrom[chrom].append((int(pos), line))
        positions.add((chrom, int(pos)))

    outdir.mkdir(parents=True, exist_ok=True)
    all_rows, additions, extra_meta = [], [], {}
    summary = dict(min_gp=min_gp, min_af=min_af, dr2_label=DR_LABEL, regions=[])
    for region in manifest["regions"]:
        chrom, start, end = (region[k] for k in ("chrom", "start", "end"))
        if chrom not in CONTIGS[:22] or not 0 <= start < end:
            raise ValueError("Expected an autosomal BED interval in the panel manifest")
        name = f"{chrom}_{start}_{end}"
        panel = panel_dir / f"panel.{name}.vcf.gz"
        sites = panel_sites(panel)
        rows = [line for pos, line in by_chrom[chrom] if start < pos <= end]
        counts = dict(region=name, genes=region["genes"], target_records=len(rows), dropped=0,
                      target_only=0, imputed=0, imputed_passing_gp=0, imputed_excluded_rare=0)
        target_path = outdir / f"target.{name}.vcf"
        matched = conform(rows, sites, counts)
        write_vcf(target_path, headers, matched)
        result = []
        if matched:
            # PLINK maps use bare chromosome numbers. Match the VCF contig names for Beagle.
            prefix = (outdir / f"beagle.{name}").resolve()
            with tempfile.TemporaryDirectory(dir=outdir) as directory:
                work = Path(directory).resolve()
                map_path = work / "genetic.map"
                with (panel_dir / f"plink.{chrom}.GRCh38.map").open() as src, map_path.open("w") as dest:
                    for line in src:
                        fields = line.split()
                        if fields:
                            fields[0] = chrom
                            dest.write("\t".join(fields) + "\n")
                subprocess.run([java, "-Xmx4g", f"-Djava.io.tmpdir={work}", "-jar", str(beagle.resolve()),
                                f"gt={target_path.resolve()}", f"ref={panel.resolve()}", f"map={map_path}",
                                f"chrom={chrom}:{start+1}-{end}", f"out={prefix}", "impute=true", "gp=true",
                                f"nthreads={threads}"], cwd=work, check=True)
            with gzip.open(str(prefix) + ".vcf.gz", "rt") as handle:
                output_headers, result = read_vcf(handle)
            if output_headers[-1] != headers[-1]:
                raise ValueError("Beagle output sample does not match the target")
            for line in output_headers[:-1]:
                if not line.startswith("##fileformat="):
                    extra_meta.setdefault(line.split(",")[0] if "=<ID=" in line else line, line)
        summarize_calls(result, sites, positions, min_gp, min_af, counts, additions)
        all_rows.extend(result)
        summary["regions"].append(counts)
    for line in headers[1:-1]:
        if line.startswith("##contig="):
            extra_meta.setdefault(line.split(",")[0], line)
    write_vcf(outdir / "imputed.vcf", [headers[0], *extra_meta.values(),
              "##beagle_version=" + manifest["beagle_version"], "##imputation_panel=" + manifest["panel"],
              "##imputation_note=" + NOTE, headers[-1]], all_rows)
    write_vcf(outdir / "pharmcat_input.vcf", [*headers[:-1],
              '##INFO=<ID=IMPUTED,Number=0,Type=Flag,Description="Statistically imputed genotype">',
              '##INFO=<ID=GP,Number=1,Type=Float,Description="Maximum genotype posterior probability">',
              '##INFO=<ID=DR2,Number=1,Type=Float,Description="Estimated squared genotype correlation">',
              headers[-1]], original + additions)
    (outdir / "imputation_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    write_report(outdir / "imputation_summary.md", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("target", "panel-dir", "beagle"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--outdir", type=Path, default=Path("."))
    parser.add_argument("--min-gp", type=float, default=.95)
    parser.add_argument("--min-af", type=float, default=.01)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--java", default="java")
    run(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
