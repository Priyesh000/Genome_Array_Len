#!/usr/bin/env python3
"""Fetch gnomAD v4.1 joint allele frequencies for chip positions that carry a ClinVar SNV.

Run once before the supplemental workflow; the workflow itself stays offline.

Privacy: the query set is every chip position with any ClinVar SNV, chosen from
the chip's marker coordinates and ClinVar alone. The genotype column is never
read, so the remote server learns the chip design, not which alleles this
person carries. Only indexed byte ranges are downloaded (no full gnomAD files).

Requires pysam (htslib with remote-file support).
"""

import argparse
import gzip
import multiprocessing
import os
import time
from pathlib import Path

BASE = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint"
URL = BASE + "/gnomad.joint.v4.1.sites.{chrom}.vcf.bgz"
FIELDS = ("AC_joint", "AN_joint", "AF_joint", "nhomalt_joint", "AC_joint_XY", "AN_joint_XY",
          "AF_joint_XY", "grpmax_joint")
HEADER = ("chrom", "pos", "ref", "alt", "status", "filter") + FIELDS
CONTIGS = {str(n) for n in range(1, 23)} | {"X", "Y"}  # gnomAD v4.1 has no chrM


def chip_positions(genotype_path):
    """Chromosome/position of every marker row. The genotype column is not read."""
    positions = set()
    with open(genotype_path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 3)
            if fields[1] in CONTIGS:
                positions.add((f"chr{fields[1]}", int(fields[2])))
    return positions


def query_positions(genotype_path, clinvar_path):
    chip = chip_positions(genotype_path)
    wanted = set()
    with gzip.open(clinvar_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt = line.split("\t", 5)[:5]
            key = (f"chr{chrom}", int(pos))
            if len(ref) == 1 and len(alt) == 1 and key in chip:
                wanted.add(key)
    return sorted(wanted, key=lambda k: (k[0], k[1]))


_handles = {}


def clusters(positions, gap=5000):
    """Group sorted positions within `gap` bp; one range request costs about the same as one point."""
    groups = []
    for chrom, pos in positions:
        if groups and groups[-1][0] == chrom and pos - groups[-1][1][-1] <= gap:
            groups[-1][1].append(pos)
        else:
            groups.append((chrom, [pos]))
    return groups


def _fetch(groups):
    import pysam
    out = []
    for chrom, wanted in groups:
        for attempt in range(4):
            try:
                if chrom not in _handles:
                    url = URL.format(chrom=chrom)
                    _handles[chrom] = pysam.TabixFile(url, index=url + ".tbi")
                rows = list(_handles[chrom].fetch(chrom, wanted[0] - 1, wanted[-1]))
                break
            except (OSError, ValueError):
                _handles.pop(chrom, None)
                time.sleep(2 ** attempt)
        else:
            out.extend((chrom, pos, ".", ".", "error", ".") + (".",) * len(FIELDS) for pos in wanted)
            continue
        hits = set()
        targets = set(wanted)
        for row in rows:
            cols = row.split("\t", 8)
            pos = int(cols[1])
            if pos not in targets or len(cols[3]) != 1 or len(cols[4]) != 1:
                continue
            info = dict(kv.split("=", 1) for kv in cols[7].split(";") if "=" in kv)
            out.append((chrom, pos, cols[3], cols[4], "found", cols[6])
                       + tuple(info.get(f, ".") for f in FIELDS))
            hits.add(pos)
        out.extend((chrom, pos, ".", ".", "absent", ".") + (".",) * len(FIELDS)
                   for pos in wanted if pos not in hits)
    return out


def partial_path(path):
    return path.with_name(path.name + ".partial.tsv")


def load_existing(path):
    """Reuse completed rows from an earlier run's output and its in-progress partial file."""
    done, rows, rows_seen = set(), [], set()
    for source, opener in ((path, gzip.open), (partial_path(path), open)):
        if not source.exists():
            continue
        with opener(source, "rt", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#") or line.startswith("chrom\t"):
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) == len(HEADER) and cols[4] != "error" and tuple(cols) not in rows_seen:
                    rows_seen.add(tuple(cols))
                    done.add((cols[0], int(cols[1])))
                    rows.append(tuple(cols))
    return done, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genotypes", required=True, help="raw chip export (only coordinates are read)")
    parser.add_argument("--clinvar", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--processes", type=int, default=16)
    parser.add_argument("--index-cache", type=Path, default=Path("resources/gnomad_tbi_cache"),
                        help="htslib saves remote .tbi indexes in the working directory; workers run here")
    args = parser.parse_args()

    positions = query_positions(args.genotypes, args.clinvar)
    done, rows = load_existing(args.output)
    todo = [p for p in positions if p not in done]
    print(f"{len(positions)} chip positions with a ClinVar SNV; {len(todo)} to query", flush=True)

    groups = clusters(todo)
    chunks = [groups[i:i + 25] for i in range(0, len(groups), 25)]
    print(f"{len(groups)} range requests in {len(chunks)} chunks", flush=True)
    started = time.time()
    args.index_cache.mkdir(parents=True, exist_ok=True)
    with multiprocessing.Pool(args.processes, initializer=os.chdir,
                              initargs=(str(args.index_cache.resolve()),)) as pool, \
            open(partial_path(args.output), "a", encoding="utf-8") as partial:
        for n, result in enumerate(pool.imap_unordered(_fetch, chunks), 1):
            result = [tuple(map(str, r)) for r in result]
            rows.extend(result)
            # Completed rows survive an interruption; errors are retried on the next run.
            partial.writelines("\t".join(r) + "\n" for r in result if r[4] != "error")
            partial.flush()
            if n % 20 == 0:
                left = (time.time() - started) / n * (len(chunks) - n) / 60
                print(f"  {n}/{len(chunks)} chunks, ~{left:.0f} min left", flush=True)

    rows.sort(key=lambda r: (r[0], int(r[1]), r[3]))
    errors = sum(r[4] == "error" for r in rows)
    with gzip.open(args.output, "wt", encoding="utf-8") as handle:
        handle.write(f"# source={BASE} (gnomAD v4.1 joint exomes+genomes)\n")
        handle.write(f"# retrieved={time.strftime('%Y-%m-%d')}; query set=chip coordinates x ClinVar SNVs\n")
        handle.write("\t".join(HEADER) + "\n")
        handle.writelines("\t".join(r) + "\n" for r in rows)
    partial_path(args.output).unlink(missing_ok=True)
    print(f"wrote {len(rows)} rows; {errors} positions failed (rerun to retry)", flush=True)


if __name__ == "__main__":
    main()
