#!/usr/bin/env python3
"""Fetch public Beagle resources and autosomal GRCh38 PharmCAT panel slices."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import urllib.request
import zipfile

JAR = "beagle.27Feb25.75f.jar"
MAP = "plink.GRCh38.map.zip"
JAR_URL = "https://faculty.washington.edu/browning/beagle/" + JAR
MAP_URL = "https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/" + MAP
PANEL = ("http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
         "working/20220422_3202_phased_SNV_INDEL_SV/"
         "1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
BASES = frozenset("ACGT")
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def regions_from_bed(path, pad_kb):
    if pad_kb < 0:
        raise ValueError("Padding must be nonnegative")
    intervals = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith(("#", "track ", "browser ")):
            continue
        chrom, start, end, gene = line.split()[:4]
        gene = gene.removeprefix("PX=")
        if chrom not in AUTOSOMES:
            continue
        start, end = int(start), int(end)
        if not 0 <= start < end:
            raise ValueError(f"Invalid BED interval: {line}")
        intervals.append((AUTOSOMES.index(chrom), max(0, start - pad_kb * 1000), end + pad_kb * 1000, gene))
    regions = []
    for index, start, end, gene in sorted(intervals):
        chrom = AUTOSOMES[index]
        if regions and regions[-1]["chrom"] == chrom and start < regions[-1]["end"]:
            region = regions[-1]
            region["end"] = max(end, region["end"])
            if gene not in region["genes"]:
                region["genes"].append(gene)
        else:
            regions.append(dict(chrom=chrom, start=start, end=end, genes=[gene]))
    return regions


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def run(regions_bed, pad_kb, outdir, force=False):
    regions = regions_from_bed(regions_bed, pad_kb)
    if not regions:
        raise ValueError("No autosomal intervals in BED")
    maps = sorted({f"plink.{r['chrom']}.GRCh38.map" for r in regions})
    names = [JAR, MAP, *maps]
    for r in regions:
        r["panel"] = "panel.{chrom}_{start}_{end}.vcf.gz".format(**r)
        r["url"] = PANEL.format(**r)
        names.extend([r["panel"], r["panel"] + ".tbi"])
    manifest = "panel_manifest.json"
    outdir.mkdir(parents=True, exist_ok=True)
    for name in [*names, manifest]:
        if (outdir / name).exists() and not force:
            raise FileExistsError(outdir / name)

    import pysam  # Only the one-time fetch needs HTSlib.
    with tempfile.TemporaryDirectory(dir=outdir) as directory:
        stage = Path(directory)
        for name, url in [(JAR, JAR_URL), (MAP, MAP_URL)]:
            with urllib.request.urlopen(url) as source, (stage / name).open("wb") as dest:
                shutil.copyfileobj(source, dest)
        with zipfile.ZipFile(stage / MAP) as archive:
            members = archive.namelist()
            for name in maps:
                member = f"no_chr_in_chrom_field/{name}"
                if member not in members:
                    raise ValueError(f"Missing {member} in {MAP}. Archive members: {members}")
                with archive.open(member) as source, (stage / name).open("wb") as dest:
                    shutil.copyfileobj(source, dest)
        for r in regions:
            path = str(stage / r["panel"])
            r["records"] = 0
            with pysam.VariantFile(r["url"]) as source:
                with pysam.VariantFile(path, "wz", header=source.header) as dest:
                    for rec in source.fetch(r["chrom"], r["start"], r["end"]):
                        if (rec.alts and len(rec.alts) == 1 and rec.ref in BASES
                                and rec.alts[0] in BASES and rec.ref != rec.alts[0]):
                            dest.write(rec)
                            r["records"] += 1
            pysam.tabix_index(path, preset="vcf", force=True)
        data = dict(beagle_version="5.5 (27Feb25.75f)", beagle_url=JAR_URL, maps_url=MAP_URL,
                    panel="1000 Genomes 30x GRCh38 phased panel (20220422, 3202 samples)",
                    pysam_version=pysam.__version__, retrieved=datetime.now(timezone.utc).isoformat(),
                    coordinates="0-based half-open", pad_kb=pad_kb, regions=regions,
                    sha256={name: sha256(stage / name) for name in names})
        (stage / manifest).write_text(json.dumps(data, indent=2) + "\n")
        for name in [*names, manifest]:
            if force:
                (stage / name).replace(outdir / name)
            else:
                (outdir / name).hardlink_to(stage / name)
    print(f"Fetched {sum(r['records'] for r in regions)} SNVs across {len(regions)} regions into {outdir}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regions-bed", type=Path, required=True)
    parser.add_argument("--pad-kb", type=int, default=1000)
    parser.add_argument("--outdir", type=Path, default=Path("resources/imputation"))
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    run(args.regions_bed, args.pad_kb, args.outdir, args.force)


if __name__ == "__main__":
    main()
