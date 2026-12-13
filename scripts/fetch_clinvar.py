#!/usr/bin/env python3
"""Fetch and verify a dated GRCh38 ClinVar release for subsequent offline use."""

import argparse
from datetime import date
import filecmp
import gzip
import hashlib
import os
from pathlib import Path
import re
import tempfile
import urllib.request

URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"


def download(url, path, digest=None):
    with urllib.request.urlopen(url) as response, path.open("wb") as handle:
        while chunk := response.read(1024 * 1024):
            handle.write(chunk)
            if digest is not None:
                digest.update(chunk)


def release_date(path):
    with gzip.open(path, "rb") as handle:
        for line in handle:
            if not line.startswith(b"##"):
                break
            if line.startswith(b"##fileDate="):
                match = re.fullmatch(rb"##fileDate=(\d{4})(-?)(\d{2})\2(\d{2})", line.rstrip())
                if not match:
                    break
                year, _, month, day = match.groups()
                return date(int(year), int(month), int(day)).strftime("%Y%m%d")
    raise ValueError("Missing or invalid ##fileDate in VCF header")


def check_existing(staged, target):
    if target.is_symlink() or not target.is_file() or not filecmp.cmp(staged, target, shallow=False):
        raise FileExistsError(f"Refusing to overwrite {target}")


def fetch(outdir, url=URL):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as directory:
        tmp = Path(directory)
        checksum, vcf, index = tmp / "md5", tmp / "vcf", tmp / "index"
        download(url + ".md5", checksum)
        with checksum.open("rb") as handle:
            tokens = handle.readline().split()
        if not tokens or not re.fullmatch(rb"[0-9a-fA-F]{32}", tokens[0]):
            raise ValueError("Invalid expected MD5")
        digest = hashlib.md5()
        download(url, vcf, digest)
        download(url + ".tbi", index)
        if digest.hexdigest() != tokens[0].decode().lower():
            raise ValueError("VCF MD5 mismatch")
        stamp = release_date(vcf)
        name = f"clinvar_{stamp}.vcf.gz"
        checksum.write_text(f"{digest.hexdigest()}  {name}\n", encoding="ascii")
        files = [(vcf, out / name), (index, out / (name + ".tbi")),
                 (checksum, out / (name + ".md5"))]
        for staged, target in files:
            if os.path.lexists(target):
                check_existing(staged, target)
        # Link then unlink on temp cleanup: atomic no-replace publication, even across concurrent runs.
        # Publish the VCF last so a newly visible VCF has both sidecars.
        for staged, target in reversed(files):
            try:
                os.link(staged, target)
            except FileExistsError:
                check_existing(staged, target)
    print(f"Release {stamp}")
    for _, target in files:
        print(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", default="resources")
    parser.add_argument("--url", default=URL)
    args = parser.parse_args()
    try:
        fetch(args.outdir, args.url)
    except (OSError, ValueError, EOFError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
