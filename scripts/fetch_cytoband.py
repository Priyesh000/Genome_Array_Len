#!/usr/bin/env python3
"""Fetch and verify the UCSC hg38 cytoband table for later offline use."""

import argparse
import fcntl
import gzip
import hashlib
import json
import os
import shutil
import tempfile
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz"
PRIMARY_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fetch(output, expected=None, force=False):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as directory:
        staged = Path(directory) / "download"
        with urllib.request.urlopen(URL, timeout=60) as response, staged.open("wb") as handle:
            shutil.copyfileobj(response, handle)
        with gzip.open(staged, "rt", encoding="utf-8") as handle:
            saw_primary = False
            for line_number, line in enumerate(handle, 1):
                chrom, start, end, name, stain = line.rstrip("\r\n").split("\t")
                primary = chrom in PRIMARY_CHROMS
                if not chrom or not stain or (primary and not name) or not 0 <= int(start) < int(end):
                    raise ValueError(f"Invalid cytoband at line {line_number}")
                saw_primary = saw_primary or primary
            if not saw_primary:
                raise ValueError("No primary-chromosome rows in cytoband table")
        digest = sha256(staged)
        if expected is not None and expected.lower() != digest:
            raise ValueError("Expected SHA-256 differs from downloaded SHA-256")
        metadata = dict(url=URL, retrieved_utc=datetime.now(timezone.utc).isoformat(),
                        sha256=digest, size_bytes=staged.stat().st_size)
        checksum = Path(directory) / "checksum"
        source = Path(directory) / "source"
        checksum.write_text(f"{digest}  {output.name}\n", encoding="utf-8")
        source.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        # Serialize the checksum check and all three renames across concurrent fetches.
        parent_fd = os.open(output.parent, os.O_RDONLY)
        try:
            fcntl.flock(parent_fd, fcntl.LOCK_EX)
            if output.exists() and not force and sha256(output) != digest:
                raise ValueError("Existing output differs (use --force to replace)")
            staged.replace(output)
            checksum.replace(str(output) + ".sha256")
            source.replace(str(output) + ".source.json")
        finally:
            os.close(parent_fd)
    return digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="resources/cytoBand.hg38.txt.gz")
    parser.add_argument("--expected-sha256", metavar="HEX")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    try:
        print(fetch(args.output, args.expected_sha256, args.force))
    except (OSError, EOFError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
