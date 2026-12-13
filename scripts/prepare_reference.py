#!/usr/bin/env python3
"""Decompress a reference FASTA and generate its samtools-compatible FAI."""

import argparse
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory


def write_reference(source, fasta, index):
    name = None
    length = 0
    offset = 0
    bases_per_line = 0
    bytes_per_line = 0
    short_line = False
    contigs = set()

    for line in source:
        if line.startswith(b">"):
            if name is not None:
                write_index_row(index, name, length, offset, bases_per_line, bytes_per_line)
            header = line[1:].split()
            if not header:
                raise ValueError("FASTA contains an empty contig header")
            name = header[0]
            if name in contigs:
                raise ValueError(f"Duplicate FASTA contig {name!r}")
            contigs.add(name)
            length = 0
            offset = fasta.tell() + len(line)
            bases_per_line = 0
            bytes_per_line = 0
            short_line = False
        else:
            count = len(line.rstrip(b"\r\n"))
            if name is None or not count:
                raise ValueError("Expected a FASTA header followed by nonempty sequence lines")
            if not length:
                bases_per_line = count
                bytes_per_line = len(line)
            if short_line or count > bases_per_line or len(line) > bytes_per_line:
                raise ValueError(f"Inconsistent FASTA line wrapping in {name!r}")
            short_line = count != bases_per_line or len(line) != bytes_per_line
            length += count
        fasta.write(line)

    if name is None:
        raise ValueError("FASTA has no contigs")
    write_index_row(index, name, length, offset, bases_per_line, bytes_per_line)


def write_index_row(index, name, length, offset, bases_per_line, bytes_per_line):
    if not length:
        raise ValueError(f"Missing FASTA sequence for {name!r}")
    index.write(b"\t".join((name, str(length).encode(), str(offset).encode(),
                            str(bases_per_line).encode(), str(bytes_per_line).encode())) + b"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="gzip-compressed FASTA")
    parser.add_argument("output", type=Path, help="destination for the uncompressed FASTA")
    args = parser.parse_args()
    index_path = Path(f"{args.output}.fai")
    if args.output.exists() or index_path.exists():
        parser.error("Output FASTA or index already exists")

    with TemporaryDirectory(prefix="reference-", dir=args.output.parent) as temp:
        fasta_path = Path(temp) / "reference.fa"
        temp_index = Path(temp) / "reference.fa.fai"
        with (gzip.open(args.source, "rb") as source, fasta_path.open("wb") as fasta,
              temp_index.open("wb") as index):
            write_reference(source, fasta, index)
        fasta_path.rename(args.output)
        temp_index.rename(index_path)


if __name__ == "__main__":
    main()
