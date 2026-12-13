#!/usr/bin/env python3
"""Convert forward-strand consumer genotypes to a reference-backed SNP VCF."""

import argparse
import csv
from collections import Counter
from contextlib import ExitStack
from itertools import groupby
import json
from pathlib import Path
import re
import tempfile
from typing import NamedTuple


CONTIGS = tuple(f"chr{number}" for number in range(1, 23)) + ("chrX", "chrY", "chrM")
CONTIG_ORDER = {name: index for index, name in enumerate(CONTIGS)}
GRCH38_LENGTHS = dict(zip(CONTIGS, (
    248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
    159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
    114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
    58617616, 64444167, 46709983, 50818468, 156040895, 57227415, 16569,
)))
BASES = frozenset("ACGT")
MISSING = {"", "-", "--", ".", "./.", "00", "N", "NN", "NA", "N/A", "#N/A"}
VALID_TOKEN = re.compile(r"[!-:<-~]+")
QC_FIELDS = (
    "input_records", "malformed_records", "unsupported_contig_records",
    "out_of_bounds_records", "no_call_records", "unsupported_indel_records",
    "unsupported_genotype_records", "ambiguous_reference_records",
    "duplicate_records", "conflicting_duplicate_records", "reference_records",
    "variant_records", "multiallelic_variant_records",
)


class Call(NamedTuple):
    chromosome: str
    position: int
    identifier: str
    alleles: str


class IndexEntry(NamedTuple):
    name: str
    length: int
    offset: int
    line_bases: int
    line_bytes: int


def canonical_contig(name):
    name = name.upper().removeprefix("CHR")
    if name in {"M", "MT"}:
        return "chrM"
    chromosome = f"chr{name}"
    return chromosome if chromosome in CONTIG_ORDER else None


def load_fasta_index(index_path):
    entries = {}
    with index_path.open(encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            chromosome = canonical_contig(row[0])
            if chromosome is None:
                continue
            if chromosome in entries:
                raise ValueError(f"Duplicate FASTA index entries for {chromosome}")
            if len(row) < 5:
                raise ValueError(f"Invalid FASTA index entry for {chromosome}")
            entry = IndexEntry(row[0], *map(int, row[1:5]))
            if entry.length != GRCH38_LENGTHS[chromosome]:
                raise ValueError(
                    f"{chromosome} has length {entry.length} in the FASTA index. "
                    f"GRCh38 requires {GRCH38_LENGTHS[chromosome]}."
                )
            if entry.offset < 0 or not 0 < entry.line_bases <= entry.line_bytes:
                raise ValueError(f"Invalid FASTA index offsets for {chromosome}")
            entries[chromosome] = entry
    if not entries:
        raise ValueError("FASTA index contains no recognized GRCh38 primary contigs")
    return entries


def open_reference(path, index_path, entries, stack):
    reference = stack.enter_context(path.open("rb"))
    if reference.peek(2)[:2] == b"\x1f\x8b":
        try:
            import pysam
        except ImportError as error:
            raise ValueError(
                "Compressed FASTA requires pysam and a BGZF index (.fai and .gzi). "
                "Alternatively use an uncompressed FASTA with its .fai."
            ) from error
        reference = stack.enter_context(
            pysam.FastaFile(str(path), filepath_index=str(index_path))
        )

        def fetch(chromosome, position):
            return reference.fetch(entries[chromosome].name, position - 1, position).upper()
    else:
        def fetch(chromosome, position):
            entry = entries[chromosome]
            line, column = divmod(position - 1, entry.line_bases)
            reference.seek(entry.offset + line * entry.line_bytes + column)
            return reference.read(1).decode("ascii").upper()
    return fetch


def read_calls(path, counts):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            if not row or row[0].lstrip().startswith("#"):
                continue
            if [cell.lower() for cell in row] == ["rsid", "chromosome", "position", "genotype"]:
                continue
            counts["input_records"] += 1
            if len(row) != 4:
                counts["malformed_records"] += 1
                continue
            identifier, chromosome, position, genotype = (cell.strip() for cell in row)
            if not VALID_TOKEN.fullmatch(identifier) or not position.isascii() or not position.isdecimal():
                counts["malformed_records"] += 1
                continue
            chromosome = canonical_contig(chromosome)
            if chromosome is None:
                counts["unsupported_contig_records"] += 1
                continue
            position = int(position)
            if not 1 <= position <= GRCH38_LENGTHS[chromosome]:
                counts["out_of_bounds_records"] += 1
                continue
            genotype = genotype.upper()
            if genotype in MISSING:
                counts["no_call_records"] += 1
            elif set(genotype) <= {"I", "D"}:
                counts["unsupported_indel_records"] += 1
            elif len(genotype) in {1, 2} and set(genotype) <= BASES:
                yield Call(chromosome, position, identifier, "".join(sorted(genotype)))
            else:
                counts["unsupported_genotype_records"] += 1


def write_vcf(output, calls, entries, fetch, sample, counts, observed_ploidy, include_ref=False):
    output.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
    output.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Unphased genotype">\n')
    for chromosome in CONTIGS:
        if chromosome in entries:
            output.write(f"##contig=<ID={chromosome},length={entries[chromosome].length}>\n")
    output.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")

    for (chromosome, position), group in groupby(calls, key=lambda call: call[:2]):
        group = list(group)
        alleles = group[0].alleles
        if any(call.alleles != alleles for call in group):
            counts["conflicting_duplicate_records"] += len(group)
            continue
        counts["duplicate_records"] += len(group) - 1
        ref = fetch(chromosome, position)
        if len(ref) != 1 or ref not in "ACGTRYSWKMBDHVN":
            raise ValueError(f"Invalid FASTA base at {chromosome}:{position}. Check the FASTA and its index.")
        if ref not in BASES:
            counts["ambiguous_reference_records"] += 1
            continue
        observed_ploidy[chromosome][str(len(alleles))] += 1
        alt = sorted(set(alleles) - {ref})
        if not alt:
            counts["reference_records"] += 1
            if not include_ref:
                continue
        else:
            counts["variant_records"] += 1
        if len(alt) > 1:
            counts["multiallelic_variant_records"] += 1
        indices = {base: index for index, base in enumerate([ref, *alt])}
        gt = "/".join(map(str, sorted(indices[base] for base in alleles)))
        identifiers = sorted({call.identifier for call in group} - {"."})
        marker = ";".join(identifiers) if identifiers else "."
        output.write(f"{chromosome}\t{position}\t{marker}\t{ref}\t{','.join(alt) or '.'}\t.\t.\t.\tGT\t{gt}\n")


def convert(input_path, reference_path, index_path, output_path, qc_path, sample, *, include_ref=False):
    if not VALID_TOKEN.fullmatch(sample) or sample == ".":
        raise ValueError("Sample ID must be a nonempty VCF token")
    paths = [input_path, reference_path, index_path, output_path, qc_path]
    if len({path.resolve() for path in paths}) != len(paths):
        raise ValueError("Input, reference, index, VCF, and QC paths must be distinct")

    entries = load_fasta_index(index_path)
    counts = Counter({field: 0 for field in QC_FIELDS})
    calls = sorted(read_calls(input_path, counts), key=lambda call: (CONTIG_ORDER[call.chromosome], call.position))
    if not calls:
        raise ValueError("Input contains no supported SNP calls")
    missing = {call.chromosome for call in calls} - entries.keys()
    if missing:
        raise ValueError(f"FASTA is missing input contigs: {', '.join(sorted(missing, key=CONTIG_ORDER.get))}")

    observed_ploidy = {chromosome: Counter() for chromosome in CONTIGS}
    with ExitStack() as stack:
        fetch = open_reference(reference_path, index_path, entries, stack)
        vcf_directory = Path(stack.enter_context(tempfile.TemporaryDirectory(dir=output_path.parent)))
        if qc_path.parent == output_path.parent:
            qc_directory = vcf_directory
        else:
            qc_directory = Path(stack.enter_context(tempfile.TemporaryDirectory(dir=qc_path.parent)))
        vcf_temp, qc_temp = vcf_directory / "variants.vcf", qc_directory / "qc.json"
        with vcf_temp.open("w", encoding="utf-8", newline="\n") as output:
            write_vcf(output, calls, entries, fetch, sample, counts, observed_ploidy, include_ref)
        with qc_temp.open("w", encoding="utf-8", newline="\n") as output:
            json.dump({
                "reference_build": "GRCh38",
                "genotype_strand": "forward_assumed",
                "sample_id": sample,
                "counts": counts,
                "called_ploidy_by_chromosome": {
                    chromosome: dict(ploidy)
                    for chromosome, ploidy in observed_ploidy.items() if ploidy
                },
            }, output, indent=2)
            output.write("\n")
        vcf_temp.replace(output_path)
        qc_temp.replace(qc_path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path, help="GRCh38 FASTA")
    parser.add_argument("--reference-index", type=Path, help="FAI path, defaults to <reference>.fai")
    parser.add_argument("--build", required=True, choices=["GRCh38"])
    parser.add_argument("--output", required=True, type=Path, help="Uncompressed output VCF")
    parser.add_argument("--qc", required=True, type=Path, help="Output JSON describing skipped and retained records")
    parser.add_argument("--sample-id", default="SAMPLE")
    parser.add_argument("--include-ref", action="store_true", help="Write called reference-only sites")
    args = parser.parse_args()
    try:
        convert(
            args.input, args.reference, args.reference_index or Path(f"{args.reference}.fai"),
            args.output, args.qc, args.sample_id, include_ref=args.include_ref,
        )
    except (OSError, ValueError) as error:
        parser.exit(1, f"Conversion failed: {error}\n")


if __name__ == "__main__":
    main()
