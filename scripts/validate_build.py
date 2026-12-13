#!/usr/bin/env python3
"""Corroborate array coordinates against shared rsIDs from a local GRCh38 ClinVar VCF."""

import argparse
import gzip
import json
from pathlib import Path


def normalize_chromosome(chromosome):
    chromosome = chromosome.removeprefix("chr")
    return "MT" if chromosome == "M" else chromosome


def read_array(path):
    markers = {}
    with path.open(encoding="utf-8-sig") as source:
        for line in source:
            if line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) == 4 and fields[0].startswith("rs") and fields[2].isdigit():
                rsid, chromosome, position, genotype = fields
                markers[rsid[2:]] = (normalize_chromosome(chromosome), int(position), genotype)
    return markers


def compare_coordinates(markers, clinvar_path):
    shared = set()
    concordant = set()
    compatible = set()
    examples = []
    headers = []
    open_vcf = gzip.open if clinvar_path.suffix == ".gz" else open
    with open_vcf(clinvar_path, "rt", encoding="utf-8") as source:
        for line in source:
            if line.startswith("#"):
                if line.startswith(("##reference=", "##fileDate=")):
                    headers.append(line.strip())
                continue
            if not line.strip():
                continue
            chromosome, position, _, ref, alt, _, _, info = line.rstrip("\n").split("\t", 7)
            rs_field = next((item[3:] for item in info.split(";") if item.startswith("RS=")), "")
            for rsid in rs_field.replace(",", "|").split("|"):
                if rsid not in markers:
                    continue
                shared.add(rsid)
                sample_chromosome, sample_position, genotype = markers[rsid]
                if (sample_chromosome, sample_position) != (normalize_chromosome(chromosome), int(position)):
                    continue
                if rsid not in concordant and len(examples) < 20:
                    examples.append({"rsid": f"rs{rsid}", "chrom": chromosome, "position": sample_position})
                concordant.add(rsid)
                alleles = {allele for allele in [ref, *alt.split(",")] if len(allele) == 1}
                if set(genotype) <= alleles:
                    compatible.add(rsid)

    discordant = shared - concordant
    fraction = len(concordant) / len(shared) if shared else 0
    inferred = "GRCh38" if "##reference=GRCh38" in headers and fraction > 0.99 and len(concordant) > 100 else "UNRESOLVED"
    return {
        "method": "Compare array rsID coordinates with the local GRCh38 ClinVar VCF. "
                  "The observed coordinate concordance corroborates the inferred build. "
                  "Allele concordance is supplementary and cannot validate strand globally.",
        "clinvar_headers": headers,
        "shared_rsids": len(shared),
        "coordinate_concordant_rsids": len(concordant),
        "coordinate_discordant_only_rsids": len(discordant),
        "coordinate_discordant_only_ids": [f"rs{rsid}" for rsid in sorted(discordant)],
        "coordinate_concordance_fraction": fraction,
        "alleles_compatible_with_a_clinvar_record_rsids": len(compatible),
        "examples": examples,
        "inferred_build": inferred,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--clinvar", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = compare_coordinates(read_array(args.input), args.clinvar)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: value for key, value in result.items()
                      if key not in {"examples", "coordinate_discordant_only_ids"}}, indent=2))
    if result["inferred_build"] == "UNRESOLVED":
        raise SystemExit("Build evidence insufficient. GRCh38 requires more than 100 concordant shared "
                         "rsIDs and greater than 99% coordinate concordance.")


if __name__ == "__main__":
    main()
