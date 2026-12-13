#!/usr/bin/env python3
"""Screen for distinct heterozygous SNPs sharing an autosomal ClinVar gene."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass, field
from itertools import combinations
import json
from pathlib import Path
import re

from annotate_clinvar import carried_alleles, chromosome, vcf_records


AUTOSOMES = {str(number) for number in range(1, 23)}
PATHOGENIC = {"pathogenic", "likely_pathogenic"}
ELIGIBLE = PATHOGENIC | {"conflicting", "uncertain"}
PLACEHOLDERS = {"", ".", "not_provided", "not_specified"}
VARIANT_FIELDS = (
    "position", "marker", "ref", "alt", "gt", "categories", "clinvar_ids",
    "review_stars", "conditions", "geneinfo", "clinvar_urls",
)
PAIR_FIELDS = (
    "gene", "gene_id", "chromosome", "status", "phase", "evidence",
    "shared_clinvar_conditions",
    *(f"{field}_{number}" for number in (1, 2) for field in VARIANT_FIELDS),
)


@dataclass(frozen=True)
class Genotype:
    marker: str
    gt: str
    phase_set: str
    phase_index: int | None


@dataclass
class GeneVariant:
    position: int
    ref: str
    alt: str
    genotype: Genotype
    rows: list = field(default_factory=list)

    def values(self, field_name):
        return {value for row in self.rows for value in row[field_name].split("|")
                if value not in PLACEHOLDERS}

    def direct_rows(self, gene):
        return [row for row in self.rows if row["GENEINFO"] == gene]

    def report_fields(self):
        return {
            "position": self.position, "marker": self.genotype.marker,
            "ref": self.ref, "alt": self.alt, "gt": self.genotype.gt,
            "categories": "|".join(sorted(self.values("categories"))),
            "clinvar_ids": "|".join(sorted(self.values("clinvar_variation_id"))),
            "review_stars": "|".join(sorted(self.values("review_stars"))),
            "conditions": "|".join(sorted(self.values("CLNDN"))),
            "geneinfo": "|".join(sorted(self.values("GENEINFO"))),
            "clinvar_urls": "|".join(sorted(self.values("clinvar_url"))),
        }


def load_clinvar_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        required = {
            "chrom", "pos", "ref", "alt", "gt", "alt_dosage", "categories",
            "GENEINFO", "CLNDN", "clinvar_variation_id", "review_stars", "clinvar_url",
        }
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"{path} does not have the required ClinVar TSV columns")
        yield from reader


def exact_key(row):
    return (chromosome(row["chrom"]), int(row["pos"]), row["ref"], row["alt"])


def read_heterozygotes(vcf, keys):
    calls = {}
    for locus, columns in vcf_records(vcf, "GRCh38"):
        if not keys.get(locus):
            continue
        gt, dosage = carried_alleles(columns)
        tokens = re.split(r"[/|]", gt)
        if len(tokens) != 2 or "." in tokens or len(set(tokens)) != 2:
            continue
        sample = dict(zip(columns[8].split(":"), columns[9].split(":")))
        alternatives = columns[4].upper().split(",")
        for alternate in keys[locus]:
            if dosage.get(alternate) != 1:
                continue
            phased_index = tokens.index(str(alternatives.index(alternate) + 1)) if "|" in gt else None
            key = (*locus, alternate)
            if key in calls:
                raise ValueError(f"Duplicate VCF call for {key}")
            calls[key] = Genotype(columns[2], gt, sample.get("PS", "."), phased_index)
    return calls


def phase_for(left, right):
    if (left.phase_index is None or right.phase_index is None
            or left.phase_set in {"", "."} or left.phase_set != right.phase_set):
        return "unknown"
    return "cis" if left.phase_index == right.phase_index else "trans"


def pair_records(genes):
    for (chrom, gene), variants in sorted(genes.items(), key=lambda item: (item[0][1], int(item[0][0]))):
        symbol, gene_id = gene.split(":", 1)
        ordered = sorted(variants.values(), key=lambda variant: (variant.position, variant.alt))
        for left, right in combinations(ordered, 2):
            if left.position == right.position:
                continue
            phase = phase_for(left.genotype, right.genotype)
            direct = [variant.direct_rows(gene) for variant in (left, right)]
            plp_count = sum(
                bool(PATHOGENIC.intersection(category for row in rows for category in row["categories"].split("|")))
                for rows in direct
            )
            if not all(direct):
                status = "overlapping_gene_annotation"
            else:
                status = {"unknown": "unphased_candidate", "cis": "cis_excluded", "trans": "phased_trans_candidate"}[phase]
            comparison = {
                "gene": symbol, "gene_id": gene_id, "chromosome": f"chr{chrom}",
                "status": status, "phase": phase,
                "evidence": f"{plp_count}_alleles_with_single_gene_pathogenic_or_likely_pathogenic_annotation",
                "shared_clinvar_conditions": "|".join(sorted(left.values("CLNDN") & right.values("CLNDN"))),
            }
            for number, variant in enumerate((left, right), 1):
                comparison.update({f"{key}_{number}": value for key, value in variant.report_fields().items()})
            yield comparison


def screen(clinvar_matches, genotype_vcf):
    eligible = []
    targets = defaultdict(set)
    counts = Counter()
    for row in load_clinvar_rows(clinvar_matches):
        counts["clinvar_rows"] += 1
        if not ELIGIBLE.intersection(row["categories"].split("|")):
            counts["excluded_clinvar_category_rows"] += 1
            continue
        chrom, pos, ref, alt = exact_key(row)
        if chrom not in AUTOSOMES:
            counts["non_autosomal_rows"] += 1
            continue
        eligible.append(row)
        targets[(chrom, pos, ref)].add(alt)

    heterozygotes = read_heterozygotes(genotype_vcf, targets)
    genes = defaultdict(dict)
    for row in eligible:
        key = exact_key(row)
        genotype = heterozygotes.get(key)
        if genotype is None:
            counts["not_diploid_heterozygous_for_alt_rows"] += 1
            continue
        if genotype.gt != row["gt"] or row["alt_dosage"] != "1":
            raise ValueError(f"ClinVar summary genotype does not match VCF for {key}")
        counts["heterozygous_eligible_rows"] += 1
        chrom, pos, ref, alt = key
        for gene in set(row["GENEINFO"].split("|")):
            if not re.fullmatch(r"[^:|]+:[0-9]+", gene):
                continue
            variants = genes[(chrom, gene)]
            variant = variants.setdefault((pos, ref, alt), GeneVariant(pos, ref, alt, genotype))
            if row not in variant.rows:
                variant.rows.append(row)

    pairs = list(pair_records(genes))
    status_counts = Counter(row["status"] for row in pairs)
    candidate_statuses = {"unphased_candidate", "phased_trans_candidate"}
    primary = [row for row in pairs if row["status"] in candidate_statuses]
    summary = {
        "reference_build": "GRCh38",
        "scope": "Exact ClinVar-matched autosomal SNPs with complete diploid heterozygous GT, grouped by distinct position and NCBI Gene ID.",
        "included_clinvar_categories": sorted(ELIGIBLE),
        "phase_rule": "Phase is unknown unless both variants have phased GT and share an explicitly recorded phase set.",
        "gene_association_rule": "Both variants require an eligible ClinVar record listing the gene alone for primary candidate status. Shared multi-gene annotations are flagged for review.",
        "interpretation": "Pairs describe observed array genotypes and ClinVar annotations. Clinical relevance also requires disease-specific interpretation, valid assay calls, and evidence that the alleles are on opposite homologs.",
        "counts": counts,
        "distinct_pair_counts": {status: status_counts[status] for status in (
            "unphased_candidate", "phased_trans_candidate", "cis_excluded", "overlapping_gene_annotation",
        )},
        "primary_candidate_genes": sorted({row["gene"] for row in primary}),
        "primary_candidates_with_two_pathogenic_or_likely_pathogenic_annotations": sum(
            row["evidence"].startswith("2_") for row in primary
        ),
    }
    return pairs, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clinvar-matches", required=True, type=Path)
    parser.add_argument("--genotype-vcf", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--summary", required=True, type=Path)
    args = parser.parse_args()
    try:
        paths = {path.resolve() for path in (args.clinvar_matches, args.genotype_vcf, args.output, args.summary)}
        if len(paths) != 4:
            raise ValueError("Inputs and outputs must use distinct paths")
        pairs, summary = screen(args.clinvar_matches, args.genotype_vcf)
        with args.output.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=PAIR_FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(pairs)
        args.summary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    except (OSError, ValueError) as error:
        parser.exit(1, f"Compound heterozygosity screen failed: {error}\n")


if __name__ == "__main__":
    main()
