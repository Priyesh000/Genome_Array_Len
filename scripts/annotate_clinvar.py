#!/usr/bin/env python3
"""Annotate called SNP alleles in a one-sample VCF with a local ClinVar VCF."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
import re
from urllib.parse import quote


CLINVAR_FIELDS = (
    "ALLELEID", "RS", "GENEINFO", "CLNSIG", "CLNREVSTAT", "CLNDN", "CLNDISDB",
    "CLNSIGCONF", "CLNSIGINCL", "CLNSIGSCV", "CLNDNINCL", "CLNDISDBINCL", "CLNHGVS",
    "CLNVI", "CLNVC", "CLNVCSO", "MC", "ORIGIN", "DBVARID", "AF_ESP", "AF_EXAC", "AF_TGP",
    "ONC", "ONCREVSTAT", "ONCDN", "ONCDISDB", "ONCINCL", "ONCCONF", "ONCSCV",
    "ONCDNINCL", "ONCDISDBINCL", "SCI", "SCIREVSTAT", "SCIDN", "SCIDISDB", "SCIINCL",
    "SCISCV", "SCIDNINCL", "SCIDISDBINCL",
)
CATEGORIES = {
    "pathogenic": "Pathogenic",
    "likely_pathogenic": "Likely pathogenic",
    "conflicting": "Conflicting germline classifications",
    "uncertain": "Uncertain significance",
    "risk": "Risk, susceptibility or protective",
    "drug_response": "Drug response",
    "benign": "Benign or likely benign",
    "included_only": "Included variant without direct germline classification",
    "somatic_only": "Direct somatic or oncogenic classification only",
    "other": "Other or unclassified",
}
INTERPRETATIONS = {
    "pathogenic": "pathogenic",
    "likely_pathogenic": "likely_pathogenic",
    "uncertain_significance": "uncertain",
    "vus": "uncertain",
    "vus-high": "uncertain",
    "vus-mid": "uncertain",
    "vus-low": "uncertain",
    "risk_factor": "risk",
    "established_risk_allele": "risk",
    "likely_risk_allele": "risk",
    "uncertain_risk_allele": "risk",
    "pathogenic,_low_penetrance": "risk",
    "likely_pathogenic,_low_penetrance": "risk",
    "association": "risk",
    "protective": "risk",
    "drug_response": "drug_response",
    "benign": "benign",
    "likely_benign": "benign",
}
REVIEW_STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
    "no_assertion_criteria_provided": 0,
    "no_assertion_provided": 0,
    "no_assertion_for_the_individual_variant": 0,
    "no_classification_provided": 0,
    "no_classification_for_the_individual_variant": 0,
}
VCF_KEYS = ("ALT", "VARIATION_ID", "CATEGORY", "REVIEW_STARS", *CLINVAR_FIELDS)
OUTPUT_FILES = (
    "annotated.vcf", "clinvar_matches.tsv", "clinvar_gene_summary.tsv",
    "clinvar_summary.json", "clinvar_report.md",
)


@dataclass(frozen=True)
class ClinVarRecord:
    variation_id: str
    fields: dict
    categories: tuple
    stars: int | None

    @property
    def genes(self):
        field = self.fields.get("GENEINFO", "")
        return sorted({entry.split(":", 1)[0] for entry in field.split("|")
                       if entry and entry != "."})

    @property
    def url(self):
        if self.variation_id.isdigit():
            return f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{self.variation_id}/"
        return ""


def open_vcf(path):
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8")


def chromosome(value):
    value = value.upper().removeprefix("CHR")
    return "MT" if value == "M" else value


def check_reference(line, expected, source):
    if not line.startswith(("##reference=", "##assembly=", "##contig=")):
        return
    markers = {
        "GRCh37": r"GRCh37|\bhg19\b|GCF_000001405\.13\b|GCA_000001405\.1[34]\b",
        "GRCh38": r"GRCh38|\bhg38\b|GCF_000001405\.(?:1[5-9]|[2-4][0-9])\b",
    }
    for assembly, pattern in markers.items():
        if assembly != expected and re.search(pattern, line, re.IGNORECASE):
            raise ValueError(f"{source} header names {assembly}, expected {expected}")


def vcf_records(path, assembly, header=None):
    saw_header = False
    with open_vcf(path) as stream:
        for line_number, line in enumerate(stream, start=1):
            if line.startswith("#"):
                check_reference(line, assembly, path)
                if line.startswith("#CHROM\t"):
                    saw_header = True
                    if header is not None and len(line.rstrip("\r\n").split("\t")) != 10:
                        raise ValueError(f"{path} must have exactly one sample column")
                if header is not None:
                    header.append(line)
                continue
            if not line.strip():
                continue
            if not saw_header:
                raise ValueError(f"{path} has no #CHROM header before its records")
            columns = line.rstrip("\r\n").split("\t")
            if len(columns) < 8:
                raise ValueError(f"{path}:{line_number} has fewer than eight VCF fields")
            try:
                position = int(columns[1])
                if position < 1:
                    raise ValueError
            except ValueError:
                raise ValueError(f"{path}:{line_number} has an invalid POS") from None
            yield (chromosome(columns[0]), position, columns[3].upper()), columns
    if not saw_header:
        raise ValueError(f"{path} has no #CHROM header")


def carried_alleles(columns):
    if len(columns) != 10:
        raise ValueError(f"{columns[0]}:{columns[1]} must have exactly one sample")
    fields = dict(zip(columns[8].split(":"), columns[9].split(":")))
    genotype = fields.get("GT", ".")
    alternatives = columns[4].upper().split(",")
    dosage = Counter()
    for allele in re.split(r"[/|]", genotype):
        if allele == ".":
            continue
        if not allele.isascii() or not allele.isdigit() or int(allele) > len(alternatives):
            raise ValueError(f"{columns[0]}:{columns[1]} has invalid GT {genotype!r}")
        index = int(allele)
        if index:
            dosage[alternatives[index - 1]] += 1
    ref = columns[3].upper()
    dosage = {alt: count for alt, count in dosage.items()
              if alt in {"A", "C", "G", "T"} and alt != ref}
    return genotype, dosage if ref in {"A", "C", "G", "T"} else {}


def parse_info(text):
    return dict(field.split("=", 1) for field in text.split(";") if "=" in field)


def categories_for(info):
    significance = info.get("CLNSIG", "").lower()
    terms = re.split(r"[/|]", significance)
    categories = {INTERPRETATIONS[term] for term in terms if term in INTERPRETATIONS}
    if any(term.startswith("conflicting_") for term in terms):
        categories.difference_update({"pathogenic", "likely_pathogenic"})
        categories.add("conflicting")
    if categories:
        return tuple(category for category in CATEGORIES if category in categories)
    if any(info.get(key, ".") not in {"", "."} for key in ("ONC", "SCI")):
        return ("somatic_only",)
    if info.get("CLNSIGINCL", ".") not in {"", "."}:
        return ("included_only",)
    return ("other",)


def load_matches(path, assembly, targets):
    matches = defaultdict(list)
    seen = set()
    for locus, columns in vcf_records(path, assembly):
        alternate = columns[4].upper()
        target = (*locus, alternate)
        # ClinVar VCF records describe individual alternate alleles. Never apply
        # a row-level classification to a constituent of a multi-ALT row.
        if target not in targets:
            continue
        info = parse_info(columns[7])
        signature = (target, columns[2], columns[7])
        if signature in seen:
            continue
        seen.add(signature)
        matches[target].append(ClinVarRecord(
            columns[2], info, categories_for(info), REVIEW_STARS.get(info.get("CLNREVSTAT")),
        ))
    return matches


def match_info(entries):
    values = defaultdict(list)
    for alt, record in entries:
        values["ALT"].append(alt)
        values["VARIATION_ID"].append(record.variation_id)
        values["CATEGORY"].append("|".join(record.categories))
        values["REVIEW_STARS"].append(record.stars if record.stars is not None else ".")
        for key in CLINVAR_FIELDS:
            values[key].append(record.fields.get(key, "."))
    return ";".join(
        f"CV_{key}=" + ",".join(quote(str(value), safe="._:/|-") for value in values[key])
        for key in VCF_KEYS if any(value != "." for value in values[key])
    )


def write_header(stream, header):
    prefix = "##INFO=<ID=CV_"
    if any(line.startswith(prefix) for line in header):
        raise ValueError("Input VCF already uses CV_ INFO fields")
    stream.writelines(header[:-1])
    for key in VCF_KEYS:
        description = (
            f"ClinVar {key}; one value per match in CV_ALT order; "
            "reserved characters percent encoded"
        )
        stream.write(f'{prefix}{key},Number=.,Type=String,Description="{description}">\n')
    stream.write(header[-1])


def report_sort(row):
    return (
        min(list(CATEGORIES).index(category) for category in row["categories"].split("|")),
        -(int(row["review_stars"]) if row["review_stars"] != "" else -1),
        row["chrom"], row["pos"], row["alt"], row["clinvar_variation_id"],
    )


def write_tsv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def markdown_cell(value):
    return str(value).replace("|", r"\|").replace("_", " ")


def write_report(path, summary, rows):
    release = summary["clinvar_release"] or "Date unavailable"
    lines = [
        "# ClinVar annotation of called SNP alleles",
        "",
        f"Reference assembly **{summary['assembly']}**. ClinVar release **{release}**.",
        f"{summary['matched_alleles']:,} of {summary['carried_snp_alleles']:,} distinct called "
        f"alternate SNP alleles matched the local ClinVar VCF. Those alleles span "
        f"{summary['matched_loci']:,} loci.",
        "",
        "Matches require the same chromosome, position, reference base and alternate base. "
        "A shared rsID is insufficient. The genotype must contain the matched alternate base.",
        "",
        "These are ClinVar classifications of variants. Consumer-chip calls can be inaccurate, "
        "and any finding considered for medical use needs independent clinical confirmation and "
        "interpretation in the context of the person, inheritance and condition. This analysis "
        "covers called SNPs present in this dataset. Missing matches cannot rule out a condition "
        "or variants beyond this assay's coverage.",
        "",
        "## Exact matches by classification",
        "",
        "| Classification | Distinct alleles |",
        "| --- | ---: |",
    ]
    lines.extend(
        f"| {label} | {summary['alleles_by_category'][category]:,} |"
        for category, label in CATEGORIES.items()
    )
    lines.extend([
        "",
        "An allele can appear in more than one category. Included-variant assertions concern a "
        "larger genotype or haplotype. The detailed TSV retains those assertions and the raw "
        "ClinVar VCF fields. The gene table groups matches by the gene symbols supplied by "
        "ClinVar, so one allele may contribute to more than one gene.",
        "",
        "## Pathogenic and likely pathogenic germline classifications",
        "",
    ])
    candidates = [
        row for row in rows
        if {"pathogenic", "likely_pathogenic"}.intersection(row["categories"].split("|"))
    ]
    if candidates:
        lines.extend([
            "The condition column displays names aggregated in the ClinVar VCF. "
            "Use the linked record to check the condition-specific submissions and interpretation.",
            "",
            "| Allele | Genotype | Gene | ClinVar classification | Review | Reported condition | ClinVar |",
            "| --- | --- | --- | --- | --- | --- | --- |",
        ])
        for row in candidates:
            identifier = row["clinvar_variation_id"]
            link = f"[{identifier}]({row['clinvar_url']})" if row["clinvar_url"] else identifier
            stars = row["review_stars"]
            values = [
                f"{row['chrom']}:{row['pos']} {row['ref']}>{row['alt']}",
                row["gt"], row["GENEINFO"], row["CLNSIG"],
                f"{stars} stars" if stars != "" else row["CLNREVSTAT"],
                row["CLNDN"], link,
            ]
            lines.append("| " + " | ".join(map(markdown_cell, values)) + " |")
    else:
        lines.append("No called alternate SNP alleles matched these classifications in this release.")
    lines.extend([
        "",
        "[ClinVar classification documentation](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/) · "
        "[ClinVar review status documentation](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/)",
    ])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_outputs(vcf_path, out_dir, assembly, header, targets, matches, summary):
    rows = []
    gene_alleles = defaultdict(set)
    category_alleles = defaultdict(set)
    gene_category_alleles = defaultdict(set)
    matched_locus_set = {allele[:2] for allele in matches}
    with (out_dir / "annotated.vcf").open("w", encoding="utf-8") as vcf:
        write_header(vcf, header)
        for locus, columns in vcf_records(vcf_path, assembly):
            genotype, dosage = carried_alleles(columns)
            entries = []
            for alt, count in dosage.items():
                allele = (*locus, alt)
                for record in matches.get(allele, ()):
                    entries.append((alt, record))
                    rows.append({
                        "chrom": columns[0], "pos": locus[1], "ref": locus[2], "alt": alt,
                        "input_id": columns[2], "gt": genotype, "alt_dosage": count,
                        "clinvar_variation_id": record.variation_id,
                        "categories": "|".join(record.categories),
                        "review_stars": record.stars if record.stars is not None else "",
                        "clinvar_url": record.url,
                        **{key: record.fields.get(key, "") for key in CLINVAR_FIELDS},
                    })
                    for category in record.categories:
                        category_alleles[category].add(allele)
                    for gene in record.genes:
                        gene_alleles[gene].add(allele)
                        for category in record.categories:
                            gene_category_alleles[gene, category].add(allele)
            if entries:
                annotation = match_info(entries)
                columns[7] = annotation if columns[7] == "." else f"{columns[7]};{annotation}"
            vcf.write("\t".join(columns) + "\n")
    rows.sort(key=report_sort)
    write_tsv(out_dir / "clinvar_matches.tsv", (
        "chrom", "pos", "ref", "alt", "input_id", "gt", "alt_dosage",
        "clinvar_variation_id", "categories", "review_stars", "clinvar_url", *CLINVAR_FIELDS,
    ), rows)
    gene_rows = [
        {
            "gene": gene,
            "matched_alleles": len(alleles),
            **{category: len(gene_category_alleles[gene, category]) for category in CATEGORIES},
        }
        for gene, alleles in gene_alleles.items()
    ]
    gene_rows.sort(key=lambda row: (
        -(row["pathogenic"] + row["likely_pathogenic"]), -row["matched_alleles"], row["gene"],
    ))
    write_tsv(out_dir / "clinvar_gene_summary.tsv", ("gene", "matched_alleles", *CATEGORIES), gene_rows)
    summary.update({
        "carried_snp_alleles": len(targets),
        "matched_alleles": len(matches),
        "matched_loci": len(matched_locus_set),
        "clinvar_records": sum(map(len, matches.values())),
        "tsv_match_rows": len(rows),
        "matched_genes": len(gene_alleles),
        "pathogenic_or_likely_pathogenic_alleles": len(
            category_alleles["pathogenic"] | category_alleles["likely_pathogenic"]
        ),
        "alleles_by_category": {category: len(category_alleles[category]) for category in CATEGORIES},
    })
    (out_dir / "clinvar_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_report(out_dir / "clinvar_report.md", summary, rows)


def clinvar_metadata(path):
    metadata = {}
    with open_vcf(path) as stream:
        for line in stream:
            if not line.startswith("##"):
                break
            key, _, value = line[2:].strip().partition("=")
            if key in {"fileDate", "source", "reference"}:
                metadata[key] = value
    return metadata


def annotate(vcf, clinvar, out_dir, assembly, release=None):
    input_paths = {vcf.resolve(), clinvar.resolve()}
    if input_paths.intersection((out_dir / name).resolve() for name in OUTPUT_FILES):
        raise ValueError("An output path would overwrite an input VCF")
    header = []
    targets = set()
    record_count = 0
    for locus, columns in vcf_records(vcf, assembly, header):
        record_count += 1
        _, dosage = carried_alleles(columns)
        targets.update((*locus, alt) for alt in dosage)
    matches = load_matches(clinvar, assembly, targets)
    metadata = clinvar_metadata(clinvar)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = {
        "assembly": assembly,
        "clinvar_release": release or metadata.get("fileDate"),
        "clinvar_header": metadata,
        "input_vcf_records": record_count,
    }
    write_outputs(vcf, out_dir, assembly, header, targets, matches, summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--clinvar", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--assembly", choices=["GRCh37", "GRCh38"], required=True)
    parser.add_argument("--clinvar-release")
    args = parser.parse_args()
    try:
        annotate(args.vcf, args.clinvar, args.out_dir, args.assembly, args.clinvar_release)
    except (OSError, ValueError) as error:
        parser.exit(1, f"ClinVar annotation failed: {error}\n")


if __name__ == "__main__":
    main()
