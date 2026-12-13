#!/usr/bin/env bash
set -euo pipefail
umask 077

project=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
if [[ -x "$project/tools/nextflow" ]]; then
    export NXF_HOME=${NXF_HOME:-"$project/tools/nxf-home"}
    nextflow_bin=${NEXTFLOW_BIN:-"$project/tools/nextflow"}
else
    nextflow_bin=${NEXTFLOW_BIN:-nextflow}
fi
export NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
fixture=$(mktemp -d)
trap 'rm -rf -- "$fixture"' EXIT
cd -- "$fixture"

python3 - <<'PY'
import gzip
from pathlib import Path

# A synthetic mitochondrial contig with the GRCh38 contig length.
with gzip.open("reference.fa.gz", "wt") as fasta:
    fasta.write(">chrM\n")
    for start in range(0, 16569, 50):
        fasta.write("A" * min(50, 16569 - start) + "\n")

with Path("export.txt").open("w") as source, gzip.open("clinvar.vcf.gz", "wt") as clinvar:
    source.write("# rsid\tchromosome\tposition\tgenotype\n")
    clinvar.write("##fileformat=VCFv4.2\n##reference=GRCh38\n##fileDate=20260101\n")
    clinvar.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for position in range(1, 102):
        genotype = "AG" if position == 1 else "AA"
        source.write(f"rs{position}\tMT\t{position}\t{genotype}\n")
        clinvar.write(f"MT\t{position}\t{position}\tA\tG\t.\t.\tRS={position};"
                      "ALLELEID=44;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;"
                      "GENEINFO=TEST:1;CLNDN=Test_condition\n")
    clinvar.write("MT\t1\t102\tA\tC\t.\t.\tRS=1;CLNSIG=Benign\n")
PY

python3 "$project/scripts/prepare_reference.py" reference.fa.gz reference.fa
"$nextflow_bin" run "$project/main.nf" -ansi-log false \
    --input export.txt --reference reference.fa --clinvar clinvar.vcf.gz --outdir results

python3 "$project/ai/review.py" results --provider openai --model preview --variant-row 1 > preview.txt
grep -q reviewed_clinvar_variation_id preview.txt
python3 - <<'PY'
import csv
import hashlib
import json
from pathlib import Path

results = Path("results")
assert (results / "build_validation.json").is_file()
evidence = json.loads((results / "build_validation.json").read_text())
assert evidence["coordinate_concordant_rsids"] == 101, evidence
assert evidence["inferred_build"] == "GRCh38", evidence
summary = json.loads((results / "clinvar_summary.json").read_text())
assert summary["matched_alleles"] == 1, summary
assert summary["alleles_by_category"]["pathogenic"] == 1, summary
assert summary["alleles_by_category"]["benign"] == 0, summary
assert "chrM\t1\trs1\tA\tG" in (results / "annotated.vcf").read_text()
with (results / "clinvar_matches.tsv").open() as matches:
    assert len(list(csv.DictReader(matches, delimiter="\t"))) == 1
provenance = json.loads((results / "provenance.json").read_text())
assert provenance["inputs"]["genotype_export"]["sha256"] == hashlib.sha256(Path("export.txt").read_bytes()).hexdigest()
for name in ("conversion_qc.json", "clinvar_gene_summary.tsv", "clinvar_report.md",
             "nextflow_trace.tsv", "nextflow_report.html", "nextflow_timeline.html"):
    assert (results / name).stat().st_size > 0, name
print("Synthetic Nextflow end-to-end test passed")
PY
