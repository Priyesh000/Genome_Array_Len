#!/usr/bin/env bash
# Run inside the disconnected test container in a fresh writable directory.
set -euo pipefail
umask 077
export HOME=/tmp NXF_HOME=/tmp/nxf NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
export PYTHONPATH=/code/scripts PYTHONDONTWRITEBYTECODE=1
python3 /code/ai/isolation.py
mkdir child mother father previous analysis
python3 /code/tests/synthetic.py
# Discard the mock core outputs used by the standalone supplemental smoke test.
mv analysis mock-analysis
mv genotypes.grch38.vcf mock.vcf
/nextflow -C /code/nextflow.config run /code/main.nf -ansi-log false \
  --input child/export.txt --reference reference.fa --clinvar clinvar.vcf.gz \
  --sample_id SYNTHETIC_CANARY --outdir analysis
/nextflow -C /code/deeper_nextflow.config run /code/deeper_analysis.nf -ansi-log false \
  --input child/export.txt --vcf analysis/genotypes.grch38.vcf --matches analysis/clinvar_matches.tsv \
  --gnomad gnomad.tsv.gz --clinvar clinvar.vcf.gz --cytoband bands.txt.gz \
  --imprinted imprinted.tsv --acmg_sf acmg.tsv --sex male --mother mother/export.txt \
  --father father/export.txt --genome_reference reference.fa --evidence evidence.json \
  --previous_matches previous/clinvar_matches.tsv --previous_summary previous/clinvar_summary.json \
  --outdir supplemental
python3 /code/ai/isolation.py
python3 - <<'PY'
from pathlib import Path
import json, hashlib
def read(name):
    return json.loads(Path(name).read_text())
assert read("analysis/clinvar_summary.json")["matched_alleles"] == 40
assert read("analysis/conversion_qc.json")["sample_id"] == "SYNTHETIC_CANARY"
assert read("supplemental/trio_qc.json")["mode"] == "trio"
review = read("supplemental/tertiary_review.json")
assert review["ranked_variants"] == 40 and review["ranked_genes"] == 2
assert review["tiers"] == {"P/LP": 2, "benign": 38}
inputs = read("supplemental/deeper_provenance.json")["inputs"]
for name in ["clinvar_matches.tsv", "genotypes.grch38.vcf"]:
    assert inputs[name]["sha256"] == hashlib.sha256(Path("analysis", name).read_bytes()).hexdigest()
print("Verified core-to-supplemental handoff and disconnected execution")
PY
