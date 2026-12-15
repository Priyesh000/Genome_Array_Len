#!/usr/bin/env bash
set -euo pipefail
umask 077

project=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
nextflow_bin=${NEXTFLOW_BIN:-nextflow}
export NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
export PYTHONDONTWRITEBYTECODE=1
fixture=$(mktemp -d "$project/.deeper-smoke.XXXXXXXX")
trap 'rm -rf -- "$fixture"' EXIT
cd -- "$fixture"
mkdir -p pipeline/panels pipeline/scripts child mother father previous analysis
cp "$project/panels/evidence.json" pipeline/panels/
cp "$project"/deeper_{analysis.nf,nextflow.config} pipeline/
cp "$project"/scripts/{acmg_sf_tag,analyze_compound_hets,annotate_clinvar,assay_coverage,clinvar_delta,convert_to_vcf,rare_call_qc,tertiary_review,roh_upd,sex_check,trio_analysis,validate_build}.py pipeline/scripts/
cp "$project/scripts/assay_coverage_context.md" pipeline/scripts/

cp "$project/scripts/rank_neurodevelopment.py" pipeline/scripts/

PYTHONPATH=pipeline/scripts python3 "$project/tests/synthetic.py"

run() {
    "$nextflow_bin" -C pipeline/deeper_nextflow.config run pipeline/deeper_analysis.nf -ansi-log false \
        --input child/export.txt --matches analysis/clinvar_matches.tsv --vcf genotypes.grch38.vcf \
        --gnomad gnomad.tsv.gz --clinvar clinvar.vcf.gz --cytoband bands.txt.gz \
        --imprinted imprinted.tsv --acmg_sf acmg.tsv "$@"
}

run --outdir baseline
run --evidence evidence.json --sex male -resume --outdir family --genome_reference reference.fa --mother mother/export.txt --father father/export.txt \
    --previous_matches previous/clinvar_matches.tsv --previous_summary previous/clinvar_summary.json

python3 - <<'PY'
import hashlib
import json
from pathlib import Path

base = set("""sex_check.json sex_check.md compound_het_candidates.tsv compound_het_summary.json
neurodevelopment_ranked_variants.tsv neurodevelopment_ranking_summary.json rare_call_qc.json rare_call_qc.md
rare_call_qc_sites.tsv roh_segments.tsv roh_upd.json roh_upd.md clinvar_matches.acmg_sf.tsv acmg_sf_summary.json
acmg_sf_summary.md ranked_variants.tsv ranked_genes.tsv tertiary_review.json tertiary_review.md
assay_coverage.tsv assay_coverage.json assay_coverage.md""".split())
extra = set("""clinvar_delta.tsv clinvar_delta.json clinvar_delta.md trio_qc.json trio_qc.md
trio_plp_homozygous.tsv trio_compound_het_phase.tsv trio_upd_by_chromosome.tsv child.full_qc.json""".split())
for role in ("mother", "father"):
    extra.update([f"build_validation_{role}.json", f"{role}.full_qc.json",
                  f"sex_check_{role}.md", f"sex_check_{role}.json"])
for name, trio in [("baseline", False), ("family", True)]:
    root = Path(name)
    ranking = json.loads((root / "neurodevelopment_ranking_summary.json").read_text())
    assert ranking["ranked_rows"] == (2 if trio else 0)
    review = json.loads((root / "tertiary_review.json").read_text())
    assert (review["ranked_variants"], review["ranked_genes"], review["tiers"]) == (2, 1, {"P/LP": 2})
    assert review["pair_statuses"] == {"unphased_candidate": 1}
    published = base | (extra if trio else set())
    expected = published | set("""deeper_provenance.json deeper_nextflow_trace.tsv
                                  deeper_nextflow_report.html deeper_nextflow_timeline.html""".split())
    assert {p.name for p in root.iterdir()} == expected, list(root.iterdir())
    manifest = json.loads((root / "deeper_provenance.json").read_text())
    assert manifest["optional_steps"] == dict(clinvar_delta=trio, trio="trio" if trio else None)
    workflow_files = set("""deeper_analysis.nf deeper_nextflow.config analyze_compound_hets.py annotate_clinvar.py
                         rank_neurodevelopment.py tertiary_review.py rare_call_qc.py sex_check.py roh_upd.py acmg_sf_tag.py
                         assay_coverage.py assay_coverage_context.md""".split())
    if trio:
        workflow_files.update("clinvar_delta.py validate_build.py convert_to_vcf.py trio_analysis.py".split())
    assert set(manifest["workflow_files"]) == workflow_files
    assert set(manifest["outputs"]) == published
    for filename, record in manifest["outputs"].items():
        data = (root / filename).read_bytes()
        assert data and record == dict(sha256=hashlib.sha256(data).hexdigest(), size_bytes=len(data)), filename
    if trio:
        for key, path in {"genotypes.txt": "child/export.txt", "mother_genotypes.txt": "mother/export.txt",
                          "father_genotypes.txt": "father/export.txt", "reference.fa": "reference.fa",
                          "reference.fa.fai": "reference.fa.fai", "previous_clinvar_matches.tsv": "previous/clinvar_matches.tsv",
                          "previous_summary.json": "previous/clinvar_summary.json",
                          "current_summary.json": "analysis/clinvar_summary.json"}.items():
            assert manifest["inputs"][key]["sha256"] == hashlib.sha256(Path(path).read_bytes()).hexdigest(), key
        assert json.loads((root / "trio_qc.json").read_text())["mode"] == "trio"
    print(f"{name} published files and provenance verified")
PY

if run --outdir mismatch --sex female > mismatch.log 2>&1; then
    echo "Expected the child sex gate to fail" >&2
    exit 1
fi
grep -F 'SEX_CHECK (child): genotype pattern XY is not compatible with expected sex female' mismatch.log
echo "Synthetic supplemental Nextflow end-to-end test passed"
