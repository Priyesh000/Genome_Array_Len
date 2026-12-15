#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")/.."
: "${NEXTFLOW_BIN:?Set NEXTFLOW_BIN to the absolute standalone executable path}"
test -x "$NEXTFLOW_BIN"
d=$(mktemp -d "$HOME/arraylens-synthetic.XXXXXXXX")
echo "Test directory $d"
mkdir -p "$d/code"/{tests,scripts,panels,ai} "$d/run"
cp main.nf deeper_analysis.nf nextflow.config deeper_nextflow.config "$d/code/"
cp tests/{chain.sh,synthetic.py} "$d/code/tests/"
cp ai/isolation.py "$d/code/ai/"
cp scripts/{acmg_sf_tag,analyze_compound_hets,annotate_clinvar,assay_coverage,clinvar_delta,convert_to_vcf,rare_call_qc,tertiary_review,record_provenance,roh_upd,sex_check,trio_analysis,validate_build,rank_neurodevelopment}.py scripts/assay_coverage_context.md "$d/code/scripts/"
cp panels/evidence.json "$d/code/panels/"
docker run --rm --pull=never --network=none --read-only --log-driver=none \
    --cap-drop=ALL --security-opt=no-new-privileges --user "$(id -u):$(id -g)" \
    --memory=3g --memory-swap=3g --cpus=3 --pids-limit=512 \
    --tmpfs=/tmp:rw,exec,nosuid,nodev,size=512m \
    --mount "type=bind,src=$d/code,dst=/code,readonly" \
    --mount "type=bind,src=$NEXTFLOW_BIN,dst=/nextflow,readonly" \
    --mount "type=bind,src=$d/run,dst=/run-test" \
    -w /run-test arraylens-nextflow-base bash /code/tests/chain.sh
echo "RESULTS=$d/run/analysis"
