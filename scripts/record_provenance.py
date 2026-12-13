"""Record the exact inputs, pipeline code and runtimes used for the analysis."""

import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path


def describe_file(path, source_name=None):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    description = {"sha256": digest.hexdigest(), "size_bytes": path.stat().st_size}
    if source_name:
        description["filename"] = source_name
    return description


def main():
    nextflow_version, sample_id, clinvar_release, reference_name, clinvar_name = sys.argv[1:]
    java = subprocess.run(["java", "-version"], capture_output=True, text=True, check=True)
    pipeline_files = (
        "main.nf", "nextflow.config", "convert_to_vcf.py",
        "annotate_clinvar.py", "validate_build.py", "record_provenance.py",
    )
    manifest = {
        "assembly": "GRCh38",
        "sample_id": sample_id,
        "clinvar_release_argument": clinvar_release or None,
        "inputs": {
            "genotype_export": describe_file(Path("source.txt")),
            "reference_fasta": describe_file(Path("reference.fa"), reference_name),
            "reference_index": describe_file(Path("reference.fa.fai"), f"{reference_name}.fai"),
            "clinvar_vcf": describe_file(Path("clinvar.data"), clinvar_name),
        },
        "pipeline": {filename: describe_file(Path(filename)) for filename in pipeline_files},
        "runtime": {
            "nextflow": nextflow_version,
            "python": platform.python_version(),
            "java": (java.stderr or java.stdout).strip(),
        },
    }
    Path("provenance.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
