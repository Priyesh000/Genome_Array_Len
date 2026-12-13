#!/usr/bin/env python3
"""Install and verify PharmCAT with a local GRCh38 reference on macOS."""

import argparse
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request

VERSION = "3.4.0"
URL = f"https://github.com/PharmGKB/PharmCAT/releases/download/v{VERSION}/pharmcat-pipeline-{VERSION}.tar.gz"
SHA256 = "8b3f3fc559a80c00b2dc38ba1c9f617f2271060338a7ca550e4213381556e212"
WRAPPERS = ("pharmcat_pipeline", "pharmcat_vcf_preprocessor", "pharmcat")
POSITIONS = "pharmcat_positions.vcf.bgz"
FILES = (*WRAPPERS, "pharmcat.jar", "pcat/preprocess.py", "pcat/utilities.py", "pcat/common.py",
         POSITIONS, POSITIONS + ".csi", "pharmcat_positions.uniallelic.vcf.bgz",
         "pharmcat_positions.uniallelic.vcf.bgz.csi", "pharmcat_positions.vcf",
         "pharmcat_regions.bed", "requirements.txt")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
VCF = """##fileformat=VCFv4.2
##contig=<ID=chr10,length=133797422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSMOKE
chr10\t94761900\t.\tC\tT\t.\tPASS\t.\tGT\t0/0
chr10\t94781859\t.\tG\tA\t.\tPASS\t.\tGT\t0/1
chr10\t94842866\t.\tA\tG\t.\tPASS\t.\tGT\t0/0
"""


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def metadata(path):
    try:
        data = json.loads(path.read_text())
        return data if isinstance(data, dict) else {}
    except (FileNotFoundError, ValueError):
        return {}


def install_release(dest, force):
    stamp = ".release.json"
    release = metadata(dest / stamp)
    if (not force and release.get("tarball_sha256") == SHA256 and release.get("retrieved_utc")
            and all((dest / name).is_file() for name in FILES)
            and all(os.access(dest / name, os.X_OK) for name in WRAPPERS)):
        return release
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "release"
        archive = Path(tmp) / "release.tar.gz"
        with urllib.request.urlopen(URL, timeout=120) as response, archive.open("wb") as out:
            shutil.copyfileobj(response, out)
        if digest(archive) != SHA256:
            raise ValueError("PharmCAT tarball SHA-256 mismatch")
        if not hasattr(tarfile, "data_filter"):
            raise ValueError("Safe extraction requires Python with tarfile.data_filter (3.10.12+)")
        stage.mkdir()
        with tarfile.open(archive, "r:gz") as tar:
            tar.extractall(stage, filter="data")
        for name in FILES:
            if not (stage / name).is_file():
                raise ValueError(f"Missing release entry: {name}")
        for name in WRAPPERS:
            path = stage / name
            path.chmod(path.stat().st_mode | 0o111)
        release = dict(tarball_sha256=SHA256, retrieved_utc=datetime.now(timezone.utc).isoformat())
        (stage / stamp).write_text(json.dumps(release))
        backup = Path(tmp) / "previous"
        if dest.exists():
            dest.rename(backup)
        try:
            stage.rename(dest)
        except OSError:
            if backup.exists():
                backup.rename(dest)
            raise
    return release


def offline(*args, **kwargs):
    return subprocess.run(SANDBOX + list(map(str, args)), check=True, **kwargs)


def version_line(*args):
    output = offline(*args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    return next(iter(output.strip().splitlines()), "")


def check_tool(line, name):
    match = re.match(rf"^{name}(?: \(htslib\))? (\d+)\.(\d+)", line)
    if not match or tuple(map(int, match.groups())) < (1, 18):
        raise ValueError(f"Expected {name} >= 1.18, got {line!r}")


def verify_env(bin_dir):
    bcftools = version_line(bin_dir / "bcftools", "--version")
    check_tool(bcftools, "bcftools")
    check_tool(version_line(bin_dir / "bgzip", "--version"), "bgzip")
    offline(bin_dir / "python3", "-c", "import pandas, colorama, packaging")
    return bcftools, version_line(bin_dir / "python3", "--version")


def verify_reference(ref):
    for path in (ref, Path(str(ref) + ".gzi"), Path(str(ref) + ".fai")):
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty reference file: {path}")
    with Path(str(ref) + ".fai").open() as handle:
        lengths = dict(line.rstrip().split("\t")[:2] for line in handle)
    # ponytail: check assembly landmarks, without comparing every reference base.
    required = {f"chr{c}" for c in (*range(1, 23), "X", "Y")}
    if required - lengths.keys() or lengths.get("chr1") != "248956422":
        raise ValueError("Reference index lacks GRCh38 contigs or has the wrong chr1 length")


def build_reference(source, ref, bin_dir, threads):
    with tempfile.TemporaryDirectory(dir=ref.parent) as tmp:
        staged = Path(tmp) / ref.name
        partial = staged.with_suffix(".bgz.tmp")
        with partial.open("wb") as out:
            offline(bin_dir / "bgzip", "-@", threads, "-c", source, stdout=out)
        partial.rename(staged)
        offline(bin_dir / "samtools", "faidx", staged)
        verify_reference(staged)
        for suffix in ("", ".fai", ".gzi"):
            Path(str(staged) + suffix).replace(str(ref) + suffix)


def file_sizes(directory):
    return {str(p.relative_to(directory)): p.stat().st_size
            for p in directory.rglob("*") if p.is_file()}


def smoke(directory, dest, bin_dir, env):
    vcf = directory / "smoke.vcf"
    out = directory / "out"
    vcf.write_text(VCF)
    offline(bin_dir / "python3", dest / "pharmcat_pipeline", vcf, "-o", out, "-bf", "smoke",
            "-reporterJson", "-reporterHtml", env=env, cwd=directory)
    for name in ("report", "match", "phenotype"):
        path = out / f"smoke.{name}.json"
        if not path.is_file():
            raise ValueError(f"Missing smoke test result: {path}")


def setup(args, prefix):
    dest = prefix / f"pharmcat-{VERSION}"
    env_dir = prefix / "pharmcat-env"
    bin_dir = env_dir / "bin"
    env = dict(os.environ, PATH=str(bin_dir) + os.pathsep + os.environ.get("PATH", ""),
               BCFTOOLS_PATH=str(bin_dir / "bcftools"), BGZIP_PATH=str(bin_dir / "bgzip"))
    print("1. Checking Java", flush=True)
    java = version_line("java", "-version")
    match = re.search(r'version "(\d+)', java)
    if not match or int(match[1]) < 17:
        raise ValueError(f"Expected Java >= 17, got {java!r}")
    if not args.check:
        print("2. Checking pinned PharmCAT release", flush=True)
        release = install_release(dest, args.force)

    print("3. Checking conda environment", flush=True)
    recreate = args.force or not env_dir.exists()
    if args.check or not recreate:
        try:
            bcftools, python = verify_env(bin_dir)
        except (OSError, ValueError, subprocess.CalledProcessError):
            if args.check:
                raise
            recreate = True
    if recreate and not args.check:
        conda = (args.conda or os.getenv("CONDA_EXE") or shutil.which("conda")
                 or str(Path.home() / "miniconda3/bin/conda"))
        subprocess.run([conda, "create", "-y", "-p", str(env_dir), "--override-channels",
                        "-c", "conda-forge", "-c", "bioconda", "python=3.12", "bcftools>=1.18",
                        "htslib>=1.18", "samtools>=1.18", "pandas>=2.3.3", "colorama>=0.4.6",
                        "packaging>=24.1"], check=True)
        bcftools, python = verify_env(bin_dir)

    print("4. Checking local GRCh38 reference", flush=True)
    ref = dest / "reference.fna.bgz"
    manifest = dest / "SETUP.json"
    old = metadata(manifest)
    completed = False
    if args.check:
        verify_reference(ref)
    else:
        source = args.reference_fasta.resolve()
        info = source.stat()
        current = dict(**release, version=VERSION, tarball_url=URL, java_version=java,
                       bcftools_version=bcftools, python_version=python, conda_env=str(env_dir),
                       reference_source=str(source), source_mtime_ns=info.st_mtime_ns,
                       source_size=info.st_size, network_denied_steps=["prep", "smoke"])
        try:
            verify_reference(ref)
            ref_hash = digest(ref)
            reuse = (not args.force and old.get("reference_sha256") == ref_hash
                     and all(old.get(k) == current[k] for k in
                             ("reference_source", "source_mtime_ns", "source_size")))
        except (ValueError, FileNotFoundError):
            reuse = False
        if not reuse:
            manifest.unlink(missing_ok=True)
            build_reference(source, ref, bin_dir, args.threads)
            ref_hash = digest(ref)
        current.update(reference_sha256=ref_hash, reference_size=ref.stat().st_size)
        sizes = file_sizes(dest)
        helpers = old.get("prepared_files", {})
        current["prepared_files"] = helpers
        completed = (reuse and not recreate and current == old
                     and all(sizes.get(name) == size for name, size in helpers.items()))
        print("5. " + ("Reusing prepared positions" if completed else "Preparing positions offline"), flush=True)
        if not completed:
            manifest.unlink(missing_ok=True)
            offline(bin_dir / "python3", "-c",
                    "import sys; from pathlib import Path; sys.path.insert(0, sys.argv[1]); "
                    "import pcat; pcat.prep_pharmcat_positions(*map(Path, sys.argv[2:]))",
                    dest, dest / POSITIONS, ref, env=env, cwd=dest)
            current["prepared_files"] = {name: size for name, size in file_sizes(dest).items()
                                         if name in helpers or sizes.get(name) != size}
    if args.check or not completed or args.keep_smoke:
        if args.keep_smoke:
            args.keep_smoke.mkdir(parents=True, exist_ok=True)
            directory = Path(tempfile.mkdtemp(prefix="smoke-", dir=args.keep_smoke)).resolve()
            print(f"6. Running offline smoke test in {directory}", flush=True)
            smoke(directory, dest, bin_dir, env)
        else:
            print("6. Running offline smoke test", flush=True)
            with tempfile.TemporaryDirectory() as tmp:
                smoke(Path(tmp), dest, bin_dir, env)
    else:
        print("6. Reusing successful smoke test")
    if not args.check:
        print("7. Checking SETUP.json")
        if current != old or not manifest.exists():
            temp = manifest.with_suffix(".json.tmp")
            temp.write_text(json.dumps(current, indent=2) + "\n")
            temp.replace(manifest)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, default=Path("tools"))
    parser.add_argument("--reference-fasta", type=Path, default=Path("resources/hg38.fa"))
    parser.add_argument("--conda")
    parser.add_argument("--threads", type=int, default=4)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--force", action="store_true")
    mode.add_argument("--check", action="store_true")
    parser.add_argument("--keep-smoke", type=Path, metavar="DIR")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be positive")
    prefix = args.prefix.resolve()
    try:
        if not args.check:
            prefix.mkdir(parents=True, exist_ok=True)
        fd = os.open(prefix, os.O_RDONLY)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX)
            setup(args, prefix)
        finally:
            os.close(fd)
    except (OSError, ValueError, tarfile.TarError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"PharmCAT setup failed: {exc}\n")


if __name__ == "__main__":
    main()
