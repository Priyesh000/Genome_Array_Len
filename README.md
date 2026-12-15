# ArrayLens

**GRCh38 SNP array annotation and review**

I built ArrayLens as a personal project to explore what a consumer SNP array export can tell me, which records match a particular ClinVar release and where the evidence runs out. It is intended for personal learning and noncommercial research. It is not intended for commercial products, clinical decisions or treatment advice.

Use it to trace a result back to a called allele, check annotation quality, compare releases or prepare questions for a qualified reviewer. A database match cannot establish a diagnosis or rule out disease. The optional AI drafts can contain mistakes. Always return to the underlying records.

## How the pieces fit together

```mermaid
flowchart LR
  A[Private array export] --> B[Core workflow]
  R[Local reference files] --> B
  B --> C[VCF and ClinVar matches]
  C --> D[Optional supplemental workflow]
  D --> E[Private evidence and QC]
  C --> E
  B --> F[Summary counts]
  F --> G{Request AI review?}
  G -->|No| H[Human review]
  G -->|Yes| I[Preview minimized request]
  I -->|Approve| J[Unverified AI draft]
  J --> H
  E --> H
```

Start with the core workflow. Add supplemental checks when you have the extra reference tables. You can stop after either stage. Both work without AI accounts, model weights or API keys.

## Deterministic analysis

For a fixed export, toolchain and reference release, these rules determine which records match. The workflow retains hashes so you can trace differences across runs.

```mermaid
flowchart TD
  A[Array coordinates and ClinVar rsIDs] --> B{GRCh38 corroborated?}
  B -->|No| C[Stop and inspect build evidence]
  B -->|Yes| D[Read FASTA bases and convert SNP calls]
  D --> E[Single-sample VCF and conversion QC]
  E --> F[Match chromosome, position, REF and called ALT]
  F --> G[ClinVar tables and summary]
  G --> H[Panel and coverage checks]
  G --> I[Rare-call and homozygosity checks]
  G --> J[Optional family and release comparisons]
  H --> L[Variant and gene ranking]
  I --> L
  L --> K[Private reports and provenance]
  J --> K
```

## Nondeterministic interpretation

Every role starts from the same restricted interface. Prior drafts never become input to another role. Choose a different provider for each role to mix local and remote work.

```mermaid
flowchart TD
  A[Five counts grouped into ranges] --> B[Choose research, analysis or report]
  X[Optional single reviewed gene or ClinVar ID] --> B
  B --> C[Preview prompt, model and destination]
  C --> D{Approve exact request?}
  D -->|No| E[Stop]
  D -->|Local default| F[Docker Desktop VM]
  F --> G[Network disabled, disposable llama.cpp worker]
  F -->|Optional live research| L[Model chooses a public research topic]
  L --> M[Restricted Europe PMC search]
  M --> N[PubMed, PMC and bioRxiv excerpts]
  N --> G
  D -->|External permission also given| H[Host HTTPS broker]
  H --> I[OpenAI, Gemini or Anthropic]
  G --> J[Private draft JSON]
  I --> J
  J --> K[Check against evidence before use]
```

For current publications, use [live research](ai/README.md#live-research) with the local model. A restricted tool fetches recent abstracts using a model-selected scientific topic. No sample data enters the query. A recognized source does not guarantee a correct claim. Treat preprints as preliminary.

Only the local path keeps inference on your machine. Remote requests disclose the previewed data to the selected provider. Even a single variant may be identifying. Keep input files, logs, previews, drafts and results private. Read [security and privacy](SECURITY.md) before using real data.

## Try it without personal data

Use macOS or Linux with Bash, Make, Python 3.10+, Java 21 and [Nextflow 25.10.2 standalone](https://github.com/nextflow-io/nextflow/releases/download/v25.10.2/nextflow-25.10.2-dist) on PATH as an executable named `nextflow`. The default workflows use Python's standard library. Initialize Nextflow before going offline.

```bash
nextflow -version
make test
```

The tests generate small synthetic exports and references, run both workflows, compare output and provenance, and verify that incompatible family input fails. Use `make unit` for Python alone. No model, API keys or real samples are needed.

## Input contract

Use UTF-8 tab-separated rows, one marker per line, with a commented header. Positions are one-based. Use chromosomes 1–22, X, Y and MT, uppercase single or paired A/C/G/T calls, and -- for missing calls. Supply a forward-strand export. Strand is assumed. The example only illustrates formatting.

```text
# rsid	chromosome	position	genotype
rs1	1	10001	AG
rs2	1	10002	--
```

The build check needs a ClinVar VCF declaring GRCh38, over 100 concordant shared rsIDs and more than 99% coordinate concordance. Review conversion_qc.json for skipped or ambiguous calls. FASTQ, BAM, sequencing VCF, other genome builds and strand conversion are outside this input contract.

## Run on your own array

From this checkout, create a new private working directory for each run. Reserve several GB for references and intermediate files. Obtain the [UCSC hg38 FASTA](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz) and [GRCh38 ClinVar VCF](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz) in advance. Keep versioned copies. The URLs change over time.

```bash
umask 077
ARRAYLENS="$PWD"
RUN=$(mktemp -d "$HOME/arraylens-run.XXXXXXXX")
cd "$RUN"
export NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
ARRAY=/absolute/path/to/export.txt
CLINVAR=/absolute/path/to/clinvar.vcf.gz
python3 "$ARRAYLENS/scripts/prepare_reference.py" /absolute/path/to/hg38.fa.gz hg38.fa
nextflow -C "$ARRAYLENS/nextflow.config" run "$ARRAYLENS/main.nf" \
  --input "$ARRAY" --reference "$PWD/hg38.fa" --clinvar "$CLINVAR" --outdir analysis
```

An existing uncompressed FASTA with adjacent .fai can be reused. The core workflow also accepts plain .vcf. Keep the default SAMPLE identifier. Inspect analysis/build_validation.json and conversion_qc.json before using genotypes.grch38.vcf, annotated.vcf, clinvar_matches.tsv, clinvar_gene_summary.tsv, clinvar_summary.json or clinvar_report.md. Keep provenance.json with the inputs to check hashes and runtime versions. Timings, paths, logs and timestamps can differ between runs.

## Supplemental analysis

In the same private directory use the same export, compressed ClinVar release and core results. Provide [hg38 cytobands](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz) and a local gzipped gnomAD v4.1 joint frequency table for the array's markers. The TSV columns are defined in [fetch_gnomad_af.py](scripts/fetch_gnomad_af.py). The bundled lookup panels include their source citations.

```bash
nextflow -C "$ARRAYLENS/deeper_nextflow.config" run "$ARRAYLENS/deeper_analysis.nf" \
  --input "$ARRAY" --clinvar "$CLINVAR" --genome_reference "$PWD/hg38.fa" \
  --cytoband /absolute/path/to/cytoBand.txt.gz --gnomad /absolute/path/to/sites.tsv.gz \
  --outdir supplemental
```

* Review rare-call QC, candidate pairs, runs of homozygosity, sex chromosome QC, secondary finding tags, assay coverage and deeper_provenance.json. The expected sex defaults to unknown.
* Supply `--evidence /path/panel.json` with a JSON object such as `{"TEST": {}}`. Only gene keys are used. The default panel is empty. The neurodevelopment_* tables sort panel matches by ClinVar review stars. Stars describe review status, without assigning personal risk.
* For an authorized family comparison add `--mother FILE` and/or `--father FILE` plus `--sex male` or `--sex female` for the index sample. For release comparison add `--previous_matches FILE` and optionally `--previous_summary FILE`.
* Optional PharmCAT and imputation require separate external software and reference panels. See `scripts/setup_pharmcat.py --help`, `scripts/fetch_imputation_panel.py --help` via Python and [configuration](deeper_nextflow.config). Both features default off.

Reference preparation can require network access. Use fetch_clinvar.py and fetch_cytoband.py separately before offline work. The optional gnomAD fetcher requires pysam with remote support. Its requests disclose marker regions to a third party. Use a public chip design in the four-column format with dummy calls or supply a precomputed local table. Never run online fetchers against private exports.

### Variant and gene ranking

The supplemental workflow runs `TERTIARY_REVIEW` automatically, even with an empty panel. Start with `tertiary_review.md` for the call-quality checks and shortlists. The machine-readable counts are in `tertiary_review.json`. All four outputs are included in `deeper_provenance.json`.

* `ranked_variants.tsv` has one row per matched GRCh38 chromosome, position, REF and ALT. It keeps unmatched gene annotations blank and merges duplicate records. It includes the genotype, classification, conditions, molecular consequence, ClinVar IDs, gnomAD data, copy model, strand warnings, ACMG screening tags, runs of homozygosity and same-gene pair statuses.
* `ranked_genes.tsv` has one row per annotated gene with a link by row number to its best allele. Counts use distinct alleles. A multi-gene allele contributes to each annotation, so summing gene counts can double count it. Coverage is blank for genes outside the coverage analysis. A covered position alone does not establish sensitivity to an allele.

Review order starts with direct pathogenic or likely pathogenic (P/LP) classifications, then conflicting, uncertain, risk, drug response, other, included-only, somatic-only and benign annotations. Conflicting records or mixed P/LP and benign or uncertain classifications go into the conflicting group. Within a group, higher [ClinVar review stars](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/), a single gene annotation and membership in the supplied panel take precedence, in that order. Missing stars sort after zero. Gene priority uses the best allele and the gene's own panel membership. More probes give no advantage. Equal `priority_group` values within a table indicate ties. The unique `rank` column orders ties by genomic location or gene symbol for reproducibility.

This is a review heuristic. It cannot estimate personal risk, validate a genotype or establish a diagnosis. The review flags every P/LP call for confirmation and highlights diploid two-copy calls with gnomAD PASS frequency below 0.1% and zero reference homozygotes. The threshold is a QC heuristic. Missing or filtered frequencies, copy count, pair status and ROH overlap never raise priority. Pair statuses come from the single-sample screen. Check any separate family results for phase evidence. [Array validation research](https://pubmed.ncbi.nlm.nih.gov/33589468/) illustrates why rare calls need independent verification.

## Optional AI

Follow the [AI guide](ai/README.md) for local, hybrid or remote drafts. Each role runs only on explicit request. No AI output feeds back into the workflows.

## Reproduce the linked synthetic run

The following optional integration test uses Docker Desktop and a local standalone Nextflow executable. It runs the core workflow, feeds the resulting files into supplemental analysis with synthetic parents and previous-release data, and verifies the handoff by hash. Build the test image before disconnecting. Use a clean checkout for the read-only source mount. The runner copies only test code and the workflow files into a temporary directory.

```bash
docker build -t arraylens-nextflow-base - < tests/Dockerfile
NEXTFLOW_BIN="$(command -v nextflow)" bash tests/offline.sh
```

Use the printed analysis directory as RESULTS in the [AI guide](ai/README.md). Preview and approve each local role separately. Expect 2,820 synthetic rows and 40 matched alleles. The model should receive only the ranges 1,000–9,999 and 10–99 for these two fields. The sample marker SYNTHETIC_CANARY should never appear in a prompt or draft. This test excludes optional PharmCAT and imputation.
