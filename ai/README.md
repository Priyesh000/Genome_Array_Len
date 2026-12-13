# Reviewed AI drafts

Run these examples from the checkout root. Set RESULTS to the private analysis directory from the main workflow. The roles research, analysis and report are separate one-shot prompts. Research suggests questions for a human to verify. The model has no browser or shell. Optional live research uses one restricted search tool.

## Local default

Use a trusted local Docker Desktop Linux VM on macOS or Linux with at least 6 GiB available for the worker plus VM overhead. Run `make isolation` on that Desktop context for a synthetic runtime check. Use the default local builder. Prepare a small trusted GGUF instruct model with a compatible embedded chat template. Verify its checksum against the publisher. Building needs network access for Python and compiler dependencies. The build context includes only worker code and its Dockerfile. At inference the launcher streams the model into anonymous worker memory. No weight file is mounted or copied into the image. Allow room for weights, context and runtime overhead within 6 GiB.

```bash
RESULTS=/absolute/path/to/analysis
cp /absolute/path/to/instruct.gguf ai/model.gguf
docker build -t arraylens-local ai
IMAGE=$(docker image inspect arraylens-local --format '{{.Id}}')
python3 ai/review.py "$RESULTS" --role analysis --model "$IMAGE"
```

Inspect the preview privately. Repeat the same command with `--approve DIGEST` using the printed digest. This binds the request to the image ID, GGUF checksum, role and projected fields. The launcher checks the local Desktop daemon, never pulls at inference, and fails closed without a supported VM. See [sandbox.py](sandbox.py). A missing model, insufficient memory, unsupported template or a five-minute timeout can fail inference.

For a small functional test use [Qwen2.5 0.5B Instruct Q4_K_M](https://huggingface.co/Qwen/Qwen2.5-0.5B-Instruct-GGUF/tree/9217f5db79a29953eb74d5343926648285ec7e67) as ai/model.gguf. Its SHA-256 is `74a4da8c9fdbcd15bd1f6d01d621410d31c6fc00986f5eb687824e7b93d7a9db`. This small model can hallucinate or truncate text. Test the plumbing with synthetic data and independently verify every claim.

## Live research

Use the local image and RESULTS from above. Add `--live-research` to any local role.

```bash
python3 ai/review.py "$RESULTS" --model "$IMAGE" --role research --live-research
```

Review the policy and repeat with `--approve DIGEST`. Approval covers a single run, including the model's choice of public topic and all three searches. You do not need to choose papers. The digest covers the allowed search policy and original prompt. Live results can change. The exact final inference prompt and retrieved source metadata are stored with the draft.

1. A new, network-disabled worker sees only the role and scientific topic menu. It selects one of ClinVar interpretation, array genotyping, validation, population frequency, inheritance, coverage or pharmacogenomics. It never sees the sample or a prior draft.
2. The host sends fixed HTTPS searches to [Europe PMC](https://europepmc.org/) for recent PubMed, PubMed Central and bioRxiv records. The service sees your IP, timing and a generic topic. No arbitrary search string, identifier or URL is forwarded. The tool does not follow links, redirects or instructions from abstracts.
3. The host validates source type, record ID and publication date. It keeps at most one dated title and abstract excerpt per collection, labels bioRxiv preprints and constructs record links from validated IDs. Timeouts appear under `literature.source_status`. A run without usable records fails.
4. A separate offline worker gets the excerpts and minimized case context. It cannot make another request. Use `literature.records` for source links and compare any claimed citation against the actual publication. The tool retrieves excerpts, not full papers. The model can misread a source or cite a record that does not exist.

Live research cannot be combined with cloud inference or `--allow-external`. Omit the live flag to stay offline. Additional scientific collections require an explicit reviewed adapter and tests. Do not grant raw web access to cover unknown journals.

## Evidence selection

By default the only sample data is five counts grouped into powers of ten, with zero through nine in one bucket. To include a single gene add `--gene-row 3`, or use `--variant-row 3` for a ClinVar variation ID. Rows count from 1 after the header of clinvar_matches.tsv. Inspect the row locally before choosing. Multi-gene rows cannot be used for gene selection. Review the new preview. No raw genotype, zygosity, narrative, sample name, path, family or prior draft is forwarded. Treat even a single selected ID as sensitive.

## Hybrid and remote use

Choose a provider separately for each role. For example, keep variant analysis local and request an aggregate-only remote report. Roles do not automatically exchange data. For fully remote work select a provider on each invocation. Previewing needs no credentials or Docker. Each approved remote request leaves the machine and may incur charges.

```bash
python3 ai/review.py "$RESULTS" --role report --provider openai --model MODEL_ID
```

Replace MODEL_ID with an available bare model ID. Provide the corresponding key through a private environment variable only for the approved invocation. Repeat the preview command with **both** `--approve DIGEST --allow-external`. Any change to the request requires another preview. There is no fallback to another provider.

| Provider | Key variable | API |
| --- | --- | --- |
| openai | OPENAI_API_KEY | [Responses](https://platform.openai.com/docs/api-reference/responses/create) |
| anthropic | ANTHROPIC_API_KEY | [Messages](https://docs.anthropic.com/en/api/messages) |
| gemini | GEMINI_API_KEY | [GenerateContent](https://ai.google.dev/api/generate-content) |

The host broker in [providers.py](providers.py) uses fixed HTTPS destinations. To integrate a different provider or SDK, add a reviewed adapter there and tests for the exact outbound request. Keep secrets out of previews and worker images. Disable SDK telemetry, automatic tools, redirects and retries. Model-specific options and policies vary.

Private draft JSON includes the request and unverified response. Open as plain text. The same request cannot overwrite an existing draft. An interrupted or failed run can leave an empty reservation file. Check provider status before removing that empty file and retrying.
