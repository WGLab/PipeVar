# Clinical notes and phenotype extraction

PipeVar accepts either an HPO file (`--hpo`) or a clinical note (`--note`).
HPO files go straight to prioritization and need no note-extraction images,
models, or GPU. See the [phenotype-file format](INPUTS.md#phenotype-files).

Clinical notes are converted to HPO terms before prioritization. PhenoTagger
is the default extractor; PhenoGPT2 is an optional alternative requiring a GPU
and separately provided model directories.

## Use clinical notes with PhenoTagger

In a supported run command, replace the HPO argument with:

```text
--note /data/sample.note.txt
```

PhenoTagger's image includes its models. No PhenoGPT2 model paths or GPU flags
are needed. The [running guide](USAGE.md#oxford-nanopore-combined-analysis)
includes a complete clinical-note example.

## Prepare phenotype images

Standard setup prepares both phenotype-extraction images unless
`--skip-phenotype-images` is supplied. If you skipped them for an HPO run,
prepare them later from the repository root without repeating database setup:

```bash
bash scripts/prepare_phenotype_images.sh --profile=local_docker
```

For Singularity, choose a shared image destination:

```bash
bash scripts/prepare_phenotype_images.sh \
  --profile=local_singularity \
  --image-dir=/shared/pipevar/images
```

Use `--profile=slurm_singularity` for SLURM. This helper prepares both images,
including the optional PhenoGPT2 image. Docker preparation pulls both tags and
clears configured SIF paths. Singularity preparation validates the images,
stores checksum-named read-only SIFs, and records their absolute paths in
`nextflow.config`. Existing validated `*.current.sif` pointers are reused.
This command changes image settings, so preserve intentional local settings
before rerunning it.

For Singularity, configure temporary storage and caches before preparing
images if the runtime defaults lack space; see
[cache and temporary storage](#cache-and-temporary-storage). The manual
[one-time staging procedure](#one-time-sif-staging) also records source registry
digests.

## PhenoGPT2 and GPU execution

PhenoGPT2 is used for clinical notes only. A supported run requires:

```text
--phenotype_extractor phenogpt2
--GPU yes
--phenogpt2_model_host_path /absolute/versioned/new_model
```

Keep the supported batching defaults: `--phenogpt2_batch_size 1`,
`--phenogpt2_chunk_batch_size 1`, `--phenogpt2_max_forks 1`, and
`--phenogpt2_wc 0`. These values are enforced by input validation. Model
paths must resolve to complete existing directories; setup does not download
the PhenoGPT2 models.

With negation processing enabled, also provide:

```text
--phenogpt2_negation yes
--phenogpt2_negation_model_host_path /absolute/versioned/negation-model
--phenogpt2_embedding_model_host_path /absolute/versioned/embedding-model
```

`--phenogpt2_cache_host_path` optionally mounts a pre-created writable cache.
Model directories are mounted read-only. The configured backend adds `--nv` for
Singularity or `--gpus 1` for Docker. Scheduler GPU options come from
`--gpu_cluster_options`, whose default is `--gres=gpu:1`.

Keep model directories immutable and versioned. All paths must be available at
the same absolute location on every node that can execute the task.

## Pre-staging large phenotype-extraction images

PhenoGPT2 and PhenoTagger are large Docker images. Converting either image to
SIF during workflow launch can exceed the default pull timeout or temporary
filesystem capacity. The Singularity profiles accept pre-staged images without
changing the source Docker images:

```text
--phenogpt2_sif /shared/pipevar/images/phenogpt2_0.4_sha256-<digest>.sif
--phenotagger_sif /shared/pipevar/images/phenotagger_sha256-<digest>.sif
```

Both parameters are optional. Without them, PipeVar retains the module Docker
tags and lets Nextflow pull and convert the images. A supplied path is always
validated, even if that extractor is not selected: it must be absolute and
resolve to a readable regular file. PipeVar canonicalizes the path and passes a
properly encoded `file:///` URI to Singularity. Docker profiles reject SIF
parameters rather than silently pulling or ignoring a different image.

PipeVar allows two hours for remote Singularity pulls. Increasing the timeout
does not correct insufficient space, permissions, registry access, or a cache
that is not visible to compute nodes.

### Cache and temporary storage

Use a per-user shared location for Nextflow's reusable SIF cache and large
local scratch on the conversion host for Singularity's OCI cache and temporary
workspace:

```bash
export PIPEVAR_SHARED=/shared/users/YOUR_USERNAME/pipevar-containers
export PIPEVAR_SCRATCH=/local-scratch/YOUR_USERNAME/pipevar-singularity
export NXF_SINGULARITY_CACHEDIR="${PIPEVAR_SHARED}/nextflow-cache"
export SINGULARITY_CACHEDIR="${PIPEVAR_SCRATCH}/oci-cache"
export SINGULARITY_TMPDIR="${PIPEVAR_SCRATCH}/tmp"

mkdir -p "${NXF_SINGULARITY_CACHEDIR}" \
  "${SINGULARITY_CACHEDIR}" "${SINGULARITY_TMPDIR}" \
  "${PIPEVAR_SHARED}/images"
chmod 700 "${NXF_SINGULARITY_CACHEDIR}" \
  "${SINGULARITY_CACHEDIR}" "${SINGULARITY_TMPDIR}"
```

`NXF_SINGULARITY_CACHEDIR` must be visible at the same absolute path from the
Nextflow launch host and every SLURM compute node. Do not share a writable
runtime cache between users, and use filesystems that support atomic rename.
Check both free bytes and inodes before conversion. Reserve at least three times
the largest source-image size plus headroom in `SINGULARITY_TMPDIR`; a
15 GB source image, for example, needs at least 45 GB plus headroom. If the site
exposes Apptainer as `singularity`, use the corresponding
`APPTAINER_CACHEDIR` and `APPTAINER_TMPDIR` variables required by that runtime.

### One-time SIF staging

Resolve each mutable tag to a registry digest before staging. On a host with
Docker access, after pulling the images with the helper, record the digests:

```bash
docker image inspect --format '{{join .RepoDigests "\n"}}' \
  beoungl/docker_test:phenogpt2_0.4
docker image inspect --format '{{join .RepoDigests "\n"}}' \
  beoungl/docker_test:phenotagger
```

Pull each digest-qualified image to a unique temporary filename in the final
shared image directory. Set these variables to the recorded SHA-256 hex
values, without the `sha256:` prefix, before running the pull commands:

```bash
export PIPEVAR_PHENOGPT2_DIGEST=REPLACE_WITH_REGISTRY_SHA256_HEX
export PIPEVAR_PHENOTAGGER_DIGEST=REPLACE_WITH_REGISTRY_SHA256_HEX

singularity pull \
  "${PIPEVAR_SHARED}/images/.phenogpt2_0.4_sha256-${PIPEVAR_PHENOGPT2_DIGEST}.sif.partial" \
  "docker://beoungl/docker_test@sha256:${PIPEVAR_PHENOGPT2_DIGEST}"
singularity pull \
  "${PIPEVAR_SHARED}/images/.phenotagger_sha256-${PIPEVAR_PHENOTAGGER_DIGEST}.sif.partial" \
  "docker://beoungl/docker_test@sha256:${PIPEVAR_PHENOTAGGER_DIGEST}"
```

Validate each temporary image before publication:

```bash
singularity inspect "${PIPEVAR_SHARED}/images/.phenogpt2_0.4_sha256-${PIPEVAR_PHENOGPT2_DIGEST}.sif.partial"
singularity sif list "${PIPEVAR_SHARED}/images/.phenogpt2_0.4_sha256-${PIPEVAR_PHENOGPT2_DIGEST}.sif.partial"
sha256sum "${PIPEVAR_SHARED}/images/.phenogpt2_0.4_sha256-${PIPEVAR_PHENOGPT2_DIGEST}.sif.partial"
```

Repeat the checks for PhenoTagger. Confirm the final filename is unused, then
atomically rename the validated file on the same filesystem and make it
read-only:

```bash
mv "${PIPEVAR_SHARED}/images/.phenogpt2_0.4_sha256-${PIPEVAR_PHENOGPT2_DIGEST}.sif.partial" \
  "${PIPEVAR_SHARED}/images/phenogpt2_0.4_sha256-${PIPEVAR_PHENOGPT2_DIGEST}.sif"
chmod 0444 "${PIPEVAR_SHARED}/images/phenogpt2_0.4_sha256-${PIPEVAR_PHENOGPT2_DIGEST}.sif"
```

Stage PhenoTagger the same way. Never overwrite an existing SIF path: retain
the source registry digest, final SIF SHA-256, and `singularity inspect`
metadata, and use a new versioned path whenever contents change. This keeps
Nextflow `-resume` behavior auditable. Preserve `NXF_SINGULARITY_CACHEDIR` for
other containers that still use normal Nextflow caching.

## Changed models and resume

Use a fresh work directory whenever external model contents change. Mounted
model contents are outside normal Nextflow input staging. Keep models and SIFs
at immutable versioned paths.

See the [parameter reference](PARAMETERS.md#phenotype-extraction) for options,
the [installation guide](INSTALLATION.md) for execution environments, and the
[output guide](OUTPUTS.md#phenotype-outputs) for extracted HPO files.
