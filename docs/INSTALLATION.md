# PipeVar installation and setup

This guide covers software prerequisites, `setup.sh`, execution profiles,
container mounts, runtime resources, troubleshooting, and
reproducibility. Start with the shorter setup path in the
[root README](../README.md) if you only need a local first run.

## On this page

- [Prerequisites](#prerequisites)
- [Execution environments](#execution-environments)
- [What setup does](#what-setupsh-does)
- [Setup examples](#setup-examples)
- [Profiles and bind paths](#execution-profiles)
- [Optional clinical-note extraction and GPU setup](PHENOTYPE_EXTRACTION.md)
- [Runtime resources](#runtime-resource-model)
- [Troubleshooting](#troubleshooting)
- [Reproducibility](#reproducibility)

## Prerequisites

Provide the following before running PipeVar:

- Nextflow 24.10.6 or newer and Java 17 or newer; see the
  [verified compatibility matrix](NEXTFLOW_COMPATIBILITY.md);
- Docker or Singularity;
- SLURM only when using a cluster profile;
- a licensed ANNOVAR installation containing `annotate_variation.pl`;
- storage for downloaded annotation and phenotype resources; and
- an hg38 reference FASTA with the companion files required by the selected
  workflow.

ANNOVAR must be obtained through its
[registration and download process](https://www.openbioinformatics.org/annovar/annovar_download_form.php).

## Execution environments

PipeVar documentation targets containerized Linux execution. The repository
provides these configured environments:

| Host environment | PipeVar profile | Repository status |
| --- | --- | --- |
| Linux workstation or server with Docker | `local_docker` | Configured and documented |
| Linux workstation or server with Singularity | `local_singularity` | Configured and documented |
| Linux SLURM cluster with Singularity | `standard` or `slurm_singularity` | Configured and documented |
| macOS, Windows, or WSL | None | Not documented or verified |

“Configured and documented” means the profile exists in `nextflow.config`; it
is not a claim that every distribution or runtime version has been tested. The
repository records a maintainer-verified Nextflow and Java matrix in
[Nextflow compatibility](NEXTFLOW_COMPATIBILITY.md), but does not certify every
Linux distribution, container runtime, scheduler, CPU architecture, or GPU.
Operators should record these versions with every run.

Containers package most analysis tools, but Nextflow, Java, the container
runtime, filesystem mounts, and any scheduler still operate on the host.
Run Nextflow from a writable directory and ensure `NXF_HOME` is writable. Use
`local_docker` or `local_singularity` on a workstation; the `standard` and
`slurm_singularity` profiles require a working SLURM installation.
Parser behavior and verified version combinations are documented in the
[compatibility matrix](NEXTFLOW_COMPATIBILITY.md).

## What `setup.sh` does

Run `setup.sh` from the PipeVar repository root. The script:

1. validates that the configured ANNOVAR directory contains
   `annotate_variation.pl`;
2. downloads the hg38 ANNOVAR databases used by PipeVar;
3. downloads and extracts full or light PhenoSV resources;
4. downloads the Phen2Gene knowledge-base assets;
5. adjusts paths inside the downloaded PhenoSV resources;
6. records ANNOVAR and PhenoSV host paths in `nextflow.config`; and
7. replaces `profiles.standard` with the selected execution backend.

The downloaded ANNOVAR set includes refGene, cytoBand, ExAC 0.3, avsnp147,
dbNSFP 4.7a, gnomAD 4.1 exome/genome, ClinVar 2024-09-17, and GTEx v8 eQTL/sQTL
resources.

The script does not install Nextflow, Java, Docker, Singularity, SLURM, or
ANNOVAR itself. It also does not install a reference FASTA/index bundle, custom
ExpansionHunter catalog, optional HmtVar data, or PhenoGPT2 models and caches.
By default, it also prepares both clinical-note extraction images. HPO-only
runs can skip them with `--skip-phenotype-images`; see
[phenotype image preparation](PHENOTYPE_EXTRACTION.md#prepare-phenotype-images)
when adding clinical notes later.

## Setup examples

### Guided setup

```bash
bash setup.sh --skip-phenotype-images
```

These setup examples use HPO input and skip unused clinical-note images.
Omit `--skip-phenotype-images` when preparing clinical-note extraction too.
The guided flow prompts for resource locations, bind sources, and the execution
backend.

### Local Docker

```bash
bash setup.sh --non-interactive \
  --profile=local_docker \
  --annovar-dir=/data/annovar \
  --phenosv-dir=/data/PhenoSV_model \
  --skip-phenotype-images
```

### Local Singularity

```bash
bash setup.sh --non-interactive \
  --profile=local_singularity \
  --annovar-dir=/data/annovar \
  --phenosv-dir=/data/PhenoSV_model \
  --skip-phenotype-images
```

### SLURM with Singularity

```bash
bash setup.sh --non-interactive \
  --profile=slurm_singularity \
  --annovar-dir=/shared/annovar \
  --phenosv-dir=/shared/PhenoSV_model \
  --skip-phenotype-images
```

### Light PhenoSV resources

`light` is a positional setup argument:

```bash
bash setup.sh light --non-interactive \
  --profile=local_singularity \
  --annovar-dir=/data/annovar \
  --phenosv-dir=/data/PhenoSV_model \
  --skip-phenotype-images
```

This chooses the smaller PhenoSV resource bundle. Workflow light-mode behavior
is described in [Running PipeVar](USAGE.md#light-mode).

## Setup options

| Option | Meaning |
| --- | --- |
| `--non-interactive` | Use supplied values and defaults without prompts |
| `--profile=standard` | Configure the default SLURM/Singularity backend |
| `--profile=slurm_singularity` | Configure SLURM with Singularity explicitly |
| `--profile=local_singularity` | Configure local execution with Singularity |
| `--profile=local_docker` | Configure local execution with Docker |
| `--annovar-dir=<DIR>` | Existing ANNOVAR installation and database directory |
| `--phenosv-dir=<DIR>` | PhenoSV resource destination |
| `--annovar-bind=<DIR>` | Host bind source when it differs from the ANNOVAR install path |
| `--phenosv-bind=<DIR>` | Host bind source when it differs from the PhenoSV resource path |
| `--phenotype-image-dir=<DIR>` | Destination for validated PhenoGPT2 and PhenoTagger SIFs; defaults to `./containers` for Singularity |
| `--skip-phenotype-images` | Skip both phenotype-container pulls and leave existing SIF settings unchanged |

When bind options are omitted, their sources default to the corresponding
resource directories.

For clinical-note image locations, caches, and backend-specific preparation,
see [phenotype image preparation](PHENOTYPE_EXTRACTION.md#prepare-phenotype-images).

## Configuration changes and reruns

The setup script edits `nextflow.config`. Selecting a setup profile replaces
`profiles.standard`; it does not rewrite the separately named profile with the
same backend. For example, `--profile=local_docker` makes `standard` use local
Docker while leaving the named `local_docker` block intact.

Setup redownloads several resources on repeated runs. Treat rerunning it as a
configuration and download operation, not as a no-op. Keep a copy of intentional
local configuration changes before rerunning setup.

## Execution profiles

| Profile | Executor | Containers | Use case |
| --- | --- | --- | --- |
| `standard` | SLURM by repository default | Singularity | Default cluster configuration; setup can replace it |
| `slurm_singularity` | SLURM | Singularity | Explicit cluster execution |
| `local_singularity` | Local | Singularity | Workstation or single server |
| `local_docker` | Local | Docker | Docker-capable workstation or server |

Select a named profile with the Nextflow option `-profile`, for example
`-profile local_docker`. Complete runnable commands are provided in the
[root README](../README.md#3-run-one-sample-with-docker) and
[running guide](USAGE.md).

## Container bind paths

| PipeVar parameter | Container path | Purpose |
| --- | --- | --- |
| `--annovar_host_path` | `/annovar` | ANNOVAR installation and databases |
| `--phenosv_host_path` | `/PhenoSV/train_data` | PhenoSV model resources |

The host paths must exist wherever tasks execute. On a cluster, use identical
absolute paths on the submit and compute nodes. ANNOVAR paths are mounted only
for ANNOVAR tasks, and the PhenoSV path is mounted only for PhenoSV tasks;
unrelated routes do not require either resource directory.

## PhenoGPT2 and GPU execution

PhenoGPT2 is an optional clinical-note extractor. HPO input needs no extractor
models or GPU. For required models, GPU settings, negation, and caches, use the
[phenotype extraction guide](PHENOTYPE_EXTRACTION.md#phenogpt2-and-gpu-execution).

## Pre-staging large phenotype-extraction images

HPO-only setup can skip these images with `--skip-phenotype-images`. To prepare
images later or configure shared SIFs, follow
[phenotype image preparation](PHENOTYPE_EXTRACTION.md#prepare-phenotype-images).
Manual staging and storage requirements are in
[the staging reference](PHENOTYPE_EXTRACTION.md#pre-staging-large-phenotype-extraction-images).

<a id="cache-and-temporary-storage"></a>
<a id="one-time-sif-staging"></a>

The former cache and staging sections have moved to
[cache and temporary storage](PHENOTYPE_EXTRACTION.md#cache-and-temporary-storage)
and [one-time SIF staging](PHENOTYPE_EXTRACTION.md#one-time-sif-staging).

## Runtime resource model

PipeVar configures up to three retries. Many CPU and memory requests scale with
the retry attempt, while time limits remain fixed. LongPhase is intentionally
different: it keeps eight task CPUs across retries while its memory request
increases from 64 GB to 128 GB and then 256 GB. This avoids increasing
chromosome-level parallelism while recovering from an out-of-memory exit.
Local profiles retain these requests and do not automatically scale them down
for a workstation.

These are configured per-task allocations, not measured consumption or a
whole-run minimum. Local capacity must cover the largest tasks that Nextflow
runs concurrently. Disk requirements are not currently quantified; allow space
for references, downloaded databases, container images, published results, and
the Nextflow work directory.

Representative first-attempt allocations are:

| Workload | CPU | Memory | Time |
| --- | ---: | ---: | ---: |
| DeepVariant | 16 | 64 GB | 72 h |
| PhenoGPT2 | 16 by default | 64 GB | 12 h |
| Clair3 | 8 | 32 GB | 72 h |
| NanoCaller | 8 | 32 GB | 48 h |
| Manta | 4 | 32 GB | 48 h |
| CNVnator | 2 | 32 GB | 72 h |
| LongPhase | 8 | 64 GB | 24 h |
| ANNOVAR or repeat analysis | 1-2 | 16 GB | 12-72 h |
| Mitochondrial processes | 1-4 | 4-8 GB | 2-8 h |
| Final filters and reports | 1 | 4-8 GB | 1-8 h |

Use `--deepvariant_max_forks` to cap concurrent DeepVariant tasks on shared or
local systems. PhenoGPT2 defaults to one concurrent task.

Observed values from a supplied 30× example are kept separate from these
scheduler requests. See [Resources and 30× example benchmark](BENCHMARKS.md) for
the measurements, their limitations, and the metadata still needed for a
reproducible comparison.

## Troubleshooting

### Nextflow fails before parsing the workflow

Confirm that `java -version` reports Java 17 or newer and that Nextflow can
write to both the launch directory and `NXF_HOME`. An
`UnsupportedClassVersionError` reporting class-file version 61 with a runtime
maximum of 55 means Java 11 attempted to launch a Java-17 Nextflow build.

### Local runs try to submit to SLURM

The repository's `standard` profile uses SLURM by default. Select
`-profile local_docker` or `-profile local_singularity`, or intentionally replace
`standard` through setup.

### A SLURM task ignores the launcher's CPU or memory allocation

The `standard` and `slurm_singularity` profiles submit every Nextflow process
as its own SLURM child job. CPUs and memory requested by an `sbatch` launcher
job apply to the Nextflow orchestrator and are not inherited by those child
jobs. Configure compute resources with the matching process selector in
`nextflow.config`; LongPhase must be selected as `LONGPHASE_CALL`, not the
retired `LONGPHASE_PHASE` or `LONGPHASE_HAPLOTAG` names. Its task log prints the
effective request, phase/haplotag thread counts, and detected cgroup limit.
The enabled trace also records the scheduler job ID (`native_id`), attempt,
requested CPUs/memory, and peak RSS for comparison with `sacct`.

### Containers cannot see ANNOVAR or PhenoSV

Check the configured host paths and confirm that they exist on every execution
node. The profiles mount them at `/annovar` and `/PhenoSV/train_data`.

### A local task requests too many resources

Reduce task concurrency, set `--deepvariant_max_forks`, or use a scheduler with
appropriate capacity. A retry can request more CPU and memory than the first
attempt, except that LongPhase keeps CPU concurrency fixed and scales only
memory.

### A resumed PhenoGPT2 run uses changed models

See [changed models and resume](PHENOTYPE_EXTRACTION.md#changed-models-and-resume).

## Reproducibility

Published outputs remain compatible across the simplified refactor, but old
`-resume` state from `PipeVar_mito` or an earlier `PipeVar_simplified` workflow
graph is not compatible. Start a new run after upgrading from those graphs.

- The four vendored nf-core caller modules are locked in `modules.json`; do not
  edit files below `modules/nf-core`. PipeVar-specific output adaptation lives
  below `modules/local`.
- Record the PipeVar revision, command, profile, parameter values, reference and
  database versions, and container identifiers.
- Keep reference, ANNOVAR, PhenoSV, and PhenoGPT2 resources in immutable,
  versioned locations.
- Use `-resume` only when code, inputs, mounted resources, and containers are
  unchanged.
- Preserve the Nextflow report and trace, which are enabled by default.

The exact upstream revision, caller containers, retained output contracts, and
deferred Clair3 evaluation are documented in
[nf-core module provenance](NFCORE_MODULES.md).

Return to the [documentation map](../README.md#documentation) or continue with
the [input guide](INPUTS.md).
