# PipeVar

PipeVar is a Nextflow pipeline for rare-disease variant analysis. It uses a
patient's phenotype to prioritize candidate variants and genes from short-read
or long-read sequencing data.

You can start with aligned reads, existing variant calls, or prepared
annotations. From aligned reads, PipeVar can analyze small variants,
structural/copy-number variants, and repeats together and produce an HTML
report. Results are prioritized candidates for expert review.

## Choose your starting point

| You have | PipeVar does | Start here |
| --- | --- | --- |
| BAM/CRAM | Calls, annotates, and prioritizes variants | [Aligned-read examples](docs/USAGE.md#short-read-combined-analysis) |
| Existing VCF | Annotates and prioritizes supplied calls | [VCF example](docs/USAGE.md#existing-small-variant-vcf) |
| Prepared ANNOVAR annotations | Reuses a matching multianno TXT/VCF pair to prioritize candidates | [Prepared-annotation example](docs/USAGE.md#prepared-annovar-small-variants) |

Each sample needs phenotype information: Human Phenotype Ontology (HPO)
identifiers or a clinical note. The example below uses HPO identifiers directly.
For [clinical notes](docs/PHENOTYPE_EXTRACTION.md), PipeVar extracts HPO terms
before prioritization. Inputs and annotation resources must use hg38.

## Quick start

This example analyzes one short-read BAM using Docker. It includes small
variants, structural/copy-number variants, and repeat screening.

### 1. Prepare software and input files

You need:

- Linux, Docker, and a [supported Nextflow/Java combination](docs/NEXTFLOW_COMPATIBILITY.md).
- A licensed [ANNOVAR installation](docs/INSTALLATION.md#prerequisites).
- An hg38-aligned BAM with its `.bam.bai` index and the reference FASTA used
  for alignment, with its `.fai` index; see [input preparation](docs/INPUTS.md#reference-files).
- An HPO file containing one identifier per line, using terms appropriate for
  your sample. For example, `/data/sample.hpo.txt` could contain:

  ```text
  HP:0001250
  HP:0001263
  ```

Check [compute and storage requirements](docs/INSTALLATION.md#runtime-resource-model)
before setup. Use absolute paths for data and resources and a writable results
directory. Replace the example paths in both commands with your own.

### 2. Download resources and configure PipeVar

```bash
git clone https://github.com/WGLab/PipeVar.git PipeVar
cd PipeVar

bash setup.sh --non-interactive \
  --profile=local_docker \
  --annovar-dir=/data/annovar \
  --phenosv-dir=/data/PhenoSV_model \
  --skip-phenotype-images
```

Point `--annovar-dir` to your existing ANNOVAR installation and choose a
download directory for `--phenosv-dir`, which holds structural-variant scoring
resources. Setup downloads the required ANNOVAR databases and other analysis
resources, then updates paths and the default execution profile in
`nextflow.config`. It does not install host software, ANNOVAR, or the reference
genome.

HPO input bypasses clinical-note extraction, so `--skip-phenotype-images` skips
the extraction images. This example requires no GPU. See
[installation and setup](docs/INSTALLATION.md) for Singularity, SLURM, and setup
reruns.

### 3. Run one sample with Docker

```bash
nextflow run main.nf \
  -profile local_docker \
  --bam /data/sample.bam \
  --ref_fa /refs/hg38.fa \
  --hpo /data/sample.hpo.txt \
  --type short \
  --out_prefix sample \
  --output_directory /results/sample
```

`--type short` selects short reads; use `ont` or `pacbio` for those sequencing
technologies. Without `--mode`, PipeVar runs the small-variant,
structural/copy-number, and repeat analyses together. For a single analysis
branch, VCF input, or batch execution, use the
[running guide](docs/USAGE.md).

## Results and next steps

The example publishes these files directly into `/results/sample`:

| File | Use |
| --- | --- |
| `sample.variant_html_report.html` | Open first for candidate variants and repeat evidence |
| `sample.prio.vcf` | Ranked small and structural/copy-number variants for variant-level review |
| `sample.prio_gene.vcf` | Gene-ranked summary selecting the best candidate variant or pair per gene |

These are candidates for expert review, not a diagnosis. Other routes can
produce different files, and HTML reports depend on the selected route. See the
[output guide](docs/OUTPUTS.md) for the complete output descriptions.

For multiple samples, use a [CSV sample sheet](docs/INPUTS.md#choose-a-sample-sheet);
samples are analyzed independently. [Mitochondrial analysis](docs/USAGE.md#mitochondrial-analysis)
is optional and publishes a separate prioritized table.

## Documentation

| Task | Guide |
| --- | --- |
| Set up resources, Docker, Singularity, or SLURM | [Installation](docs/INSTALLATION.md) |
| Prepare files or sample sheets | [Inputs](docs/INPUTS.md) |
| Run other inputs or analyses, or resume a run | [Usage](docs/USAGE.md) |
| Use clinical notes or configure PhenoGPT2 | [Phenotype extraction](docs/PHENOTYPE_EXTRACTION.md) |
| Find options or published results | [Parameters](docs/PARAMETERS.md) · [Outputs](docs/OUTPUTS.md) |
| Understand the analysis or plan resources | [Workflow](docs/WORKFLOW.md) · [Nuclear figures](docs/PIPEVAR_NUCLEAR_FIGURES.md) · [Benchmarks](docs/BENCHMARKS.md) |

## Status and support

PipeVar 0.5.0 is under active development. Report reproducible problems through
the [GitHub issue tracker](https://github.com/WGLab/PipeVar/issues). Include the
PipeVar revision, command, profile, Nextflow version, reference build, and
relevant logs with patient information removed.

Maintainer references: [code map](workflow.md), [architecture](docs/ARCHITECTURE.md),
[runtime compatibility](docs/NEXTFLOW_COMPATIBILITY.md),
[nf-core provenance](docs/NFCORE_MODULES.md), and
[container scripts](docs/CONTAINER_SCRIPTS.md).
