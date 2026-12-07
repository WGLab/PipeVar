# Running PipeVar

This guide explains how PipeVar chooses a workflow and provides examples beyond
the first local run in the [root README](../README.md).

## On this page

- [Choose a route](#how-pipevar-chooses-a-route)
- [Caller selection](#caller-selection)
- [Single-sample examples](#single-sample-examples)
- [Batch examples](#batch-examples)
- [Cluster execution](#cluster-example)
- [Light and targeted analysis](#light-mode)
- [Mitochondrial analysis](#mitochondrial-analysis)
- [Phenotype extraction](#phenotype-extraction)
- [Resume a run](#resume-a-run)

## How PipeVar chooses a route

Four choices determine the main route:

1. input: aligned reads, VCF, or prepared ANNOVAR annotations;
2. sequencing type: `short`, `ont`, or `pacbio` for aligned reads;
3. analysis: small variants, structural/copy-number variants, or combined; and
4. execution: one sample or a sample sheet.

`--mode snp` selects the small-variant branch. `--mode sv` selects the
structural/copy-number and repeat branch. Omitting `--mode` selects the supported
combined route for aligned reads.

Aligned-read users should always provide `--type short`, `--type ont`, or
`--type pacbio`; the configured default is `ont`. “Omit `--mode`” means the
option must not appear in the command—`--mode combined` is not valid.

`--type` also selects the bundled common-SV catalog for imported raw or
annotated SVs: use `--type short` for short-read calls. `ont`, `pacbio`, or
omitting `--type` selects the long-read catalog. A run uses one sequencing type
for all imported SV samples in its sample sheet.

### Common routes

| Input | Sequencing | Mode | Main result |
| --- | --- | --- | --- |
| Single BAM/CRAM | `short`, `ont`, `pacbio` | `snp`, `sv`, or omitted | Called and prioritized variants; combined routes add a report |
| Basic sample sheet with BAM/CRAM | `short`, `ont`, `pacbio` | `snp`, `sv`, or omitted | Per-sample batch results |
| Single VCF | `--type short` for short-read SVs; otherwise default `ont` | `--mode snp` or `--mode sv` required | Re-annotated and prioritized supplied calls |
| Basic sample sheet with VCF | `--type short` for short-read SVs; otherwise default `ont` | `--mode snp` or `--mode sv` required | Per-sample VCF analysis |

### Advanced typed and prepared-input routes

| Input | Sequencing | Mode | Main result |
| --- | --- | --- | --- |
| Typed sheet with `bam_ngs`/`cram_ngs` | `--type short`, `--type ont`, or `--type pacbio` | `snp`, `sv`, or omitted | Per-sample batch results |
| Typed sheet with `vcf_snv`/`vcf_sv` | `--type short` for short-read SVs; otherwise default `ont` | Do not supply; `input_kind` selects it | Per-sample VCF analysis |
| Prepared ANNOVAR small variants | Omit `--type` | `--mode snp` or omit `--mode` | Re-prioritized supplied annotations |
| Typed sheet with `annotated_snv` | `--type short` for short-read alignments or imported short-read SVs | Inferred from populated path columns; follow the input guide | Prepared evidence with optional structural/copy-number and repeat branches |

Detailed file requirements are in the [input guide](INPUTS.md).

## Caller selection

| Data | Default small-variant caller | Light small-variant caller | Structural/copy-number analysis | Repeat analysis |
| --- | --- | --- | --- | --- |
| Short read | DeepVariant | GATK HaplotypeCaller | Manta and CNVnator | ExpansionHunter |
| Oxford Nanopore | Clair3 | NanoCaller | Sniffles | NanoRepeat |
| PacBio | Clair3 | NanoCaller | Sniffles | NanoRepeat |
| Existing VCF | Supplied calls | Not applicable | Supplied calls | Requires an alignment |

## Single-sample examples

### Short-read combined analysis

After [installation and resource setup](INSTALLATION.md), run from the
repository root. Replace the example paths with absolute paths to your indexed
hg38 alignment/reference, HPO file, and writable output directory.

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

Omitting `--mode` runs small-variant, structural/copy-number, and repeat analysis.
Open `/results/sample/sample.variant_html_report.html` first; see the
[output guide](OUTPUTS.md) for the prioritized VCFs and other published files.

### Oxford Nanopore combined analysis

```bash
nextflow run main.nf \
  -profile local_singularity \
  --bam /data/sample.ont.bam \
  --ref_fa /refs/hg38.fa \
  --note /data/sample.note.txt \
  --type ont \
  --out_prefix sample_ont \
  --output_directory /results/sample_ont
```

Use `--type pacbio` for a PacBio aligned-read input.

<a id="small-variants-only"></a>

### Small-variant branch

Short-read alignments also run ExpansionHunter repeat screening with
`--mode snp`. This branch does not create the combined HTML report.

```bash
nextflow run main.nf \
  -profile local_docker \
  --bam /data/sample.bam \
  --ref_fa /refs/hg38.fa \
  --hpo /data/sample.hpo.txt \
  --type short \
  --mode snp \
  --out_prefix sample_snp
```

### Structural/copy-number variants and repeats

```bash
nextflow run main.nf \
  -profile local_docker \
  --bam /data/sample.bam \
  --ref_fa /refs/hg38.fa \
  --hpo /data/sample.hpo.txt \
  --type short \
  --mode sv \
  --out_prefix sample_sv
```

### Existing small-variant VCF

```bash
nextflow run main.nf \
  -profile local_docker \
  --vcf /data/sample.vcf \
  --ref_fa /refs/hg38.fa \
  --mode snp \
  --hpo /data/sample.hpo.txt \
  --out_prefix sample_vcf
```

### Prepared ANNOVAR small variants

```bash
nextflow run main.nf \
  -profile local_docker \
  --annotated_snv yes \
  --annovar_txt /data/sample.hg38_multianno.txt \
  --vcf /data/sample.hg38_multianno.vcf \
  --hpo /data/sample.hpo.txt \
  --out_prefix sample_annotated
```

## Batch examples

### Basic sample sheet

```bash
nextflow run main.nf \
  -profile local_docker \
  --input_csv /data/samples.csv \
  --bam true \
  --note no \
  --ref_fa /refs/hg38.fa \
  --type short \
  --output_directory /results/batch
```

`--note no` means `note_path` contains HPO files. Omit it when `note_path`
contains clinical notes.

### Typed sample sheet

```bash
nextflow run main.nf \
  -profile local_singularity \
  --input_csv /data/samples.csv \
  --ref_fa /refs/hg38.fa \
  --type short \
  --output_directory /results/batch
```

Do not add `--bam true` or `--vcf true`; each row's `input_kind` identifies the
input. See [Input guide](INPUTS.md#typed-sample-sheet) for schemas and examples.

## Cluster example

The named SLURM profile uses Singularity:

```bash
nextflow run main.nf \
  -profile slurm_singularity \
  --input_csv /shared/batch/samples.csv \
  --ref_fa /shared/references/hg38.fa \
  --type ont \
  --output_directory /shared/results/batch
```

Host resource and model paths must be visible at the same absolute locations on
the submit and compute nodes. See [Installation and setup](INSTALLATION.md).

## Light mode

Set `--light yes` with the documented small-variant branch (`--mode snp`):

- short reads use GATK HaplotypeCaller instead of DeepVariant;
- long reads use NanoCaller instead of Clair3; and
- PhenoSV uses its light configuration where applicable.

Use the default full configuration for combined analysis.

## Targeted analysis and gene restriction

`--target yes` builds phenotype-ranked regions from the top Phen2Gene results
and restricts supported small-variant calling or annotation. Change the number
of retained genes with `--phen2gene_filter`; the default is `500`.

Use `--gene` to restrict final prioritization to comma-separated symbols or a
one-symbol-per-line file. Typed `annotated_snv` input does not support targeted
region construction.

## Mitochondrial analysis

Enable mitochondrial analysis with `--mito yes` for BAM/CRAM input. It is
supported with `--mode snp` or an omitted mode, but not with `--mode sv`.
Long-read mitochondrial analysis is not supported with `--light yes`.

Both routes require the supplied FASTA and its `.fai` index. Short-read runs
reuse existing dictionary and BWA sidecars or prepare missing files once in a
cached task without changing the source reference directory. Annotation uses
datasets bundled in the image; no extra annotation paths or analysis-time
network access are needed.

Both routes produce normalized calls, full annotations, and a prioritized table
separate from the nuclear prioritized VCF. Prioritization requires caller
`PASS`, the configured read/VAF QC floors and priority AF threshold, and either
APOGEE2 or MitoTIP support. Combined routes include these candidates in the HTML
report; SNP-only routes retain the standalone mitochondrial outputs.

```bash
nextflow run main.nf \
  -profile local_docker \
  --bam /data/sample.bam \
  --ref_fa /refs/hg38.fa \
  --hpo /data/sample.hpo.txt \
  --type short \
  --mito yes \
  --out_prefix sample
```

## Phenotype extraction

Direct HPO input uses `--hpo`. Clinical-note input uses `--note` and defaults to
PhenoTagger.

HPO input bypasses both note extractors. For image preparation, clinical-note
examples, and optional PhenoGPT2 models/GPU settings, use the
[phenotype extraction guide](PHENOTYPE_EXTRACTION.md).

## Resume a run

Add `-resume` when code, inputs, parameters, containers, and mounted resources
are unchanged:

```bash
nextflow run main.nf \
  -resume \
  -profile local_docker \
  --bam /data/sample.bam \
  --ref_fa /refs/hg38.fa \
  --hpo /data/sample.hpo.txt \
  --type short \
  --out_prefix sample
```

Nextflow options such as `-resume` and `-profile` use one hyphen. PipeVar
parameters use two.

Continue with the [parameter reference](PARAMETERS.md), [workflow guide](WORKFLOW.md),
or [output guide](OUTPUTS.md).
