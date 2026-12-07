# Mitochondrial analysis

Load this reference only for mitochondrial requests or mitochondrial result review. PipeVar runs mtDNA analysis alongside supported alignment-driven nuclear routes and publishes mitochondrial candidates separately.

## Eligibility

Enable with:

```text
--mito yes
```

Required route conditions:

- input includes BAM/CRAM alignment data;
- analysis is SNP-only (`--mode snp`) or supported combined analysis (omit `--mode`);
- `--mode sv` is not present; and
- long-read input does not use `--light yes`.

VCF-only and annotation-only inputs without an alignment cannot run mitochondrial analysis. Prepared annotated-SNV inputs require an alignment path for every participating sample. Direct prepared-input commands may supply the matching annotated TXT/VCF pair with `--bam`; typed annotated manifests carry the alignment per row. Prepared alignment-backed routes support short reads only.

## Short-read route

With `--type short`, PipeVar prepares mitochondrial reads and uses Mutect2 in mitochondrial mode. Supply the matching FASTA and `<reference>.fai`. A cached preparation task reuses an existing `<reference-basename>.dict` and complete BWA sidecars (`.amb`, `.ann`, `.bwt`, `.pac`, `.sa`), or creates missing files. A partial BWA index set is rebuilt as a complete set. The source reference directory is unchanged, and the generated dictionary also feeds nuclear GATK when selected.

Confirm the alignment and reference use compatible contig names and sequence content. Preparation selects reads already mapped to the resolved mitochondrial contig and realigns against the supplied whole-genome reference; it does not recover unmapped reads or use a shifted circular reference.

## Long-read route

With `--type ont` or `--type pacbio`, PipeVar uses a mitochondrial Clair3 route followed by postprocessing. It requires the reference FASTA index but not the short-read BWA sidecars or sequence dictionary.

The route uses the standard long-read caller, so `--light yes` is invalid because light mode selects NanoCaller.

## Mitochondrial contig

`--mito_contig` supplies the preferred alias and defaults to `chrM`. A shared resolver selects one identically named contig present in both the BAM/CRAM header and FASTA index, verifies equal lengths, and passes that name to preparation and calling. If the preferred name is absent, it considers `chrM`, `MT`, `M`, and `chrMT`.

Before launch, compare:

- FASTA `.fai` contigs;
- BAM/CRAM index contigs; and
- any supplied mitochondrial alias override.

Alias selection cannot rename contigs or fix a reference/alignment sequence mismatch. When multiple fallback aliases are shared, set `--mito_contig` to the intended name; the resolver rejects an ambiguous fallback.

## Annotation and prioritization

Both short- and long-read routes normalize and index the mitochondrial callset, annotate it with mitochondrial evidence sources, and create a prioritized TSV.

MITOMAP, MitImpact, t-APOGEE, and MitoTIP datasets are bundled in the annotation image. Annotation needs no external data paths or runtime network access. `--hmtvar_data` is deprecated and ignored with a warning; HmtVar remains explicitly unavailable.

Two threshold groups are applied sequentially while constructing `*.mito.prioritized.tsv`:

- initial call-quality filters: `--mito_min_vaf`, `--mito_min_depth`, and `--mito_min_alt_reads`; and
- secondary strict priority gates: `--mito_gui_min_af`, `--mito_gui_min_apogee2`, and `--mito_gui_min_mitotip`.

Rows must have caller `FILTER=PASS`, valid read/VAF metrics meeting QC floors, caller allele fraction strictly above `--mito_gui_min_af`, and either APOGEE2 or MitoTIP strictly above its threshold. Missing or nonfinite predictor scores do not satisfy that evidence arm. Raw and annotated outputs retain caller-filtered records for review. Despite the `gui` parameter names, priority thresholds act upstream; the report consumes the resulting table. Use [PARAMETERS.md](../../../../docs/PARAMETERS.md) for defaults and report non-default thresholds with the run command.

## Expected artifacts

Use [OUTPUTS.md](../../../../docs/OUTPUTS.md) for the exact contract. Typical mitochondrial artifacts include:

- normalized/indexed `*.mito.vcf.gz` and `.tbi`;
- short-read duplicate metrics;
- `*.mito.annotated.tsv`;
- annotated/indexed mitochondrial VCF; and
- `*.mito.prioritized.tsv` as the primary review table.

The mitochondrial prioritized table remains separate from nuclear `.prio.vcf` files. A supported combined HTML report may incorporate mitochondrial evidence, but do not infer that the nuclear VCF contains mtDNA candidates.

## Completion checks

1. Confirm the expected mitochondrial VCF and index exist and are nonempty.
2. Confirm annotation and prioritized TSV headers are present even when no candidates pass.
3. Check that the resolved contig matches the reference and input alignment.
4. Record both mitochondrial threshold groups and bundled resource provenance; report HmtVar unavailable.
5. Review warnings from preparation, caller, normalization, and annotation tasks.

Mitochondrial ranks and scores are evidence for expert review. Do not convert them into pathogenicity claims or diagnoses without independent clinical interpretation.
