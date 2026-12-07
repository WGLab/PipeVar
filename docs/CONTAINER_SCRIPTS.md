# Container-resident PipeVar logic

Several PipeVar processes call project-specific scripts that are packaged in a
container rather than stored in this repository. Reviewers should treat the
container tag and command shown here as part of the biological implementation.

| Owner | Container | Container-resident entry points | Contract summary |
| --- | --- | --- | --- |
| `rankvar` | `beoungl/docker_test:rankvar_0.2.0` | `/opt/RankVar/RankVar.py`, `RankVar_nanocaller.py`, `normalize_gnomad_frequency.py` | ANNOVAR table, HPO and Phen2Gene evidence to `${sample}.rank_var.tsv`; applies GQ/AD, population-frequency and caller-specific depth controls. |
| `rankscore`, `rankscore_preannotated` | `beoungl/docker_test:rankscore_0.3.0` and `0.3.1` | `/rankscore/clinvar.sh`, `validate_preannotated_annovar_pair.py` | ANNOVAR evidence to `${sample}.rankscore_filtered.tsv` and `${sample}.clinvar.txt`; the preannotated route also validates TXT/VCF identity. |
| NGS/SNP/SV prioritization | `beoungl/docker_test:longphase_0.5.0` | `/assign_dom_or_rec*.py`, `/prio_gene_only.py`, `/clinvar_vcf_and_txt.sh`, `/rankscore_vcf_and_txt.sh`, `/rankvar_vcf_and_tsv.sh`, `/phenosv_vcf_and_tsv.sh`, `/filter_phenosv_vcf.py` | Ranked evidence plus phenotype to `${sample}.prio.vcf`, `${sample}.prio_gene.vcf`, and `${sample}.frequency_audit.tsv`. RF v3.7 uses threshold 0.1. One age-capable process serves single-sample and CSV inputs; single inputs pass a blank age. |
| LongPhase prioritization support | `beoungl/docker_test:longphase_0.5.0` | the same prioritization scripts above | Adds phased SNV/SV evidence. The same optional age field is passed in single and CSV modes. The caller retains `longphase_0.4.0` and LongPhase 1.7.3. |
| `mito_annotation`, `mito_prio` | `beoungl/docker_test:mito_annotation_0.5.0` | `/opt/mito/bin/annotate_mito_variants.py`, `/opt/mito/bin/prioritize_mito_variants.py` | Bundled MITOMAP/MitImpact/t-APOGEE/MitoTIP evidence to annotated TSV/indexed VCF and `${sample}.mito.prioritized.tsv`. Priority requires caller PASS, read/VAF QC, caller AF, and either predictor; HmtVar is unavailable. |

Some current tags are versioned, but none of the custom image references above
are content-addressed. Before changing one,
archive or vendor the invoked script sources, record the image digest, and run
variant-concordance tests. A container rebuild can change biological results
even when the Nextflow module is unchanged.

The RF v3.7 prioritization release uses threshold 0.1 and scikit-learn 1.5.2.
Its published image digest and source/model checksums are recorded in
[the release manifest](inheritance_rf_v3_7_manifest.json). Runtime sources are
preserved inside that image. The separately maintained local development suite
verifies real-model inference offline with a read-only container filesystem.
Its validation scripts are not required for runtime setup or execution.

## Host resources and runtime profiles

`annovar` and `annovar_sv` mount `--annovar_host_path` at `/annovar`.
`phenosv` mounts `--phenosv_host_path` at `/PhenoSV/train_data`.
Each consuming task checks that its host directory exists before constructing
the mount. Other tasks do not require these directories. The ANNOVAR directory
must contain the installed scripts and `humandb`; the PhenoSV directory must
contain the resources prepared by `setup.sh`.

PhenoGPT2 mounts its configured model directories read-only and its optional
cache read-write. Mount arguments are quoted to support spaces and apostrophes.
All four existing profiles retain their executor and GPU backend selections.

`setup.sh` downloads resources, then calls `update_bind_paths.sh` and
`update_profile.sh`. The same helpers can update configuration later without
downloading resources again. Resource paths are stored as absolute paths.

The local `docker_work` source tree is useful for reviewing script contracts;
it does not prove what is installed in a published image. The 2026-12-02
mitochondrial integration built `mito_annotation_0.5.0` locally as image ID
`sha256:759a4b92fcd394773bea39916954b7cbd6cd3d847acc7318e5d041d6101d34c5`.
All four installed scripts matched workspace SHA256 checksums, and 13 focused
annotation/prioritization tests passed with networking disabled. This is local
image evidence. The image was published on 2026-12-07 with manifest digest
`sha256:c0874b7ee49bea8ac2d9c9b766a0157af7aad4c7584a2bcdb939a3d1b378ad8c`.
GPU availability and complete
end-to-end biological concordance require separate runtime checks.

## Docker source audit notes

- `docker_work/html_report/Dockerfile` installs `python3-pip`, although its
  report script currently uses only the Python standard library and installs no
  packages with pip. Remove it only with a rebuilt-image smoke test.
- The reviewed PhenoSV and RankVar Dockerfiles install broad build and
  container-management packages. Their necessity cannot be established from
  the Nextflow commands alone, so package removal requires image build and
  representative runtime tests.
- Several custom images still use mutable tags. The local Dockerfiles and
  scripts therefore remain audit aids rather than proof of the published image
  contents; record image digests before changing or releasing them.
