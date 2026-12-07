# Variant report review preview

This is an isolated HTML candidate for design review. It does not change the
production renderer, Docker image, module inputs, or published workflow output.
Every example uses fabricated genes, coordinates and annotations. The populated
mitochondrial record is a hypothetical all-fields example, not a representative
biological finding.

## Open the examples

- [NGS: nuclear, mitochondrial and ExpansionHunter results](example-ngs.html)
- [Long reads: nuclear and NanoRepeat results, empty mitochondrial input](example-long.html)
- [No optional findings, with repeat producer warnings](example-empty.html)
- [Optional inputs not supplied](example-missing.html)
- [Malformed optional inputs](example-error.html)
- [80 rows visible without pagination](example-many.html)

Open these files in a browser directly. All styles, scripts and evidence are
embedded in each file; no server or internet connection is needed.

Screenshots of the NGS example: [gene/scenario](screenshots/ngs-gene.png),
[nuclear](screenshots/ngs-nuclear.png), [mitochondrial](screenshots/ngs-mito.png),
and [repeat expansions](screenshots/ngs-repeats.png). The long-read example also
has a [NanoRepeat screenshot](screenshots/long-repeats.png).

The five tabs preserve the existing Gene/Scenario default. Search includes
collapsed annotations. Every row is present initially; filtering is explicit.
Sort buttons work per table and keep missing values last. Evidence expands below
the selected row, preserving complete source values and records. Tabs support
Left/Right/Home/End focus movement and Enter/Space activation.

## Regenerate and verify

From the repository root:

```bash
python3 docs/variant-report-preview/make_examples.py
```

The Python and browser tests are preserved in the separate local development
workspace, outside this runtime repository. From that workspace, which must
retain access to the current preview assets, run:

```bash
python3 -m unittest discover -s tests/variant_report_preview -p 'test_*.py' -v
python3 tests/variant_report_preview/browser_check.py
```

To capture the four result tabs from the local development workspace:

```bash
python3 tests/variant_report_preview/browser_check.py \
  --screenshots docs/variant-report-preview/screenshots --screenshot-prefix ngs-
```

Generation and Python tests need only Python's standard library. Browser checks
also need a local Chrome executable. See the browser check's `--help` for its
options. The candidate renderer retains the production CLI argument names, but
is intentionally located outside the production image build context. Its local
CSS/JS sources are embedded during generation.

## Evidence rules

- `PRIO_MAX_SCORE` and gene-table `MAX_SCORE` are labelled **Scenario score**.
  Equal-priority compound pairs can use the mean; member records carry the same
  scenario score. Individual source scores remain separately labelled.
- Genotypes use an exact VCF sample-name match, or a disclosed sole-sample
  fallback. Unmatched multisample VCFs do not silently use the first sample.
  Missing GT never falls back to another FORMAT field.
- Mitochondrial rows are supplied prioritized records. The renderer does not
  reapply filtering. Current threshold metadata describes the upstream AND rule;
  an empty table does not imply no variants were detected. Support class remains
  a local annotation, not a clinical classification.
- Repeat results say **Flagged upstream**. ExpansionHunter logs and warnings
  do not count as findings. Its selected JSON does not provide machine-readable
  cutoffs, motifs or inheritance. NanoRepeat supplies its own strict `>` cutoff.
- SV summaries retain supplied type/interval/mate information. Full raw records
  remain available; missing coordinates and annotations are not inferred.
- Missing inputs, recognized zero-result inputs and unreadable inputs have
  distinct states. Missing values are displayed as `—`, never fabricated zeros.

## Review boundary

The authorized implementation stops at this working preview and its validation.
Review the examples before porting changes into
`docker_work/html_report/render_final_ngs_report.py` or building a candidate image.
Production adoption should verify image/script parity, render these same fixtures
inside a distinct candidate image, and retain the old image for rollback.
Upstream filtering, mitochondrial sample selection and enriched provenance are
separate work; this preview does not alter them.
