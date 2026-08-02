# Snakemake pipeline TODOs

## Blocking

- [x] REBC WGS coverage: generate a whole-genome coverage BED for hg38
  (e.g. UCSC chrom sizes minus gap regions, autosomes + X/Y only).
  Implemented in `rebc_coverage` rule — downloads from UCSC at run time.

- [x] Verify GENIE coverage positions are 1-based. Confirmed: `Start_Position`
  and `End_Position` are 1-based closed intervals (MAF convention). The -1 on
  start and passthrough of end is correct for BED 0-based half-open output.

- [x] Fix oncotree mapping in `scripts/gdc-uuid-oncotree.py`. Now queries
  `cases.diagnoses.oncotree_id` from GDC directly, with a fallback mapping
  CSV (`workflow/oncotree_mapping.REBC.csv`) for projects GDC hasn't annotated.

## Methodology

- [ ] **Systematize `coverage_pad_bp` across studies (CMA-57).** One flat
  default (15bp) currently pads every panel-based study's coverage
  (AACR_genie, TCGA, FM) — shipped bundled into FM-AD onboarding (CMA-15) as
  an off-the-cuff estimate, not a reasoned number. Review whether padding
  should vary by assay/capture chemistry (AACR_genie's panels, TCGA's WXS
  designs, and FM's targeted panel are different capture chemistries),
  where a defensible per-design value would come from, and whether the
  mechanism (`pad_intervals`/`pad_intervals_grouped` in
  `src/cancer_mutation_atlas/intervals.py`) is being used correctly at its
  three call sites. See `workflow/README.md` → Coverage → "Intron padding".

## Future studies

- [ ] Add studies 3-5 (additional rule sets + manifest entries)
- [ ] Decide on coordinate convention and verify hg19/hg38 consistency
  across all studies
- [ ] **ALCHEMIST — assess the GDC WGS artifact filter (CMA-49).** ALCHEMIST is
  a GDC study, so it can reuse the shared `gdc_wgs_artifact_filter` config block
  and `apply_gdc_wgs_artifact_filters` (as REBC does) rather than a new filter.
  Before wiring an `alchemist_artifact_filter` rule, evaluate whether the REBC
  thresholds transfer: ALCHEMIST's assay (WGS vs WXS) and matched-normal status
  change how mismapping/recurrence behave. Validate driver retention and
  removed-set gene distribution the way CMA-40 did for REBC. See
  `notes/2026-06-30.md` and the comment in
  `scripts/gdc_download/ALCHEMIST_run.sh`.
