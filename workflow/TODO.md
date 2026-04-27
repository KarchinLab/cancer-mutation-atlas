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

## Future studies

- [ ] Add studies 3-5 (additional rule sets + manifest entries)
- [ ] Decide on coordinate convention and verify hg19/hg38 consistency
  across all studies
