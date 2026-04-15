# Snakemake pipeline TODOs

## Blocking

- [ ] REBC WGS coverage: generate a whole-genome coverage BED for hg38
  (e.g. UCSC chrom sizes minus gap regions, autosomes + X/Y only).
  The `rebc_coverage` rule is a placeholder that errors until this is done.

- [ ] Verify GENIE coverage positions are 1-based. The `genie_coverage_hg19`
  rule subtracts 1 to convert to BED 0-based — confirm this is correct by
  inspecting `genomic_information.txt` against a known region.

- [ ] Fix oncotree mapping in `scripts/gdc-uuid-oncotree.py`. The
  `oncotree_code` column is empty in REBC metadata — the script maps on
  `disease_type` but OncoTree `name` may not match GDC disease type strings.

## Future studies

- [ ] Add studies 3-5 (additional rule sets + manifest entries)
- [ ] Decide on coordinate convention and verify hg19/hg38 consistency
  across all studies
