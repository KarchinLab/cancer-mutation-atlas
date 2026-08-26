# mds_iwg_2022 OncoTree mapping provenance

`workflow/oncotree_mapping.MDS_IWG.csv` is a checked-in human-review artifact,
not a mapping inferred by the workflow. It was extracted on 2026-08-25 from the
`mds_iwg_2022` sheet of `CMA Cancer Type Mappings.crosswalk.xlsx` supplied with
CMA-83. The CSV retains these reviewed sheet fields:

- `WHO_2016`
- the value after `MDS_TYPE=` in `context (MDS_TYPE)` (blank stays blank)
- `recommended_code`

All 46 reviewed rows are retained in their sheet order. The workflow requires
an exact reviewed `(WHO_2016, MDS_TYPE)` row for every sample whose WHO subtype
is present. The 87 of 3,323 source samples with no `WHO_2016` attribute use the
study-level cBioPortal `cancerTypeId: mds`, represented by OncoTree parent code
`MDS`; this is deliberately implemented as a visible fallback in the samples
rule rather than added to the human-reviewed CSV.
