# MSK cBioPortal mutation-panel survey (2026-08-13)

Survey of 28 MSK-derived cBioPortal studies: which samples have mutation
data, which are genuine patient tumor biopsies (vs cfDNA / blood / models),
which studies clear 1,000 tumor patients, and what sequencing assay each
tumor sample was run on.

Ran live against `https://www.cbioportal.org/api` on 2026-08-13. All 28
studies downloaded cleanly (zero errors in the manifest) in ~3.5 minutes.

## Headline finding: cBioPortal's `sampleType` field is unusable

`/studies/{id}/samples` returns a `sampleType` field that looks like exactly
the normalized tumor/non-tumor vocabulary this analysis needs. It is not.
**It returns the constant string `"Primary Solid Tumor"` for 100% of samples
in all 28 studies** — including both clonal-hematopoiesis blood cohorts and
both ctDNA cohorts.

The first version of this pipeline was built around that field. It ran
without error and produced a clean-looking matrix in which 27 of 28 studies
were 100% tumor biopsy — including `msk_ctdna_vte_2024`, which is 5,567
ctDNA samples. Anything downstream of that field needs the same check.

What works instead: the studies' own sample-level clinical attributes.
`SAMPLE_CLASS` (the analyte: `Tumor` / `cfDNA`) is the decisive one but
exists in only 14/28 studies; `SAMPLE_TYPE` (site: `Primary` /
`Metastasis` / `Local Recurrence`) in 23/28; `SPECIMEN_TYPE` in 2/28. Five
studies publish none of the three, so their analyte is only recoverable from
the study description — those are curated by hand in
`cbio/config.py::STUDY_LEVEL_ANALYTE` with the evidence quoted inline.

## Results

23 of 28 studies qualify at ≥1,000 tumor-biopsy patients with mutation data.

Excluded: `msk_ch_2023` and `msk_ch_2020` (blood, clonal hematopoiesis),
`msk_ctdna_vte_2024` (ctDNA), `mds_mskcc_2020` (marrow), and
`nsclc_ctdx_msk_2022` (1,667 of 2,621 samples are cfDNA, leaving 690 tumor
patients).

160,965 tumor samples across the qualifying studies:

| assay | samples |
|---|---:|
| IMPACT468 | 85,477 |
| IMPACT410 | 37,717 |
| IMPACT505 | 16,686 |
| IMPACT341 | 10,974 |
| FoundationOne | 7,494 |
| IMPACT-HEME-400 | 2,384 |
| WES/WGS (no discrete panel) | 231 |
| ACCESS129 | 2 |

Per-study breakdown in `output/study_by_sequencing_strategy_matrix.csv`.

## Caveats that matter for the atlas

- **Cross-study duplication is severe and is not deduplicated here.** The
  240,634 sample rows collapse to 151,071 distinct sample IDs — **37%
  redundancy**, 123 overlapping study pairs. `msk_impact_50k_2026` alone
  contains 97% of `msk_met_2021`, 93% of `msk_impact_2017`, 98% of
  `pancan_mimsi_msk_2024`, 99% of `breast_msk_2025`. Do not sum the matrix.
  Relevant to [CMA-66](../2026-08-09-duplicate-patient-findings.md) and the
  full-atlas dedup plan.
- `sarcoma_msk_2022` and `sarcoma_mskcc_2022` are **two distinct studies**,
  not aliases as originally suspected: 7,494 samples on Foundation Medicine
  vs 2,138 on MSK-IMPACT. If this survey should be MSK-assay-only, drop the
  former.
- **Heme malignancies are treated inconsistently.** `heme_msk_impact_2022`
  (2,382 samples) is in; `mds_mskcc_2020` is out. Both are marrow/blood
  where the blood *is* the tumor — the split is driven purely by which study
  happens to publish `SAMPLE_CLASS`, not by biology. Needs a policy.
- **"Primary and metastatic only" is applied loosely.**
  `TUMOR_BIOPSY_CATEGORIES` also admits `tumor_recurrence` and
  `tumor_unspecified`. Tightening it drops ~7,900 samples, nearly all of
  them `sarcoma_msk_2022`.

## Layout

```
cbio/                  the pipeline (config.py holds every knob)
notebooks/             end-to-end notebook over the same functions
output/                three small summary tables — committed
Snakefile              optional wrapper around the two steps
PIPELINE.md            full pipeline docs: endpoints, classification, outputs
```

Two files are **gitignored, not committed**, both regenerable:
`metadata/` (~131 MB of raw API responses, 28 studies) and
`output/master_sample_table.csv` (25 MB, one row per sample).

## Rerunning

From this directory:

```bash
uv run --extra test python -m cbio.download_metadata          # ~3.5 min, needs network
uv run --extra test python -m cbio.classify_and_build_matrix  # seconds, offline
```

The second step is offline and idempotent — rerun it after changing any
threshold or category in `cbio/config.py`. Set `CBIO_METADATA_DIR` to keep
the bulk download outside the repo.
