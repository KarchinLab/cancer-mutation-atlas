# cBioPortal MSK Mutation Panel Survey

Downloads metadata for 27 MSK-derived cBioPortal studies and builds a
study x sequencing-strategy count matrix of tumor-biopsy samples with
mutation data.

## What this does

1. **Download** (`cbio/download_metadata.py`) — for each study, pulls from
   the public cBioPortal REST API: study info, clinical attribute
   definitions, the full sample list (with cBioPortal's normalized
   `sampleType`), case (sample) lists, the sample IDs profiled for mutations,
   sample-level clinical data for a fixed set of attributes of interest, and
   per-sample gene panel assignment. Everything is written to
   `metadata/<study_id>/` as CSV/JSON/TXT.
2. **Classify + aggregate** (`cbio/classify_and_build_matrix.py`) — reads the
   downloaded metadata and:
   - flags samples with mutation data (step 1),
   - classifies every sample into `tumor_biopsy`, `pdx_xenograft`,
     `cell_line`, `cfdna_ctdna`, `normal`, `other_non_tumor`, or `unknown`
     (step 2),
   - drops studies with fewer than `MIN_TUMOR_PATIENTS` (default 1000,
     `cbio/config.py`) qualifying patients (step 3),
   - determines each remaining tumor sample's sequencing strategy /
     gene panel (step 4),
   - writes the final study x sequencing-strategy count matrix (step 5).

Outputs land in `output/`:

| file | contents |
|---|---|
| `master_sample_table.csv` | one row per sample, every study: raw sample-type fields, `tumor_category`, `has_mutation_data`, `sequencing_strategy` |
| `study_summary.csv` | per-study counts by category + pass/fail on the threshold |
| `excluded_studies.csv` | studies dropped at step 3, with why |
| `study_by_sequencing_strategy_matrix.csv` | **the final deliverable** — rows = qualifying studies, columns = sequencing strategy (gene panel / WES), values = tumor-biopsy-with-mutation-data sample counts |

## Running it

```bash
uv run --extra test python -m cbio.download_metadata          # ~3.5 min, needs network
uv run --extra test python -m cbio.classify_and_build_matrix  # seconds, offline
```

or via Snakemake: `uv run --extra workflow snakemake -j1 --forceall`, or open
`notebooks/mutation_panel_analysis.ipynb` and run all cells.

### Environment notes

This needs a normal, unrestricted internet connection to
`https://www.cbioportal.org`. It will **not** run inside network-sandboxed
environments that only allowlist specific domains.

**Live run status: completed 2026-08-13.** All 28 studies downloaded
cleanly — zero errors in `metadata/_download_manifest.csv` — in about 3.5
minutes total, not the 10–30 minutes originally estimated. No rate-limiting
was hit at the default `polite_delay`.

One thing worth knowing if the download step errors out:
- `gene-panel-data/fetch` is the authoritative source for sequencing
  strategy, but a small number of older/unusual studies may not expose a
  `MUTATION_EXTENDED` molecular profile in the expected shape. The code
  falls back to the `GENE_PANEL` clinical attribute, then to `"Unknown"`,
  and always records what happened per-study in the manifest — check
  `metadata/_download_manifest.csv` and the `sequencing_strategy` value
  `"Unknown"` in the master table before trusting a study's panel counts.

## Classification logic (step 2)

> **The cBioPortal `sampleType` field is unusable and is not used.** On the
> live API it returns the constant string `"Primary Solid Tumor"` for
> **100% of samples in all 28 of these studies** — including both
> clonal-hematopoiesis blood cohorts and both ctDNA cohorts. An earlier
> version of this pipeline trusted it and consequently classified every
> sample in 27 of 28 studies as a tumor biopsy. The field is still written
> to `master_sample_table.csv` as `api_sample_type_raw` so the claim above
> is auditable, but nothing reads it.

`classify_sample()` in `cbio/classify_and_build_matrix.py` instead uses the
study's own sample-level clinical attributes:

| attribute | meaning | available in |
|---|---|---|
| `SAMPLE_CLASS` | the analyte — `Tumor`, `cfDNA` | 14/28 studies |
| `SPECIMEN_TYPE` | collection method — `Biopsy`, `Resection`, `Cytology` | 2/28 studies |
| `SAMPLE_TYPE` | tumor site — `Primary`, `Metastasis`, `Local Recurrence`, `Unknown` | 23/28 studies |

Non-tumor analytes are matched first (so `"Primary Xenograft"` is a
xenograft, not a primary): `xenograft`/`pdx` → **pdx_xenograft**,
`cell line`/`organoid` → **cell_line**, `cfdna`/`ctdna`/`plasma` →
**cfdna_ctdna**, `normal`/`buccal`/`blood` → **blood_normal**. Remaining
samples are split by `SAMPLE_TYPE` into **tumor_primary**,
**tumor_metastasis**, **tumor_recurrence**, or — when known to be tumor
material but with no usable site call — **tumor_unspecified**.

`cbio/config.py::TUMOR_BIOPSY_CATEGORIES` controls which of those count
toward step 3's threshold and the final matrix. It defaults to all four
tumor categories; drop `tumor_recurrence` and `tumor_unspecified` from it
for the strictest reading of "only primary and metastatic."

### Study-level overrides

Five studies publish **none** of the three attributes, so no per-sample
signal exists at all. For these the analyte is a study-level fact taken from
the cBioPortal study description and recorded, with its evidence, in
`cbio/config.py::STUDY_LEVEL_ANALYTE`:

| study | assigned | basis |
|---|---|---|
| `msk_ch_2020` | `blood_normal` | "…mutations identified in **blood samples**" |
| `msk_ch_2023` | `blood_normal` | clonal hematopoiesis from **matched normals** |
| `msk_ctdna_vte_2024` | `cfdna_ctdna` | "…5,567 cancer patient **ctDNA** samples via MSK-ACCESS" |
| `mds_mskcc_2020` | `heme_marrow_blood` | myeloid neoplasm — marrow/blood, not a solid-tumor biopsy. **Judgment call** |
| `sarcoma_msk_2022` | `tumor_unspecified` | tumor tissue, but no primary-vs-met breakdown published |

`mds_mskcc_2020` and `heme_msk_impact_2022` are the two genuinely debatable
calls: in a myeloid neoplasm the marrow/blood *is* the tumor. `mds_mskcc_2020`
is currently excluded (no per-sample data at all); `heme_msk_impact_2022`
does publish `SAMPLE_CLASS=Tumor` + `SAMPLE_TYPE`, so it is included. If you
want heme malignancies out entirely, drop both from `STUDIES`.

## Interpreting the >=1000 threshold (step 3)

The request says "exclude any studies without at least 1000 **patients**
with tumor biopsy data." This pipeline applies the threshold to **patients
with at least one tumor-biopsy sample that also has mutation data**
(`n_tumor_biopsy_patients_with_mutation_data` in `study_summary.csv`),
since the whole analysis chain starts from "samples with mutation data" in
step 1. `study_summary.csv` also reports the looser
`n_tumor_biopsy_patients` count (tumor biopsies regardless of mutation
data) if you'd rather filter on that instead — swap which column
`classify_and_build_matrix.py`'s `passes_threshold` line uses if so.

## Known caveats / things to double check on a live run

- **Cross-study sample duplication is severe and is NOT deduplicated.**
  Summing the matrix double-counts heavily. Across the 28 studies the
  240,634 sample rows collapse to 151,071 distinct sample IDs — **37%
  redundancy**, with 123 overlapping study pairs. `msk_impact_50k_2026`
  alone contains 97% of `msk_met_2021`, 93% of `msk_impact_2017`, 98% of
  `pancan_mimsi_msk_2024`, and 99% of `breast_msk_2025`. Treat the matrix
  as per-study counts, not an additive total.
- `sarcoma_msk_2022` and `sarcoma_mskcc_2022` are **two distinct studies**,
  not aliases (confirmed on the live API): the former is 7,494 samples on
  the Foundation Medicine platform, the latter 2,138 on MSK-IMPACT.
- Gene panel IDs (`genePanelId`, e.g. `IMPACT341`, `IMPACT410`, `IMPACT468`,
  `IMPACT505`, `HEMEPACT_v4`, `ACCESS...`) are used verbatim as the
  "sequencing strategy" label in the final matrix — no renaming/grouping is
  applied. Group them yourself in `output/study_by_sequencing_strategy_matrix.csv`
  (e.g. all `IMPACT*` panels together) if you want a coarser view.
- A `null` `genePanelId` with `profiled=true` is labeled
  `"WES/WGS (no discrete gene panel)"` — this is cBioPortal's convention for
  "no targeted panel restriction," not necessarily literally WES; check
  `metadata/<study>/molecular_profiles.json`'s `description` field for the
  actual assay if you need to distinguish WES from WGS from panel-free
  targeted sequencing for a given study.
