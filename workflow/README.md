# Workflow for creating the Cancer Mutation Atlas

This snakemake workflow processes already-downloaded datasets into the CMA.

## Setup

The base directory should be laid out like this:

```text
<base_dir>
├── data
│   ├── AACR_genie/       # GENIE release files (data_mutations_extended.txt, etc.)
│   └── REBC/             # MuTect2 VCFs downloaded from GDC
├── Manifests
│   └── gdc_manifest.REBC.txt
└── tools
    ├── liftOver, hg19ToHg38.over.chain.gz, hg38.fa, hg38.fa.fai
    └── hotspots_v2.xls
```

`scripts/gdc_download/` has sbatch scripts for the GDC downloads (often need to
be re-run). Additional studies (ALCHEMIST, CPTAC, FM, TCGA) have download
scripts in that directory but are not yet wired into the Snakefile.

Install reference tools and the Cancer Hotspots XLS in one step:

```bash
bash workflow/bootstrap_tools.sh   # requires wget + samtools
```

The script downloads `liftOver`, the hg19→hg38 chain, hg38.fa (+ index), and
`hotspots_v2.xls`. If cancerhotspots.org rejects the download, fetch it manually
from [cancerhotspots.org/files/hotspots_v2.xls](https://www.cancerhotspots.org/files/hotspots_v2.xls)
into `tools/`.

## Running the workflow

To see a dry run of all commands that would be run, without running any of them, run this command with the working directory set to the same directory that contains this README.md and the Snakefile.

```bash
snakemake -n -p
```

The default `config.yaml` defines the base_directory to be `../../..`, which was the case for the initial runs on discover. If any of the required input files are not there, the dry run will fail to launch.

To create the atlas, run:

```bash
snakemake -j 1
```

## Outputs

All outputs are written to `prepared/` (configurable via `config.yaml`).

**Atlas (top-level):**

| File | Description |
|---|---|
| `atlas.tsv` | Germline-filtered atlas: one row per variant with per-oncotree and per-study counts |
| `atlas.oncotree.parquet` / `atlas.study.parquet` | Germline-filtered: one row per variant × OncoTree type (or study) with frequency |
| `atlas.per_sample.parquet` | Germline-filtered: one row per variant × sample with depth and VAF (nullable) |
| `atlas.germline_unfiltered.tsv` + matching `.{oncotree,study,per_sample}.parquet` | Pre-germline-filter equivalents (all somatic calls before germline removal) |
| `stats.json` | Collation statistics (source for QC report) |
| `qc_report.html` | QC report with per-study attrition and liftover summary |
| `exploration.ipynb` / `exploration.html` | Executed exploration notebook + HTML render |

**Per-study (under `prepared/<STUDY>/`):**

| File | Studies | Description |
|---|---|---|
| `prep_stats.json` | AACR_genie, REBC | Mutation/sample attrition counts in vs. out, by drop reason |
| `ref_validation_stats.json` | AACR_genie, REBC | Reference-allele validation against hg38.fa |
| `liftover_stats.json` | AACR_genie | hg19→hg38 liftover summary |
| `panel_freq_stats_summary.tsv`, `panel_freq_stats_variants.tsv` | AACR_genie | Per-panel artifact-filter statistics (see [AACR-GENIE Artifact Filtering](#aacr-genie-artifact-filtering)) |
| `panel_dropout_list.tsv`, `site_blacklist.tsv` | AACR_genie | Data-driven whole-panel and site-level blacklists |
| `artifact_filter_stats.json`, `samples_dropout_stats.json` | AACR_genie | Per-rule drop counts for the MAF/sample filter |
| `panel_blacklist_analysis.ipynb` / `panel_blacklist_analysis.html` | AACR_genie | Executed artifact-filter analysis notebook + HTML render |

## Dependency graph

![Dependency graph of all rules in the snakefile](atlas_workflow.svg)

---

## Study Data Documentation

The sections below describe the source data, processing steps, and caveats for each
study currently included in the atlas. Each section uses a cross-study table so that
differences between studies are easy to compare and new studies can be added as new rows.

### Data Sources

| Study | Consortium / Database | Cancer Type | Sequencing | Access Tier | Download Method | Manifest |
|---|---|---|---|---|---|---|
| AACR_genie | [AACR Project GENIE](https://www.aacr.org/professionals/research/aacr-project-genie/) | Pan-cancer (multiple) | Targeted panel | Open (registration required) | AACR data portal / Synapse — data release bundle | n/a |
| REBC | [GDC](https://portal.gdc.cancer.gov/) | Papillary thyroid carcinoma (THPA) | WGS | Controlled access | `gdc-client` via GDC manifest | `Manifests/gdc_manifest.REBC.txt` |

### Reference Genome & Liftover

All CMA outputs use **GRCh38 (hg38)**. Studies that provide hg19 coordinates require a
liftover step before collation.

| Study | Input Genome | Liftover Required | Method | Stats Output |
|---|---|---|---|---|
| AACR_genie | hg19 | Yes | UCSC `liftOver` + `hg19ToHg38.over.chain.gz` | `prepared/AACR_genie/liftover_stats.json` |
| REBC | hg38 | No | — | — |

Liftover is applied to both mutations and coverage intervals. A small fraction of
intervals may be lost; unmapped intervals are dropped. Per-panel liftover statistics
are recorded in `liftover_stats.json` and surfaced in the QC report.

### Tumor/Normal Calling & Mutation Extraction

| Study | Variant Caller | Source Format | Source File | Filters Applied | Snakemake Rules |
|---|---|---|---|---|---|
| AACR_genie | Various (per institution) | MAF | `data/AACR_genie/data_mutations_extended.txt` | Whole-panel dropout + site-level blacklist — see [AACR-GENIE Artifact Filtering](#aacr-genie-artifact-filtering) below | `genie_panel_freq_stats` → `genie_panel_dropout_list` → `genie_site_blacklist` → `genie_filter_maf` → `genie_mutations_hg19` → `genie_liftover_mutations` → `genie_mutations_tsv` |
| REBC | GATK4 MuTect2 | Raw somatic VCF (one per case) | `data/REBC/<file_id>/<file_name>` | `data_type = Raw Simple Somatic Mutation`; min alt depth = 5 reads | `rebc_mutect2_list` → `rebc_mutations` |

#### AACR-GENIE Artifact Filtering

AACR-GENIE pools targeted-panel calls from many institutions whose calling
pipelines differ substantially, and most panels have no matched-normal
sequencing. Variants that would be filtered at calling time by a rigorous
tumour/normal pipeline therefore survive into the MAF as platform artifacts.
Two filters run before liftover to remove them.

**1. Whole-panel dropout** ([`select_blacklisted_panels`](../src/cancer_mutation_atlas/artifact_filter.py))
removes a panel's samples *and* their mutations entirely (so they affect neither
prevalence numerator nor denominator). Two rules, OR-combined:

| Rule | Trigger |
|---|---|
| Small panel without matched normals | `n_samples < min_samples` AND `n_samples_with_normal == 0` |
| High artifact ratio | `n_var_gt5pct / n_unique_variants > max_artifact_ratio` |

A small panel that has matched-normal sequencing is *rescued* — its calling has
its own QC. The selected panels are written to `panel_dropout_list.tsv` with a
`reason` column.

**2. Site-level blacklist** ([`select_site_blacklist`](../src/cancer_mutation_atlas/artifact_filter.py))
removes individual `(panel, variant)` calls. A variant observed at carrier
frequency `> site_blacklist_freq_threshold` in *any* one panel is treated as a
platform artifact and removed from every panel that lacks matched-normal
sequencing (the assumption being that panels with normals filtered it out at
calling time and we propagate that filter to the rest). The data-driven entries
are union'd with hand-curated entries in
[`workflow/resources/genie_panel_blacklist.tsv`](resources/genie_panel_blacklist.tsv)
before being applied — use the curated TSV for surgical additions
(`panel="*"` is a cross-panel wildcard).

**Configuration** (`workflow/config.yaml`, under `genie_artifact_filter`):

| Key | Default | Meaning |
|---|---|---|
| `panel_dropout.min_samples` | `50` | Threshold for rule 1 of whole-panel dropout |
| `panel_dropout.max_artifact_ratio` | `0.01` | Threshold for rule 2 of whole-panel dropout |
| `site_blacklist_freq_threshold` | `0.05` | Carrier-frequency cutoff for an artifact site |
| `panel_blacklist` | `resources/genie_panel_blacklist.tsv` | Hand-curated site-level overrides |

**Outputs** (all under `prepared/AACR_genie/`):

| File | Contents |
|---|---|
| `panel_freq_stats_summary.tsv` | One row per panel: counts at 5/10/25/50/75% carrier-frequency tiers, `n_samples_with_normal` |
| `panel_freq_stats_variants.tsv` | One row per (panel, variant) at ≥1% freq, with `is_indel` flag |
| `panel_dropout_list.tsv` | The whole-panel-dropout selections, with `reason` |
| `site_blacklist.tsv` | Data-driven (panel, site) entries from rule 2 |
| `artifact_filter_stats.json` | Per-rule MAF drop counts (`rows_removed_blacklisted_panel`, `rows_removed_site_blacklist`, …) |
| `samples_dropout_stats.json` | Sample-level drop counts from `genie_samples` |
| `panel_blacklist_analysis.html` | Executed [analysis notebook](notebooks/genie_panel_blacklist_analysis.ipynb) showing what the workflow selected and why |

In `genie_filter_maf` the whole-panel filter runs first, then the site filter is
applied to the survivors only; drop counts are attributed accordingly (no double
counting).

### Coverage

Coverage files define the genomic regions where a mutation would be confidently called
if present. They form the denominator for prevalence calculations.

| Study | Coverage Type | Source | Caveats | Snakemake Rules |
|---|---|---|---|---|
| AACR_genie | Per-panel targeted BED | `data/AACR_genie/genomic_information.txt`, filtered to `includeInPanel == True`; hg19 1-based closed intervals lifted to hg38 | Multiple panels tracked by `SEQ_ASSAY_ID`; each sample belongs to exactly one panel. The manifest sets `coverage_panel_col: 3` and `sample_panel_col: "panel"` so collation matches each sample to its panel's intervals. | `genie_coverage_hg19` → `genie_liftover_coverage` |
| REBC | Whole-genome BED | hg38 autosomes + X/Y minus UCSC assembly gap regions; downloaded at pipeline run time from UCSC | No per-sample coverage dropout tracking | `rebc_coverage` |

### Sample Identification & OncoTree Mapping

| Study | Sample ID Field | Source File | OncoTree Source | Fallback | Snakemake Rules |
|---|---|---|---|---|---|
| AACR_genie | `SAMPLE_ID` | `data/AACR_genie/data_clinical_sample.txt` | `ONCOTREE_CODE` column (provided directly) | — | `genie_samples` |
| REBC | `submitter_id` (GDC case-level ID) | GDC API (queried by `scripts/gdc-uuid-oncotree.py`) | `diagnoses.oncotree_id` from GDC files API; secondary lookup via GDC cases API | `workflow/oncotree_mapping.REBC.csv` — add rows here for diagnoses GDC hasn't annotated | `rebc_metadata` → `rebc_samples` |

Note for REBC: MuTect2 VCFs carry an aliquot-level `##tumor_sample=` barcode. The
workflow substitutes the case-level `submitter_id` so that mutations and samples join
on the same identifier.

### Germline Filtering

Applied after collation, to the cohort-wide `atlas.germline_unfiltered.tsv`.
Three layers, OR-combined into a single removal decision per variant, with one
rescue layer:

1. **Population AF filter** — variants annotated by OpenCravat against six
   population databases are removed when any database reports an AF
   > `af_threshold` (default `0.0004`). Sources are checked in the order
   `gnomad4` → `alfa` → `regeneron` → `aou` → `esp6500` → `thousandgenomes`,
   and the first hit determines the recorded removal reason.
2. **GATK Panel of Normals** ([1000g_pon.hg38.vcf.gz](https://storage.googleapis.com/gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz))
   — variants present in the PoN are flagged.
3. **GDC Panel of Normals** (optional, enabled when `gdc_pon_url` is non-null
   in config) — additional PoN flagging.

**Rescue**: variants flagged by any of the above but listed in
[Cancer Hotspots v2](https://www.cancerhotspots.org) (allele-level match) are
retained, since these are recurrent somatic events that population databases
will catch as common variants in cancer-tumour-derived sequencing.

**Configuration** (`workflow/config.yaml`, under `germline_filter`):

| Key | Default | Meaning |
|---|---|---|
| `af_threshold` | `0.0004` | Population AF above which a variant is a germline candidate |
| `cancer_hotspots_xls` | `tools/hotspots_v2.xls` | Hotspots file for rescue (path relative to `base_dir`) |
| `gatk_pon_url` | GATK 1000G PoN URL | GATK best-practices PoN VCF |
| `gdc_pon_url` | `null` | Optional GDC PoN; set to a URL to enable |
| `oc_modules.<source>` | various | OpenCravat module slug for each AF source; `<source>_af_field` names the AF column within the module |
| `min_tumor_ad` | `5` | Minimum tumor alt depth — applied at REBC VCF parsing, not at germline filtering |

**Outputs**:

| File | Contents |
|---|---|
| `atlas.tsv` | Germline-filtered atlas (one row per surviving variant) |
| `atlas.{oncotree,study,per_sample}.parquet` | Germline-filtered parquet views |
| `germline_filter_stats.json` | Per-source removal counts plus `rescued_hotspot` |

The pre-filter outputs (`atlas.germline_unfiltered.*`) are retained for
inspection — the filter is non-destructive on the upstream atlas.

**Rule chain**: `germline_cancer_hotspots` (loads the XLS), `germline_gatk_pon`
(downloads GATK PoN), `germline_download_gdc_pon` (optional GDC PoN),
`germline_oc_input` → `germline_opencravat` (annotates AFs), `germline_filter`
(applies the partition).

## Adding a new study

A new study's Snakemake rule chain must terminate by producing three normalised
files under `prepared/<STUDY>/`:

- `coverage.bed` — BED3 of genomic regions where variants would be confidently
  called if present (the denominator for prevalence).
- `mutations.tsv` — one row per observed somatic variant with sample id and
  optional depth columns.
- `samples.tsv` — one row per sample with OncoTree code and study name.

Coordinates throughout are **GRCh38**. The collation step (`cma collate`) consumes
these files via an auto-generated `prepared/manifest.json`.

### Coverage file (BED3)

| col | field | notes |
|---|---|---|
| 1 | `contig` | e.g. `chr1` |
| 2 | `start` | 0-based, half-open |
| 3 | `end` | exclusive |

A sample is considered covered at a variant if any BED interval in the sample's
study overlaps the variant position. Per-sample coverage dropout (sites where
a specific sample lost coverage) is not currently modelled — if a study has
material dropout, the format needs an extension.

If a publication has multiple sequencing types (e.g. panel + exome), split it
into one CMA study per coverage panel. A given sample must appear in exactly
one CMA study.

### Mutation file (TSV with header)

| col | field | notes |
|---|---|---|
| 1 | `contig` | |
| 2 | `start` | 1-based VCF position (indels left-shifted with anchor base) |
| 3 | `ref` | reference sequence |
| 4 | `alt` | mutation sequence |
| 5 | `sample` | must match a row in `samples.tsv` |
| 6 | `alt_depth` *(optional)* | reads supporting the alt allele |
| 7 | `total_depth` *(optional)* | total read depth at the position |

Columns 6–7 are passed through to `atlas.per_sample.parquet` and used to compute
VAF. Use empty fields (not missing columns) when depths are unavailable.

### Sample file (TSV with header)

| col | field | notes |
|---|---|---|
| 1 | `sample` | must match the `sample` column in `mutations.tsv` and be globally unique across studies |
| 2 | `oncotree` | OncoTree leaf code (e.g. `LUAD` rather than `NSCLC`) |
| 3 | `study` | study name (alphanumeric, e.g. `TCGA`, `AACR_genie`) |

Sample identifiers must be globally unique — `CoverageIndex` halts on a
duplicate. If multiple studies could legitimately use the same sample, prefix
the id with the study name.
