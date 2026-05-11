# Snakemake Integration Test Fixtures

These files are the committed test fixtures for the Snakemake workflow integration
tests in `tests/test_snakemake_workflow.py`.  They are **fully synthetic** — no
real patient data is present.  All genomic positions come from well-known public
cancer hotspot sites (EGFR L858R/T790M, TP53 R175H, KRAS G12D).

Regenerate with:

```bash
uv run python scripts/generate_synthetic_fixtures.py \
    --tools-dir /path/to/test_base/tools \
    --out test_data/snakemake
```

Run the integration tests with:

```bash
BASE_DIR=/path/to/test_base pytest -m snakemake_integration
```

See `workflow/bootstrap_test_env.sh` for how to set up `test_base/`.

---

## Directory layout

```
test_data/snakemake/
  data/               Input data consumed by the Snakemake workflow
  Manifests/          GDC manifest files
  precomputed/        Pre-built Snakemake outputs committed to the repo
  config.template.yaml
```

### `data/` — workflow inputs

#### `data/AACR_genie/`

Synthetic GENIE study data in hg19 (the workflow lifts these over to hg38).

**`data_clinical_sample.txt`** — 5 synthetic samples across 2 sequencing panels:

| Sample | Panel | Oncotree | Notes |
|---|---|---|---|
| SYN_GENIE_0001 | SYNPANEL_A | LUAD | normal |
| SYN_GENIE_0002 | SYNPANEL_A | LUAD | normal |
| SYN_GENIE_0003 | SYNPANEL_A | SKCM | normal |
| SYN_GENIE_0004 | SYNPANEL_B | COAD | normal |
| SYN_GENIE_0005 | SYNPANEL_B | *(blank)* | exercises `samples_missing_oncotree` |

**`genomic_information.txt`** — panel coverage intervals (hg19, 1-based):

| Panel | Region | Size | Purpose |
|---|---|---|---|
| SYNPANEL_A | chr7:55,086,725–55,275,031 | ~188 kb | EGFR gene body; above 100 kb TMB threshold → TMB computable |
| SYNPANEL_B | chr17:7,571,720–7,590,868 | ~19 kb | TP53 gene body |
| SYNPANEL_B | chr12:25,357,723–25,403,870 | ~46 kb | KRAS gene body |

Panel B totals ~65 kb, which is below the 100 kb minimum coverage threshold,
so SYN_GENIE_0004 and SYN_GENIE_0005 trigger `samples_below_min_tmb_coverage`.

**`data_mutations_extended.txt`** — 8 MAF rows (hg19), each engineering a
specific attrition counter:

| Sample | Position | Variant | Counter exercised |
|---|---|---|---|
| SYN_GENIE_0001 | EGFR L858R | T→G | inside Panel A → appears in atlas |
| SYN_GENIE_0002 | EGFR T790M | C→T | inside Panel A → appears in atlas |
| SYN_GENIE_0003 | EGFR L858R | T→G | same hotspot, different sample |
| SYN_GENIE_0004 | TP53 R175H | C→T | inside Panel B → appears in atlas |
| SYN_GENIE_0005 | KRAS G12D  | C→T | inside Panel B; blank oncotree |
| SYN_GENIE_0001 | chr2:198,266,834 | T→A | outside all panels → `uncovered_unique_variants` |
| **SYN_GHOST_0001** | EGFR T790M | C→T | not in clinical file → `unknown_mutation_records` |
| SYN_GENIE_0002 | EGFR T790M site | C→G | alt_depth=50 > total_depth=30 → `mutations_with_bad_read_data` |

#### `data/REBC/`

Two synthetic MuTect2 VCFs (hg38 native, one per case), each in its own
UUID subdirectory matching the GDC manifest.

**Case 1 — SYN-REBC-0001 (BRCA):**

| Position | Filter | Normal GT | Tumor alt AD | Outcome |
|---|---|---|---|---|
| chr1:115,258,748 | PASS | 0/0 | 25 | → atlas |
| chr3:41,266,086  | PASS | 0/0 | 12 | → atlas |
| chr5:1,295,184   | germline | 0/0 | 8 | `vcf_filter` drop |
| chr7:55,191,822  | PASS | 0/1 | 8 | `normal_not_ref` drop |
| chr9:107,545,380 | PASS | 0/0 | 15 | → atlas |

**Case 2 — SYN-REBC-0002 (GBM):**

| Position | Filter | Normal GT | Tumor alt AD | Outcome |
|---|---|---|---|---|
| chr11:534,287     | PASS | 0/0 | 18 | → atlas |
| chr13:32,953,886  | PASS | 0/0 | 22 | → atlas |
| chr15:89,857,671  | PASS | 0/0 | 15 | → atlas |
| chr17:7,674,232   | PASS | 0/0 |  9 | → atlas |
| chr19:10,974,456  | PASS | 0/0 |  3 | `low_alt_depth` drop (< min_tumor_ad=5) |

Net: 3 passing variants from case 1 + 4 from case 2 = **7 REBC variants** in
the atlas.

#### `Manifests/gdc_manifest.REBC.txt`

GDC-format manifest pointing at the two synthetic VCFs by UUID and filename.

---

### `precomputed/` — pre-built Snakemake outputs

The Snakemake pipeline writes all outputs to a directory called `prepared/`.
The root `.gitignore` excludes `prepared/` (it can be tens of gigabytes of
intermediate data you'd never commit).

Some outputs need to be present *before* Snakemake runs so that Snakemake
treats them as already-built and skips the rules that would otherwise require
live network access (GDC API, UCSC downloads, Google Cloud for the GATK PoN).

These files live here as `precomputed/` to avoid the gitignore rule.  The
`workflow_dir` test fixture copies this directory to `prepared/` inside the
temporary working directory before invoking Snakemake:

```python
shutil.copytree(FIXTURE_DIR / "precomputed", work / "prepared")
```

Contents:

| File | Bypasses |
|---|---|
| `metadata/metadata.REBC.txt` | Live GDC API call that fetches case metadata |
| `metadata/dropped.REBC.csv` | Companion output of the same GDC metadata rule |
| `REBC/coverage.bed` | UCSC chrom.sizes + gap.txt.gz download; whole-chromosome intervals give REBC samples full WGS coverage so TMB is computable |
| `resources/cancer_hotspots.tsv` | Excel-to-TSV conversion of the Cancer Hotspots v2 XLS; header only (no rows) so the germline filter rescues nothing |
| `resources/gatk_pon.vcf.gz` | GATK best-practices PoN download (~1.9 GB); header only (no variants) so the PoN filter removes nothing |
