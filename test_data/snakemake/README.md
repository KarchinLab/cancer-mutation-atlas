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

#### `data/AACR_genie/v20/`

Synthetic GENIE study data in hg19 (the workflow lifts these over to hg38).

**`data_clinical_sample.txt`** — 5 synthetic samples across 2 sequencing panels:

| Sample | Panel | Oncotree | Notes |
|---|---|---|---|
| SYN_GENIE_0001 | SYNPANEL_A | LUAD | normal |
| SYN_GENIE_0002 | SYNPANEL_A | LUAD | normal |
| SYN_GENIE_0003 | SYNPANEL_A | SKCM | normal |
| SYN_GENIE_0004 | SYNPANEL_B | COAD | normal |
| SYN_GENIE_0005 | SYNPANEL_B | *(blank)* | exercises `samples_missing_oncotree` |

**`genie_combined.bed`** — panel coverage intervals (hg19, 1-based):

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

**Case 1 — SYN-REBC-0001 (THPA):**

| Position | Filter | Normal GT | Tumor alt AD | Outcome |
|---|---|---|---|---|
| chr1:115,258,748 | PASS | 0/0 | 25 | → atlas |
| chr3:41,266,086  | PASS | 0/0 | 12 | → atlas |
| chr5:1,295,184   | germline | 0/0 | 8 | `vcf_filter` drop |
| chr7:55,191,822  | PASS | 0/1 | 8 | `normal_not_ref` drop |
| chr9:107,545,380 | PASS | 0/0 | 15 | → atlas |

**Case 2 — SYN-REBC-0002 (THPA):**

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

#### `data/TCGA/`

Four synthetic GDC ensemble masked MAFs (hg38 native, WXS), gzipped, each in its
own UUID subdirectory matching `Manifests/gdc_manifest.TCGA.txt`.  Chromosomes are
written **without** the `chr` prefix (GDC convention); the `tcga_mutations` rule
re-adds it.  Three cases, one of which has two aliquot MAFs to exercise the
multi-aliquot MAF-selection logic:

| Case | Aliquot MAF | Sample type | Variant | Design | Outcome |
|---|---|---|---|---|---|
| TCGA-AA-0001 | `...primary...` | Primary Tumor | EGFR chr7:55,191,822 T->G | agilent_v2 | **kept** -> atlas |
| TCGA-AA-0001 | `...metastatic...` | Metastatic | PTEN chr10:87,864,470 A->C | agilent_v2 | **dropped** (lower-priority aliquot) |
| TCGA-BB-0002 | `...primary...` | Primary Tumor | TP53 chr17:7,674,232 C->A | vcrome | kept -> atlas |
| TCGA-CC-0003 | `...primary...` | Primary Tumor | CTNNB1 chr3:41,266,086 G->T | intersection | kept -> atlas |

`tcga_mutations` keeps exactly one MAF per case, preferring the highest-priority
tumor sample (Primary > New-Primary > Recurrent > Metastatic).  TCGA-AA-0001's
Metastatic aliquot is therefore collapsed away (`files_collapsed_multi_maf == 1`),
so its PTEN call never reaches `mutations.tsv`.  Net: **3 TCGA variants** in the
atlas (they merge with the REBC/GENIE calls that share the EGFR and TP53 loci).

All positions are hg38 (TCGA is not lifted over) and reuse loci already verified
by the REBC/GENIE fixtures where possible; ref alleles are looked up from `hg38.fa`
at generation time, so ref-validation passes with nothing dropped.

#### `Manifests/gdc_manifest.TCGA.txt`

GDC-format manifest pointing at the four synthetic MAFs by UUID and filename.

#### `data/FM/`

Two synthetic FM-AD aliquot MAFs (hg38 native, one per case), plus a third
case with metadata but no MAF file.

**Case 1 — SYN-FM-0001 (LUAD):**

| Position | Encoding | GDC_FILTER | Outcome |
|---|---|---|---|
| chr7:55,035,532 | MAF `-` insertion (`ref=-`, `alt=A`) | *(blank)* | kept — same poly-A locus GENIE's own MAF `-` fixture proves anchors + left-normalizes correctly (see `data/AACR_genie/`), written directly in hg38 since FM mutations need no liftover |
| chr9:107,545,380 A→C | plain SNV | *(blank)* | kept — reuses REBC case 1's already-validated ref (A) |
| chr13:32,953,886 A→T | plain SNV | `NonExonic` | kept — `NonExonic` alone is a positional annotation, not a germline flag |
| chr15:89,857,671 C→A | plain SNV | `gdc_pon` | **dropped** — FM's own germline/PoN assessment, trusted at prep time by `fm_mutations` |

**Case 2 — SYN-FM-0002 (BRCNOS):**

| Position | Encoding | GDC_FILTER | Outcome |
|---|---|---|---|
| chr11:534,287 G→C | plain SNV, written **twice** | *(blank)* | 1 unique row survives — exercises `variants_deduped` / `duplicate_variant_in_maf` (reuses REBC case 2's validated ref G) |
| chr5:1,295,184 G→T | plain SNV | `NonExonic;common_in_gnomAD` | **dropped** — the combined (`;`-delimited) GDC_FILTER value exercises multi-flag parsing; `common_in_gnomAD` is FM's own germline call |

Net: 4 unique variants survive into `prepared/FM/mutations.tsv`.

**Case 3 — SYN-FM-0003 (KIDNEY):** metadata only (an `Annotated Somatic
Mutation` row with no matching `Aggregated Somatic Mutation` file) — dropped
by `fm_samples`/`fm_mutations`, exercising the `no_aggregated_maf` counter.

#### `Manifests/gdc_manifest.FM.txt`

GDC-format manifest for the three FM cases.

#### `data/AACR_genie/v20/genie_combined.bed` — FM panel rows

The same file GENIE's own coverage reads from also carries 9 synthetic
FoundationOne panel-generation disclosures (`fm_coverage_hg19` reads this
file directly, mirroring the real cross-study data dependency described in
`workflow/README.md`). All are sub-windows of GENIE's own SYNPANEL_A EGFR
gene body (chr7:55,086,725-55,275,031, hg19):

| SEQ_ASSAY_ID | Generation | Region (hg19) |
|---|---|---|
| DUKE-F1-T5A | T5A | chr7:55,140,000-55,160,000 |
| VICC-01-T5A | T5A | chr7:55,155,000-55,175,000 |
| WAKE-CLINICAL-T5A | T5A | chr7:55,090,000-55,100,000 |
| DUKE-F1-T7 | T7 | chr7:55,145,000-55,165,000 |
| VICC-01-T7 | T7 | chr7:55,160,000-55,180,000 |
| WAKE-CLINICAL-T7 | T7 | chr7:55,200,000-55,210,000 |
| DUKE-F1-DX1 | DX1 | chr7:55,150,000-55,170,000 |
| VICC-01-DX1 | DX1 | chr7:55,220,000-55,230,000 |
| WAKE-CLINICAL-DX1 | DX1 | chr7:55,240,000-55,250,000 |

Per generation, DUKE+VICC overlap/touch and merge into one block that fully
covers a shared core; WAKE contributes a generation-only region elsewhere.
`intersection(T5A_union, T7_union, DX1_union)` == exactly
**chr7:55,150,000-55,170,000** (hg19, 20,001bp) — then padded ±15bp per side
(default `coverage_pad_bp`) to **55,149,985-55,170,015** (20,031bp) before
liftover. This is the expected `fm_coverage_hg19` output, verified end-to-end
(including the real liftOver, which loses 0bp here) by `test_fm_coverage`.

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
| `metadata/metadata.FM.txt` | Live GDC API call (`gdc-uuid-oncotree.py`) that `fm_metadata` would otherwise make |
| `metadata/dropped.FM.csv` | Companion output of the same rule (empty — nothing dropped) |
| `REBC/coverage.bed` | UCSC chrom.sizes + gap.txt.gz download; whole-chromosome intervals give REBC samples full WGS coverage so TMB is computable |
| `metadata/metadata.TCGA.txt` | Live GDC API call + cBioPortal/oncotree_mapping OncoTree resolution (`tcga_metadata`) |
| `metadata/dropped.TCGA.csv` | Companion output of the same TCGA metadata rule |
| `metadata/capture_kits.TCGA.csv` | GDC BAM read-group query for per-case capture kit -> design (`tcga_capture_kits`) |
| `metadata/capture_panels_by_maf.TCGA.csv` | Per-MAF coverage panel (`tcga_capture_panels`); bypasses the MC3 sample list. The synthetic samples are not in MC3, so each panel is its design |
| `TCGA/capture_kits/*.bed` | public design BED downloads + hg19->hg38 liftover (`tcga_capture_kit_beds`); one BED3 per design (`agilent_v2`, `vcrome`, `intersection`). `tcga_coverage` and `tcga_samples` then run for real against these. Includes a `.snakemake_timestamp` marker so the copied `directory()` output reads as complete. |
| `resources/cancer_hotspots.tsv` | Precomputed hotspot-matching allele set; header only (no rows), so the germline filter rescues nothing. This fixture does not exercise v3 workbook/transcript matching. |
| `resources/cancer_hotspots.outcomes.tsv` | Header-only actual-outcome fixture; there are no matching variants to classify. |
| `resources/cancer_hotspots.audit.json` | Synthetic unresolved hotspot entry for the report; intentionally has no matching alleles. |
| `resources/gatk_pon.vcf.gz` | GATK best-practices PoN download (~1.9 GB); header only (no variants) so the PoN filter removes nothing |

`oncotree.json` is deliberately **not** precomputed: the `oncotree` rule copies
the vendored `workflow/resources/oncotree.json` snapshot, so every fixture
OncoTree code must be a real code in that snapshot. A code missing from it
is excluded at collation and counted in `samples_missing_oncotree`.
