# Plan — detect call sets that filter out silent variants (CMA-43)

**Issue:** [CMA-43](https://linear.app/vaske-genomics/issue/CMA-43/check-silent-variant-submissions-in-geniemsk) —
Niki Schultz reports MSK-IMPACT variant reporting may skip silent variants that
do not change the protein. We must decide, **per call set**, whether silent
(synonymous) variants were reported at all. Where a study filters them, a
silent variant's prevalence denominator must later exclude that study's samples
(they could never have reported it) — that denominator fix is the downstream
half of CMA-43 and is **out of scope for this diagnostic**. This script only
produces the per-study/per-panel verdict + the machine-readable flag that drives
the fix.

This is a **diagnostic tool, not a production filter** — same posture as
[`scripts/rebc_artifact_audit.py`](../scripts/rebc_artifact_audit.py) and the
[CMA-40 investigation notes](2026-06-30.md).

## The signal

For SNVs inside coding sequence, a call set that reports *all* somatic coding
calls contains a substantial, predictable fraction of **synonymous
(`synonymous_variant`, i.e. "silent")** calls. In unfiltered targeted-cancer
panels and exomes the synonymous share of coding SNVs is empirically ~20–30%
(passenger synonymous mutations are plentiful even under driver selection). A
call set that drops silent variants shows a synonymous share at or near **0%**.

So the whole diagnostic reduces to: **per call set, what fraction of its coding
SNVs are synonymous, and is that fraction implausibly far below a
panel-matched expectation?**

Two independent estimates of that fraction, cross-checked:

1. **Study-native classification (cheap, direct).** MAF-based studies already
   carry `Variant_Classification`. For GENIE (`data_mutations_extended.txt`) and
   TCGA (GDC masked MAFs), just cross-tabulate `Variant_Classification`
   × panel. If a panel's MAF *never* emits `Silent` (nor `Synonymous`), that is
   near-conclusive on its own — no annotation needed.
2. **Uniform re-annotation (study-agnostic, required for VCF studies).** Re-derive
   the coding consequence for every distinct variant with **OpenCravat**, so all
   studies — including REBC, whose Mutect2 VCFs carry no consequence column — are
   measured on identical footing, and so we are not trusting each submitter's own
   (possibly transcript-inconsistent) classification.

Estimate 2 also lets us build the **panel-matched baseline** (below) with one
consistent classifier.

## Why OpenCravat, and exactly what we need from it

Variant → coding-consequence annotation is needed for estimate 2 and the
baseline. Use **OpenCravat**, which the pipeline already installs and invokes
(`germline_opencravat` rule; `cma atlas-to-oc-input`). The base gene-mapper
alone (no add-on annotators) emits everything required per variant:

| OC field | meaning | use |
|---|---|---|
| `so` | sequence-ontology term (`synonymous_variant`, `missense_variant`, `stop_gained`, `frameshift_*`, …) | silent vs non-silent classification |
| `coding` | `Yes`/`No` | restrict to coding sequence |
| `hugo`, `transcript`, `cchange`, `achange` | gene / canonical mapping | spot-checking, transcript-ambiguity audit |

Verified against `chr7:140753336 A>T` (BRAF V600E) → `so=missense_variant`,
`coding=Yes`. Silent ⇔ `so == "synonymous_variant"` on the canonical mapping;
`stop_retained_variant` / `start_retained_variant` are the only other truly
protein-neutral SNV terms and are counted with silent.

Invocation mirrors the existing rule — reuse the pipeline's `oc` binary and the
`atlas-to-oc-input` TSV format, but run with **no `-a` annotators** (base mapper
only, fast):

```
<OC_BIN> run oc_input.tsv -l hg38 -d oc_out -t text
```

For interactive spot checks the OpenCravat MCP (`annotate_variant`) returns the
same `so`/`coding` fields.

## Unit of analysis: the panel, not the study

Silent-filtering is a *reporting policy* of a sequencing center/panel, so GENIE
must be split by `SEQ_ASSAY_ID` (from `data_clinical_sample.txt`), exactly as
`genie_panel_freq_stats` does. MSK-IMPACT is a family of panels
(`MSK-IMPACT341/410/468`); other GENIE centers may differ. Reporting one number
for "GENIE" would smear MSK's behavior into the rest. Studies without panels
(REBC, TCGA WXS) are treated as a single call set each.

## The panel-matched baseline (the rigor)

A fixed "expect ~25%" threshold is weak: the synonymous share depends on which
codons a panel covers and on the cohort's trinucleotide mutation signature.
Control for panel composition:

- **Positive control from TCGA.** TCGA WXS MAFs *include* `Silent` and are known
  unfiltered. Measuring TCGA's synonymous share (both from its own
  `Variant_Classification` and from OC) (a) validates the OC classifier against a
  ground-truth label column, and (b) gives an exome-wide reference fraction.
- **Panel-restricted expectation.** For each GENIE panel, intersect the panel's
  coverage BED with the reference call set's coding SNVs and compute the
  synonymous share *within the panel's own footprint*. That is the null fraction
  `p0` this panel should show if it retained silent calls. (First-pass
  simplification: use TCGA's global coding-SNV synonymous share as `p0` for all
  panels; refine to per-panel footprint only if borderline verdicts appear.)

## Per-panel test

For each call set (study × panel):

- `n_coding_snv` — distinct reported coding SNVs (drop indels/MNVs; silent is an
  SNV concept, and indels dilute the ratio).
- `n_silent` — of those, `so == synonymous_variant` (+ the two retained-variant
  terms).
- `silent_fraction = n_silent / n_coding_snv`.
- `p0` — panel-matched expected synonymous fraction.
- **One-sided binomial test** (H0: silent retained at rate `p0`; H1: depleted).
  A filtering panel gives observed ≈ 0 vs expected `p0·n` → p-value
  astronomically small; a genuinely selection-heavy-but-unfiltered panel lands
  near `p0`.
- `verdict` — `FILTERS_SILENT` if `silent_fraction` is significantly below `p0`
  **and** in absolute terms tiny (e.g. `< 0.02`); else `RETAINS_SILENT`.

Do **not** require exactly zero silent calls: a filtered set can leak a handful
via transcript ambiguity (silent on the canonical transcript, protein-changing
on another the submitter scored). The binomial test absorbs that; the audit
column `n_silent` + a few `hugo/transcript` examples let a human eyeball the
leakers.

## Inputs / outputs

**Inputs** (raw study data, like the REBC audit — not the collated atlas, which
has already lost panel identity and consequence):
- GENIE: `data_mutations_extended.txt` + `data_clinical_sample.txt`
  (`SEQ_ASSAY_ID`), and panel coverage BEDs for the footprint baseline.
- TCGA: GDC masked MAFs (carry `Variant_Classification` — positive control).
- REBC: Mutect2 VCFs (no consequence → OC required).
- OC binary + hg38 module (already bootstrapped).

**Outputs:**
- `silent_variant_audit.tsv` — one row per study × panel:
  `study, panel, n_variants, n_coding_snv, n_silent, silent_fraction,
  expected_fraction, binom_p, native_silent_count, verdict`.
  (`native_silent_count` = silent count from the study's own
  `Variant_Classification`, blank for VCF studies — lets us confirm OC agrees
  with the MAF label where both exist.)
- `silent_filtered_panels.tsv` — the machine-readable flag list
  (`study, panel` with `verdict == FILTERS_SILENT`) that the downstream
  denominator adjustment will consume.
- stderr summary table à la the REBC audit: per panel, `silent_fraction` vs
  `p0`, verdict, and the OC-vs-native agreement rate on TCGA/GENIE.

## Validation

- **Classifier ground-truth:** on TCGA, OC `synonymous_variant` must agree with
  MAF `Variant_Classification == Silent` at high concordance (>~98%);
  disagreements are the transcript-choice cases — quantify them.
- **Positive control:** TCGA (and any non-MSK GENIE center known to report
  silent) must come back `RETAINS_SILENT` with `silent_fraction ≈ p0`.
- **Expected finding:** MSK-IMPACT panels expected `FILTERS_SILENT` — but the
  script decides from the data, not the prior.

## Status

Both phases implemented in [`scripts/silent_variant_audit.py`](../scripts/silent_variant_audit.py).

- **Phase A — done.** Streaming MAF reader, per-`SEQ_ASSAY_ID` distinct-variant
  tallies, native `Variant_Classification` verdicts, `silent_audit.tsv` +
  `silent_filtered_panels.tsv`.
- **Phase B — done.** Gathers distinct SNVs from every source (GENIE MAF, generic
  MAF, VCF study), writes the OC input, runs/ingests OpenCravat, reads
  `base__so`/`base__coding` from the sqlite `variant` table, classifies silent via
  the OC short codes `{SYN, STR, MRT}` with `base__coding == "Y"`, derives the
  panel-matched `p0` from `--baseline-study`, and applies a stdlib one-sided
  binomial test. Also emits OC-vs-native concordance per panel.
- **QC JSON — done.** `--json` writes the standardized `silent_variant_stats.json`
  (schema below); TSV / flags / JSON / stderr all derive from one typed record set.
  Pipeline wiring is proposed but not yet added to the Snakefile.

### OpenCravat SO encoding (gotcha)

The sqlite `variant` table stores `base__so` as OC's **short code** (`SYN`, `MIS`,
`STG`, `MLO`, …), not the long SO term the MCP `annotate_variant` returns, and
`base__coding` is `Y`/`N`. Silent SNV codes: `SYN` (synonymous), `STR`
(stop_retained), `MRT` (start_retained). Codes transcribed from
`cravat/vcfanno.py`. Only the `hg38` base mapper module is needed (no `-a`).

### Validation (synthetic, real OC run)

Built a 3-study MAF from a pool of 1,194 real coding SNVs that OC labelled
(314 `SYN`, 880 non-silent) across TP53/EGFR/BRAF windows, ran the full Phase B:

| study/panel | coding SNV | silent% | exp p0 | binom p | verdict |
|---|---:|---:|---:|---:|---|
| TCGA (baseline) | 100 | 22.0% | 0.22 | — | RETAINS |
| GENIE MSK-KEEP | 50 | 28.0% | 0.22 | 1 | RETAINS |
| GENIE MSK-FILT | 60 | 0.0% | 0.22 | 3.4e-07 | **FILTERS_SILENT** |
| REBC (VCF) | 3 | 33% | 0.22 | — | INSUFFICIENT_DATA (tiny fixture) |

OC-vs-native concordance 100% on the MAF studies (native labels derived from OC
here, so this checks the join, not transcript-choice disagreement — that only
appears on real data). `ruff` clean.

## Standardized QC JSON (`silent_variant_stats.json`)

`--json PATH` writes a machine-readable QC artifact alongside the TSVs. It follows
the repo's stats-JSON convention (snake_case, `json.dump(..., indent=2)`) and adds
a `schema_version` because this is a cross-cutting QC contract other stages consume
(the coverage-denominator fix reads `filters_silent`; the QC report renders
`call_sets`). One file describes every call set in that run (Phase A → `classifier:
native`; Phase B → `classifier: opencravat` with a populated `baseline`).

```jsonc
{
  "schema_version": 1,
  "check": "silent_variant_filtering",
  "generated_by": "scripts/silent_variant_audit.py",
  "classifier": "opencravat",              // "native" (Phase A) | "opencravat" (Phase B)
  "parameters": {                          // thresholds used, for reproducibility
    "min_coding_snv": 20, "filter_frac": 0.02, "alpha": 1e-06,
    "oc_genome": "hg38"                    // present only when classifier=opencravat
  },
  "baseline": {                            // null in Phase A
    "study": "TCGA",
    "source": "opencravat",                // "opencravat" | "literature_default"
    "expected_silent_fraction": 0.22       // p0 used in the binomial test
  },
  "call_sets": [                           // one object per study × panel
    {
      "study": "AACR_genie", "panel": "MSK-IMPACT468",
      "source": "opencravat",              // classification source for THIS row
      "n_variants": 12345, "n_indel": 234,
      "n_coding_snv": 8000, "n_silent": 12,
      "silent_fraction": 0.0015,           // null when n_coding_snv == 0
      "n_splice_snv": 0,
      "expected_fraction": 0.22,           // null in Phase A
      "binom_p": 3.35e-07,                 // null when not tested (kept lossless)
      "oc_concordance": {"agree": 60, "comparable": 60},  // null when N/A
      "verdict": "FILTERS_SILENT"          // FILTERS_SILENT|RETAINS_SILENT|INSUFFICIENT_DATA|NEEDS_ANNOTATION
    }
  ],
  "filters_silent": [                      // convenience mirror → feeds the denominator fix
    {"study": "AACR_genie", "panel": "MSK-IMPACT468"}
  ],
  "summary": {"n_call_sets": 4, "by_verdict": {"FILTERS_SILENT": 1, "RETAINS_SILENT": 2,
              "INSUFFICIENT_DATA": 1, "NEEDS_ANNOTATION": 0}}
}
```

Consumers key on `verdict` + `filters_silent`; everything else is evidence. All
numeric fields are `null` (never `""`/`NaN`) when undefined so the JSON is strict.

### Wiring into the pipeline QC (proposed)

The GENIE-native check is cheap (no OC) and is the ticket's actual subject, so it
is the natural default QC add. Sketch (mirrors `genie_panel_freq_stats`, which
already reads the same MAF+clinical):

```python
rule genie_silent_variant_qc:
    input:  maf=f"{GENIE_DIR}/data_mutations_extended.txt",
            clinical=f"{GENIE_DIR}/data_clinical_sample.txt"
    output: json=f"{OUT}/AACR_genie/silent_variant_stats.json",
            tsv=f"{OUT}/AACR_genie/silent_variant_audit.tsv"
    shell:  "python {workflow.basedir}/../scripts/silent_variant_audit.py"
            " --genie-maf {input.maf} --genie-clinical {input.clinical}"
            " --out {output.tsv} --json {output.json}"
```

Add `silent_variant_stats.json` to `rule all` QC targets, and (optionally) to
`report_main` via a new `cma report --silent-variant-stats` flag rendering a
"Silent-variant reporting" table. The heavier hg38/OC run (TCGA baseline + REBC)
is opt-in — it adds a full OpenCravat pass to every build — so it belongs behind a
config flag rather than the default graph. Promoting the script's core into a
`cma silent-variant-qc` subcommand (package code + a `SilentVariantStats`
dataclass in `model.py` + writer in `io.py`) is the clean long-term form, matching
how the other stats JSONs are produced.

## Running on all workflow datasets

Paths from `workflow/Snakefile`: `BASE=config["base_dir"]`; GENIE at
`$BASE/data/AACR_genie/`, TCGA MAFs at `$BASE/data/TCGA/<file_id>/<file_name>`
(one masked MAF per case), REBC Mutect2 VCFs at `$BASE/data/REBC/<file_id>/<file_name>`
enumerated by `prepared/metadata/mutect2.rawsnv.REBC.csv`, OC binary at
`$BASE/OC/oc/bin/oc`.

**Key constraint — genome.** GENIE is **hg19** (the workflow lifts it to hg38
downstream); TCGA and REBC are **hg38 native**. `oc run -l` takes one genome, so
GENIE cannot share an OC run with TCGA/REBC. GENIE also already carries
`Variant_Classification`, so it needs no OC at all → run it Phase A. OC is only
required for REBC (consequence-free VCFs), with TCGA as the hg38 baseline.

Two runs cover everything:

```bash
BASE=/path/to/base_dir
mkdir -p $BASE/prepared/silent_audit

# 1) GENIE — Phase A, native classification per SEQ_ASSAY_ID (the MSK-IMPACT answer)
uv run python scripts/silent_variant_audit.py \
    --genie-maf      $BASE/data/AACR_genie/data_mutations_extended.txt \
    --genie-clinical $BASE/data/AACR_genie/data_clinical_sample.txt \
    --out   $BASE/prepared/silent_audit/genie_native.tsv \
    --flags $BASE/prepared/silent_audit/genie_flags.tsv

# 2) TCGA + REBC — Phase B, hg38 OpenCravat, TCGA as baseline p0
#    build the REBC VCF list from the workflow metadata CSV:
python - "$BASE" > $BASE/prepared/silent_audit/rebc_vcfs.txt <<'PY'
import csv, os, sys
base = sys.argv[1]
with open(f"{base}/prepared/metadata/mutect2.rawsnv.REBC.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        print(os.path.join(base, "data", "REBC", r["file_id"], r["file_name"]))
PY
uv run python scripts/silent_variant_audit.py \
    --maf $BASE/data/TCGA/*/*.maf.gz --study TCGA \
    --vcf-list $BASE/prepared/silent_audit/rebc_vcfs.txt --vcf-study REBC \
    --oc-bin $BASE/OC/oc/bin/oc --oc-run-dir $BASE/prepared/silent_audit/oc_run \
    --oc-genome hg38 --baseline-study TCGA \
    --out   $BASE/prepared/silent_audit/hg38_oc.tsv \
    --flags $BASE/prepared/silent_audit/hg38_flags.tsv
```

Notes:
- GENIE emits one row per `SEQ_ASSAY_ID`; MSK-IMPACT panels are the target rows,
  small panels fall to `INSUFFICIENT_DATA`.
- REBC's OC step annotates all its distinct SNVs (hundreds of thousands) — the
  slow part; a single OC run is reused via `--oc-sqlite` on reruns.
- Optional uniform footing: also OC-annotate GENIE alone with `--oc-genome hg19`
  to cross-check its native labels — not required for the verdict.
- Run against the **raw** GENIE MAF (as above) to judge the submitter's reporting
  policy; point `--genie-maf` at `prepared/AACR_genie/mutations_artifact_filtered.txt`
  only if you want the post-artifact-filter picture instead.

## Phases

- **Phase A — study-native classification audit (no OpenCravat).** Cross-tabulate
  the study's own `Variant_Classification` × panel from the GENIE MAF (and TCGA
  MAF). Silent ⇔ `Variant_Classification == "Silent"`; coding-SNV denominator =
  `{Silent, Missense_Mutation, Nonsense_Mutation, Nonstop_Mutation,
  Translation_Start_Site}` restricted to SNVs. Emit per-panel
  `silent_fraction` and a first-pass verdict. This is the fastest, most direct
  signal and needs nothing but the MAF. Panels/studies whose MAF lacks a
  `Variant_Classification` column (stripped fixtures, VCF studies) are recorded
  as `NEEDS_ANNOTATION` and handed to Phase B.
- **Phase B — uniform OpenCravat re-annotation + baseline + test.** Re-derive
  `so`/`coding` for every distinct variant via OC (base mapper), covering REBC
  and any `NEEDS_ANNOTATION` panel, cross-check OC against the native label on
  TCGA/GENIE, build the panel-matched `p0`, and apply the binomial test to
  finalize each verdict.

## Proposed shape

Standalone `scripts/silent_variant_audit.py`, argparse CLI, stdlib + the repo's
existing deps, docstring-with-usage header matching
`rebc_artifact_audit.py`. Reuses the GENIE MAF/clinical read pattern from
`genie_panel_freq_stats` and the `atlas-to-oc-input` OC-input writer. No changes
to the production workflow in this task — the denominator fix (subtracting a
filtering study's samples from silent-variant coverage) is a separate follow-up
once the flag list exists.

## Out of scope (follow-up)

- Coverage-denominator adjustment: for a silent variant, exclude samples from
  any `FILTERS_SILENT` call set from its `sample_count`, per the CMA-43
  description. Belongs in the collation/coverage-index stage, driven by
  `silent_filtered_panels.tsv`.
- Non-SNV protein-neutral events (in-frame indels in silent contexts) — rare,
  deferred.
