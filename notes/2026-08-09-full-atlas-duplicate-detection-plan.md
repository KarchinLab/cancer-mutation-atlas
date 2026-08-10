# Full-atlas duplicate detection — plan (2026-08-09)

All-vs-all duplicate-sample detection across all six studies, generalising the
CMA-66 detector. Nothing here is implemented yet.

CMA-66 built and validated the machinery on one suspected pair (FM-AD × GENIE
FoundationOne panels), found two GENIE panels 62–74% duplicated with FM-AD, and
excluded them (PR #43 / CMA-55). See
`notes/2026-08-09-duplicate-patient-findings.md`. This extends the same method to
every study pair.

## What transfers unchanged

`scripts/duplicate_patient_audit.py` already does most of this and needs
generalising rather than rewriting:

- **Scoring** — Σ −ln *p_v* over variants shared inside the pair's own footprint.
- **Rarity** — from `atlas.study.parquet`, whose per-variant `variant_count` /
  `sample_count` are already the carrier and covering-sample counts, so no
  `CoverageIndex` rebuild.
- **Blocking** — inverted index over variants with ≤ K carriers. This is what
  makes the problem tractable at all: the 3.1×10¹⁰ sample pairs are never
  enumerated, and the real cost is Σ C(k,2) over rare variants.
- **Footprint algebra** — the `Footprint` class, two-pointer intersection,
  cached per design pair.
- **Threshold** — location/scale fitted to the bulk of the test distribution,
  floored at ln(N).

Going atlas-wide costs only **~5 nats** of multiple-testing (24.2 vs 19.0), under
half a shared private variant. Scale is not the obstacle.

## What actually changes

### 1. The action changes, and that raises the validation bar

This is the most important consequence and it must be settled before any code.

CMA-66's action was **panel-level exclusion**. Once that was the unit of action,
per-hit precision stopped mattering — a band that was ~half false positives was
irrelevant because whole panels were being dropped. That reasoning is what
justified descoping the permutation null and the OncoTree concordance check.

Full-atlas has a **per-pair** action: drop one side of each detected duplicate.
Precision now propagates directly into the atlas, so those two descoped items
come back as **requirements**:

- **A permutation null**, replacing CMA-66's extrapolated decay rate. That
  extrapolation was flagged as the weakest step in the analysis; it was tolerable
  only because the T5a excess was 68–84×. Per-pair decisions cannot rest on it.
- **OncoTree concordance** as an orthogonal per-hit check. Both sides carry
  `oncotree` in `samples.tsv`, so it is nearly free, and it measures the
  false-positive rate directly instead of inferring it from a decay curve.

Decide the drop policy up front too: which side loses, and does a duplicate
cluster collapse to one sample or get excluded entirely?

### 2. Three power regimes, so thresholds must be per class

Median covered variants per sample: REBC 636, ALCHEMIST 116, CPTAC_open 84,
TCGA 60, AACR_genie 5, FM 4. A single global threshold across a 100× range in
variant density is meaningless.

| class | shared footprint | expected behaviour |
|---|---|---|
| exome × exome | ~35 Mb | hundreds of nats; trivially separable |
| panel × exome | panel's ~1 Mb, **nested** inside the exome | panel contributes its full variant budget — better than it sounds |
| panel × panel, same assay | ~1 Mb | the hard case CMA-66 characterised; ~2 shared rare variants needed |
| panel × panel, cross assay | small and variable | expect low, panel-dependent sensitivity; report as a bound |

Each class needs its own null, threshold, and sensitivity estimate. Report them
separately; never pool.

### 3. Scale needs a pre-flight, not an assumption

The exome studies make the inverted index far denser than anything CMA-66
exercised (REBC alone is 381 samples × ~636 variants). The candidate count has
never been measured atlas-wide.

## Step 0 — pre-flight (measure before building)

Same discipline that paid off in CMA-66: cheap measurements that can reshape or
kill the approach, in a standalone script with aggregate-only output.

- **(a) Candidate count.** Σ C(k,2) over variants with ≤ K carriers, atlas-wide
  and split by study pair. This is the real cost. If it explodes, K comes down or
  the exome classes get their own blocking parameters.
- **(b) Design-pair count.** Distinct (design_a, design_b) combinations needing a
  footprint — ~170 GENIE panels plus TCGA capture kits plus the exome/genome
  designs. Cacheable, but the count bounds the setup cost.
- **(c) Per-class power.** Shared footprint bp and per-sample variant budget for
  each study pair, which predicts sensitivity per class before any scoring.
- **(d) The free check.** TCGA ↔ CPTAC_open by name: legacy CPTAC proteogenomic
  cohorts were built on TCGA tumours and TCGA barcodes sometimes survive in CPTAC
  metadata. This may settle the highest-prior pair with no genomics at all, and
  doubles as ground truth for calibrating the exome × exome class.

## Steps

1. **Cohorts** — every sample across the six studies, each tagged with its
   coverage design (GENIE panel, TCGA capture kit, or the study's single design).
2. **Per design-pair footprints**, cached; skip pairs whose shared footprint is
   too small to carry signal, and report what was skipped.
3. **Rarity weights** — unchanged, atlas-wide.
4. **Candidates** — inverted index, K per class if (a) demands it.
5. **Scoring** — unchanged. The discordance penalty stays off by default; it
   double-counts the sharing signal and otherwise tracks TMB (see CMA-66).
6. **Calibration per class** — permutation null, per-class thresholds, sensitivity
   from same-`PATIENT_ID` GENIE pairs and from any name-level TCGA↔CPTAC truth set.
7. **Per-hit validation** — OncoTree concordance; `age_at_diagnosis` where both
   sides have it. Note FM-AD carries no dates and no sex (confirmed against the
   GDC API), so those checks are unavailable on any FM pair.
8. **Outputs** — aggregate summary JSON (shareable) plus a scored-pairs TSV that
   stays with the restricted data.
9. **Policy and impact** — per-OncoTree denominator changes, raw and
   sensitivity-corrected, before recommending any exclusion.

## Mistakes CMA-66 made — do not repeat

Each of these was found the hard way and cost a rewrite:

- **A raw upper quantile is not a threshold.** True positives sit in the tail
  being used as the cutoff, so they inflate the bar meant to catch them; and it
  degenerates at small n (59 candidates at FDR 0.01 put the index on the maximum,
  reporting exactly one hit whatever the data said). Fit to the bulk, floor at
  ln(N).
- **A flat discordance penalty is wrong.** Under the null `n_discordant ≈ n_a +
  n_b`; under the duplicate hypothesis it is `n_a + n_b − 2·n_shared`. The term
  differs almost entirely through `n_shared`, which the reward already counts.
- **Do not assume footprints nest.** FM turned out fully nested in the VICC
  panels but shared only 0.3–13% with the WAKE ones — a 300× spread. Measure per
  design pair.
- **Expected false positives must be scaled per class.** Scaled globally,
  `DUKE-F1-DX1`'s 30 hits looked like real overlap; scaled to its own 14,404
  candidates it sat exactly at 29 expected — pure noise.
- **Never reuse a footprint-reconstruction constant as a cohort definition.**
  `FM_PANEL_SEQ_ASSAY_IDS` excludes panels for coverage reasons, not provenance
  reasons; using it to define the search cohort silently dropped FoundationOne
  panels at DFCI, UMIAMI and Providence.

## Risks

- **Candidate explosion** in the exome classes — Step 0(a) exists to catch it.
- **Within-study duplicates will dominate the hit count.** GENIE alone has 93,137
  same-patient pairs from labels. Those are a *different* problem, already tracked
  separately; this scan must report cross-study and within-study separately or the
  cross-study signal will be buried.
- **Rarity weights are mildly circular** — a duplicated variant inflates its own
  carrier count. Negligible for pairs, but a large duplicate cluster would
  suppress its own weights.
- **A true duplicate found across studies has no obvious owner.** Which study
  keeps the sample is a policy question with downstream effects on every
  per-study statistic; it needs an answer before the scan produces a list.
