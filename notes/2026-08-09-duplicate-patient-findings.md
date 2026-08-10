# Cross-study duplicate-patient audit — findings (2026-08-09)

Findings from CMA-66. Design and the reasoning behind each choice are in
`notes/2026-08-07-duplicate-patient-detection-plan.md`; this note stands alone
and does not require reading it.

## Context

The atlas counts prevalence per sample, assuming each sample is an independent
patient. Two things break that. **Cross-study:** DUKE, VICC and WAKE run
FoundationOne clinically, so a patient tested at one of those sites can appear
both in FMI's own dataset (→ FM-AD) and in that site's GENIE submission. Sample
IDs are unrelated between the two — GDC `submitter_id` vs `GENIE-DUKE-*` — so
only genomics can detect it. **Within-study:** GENIE carries multiple samples per
patient. Duplication inflates numerator and denominator together, so the bias
largely cancels for common variants; the damage concentrates in rare variants and
small OncoTree leaves, which is where the atlas is most interesting.

This was an audit, not a correction — measure first, then decide. It measured
both mechanisms.

## Headline

**Two GENIE panels are majority-duplicates of FM-AD and have been excluded**
(`DUKE-F1-T5A`, `VICC-01-T5A`; PR #43 / CMA-55). Cohort-wide the cross-study
overlap is ~2% of FM-AD, but it is not spread evenly — it is almost entirely
those two panels, and within them 62–74% of samples match an FM-AD case.

**Separately, and larger: 12.0% of GENIE patients contribute more than one
sample**, inflating GENIE's sample count ~20% over its patient count. That needs
no genomics and is tracked separately.

## Method in brief

Germline genotype concordance — the normal tool for this — is unavailable: FMI
strips germline before GDC ingest and GDC hosts no reads for FM-AD, leaving ~1%
of a germline-inclusive call set. What remains is rare somatic passengers, and
they are informative because nearly all are private (FM mean multiplicity 1.45).

Each candidate pair scores as a log-odds sum, Σ −ln *p_v*, over variants shared
inside that pair's own footprint (FM's design ∩ that sample's panel BED), with
*p_v* the atlas-wide frequency among samples covering the locus. A shared private
variant is worth ~11–12 nats. Candidates come from an inverted index over rare
variants, so the scan never enumerates all pairs. The null is fitted to the bulk
of the test distribution itself — which carries the cross-study batch effects a
within-GENIE null would miss — and floored at ln(N) = 19.0 nats over the full
1.85×10⁸ pair space.

Scope: FM-AD (18,004) × GENIE Tier 1 + Tier 2 (FoundationOne and F1-site panels).
11 panels cleared the footprint floor, 10 produced candidates, 43,684 candidate
pairs, 401 above threshold. Sensitivity **72.9%**, measured on 580 same-patient
GENIE pairs.

## What the evidence supports

![Per-panel score distributions against the null](2026-08-09-duplicate-null-by-panel.png)

Expected false positives come from the null's own measured decay (0.70 nat⁻¹),
scaled to each panel's candidate count — which is what makes the comparison fair,
since a panel with 14,404 candidates earns ~29 chance hits for free:

| panel | found | expected by chance | excess |
|---|---:|---:|---:|
| `DUKE-F1-T5A` | 59 | 0.7 | **84×** |
| `VICC-01-T5A` | 245 | 3.6 | **68×** |
| `VICC-01-T7` | 29 | 13.3 | 2.2× |
| `DFCI-F1-AB1` | 21 | 15.4 | 1.4× |
| `DUKE-F1-DX1` | 30 | 28.6 | 1.05× |
| `DUKE-F1-T7` | 7 | 8.0 | 0.9× |
| `VICC-02-XTV4` / `PROV-…LIQUIDCDX` / `VICC-01-DX1` | 5 / 4 / 1 | 7.8 / 6.5 / 1.6 | below noise |

Everything outside T5a is consistent with chance. `DUKE-F1-DX1` sits *exactly* at
its noise floor and four panels fall below theirs, so an earlier reading of this
data — that duplication was present across all FoundationOne generations — did
not survive scaling the expectation per panel.

**Three independent reasons this is not a shared-pipeline artifact:**

1. **The null is identical on every panel** — median 8.4–8.7 nats, 99.9th
   percentile 14–19. No panel has a shifted or inflated null, so an excess tail
   cannot be blamed on panel-specific artifacts.
2. **A vendor-pipeline artifact would have to hit DX1 and T7 too.** They run the
   same FoundationOne pipeline and sit at noise. The effect is specific to one
   generation, at two independent institutions.
3. **The matching is near-bijective** — 350 of 372 FM samples pair with exactly
   one GENIE sample. Artifact-driven false positives produce many-to-many
   clusters, not 1:1.

T5a is the oldest FoundationOne generation, matching FM-AD's collection era, so
the Duke/Vanderbilt patients tested on T5a are exactly those whose results would
have reached FMI and then FM-AD.

## How much of the T5a panels is duplicated

| panel | matched / total | observed | sensitivity-corrected |
|---|---:|---:|---:|
| `VICC-01-T5A` | 242 / 392 | 62% | 85% |
| `DUKE-F1-T5A` | 59 / 80 | 74% | **101%** |
| combined | 301 / 472 | 64% | 87% |

Duke exceeding 100% means the correction has run out of headroom — what appears
if essentially the whole panel is already in FM-AD.

The observed figure is a **floor**, for a reason the method predicts: T5a samples
carry a median of 5 covered variants, a pair needs roughly two shared *rare*
variants to reach 19 nats, so any sample with 0–1 covered variants — or whose
variants are all common drivers earning ~0 nats — is undetectable however genuine
the duplicate. Two caveats pull opposite ways: the denominator counts only
samples with ≥1 covered variant, so the fraction of the full panel is slightly
lower; and the 72.9% sensitivity was measured on *different-specimen* pairs and
is itself a lower bound for the same-specimen case, so the corrections overshoot.

Anywhere in 64–90% is far past salvageable, which is what made panel-level
exclusion the right action rather than pair-level correction.

## Prevalence impact

Stable across thresholds — the raw count halves but the corrected estimate barely
moves, because sensitivity falls in step:

| cut (nats) | FM samples | raw | sensitivity | corrected |
|---:|---:|---:|---:|---:|
| 19.0 | 372 | 2.07% | 72.9% | 2.83% |
| 24 | 254 | 1.41% | 65.9% | 2.14% |
| 35 | 173 | 0.96% | 53.1% | 1.81% |

**~2% of FM-AD**, dominated by T5a (92–98% of hits at the stricter cuts). This is
a cohort-level figure and understates what happens in small OncoTree leaves,
which has not yet been measured — see follow-ups.

## Within-study duplication (no genomics needed)

GENIE carries 266,615 samples over 222,891 patients. **26,841 patients (12.0%)
have more than one sample**, up to 24, giving 93,137 same-patient pairs and ~20%
sample-count inflation. Distribution: 196,050 patients with 1 sample, 19,610 with
2, 4,049 with 3, 1,327 with 4, 578 with 5, and a tail beyond.

This is larger than the cross-study effect the ticket set out to measure, and is
readable straight off `PATIENT_ID`.

## What's open

- **The expected-false column rests on extrapolating the null's measured decay
  rate**, not on a permutation null. It is the weakest step in the analysis. No
  decision currently hangs on it — the T5a excess is 68–84× — but it should be
  replaced before these numbers are published.
- **The marginal band was never resolved.** Of 401 hits, 138 sit in 19–24 nats
  where ~72 false positives are expected — roughly half noise. Panel-level
  exclusion made per-hit precision irrelevant, so this was deliberately dropped.
- **`VICC-01-T7` (2.2×, 29 vs 13.3) is undecided** — the only non-T5a panel above
  noise. OncoTree concordance on its 29 hits would settle it cheaply.
- **A single global threshold was used** where the design calls for per-panel
  thresholds. The per-panel expected-false comparison achieved the same end, but
  less directly.
- **FM-AD carries no dates and no sex** (confirmed against the GDC API: 0/300
  cases populate `year_of_diagnosis`, `days_to_collection`, or
  `demographic.gender`; only `age_at_diagnosis`). This rules out the orthogonal
  checks that would most cheaply validate individual hits.

## Actions taken and follow-ups

- **Done:** `DUKE-F1-T5A` and `VICC-01-T5A` excluded via a new curated
  whole-panel dropout mechanism (`genie_artifact_filter.panel_dropout.curated`),
  PR #43 / CMA-55. The GENIE side was dropped rather than the FM side: 472
  samples against FM-AD's 18,004, those patients remain represented through their
  sites' other panels, and FM's coverage design is built from
  `genomic_information.txt` rather than GENIE samples, so the reconstruction is
  unaffected.
- **Next:** re-run the atlas and measure the per-OncoTree delta, especially in
  small leaves.
- **Separate ticket:** unify multiple samples per patient (union of mutations,
  counted as one sample) — the 12% finding above.
- **Separate ticket:** full-atlas all-vs-all duplicate detection. Feasible: the
  3.1×10¹⁰ pairs are never enumerated because blocking on rare variants makes the
  cost Σ C(k,2) over rare variants, and the multiple-testing cost of going
  atlas-wide is only ~5 nats (24.2 vs 19.0), under half a shared variant. The real
  work is per-study-pair thresholds, since power varies enormously with variant
  density (median variants/sample: REBC 636, ALCHEMIST 116, CPTAC 84, TCGA 60,
  GENIE 5, FM 4). **TCGA ↔ CPTAC_open is the obvious first target** — legacy CPTAC
  cohorts were built on TCGA tumors, both are exomes on a shared ~35 Mb footprint,
  and a true duplicate would score in the hundreds of nats; TCGA barcodes
  sometimes survive in CPTAC metadata, so a name-level check may settle it before
  any genomics.

## Provenance

Every number here comes from two runs against the production `prepared/` tree on
2026-08-09, neither of which is reproducible from this repository alone (the
restricted data is not accessible from a development worktree):

- `scripts/duplicate_audit_feasibility.py` → `duplicate_audit_feasibility.json`
  — cohort sizes, per-panel footprints, VAF availability, variant budgets.
- `scripts/duplicate_patient_audit.py` → `duplicate_audit_summary.json`
  (aggregate) and `duplicate_audit_pairs.tsv` (scored pairs).

Those outputs live with the restricted data rather than in git. The two JSONs are
aggregate-only by construction and could be checked in; the pairs TSV names
individual samples and must not be. `.gitignore` covers all three by filename so
a run writing into the worktree cannot be committed by accident.

Re-running requires the base dir; see the usage block in each script for the
two-root argument layout (`prepared/` is relative to the workflow directory,
`data/` hangs off `config.yaml`'s `base_dir`).
