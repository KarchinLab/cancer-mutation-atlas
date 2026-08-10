# Duplicate-patient detection — audit plan (2026-08-07)

Plan for an audit of patient-level duplication between FM-AD and AACR-GENIE.
Written to be picked up in a separate worktree; nothing here has been
implemented yet.

Revised 2026-08-07 after a code review of the first draft. Changes: per-panel
footprints instead of one global intersection, symmetric germline filtering,
an empirical null taken from the test distribution, a three-tier GENIE cohort,
and a redaction contract for a restricted-access environment. The superseded
reasoning is called out inline where it was wrong, so the audit doesn't
rediscover it.

## Operating constraints

The production `prepared/` tree is not accessible from the development
worktree. Scripts are written here and **run by the data owner**, who returns
filtered output. Two consequences bind the design:

- **Every script must have an aggregate-only output mode.** Counts,
  distributions, quantiles, bp totals — never sample IDs, patient IDs, or
  variant keys. `--summary-only` is the default; emitting the scored-pairs TSV
  requires an explicit flag and that file never leaves the environment.
- **Diagnostics are separated from the audit proper**, so the cheap
  go/no-go numbers can be obtained in one short run before anything expensive
  is written. That is what Step 0 is.

Run everything with `uv run` per `AGENTS.md`.

## Context

The atlas counts prevalence per sample, assuming samples are independent
patients. They are not. Three mechanisms break the assumption, and they are not
equally detectable:

1. **Cross-study, same assay.** DUKE, VICC and WAKE run FoundationOne
   clinically and submit results to GENIE under their own `SEQ_ASSAY_ID`s
   (`DUKE-F1-T5A`, `VICC-01-T7`, `WAKE-CLINICAL-DX1`, …) — already documented in
   the `workflow/rules/FM.smk` module docstring, where those disclosures are
   what reconstructs FM's coverage design. A patient tested at one of those
   sites can plausibly appear both in FMI's own dataset (→ FM-AD) and in that
   site's GENIE submission. In the limit this is **the same specimen and the
   same variant calls reported twice**. Sample IDs are unrelated (GDC
   `submitter_id` vs `GENIE-DUKE-*`), so ID matching cannot detect it — only
   genomics can.
2. **Cross-study, different assay.** FMI is a national reference lab, not a
   DUKE/VICC/WAKE-only vendor. Any GENIE contributor that also sends specimens
   to FMI produces the same duplication with an institution-specific panel
   (MSK-IMPACT, DFCI-ONCOPANEL, …) on the GENIE side. Different assay,
   different specimen aliquot, much smaller shared footprint — harder, but
   **there is no reason to think the mechanism is rarer**, and MSK-IMPACT alone
   is a large fraction of GENIE.
3. **Within-study.** GENIE carries multiple samples per patient (primary + met,
   serial timepoints). Each currently counts as an independent sample.

Duplication inflates numerator and denominator together, so for common variants
the prevalence bias largely cancels. The damage concentrates in **rare variants
and small OncoTree leaves** — precisely where the atlas is most interesting.

**This is an audit, not a correction.** It measures whether overlap is material
enough to justify building a dedup stage. Same measure-then-decide shape as
CMA-40 (REBC artifacts) and CMA-43 (silent variants).

## Why the method is what it is

Duplicate detection in genomics is normally germline genotype concordance
(CrosscheckFingerprints, somalier, NGSCheckMate). **That is unavailable here.**

FM-AD carries 144,153 records over 18,004 cases = 8.0 raw variants/case
(`notes/2026-08-01-fm-qc-findings.md`), against ~700 expected germline variants
for a ~1.1 Mb panel footprint at typical exome density (~0.65 variants/kb of
target). FM's own germline flags (`gdc_pon` + `common_in_gnomAD`, 2,625 records
cohort-wide) account for 0.15 records/case. So FM's files hold roughly 1% of a
germline-inclusive call set: FMI's clinical pipeline removes germline before GDC
ingest, and GDC hosts no aligned reads for FM-AD (see the `FM.smk` docstring),
so there is no re-genotyping path. GENIE is the same story at ~13 records/sample.

What remains is rare somatic passengers, and they are more informative than the
low counts suggest: FM has 97,632 unique variants from 141,528 records, **mean
multiplicity 1.45**. Nearly every variant is private.

### What a shared variant is actually worth

Numbers below are from the Step 0 run of 2026-08-07 (see results section).

A shared private variant is worth `-ln(p_v)`, where `p_v` is estimated over the
samples **covering that locus**, atlas-wide — not over FM alone. FM's footprint
is exonic and is covered by essentially all of GENIE (218,156 samples carrying
variants) plus the exome studies, so a singleton is worth **~11.5–12.5 nats**.

Bonferroni over the *effective* Tier-1 pair count (18,004 FM × 6,369 samples on
the six usable Tier-1 panels = 1.15×10⁸) is **18.56 nats**. Two shared
singletons give 23–25, so **two shared private variants clear threshold with
5–6 nats of headroom** — enough to absorb a discordance penalty.

An intermediate revision of this plan asserted 9.8 nats per variant and a
three-variant operating point. That used an FM-only 18,004 denominator, which
is not what Step 3 computes. **The original estimate of 11–12 nats and a
two-variant operating point was correct**, and the difference matters: with
~4 FM variants and imperfect re-detection, `P(≥2 shared)` is far larger than
`P(≥3 shared)`, so expected sensitivity is materially better than that revision
implied.

### The variant budget is smaller than 8/sample

8.0 is a *raw record* count. `cma collate` emits a per-sample row only when the
variant falls inside that sample's own coverage (`collate.py:371`,
`is_covered_from_groups`), so the per-sample parquet — the audit's input — is
already coverage-filtered. Measured: **FM median 4, mean 6.28**; Tier-1 GENIE
**median 6, mean 8.35**. Also, 447 of 18,004 FM samples carry no covered
variant at all and can never be matched.

The median is the number that governs detection: duplicate pairs are drawn
uniformly over samples, not weighted toward the hypermutators that pull the mean
up. Plan for ~4 informative variants on the FM side of a typical pair, before
intersecting footprints and before re-detection loss.

### Why not restrict to F1 panels — the corrected cohort argument

The draft restricted the GENIE side to F1-assayed samples on two grounds. Only
one of them survives.

**The statistical ground does not.** Widening from Tier-1 F1 samples (~3k) to
all retained GENIE samples (~120k) multiplies the pair count by ~40:
**~3.7 nats**, under Bonferroni, which is the pessimistic accounting. That is
less than four tenths of one shared private variant. Restricting the search to
buy 3.7 nats while giving up the mechanism-2 population is a bad trade.

**The physical ground does.** Same assay, same vendor pipeline, near-comparable
footprint ⇒ high re-detection probability per variant. A cross-assay pair has a
smaller shared footprint and lower per-variant re-detection, so its sensitivity
is genuinely worse. But that is a reason to **expect and report lower
sensitivity per panel**, not to exclude those panels from the scan — an
undetected duplicate class is indistinguishable from an absent one, and
excluding it up front guarantees the audit cannot tell them apart.

Footprints must still be computed per panel, but the measured reason is
sharper than the one an intermediate revision gave. That revision argued FM
could not be nested in any single institution's panel, since
`_fm_panel_generation_bed` (`FM.smk:280`) **unions** across institutions before
`intersect_all` across generations, and `workflow/README.md` records gene counts
varying 3–4×. On real data FM **is** fully nested in `VICC-01-T5A` and
`VICC-01-T7` (100.00%) and in `VICC-01-DX1` / `DUKE-F1-DX1` (99.99%), and nearly
so in `DUKE-F1-T5A` (92.7%) and `DUKE-F1-T7` (93.5%).

The real problem is WAKE, and it is not a 3–4× spread but up to **300×**:
`WAKE-CLINICAL-T5A` discloses 3,236 bp against `VICC-01-T5A`'s 1,256,480 bp.
The three WAKE Tier-1 panels share 0.3% / 2.4% / 13.1% of FM's footprint and
cannot be scored against it. So per-panel footprints are required — to *exclude*
three panels, not to correct a general spread — and the machinery that does it
is what makes the wider Tier-3 scan nearly free.

## Step 0 results (run 2026-08-07)

**All five checks pass — the audit is feasible.** Build it.

| Check | Verdict |
|---|---|
| (a) panel dropout | **PASS.** 86 of 167 panels blacklisted, 8 of 9 Tier-1 survive. The drop, `WAKE-CLINICAL-T5A`, went as `small_no_normal+high_artifact_ratio` and is the 3,236 bp disclosure — no loss. |
| (b) positive set | **PASS, thin.** 158 same-`PATIENT_ID` Tier-1 pairs (146 patients). Enough to calibrate, but sensitivity carries ≈±8% at mid-range. |
| (c) VAF | **PASS.** FM 100%, GENIE 98.6%, all Tier-1 panels 100%. The discordance penalty is computable as designed; the presence-only fallback is not needed. |
| (d) variant budget | FM median 4 / mean 6.28; Tier-1 GENIE median 6 / mean 8.35. 447 FM samples carry no covered variant and can never match. |
| (e) footprints | **PASS with three exclusions.** FM = 961,957 bp. Six Tier-1 panels share 92.7–100.0%; `WAKE-CLINICAL-DX1`/`T7`/`T5A` share 13.1/2.4/0.3% and are unusable. |

**Cohorts.** FM 18,004 (17,557 with ≥1 covered variant). GENIE 266,615 retained
— Tier 1 8,408, Tier 2 6,913, Tier 3 249,338, heme-excluded 1,956. **Effective
Tier 1 = 6,369** samples, on the six DUKE/VICC panels sharing ≥80% of FM; the
remaining 2,039 sit on WAKE panels with no usable shared footprint.

**Open, and needed before calibration:** how many of the 158 positive pairs fall
on the six *usable* panels rather than the three WAKE ones. That subset, not
158, is what bounds the sensitivity estimate. Step 0 should report it split by
usable/unusable panel.

**Tiering defects found and fixed.** Both were mistiering real samples:

- FoundationOne is **not confined to DUKE/VICC/WAKE**. `DFCI-F1-AB1`,
  `DFCI-F1-CF3` and `PROV-FOUNDATIONONELIQUIDCDX` are retained in the cohort,
  and `DFCI-F1-CF2` plus `UMIAMI-FD-F1{CDX,H,L}` are among the blacklisted
  panels — all FoundationOne, all demoted to Tier 3 by an institution-prefix
  rule. `panels.py` now also matches FoundationOne branding in the name.
- `VICC-01-MYELOID` (1,238 samples) was Tier 2 on its `VICC-` prefix. It is a
  blood-cancer assay and FM-AD has no leukemia/lymphoma cases, so it is now
  heme-excluded.

Two of the F1-branded panels (`PROV-FOUNDATIONONELIQUIDCDX`, `UMIAMI-FD-F1L`)
are **liquid biopsy**. A tissue FM-AD case and a ctDNA GENIE sample from one
patient is a genuine patient duplicate, but concordance will be far lower than
tissue-to-tissue. Report them as their own stratum rather than pooling.

**Step 8 already answers itself, and the number is large.** GENIE carries
266,615 samples over 222,891 patients: **26,841 patients (12.0%) have more than
one sample**, up to 24, giving 93,137 same-patient pairs. That is ~20% inflation
of the sample count relative to patients, present in the atlas today, measured
from labels with no genomics. Distribution: 196,050 patients with 1 sample,
19,610 with 2, 4,049 with 3, 1,327 with 4, 578 with 5, 353 with 6, and a tail to
24. **Within-study duplication is the larger and better-evidenced problem**; the
cross-study genomics below addresses the part labels cannot reach.

**Germline asymmetry: real but smaller than argued.** `germline_filter` removes
7.69% of GENIE rows against 4.20% of FM rows — roughly 1.8×, not the
GENIE-only asymmetry the Step 3 rationale claimed. FM does carry germline
leakage past its own `gdc_pon`/`common_in_gnomAD` flags; the FM QC note's 0.6%
is unique variants post-coverage, which is not comparable to a per-sample row
share. **The Step 3 decision is unchanged** — the filtered table removes a real
3.5-point asymmetry for free — but the effect being corrected is modest.

## Audit results (run 2026-08-09, Tier 1 + Tier 2)

43,684 candidate pairs over 10 scoreable panels; threshold **19.03 nats**, which
was the `ln(n_pairs)` floor rather than the fitted null (15.07). 401 pairs
cleared it. Sensitivity **72.9%** (423/580 same-`PATIENT_ID` positives).

![Per-panel score distributions against the null](2026-08-09-duplicate-null-by-panel.png)

**The signal is confined to the two T5a panels.** Expected false positives are
extrapolated from the null's own decay and scaled to each panel's candidate
count — which is what makes the comparison fair, since a panel with 14,404
candidates earns ~29 chance hits for free:

| panel | found | expected by chance | excess |
|---|---:|---:|---:|
| `DUKE-F1-T5A` | 59 | 0.7 | **84×** |
| `VICC-01-T5A` | 245 | 3.6 | **68×** |
| `VICC-01-T7` | 29 | 13.3 | 2.2× |
| `DFCI-F1-AB1` | 21 | 15.4 | 1.4× |
| `DUKE-F1-DX1` | 30 | 28.6 | 1.05× |
| `DUKE-F1-T7` | 7 | 8.0 | 0.9× |
| `VICC-02-XTV4` / `PROV-…LIQUIDCDX` / `VICC-01-DX1` | 5 / 4 / 1 | 7.8 / 6.5 / 1.6 | below noise |
| `VICC-02-XTV3` | 0 | 1.1 | — |

Everything outside T5a is consistent with chance. `DUKE-F1-DX1`'s 30 hits sit
*exactly* at its noise floor, and four panels fall below theirs. `VICC-01-T7` at
2.2× is the only non-T5a case worth a second look.

**Why this is not a panel-specific artifact.** The null is identical on every
row — median 8.4–8.7 nats, 99.9th percentile 14–19 — so no panel has a shifted
or inflated null. A shared-vendor-pipeline artifact would also have to hit DX1
and T7, which run the same FoundationOne pipeline and sit at noise. Two further
signals point the same way: the matching is near-bijective (350 of 372 FM
samples pair with exactly one GENIE sample, where artifact-driven false
positives give many-to-many clusters), and T5a hits are *stronger* as well as
more numerous (median 39.2 nats vs 20.4).

**Interpretation.** T5a is the oldest FoundationOne generation, matching FM-AD's
collection era, so the Duke/Vanderbilt patients tested on T5a are exactly those
whose results would have reached FMI and then FM-AD. In absolute terms ~62% of
`VICC-01-T5A` and ~74% of `DUKE-F1-T5A` samples match an FM case.

**Impact, stable across thresholds** — raw count halves but the corrected
estimate barely moves, because sensitivity falls in step:

| cut | FM samples | raw | sensitivity | corrected |
|---:|---:|---:|---:|---:|
| 19.0 | 372 | 2.07% | 72.9% | 2.83% |
| 24 | 254 | 1.41% | 65.9% | 2.14% |
| 35 | 173 | 0.96% | 53.1% | 1.81% |

**~2% of FM-AD is duplicated in GENIE**, dominated by T5a (92–98% of hits at the
stricter cuts). Confidence stratifies: ≥35 nats (176 pairs, ~2 expected false)
is certain; 24–35 (87 pairs, ~13) is high; 19–24 (138 pairs, ~72) is roughly
half noise.

### Conclusion: exclude both T5a panels

Counting distinct GENIE samples matched, `VICC-01-T5A` is 242/392 (62%) and
`DUKE-F1-T5A` 59/80 (74%) — combined **301/472, 64% observed**. Dividing by the
measured 72.9% sensitivity gives 85%, **101%**, and 87% respectively; Duke
exceeding 100% means the correction has run out of headroom, which is what
appears if essentially the whole panel is already in FM-AD.

The observed figure is a floor, for the reason the method predicts: T5a samples
carry a median of 5 covered variants, a pair needs roughly two shared *rare*
variants to reach 19 nats, so any sample with 0–1 covered variants — or whose
variants are all common drivers earning ~0 nats — is undetectable however
genuine the duplicate. Two caveats pull opposite ways: the denominator counts
only samples with ≥1 covered variant, so the fraction of the full panel is
slightly lower; while the 72.9% sensitivity was measured on different-specimen
pairs and is itself a lower bound for the same-specimen case, so the corrected
figures likely overshoot.

Anywhere in 64–90% is far past the point where the panels are salvageable.
**Recommendation: drop `DUKE-F1-T5A` and `VICC-01-T5A` from the atlas cohort**
— the policy exclusion this plan anticipated, rather than a detector tuned until
it looks clean. Drop the *GENIE* side: it is 472 samples against FM-AD's 18,004,
those patients remain represented through their sites' other panels, and FM's
coverage design reads `genomic_information.txt` rather than GENIE samples, so
the reconstruction is unaffected.

## Remaining steps, revised

Excluding whole panels rather than individual pairs **retires most of the
outstanding validation**: per-hit precision stops mattering once the unit of
action is a panel, so the marginal 19–24 nat band no longer needs resolving.

1. **Implement the exclusion** — **done, PR #43 / CMA-55.** An earlier draft of this step named
   `workflow/resources/genie_panel_blacklist.tsv`; that was wrong. Despite its
   name that file is the *site*-level blacklist (`panel, chrom, pos, ref, alt,
   reason`) and blacklists individual variants. No curated whole-panel
   mechanism existed — `genie_panel_dropout_list` was purely data-driven — so
   one was added: `genie_artifact_filter.panel_dropout.curated` in
   `config.yaml` (panel → reason), unioned into the dropout list by
   `add_curated_panel_dropouts`. Curated panels keep their QC stats in
   `panel_dropout_list.tsv` and are tagged `curated:<reason>`; a panel already
   caught by a data-driven rule gets the tag appended rather than replacing its
   reason. Unknown panel names are warned about, since a typo'd exclusion would
   silently leave in the atlas exactly the samples it was meant to remove.
2. **Decide `VICC-01-T7`** (2.2× excess, 29 found vs 13.3 expected) — the only
   non-T5a panel above noise, and the only case where the leftover validation
   still earns its keep. OncoTree concordance on its 29 hits settles it cheaply.
3. **Re-run the atlas and quantify the delta** — per-OncoTree denominators and
   the largest single-variant prevalence shift, before and after. The ~2%
   cohort-level figure understates what happens in small leaves, which is the
   whole reason this audit exists.
4. **Tier 3 as a bound, not a hunt.** The per-panel expected-false comparison
   makes this cheap: run the sweep, report observed vs chance for each of the 62
   retained panels, and publish the bound. Do not chase individual Tier-3 hits —
   at cross-assay footprints the marginal band is mostly noise.
5. **Split out within-study duplication.** 26,841 GENIE patients (12.0%) carry
   more than one sample, 93,137 same-patient pairs, ~20% sample-count inflation.
   That is **larger than the cross-study problem this ticket set out to measure**,
   needs no genomics, and deserves its own ticket and its own policy decision
   (collapse to one sample per patient, or weight).
6. **Findings note** — **done:** `notes/2026-08-09-duplicate-patient-findings.md`,
   written to stand alone. This file remains the design record and keeps the
   reasoning, including the parts that turned out to be wrong; the findings note
   is what someone should read to learn the result.

Descoped, with reasons: **per-panel thresholds** (the implementation uses one
global cut; the per-panel expected-false comparison achieved the same end),
**a permutation null** (would firm up the expected-false column, but no decision
now hangs on it), and **OncoTree/age concordance** as general validators (kept
only for step 2).

## Method

New standalone scripts following the `scripts/fm_germline_filter_audit.py` /
`scripts/rebc_artifact_audit.py` pattern: argparse, usage block in the module
docstring, TSV + JSON outputs, run by hand against a production base dir.
**No Snakemake rule** — audit-first.

**Step 0 — feasibility diagnostics (`scripts/duplicate_audit_feasibility.py`).**
A separate, small script that prints aggregate counts only, written and run
before the audit script exists.

The `(a)`–`(e)` labels are local to this plan and the script — they are not
GENIE or CMA terminology. Each names one precondition the audit needs, and each
can kill or reshape the approach on its own:

| | Question | Killed if |
|---|---|---|
| (a) | Did the GENIE prep already discard the FoundationOne panels? | they're blacklisted → nothing to compare FM against |
| (b) | How many GENIE patients have two samples? | too few → no ground truth to measure sensitivity |
| (c) | Is VAF populated? | absent → the discordance penalty can't be computed |
| (d) | How many variants does a typical sample carry? | too few → no pair can reach threshold |
| (e) | How much of FM's footprint does each panel overlap? | too little → no shared loci to match on |

- **(a) Panel dropout.** `workflow/resources/genie_panel_blacklist.tsv` is
  header-only, so panel dropout is entirely data-driven via
  `select_blacklisted_panels`; the May run dropped 27.4% of GENIE records.
  Check `prepared/AACR_genie/panel_dropout_list.tsv` against the F1 assay IDs.
  If most Tier-1/Tier-2 panels are blacklisted, the same-assay arm collapses
  and only the cross-assay arm remains.
- **(b) Positive-set size.** Count same-`PATIENT_ID` sample pairs within
  GENIE-F1, and within all of GENIE, from `PATIENT_ID` in
  `data/AACR_genie/data_clinical_sample.txt` joined to the *retained*
  `prepared/AACR_genie/samples.tsv`. **Below ~30 Tier-1 positive pairs there is
  no power to estimate sensitivity**, and Step 6's positive set is decorative.
  This is a genuine kill check, not a nice-to-have.
- **(c) VAF availability.** `AACR_genie.smk:235` populates depth only
  `if "t_alt_count" in df.columns`, and blanks become `None` through the
  BED round-trip. Report the fraction of non-null `vaf` in the per-sample
  parquet, **split by study and by panel**. If F1-panel rows largely lack
  depth, the discordance penalty of Step 5 cannot be computed and must be
  replaced by a presence-only asymmetry term.
- **(d) Variant budget.** Per-sample covered-variant count distribution
  (median, quartiles, mean) for FM and per GENIE panel, from the per-sample
  parquet — the post-`coverage_pad_bp` replacement for the QC-note figures
  above.
- **(e) Footprint bp.** `|FM_coverage ∩ panel_p|` per panel, with the fraction
  of FM's own footprint it represents. Cheap enough to belong in Step 0 rather
  than waiting for Step 2, and equally capable of ending things: if no Tier-1
  panel shares even half of FM's ~1 Mb design, per-pair power is well below the
  estimate above and the headline arm is weaker than Tier 3's breadth.

Also reported, since it costs one extra read and settles the Step 3 argument
empirically: the **germline asymmetry** between
`atlas.per_sample.parquet` and `atlas.germline_unfiltered.per_sample.parquet`,
per study. Expect a large GENIE-side delta against a near-zero FM-side delta.

Output: one JSON of aggregates, safe to share out of the environment. The
script asserts the redaction contract (no sample or patient identifiers in the
output) before writing, rather than relying on review.

**Status: implemented.** `scripts/duplicate_audit_feasibility.py`, verified
end-to-end against a synthetic fixture with known ground truth. Every argument
except `--out` is optional; absent inputs are reported as `skipped` so a
partial run still returns something.

**Step 1 — cohorts, in three tiers.** The GENIE side is scanned in full; the
tiers exist to stratify reporting, not to filter.

- **Tier 1 — generation-mapped F1.** The nine IDs in `FM_PANEL_SEQ_ASSAY_IDS`.
  Same assay, best footprint overlap, highest expected sensitivity. This is the
  headline arm.
- **Tier 2 — F1-family, unmapped.** `VICC-01-T4B` and the
  `WAKE-CLINICAL-AB*/CF*/R2D2` panels. `FM.smk` excludes these from the
  coverage reconstruction because they don't map onto a T5a/T7/DX1 generation
  — **a coverage-reconstruction criterion, not a patient-provenance one**.
  Patients on them were still FoundationOne-tested at a site that also feeds
  FMI, so they carry the Tier-1 prior and belong in the scan. Excluded from
  Tier 2: `VICC-01-D2` / `VICC-01-T6B` (HemeComplete/HemeOnc — a genuinely
  different assay, and FM-AD's oncotree mapping has no leukemia/lymphoma cases).
- **Tier 3 — everything else in GENIE.** The mechanism-2 population. Expect low
  and panel-dependent sensitivity; report it per panel so a null result is
  interpretable as a bound rather than as silence.

FM side: all of `prepared/FM/samples.tsv`. Report all cohort sizes.

**Step 2 — per-panel shared footprints.** For each GENIE panel *p* in scope,
compute `F_p = FM_coverage ∩ panel_p_coverage`, using `intersect_all` /
`merge_intervals` (`src/cancer_mutation_atlas/intervals.py`) over
`prepared/FM/coverage.bed` and the panel-tagged rows of
`prepared/AACR_genie/coverage.bed` (BED4, panel in column 3), with
`CoverageIndex` (`model.py:417`) for lookup.

**Not one global intersection.** A GENIE sample only ever carries variants from
its own institution's disclosed BED; a union footprint would make "variant
absent from the partner's rows" ambiguous between *not present* and *not
covered*, and the Step 5 penalty would fire on loci the partner's panel never
targeted. Report `|F_p|` in bp per panel, and the FM-side and GENIE-side
variant counts falling inside each — a panel whose `F_p` is a small fraction of
FM's ~0.9–1.1 Mb has correspondingly little power, which is the per-panel
sensitivity story Tier 3 needs.

**Step 3 — rarity weights, from the *filtered* table.** Read
`prepared/atlas.per_sample.parquet` — the **post**-germline-filter table
(`workflow/Snakefile:463`).

The draft specified `atlas.germline_unfiltered.per_sample.parquet` on the
grounds that it "retains what little germline leakage exists." It does — **on
the GENIE side only.** `FM.smk:141` drops `gdc_pon`/`common_in_gnomAD` rows at
prep time, before collation, so the unfiltered table is germline-bearing for
GENIE and germline-free for FM. Germline is precisely the high-VAF class the
Step 5 penalty targets, so the unfiltered table would penalize every true
FM×GENIE duplicate for germline variants structurally absent from FM, while the
GENIE×GENIE positive set takes no such hit. The filtered table is the symmetric
choice and costs nothing: rare private somatic passengers, the entire signal
here, survive the germline filter by construction.

Per variant, carrier count over samples covering that locus; weight
`w_v = -ln(p_v)` with add-one smoothing so a singleton is finite.

**Step 4 — candidate generation.** Restrict rows to FM ∪ GENIE before indexing
(the parquet spans exome studies whose carrier lists would dominate the scan for
no benefit). Inverted index from variant → carrier list, restricted to variants
with carrier count ≤ K (default 20). Emit pairs co-occurring at ≥1 rare variant.
Keeps the scan linear instead of all-pairs.

**Step 5 — scoring, against the pair's own footprint.** For a candidate pair
(FM sample *a*, GENIE sample *b* on panel *p*), score over `F_p` only:

- `+ w_v` for each variant shared by *a* and *b* inside `F_p`.
- **The discordance penalty is implemented but off by default.** Both earlier
  revisions of this plan required it. Testing against a fixture with planted
  duplicates showed it is wrong as specified: under the null the two samples
  share almost nothing, so `n_discordant ≈ n_a + n_b`, while under the duplicate
  hypothesis it is `n_a + n_b − 2·n_shared`. The term therefore differs between
  hypotheses almost entirely through `n_shared`, which the reward already
  counts — it double-counts the signal and otherwise subtracts a TMB-dependent
  constant. Concretely, a planted *different-specimen* duplicate with 3 shared
  variants scored **−3.6** with the penalty on and **+13.2** with it off,
  because 14 discordant calls — ordinary tumour heterogeneity, not assay
  dropout — outweighed real evidence. The stated motivation (stop hypermutators
  floating up on collisions) is already served by the rarity weighting, since a
  collision on a common variant earns ~0 nats. Enable via `--dropout-prob` only
  if the real-data positive set shows the scores need it.
- Footprint restriction still applies to both terms: a variant outside `F_p`
  can neither earn nor cost, because the partner's panel never targeted it.
- **Normalization is deferred.** Per-class thresholds (Step 6) already handle
  most of the cross-footprint incomparability, and an unvalidated normalizer
  would be another unmeasured knob. Revisit if the Tier-3 sweep, where
  footprints vary far more, needs it.

**Step 6 — calibration from the test distribution.** Three distributions, with
the null taken from the right place:

- **Primary null — a location/scale fit to the FM×GENIE *bulk*, not a raw upper
  quantile of it.** A raw quantile fails twice: the true positives sit in the
  tail being used as the cutoff, so they inflate the very threshold meant to
  catch them; and it degenerates at small n (with 59 candidates at FDR 0.01 the
  index lands on the maximum, reporting exactly one hit whatever the data says
  — observed in testing). Fit median and MAD-derived σ to the lower 95% of
  scores, take a normal deviate at the Bonferroni level over the **full** pair
  space, and floor the result at `ln(n_pairs)` — the plan's ~18.6-nat bound for
  Tier 1, which keeps the answer sane if the fitted scale collapses. The
  summary records which of the two is binding. Even under materially bad
  overlap, ≥99.99% of FM×GENIE pairs are non-duplicates, so the bulk of the
  test distribution *is* the null, and it carries the cross-study batch effect
  for free. Set the threshold from its tail (empirical-null / BH-FDR framing
  rather than raw Bonferroni).
- **Cross-check null — random cross-`PATIENT_ID` pairs within GENIE-F1.** The
  draft made this the primary calibrator. It cannot be: it shares neither the
  filter regime (site blacklist on GENIE only; prep-time germline strip on FM
  only), nor the footprint, nor the build handling (FM native hg38, GENIE lifted
  from hg19) with the test set. The draft's reasoning that a same-assay null
  absorbs shared FFPE/chemistry artifacts is correct as far as it goes, but the
  cross-study batch effect is the larger one here and a within-GENIE null cannot
  absorb it. Keep it as a sanity comparison only.
- **Positive — same-`PATIENT_ID` GENIE sample pairs**, per tier. Free ground
  truth; size established in Step 0(b).

Thresholds are set **per comparison class** (FM×Tier-1, FM×Tier-2, FM×Tier-3
per panel, GENIE×GENIE, FM×FM) — different footprints and filter regimes mean
one raw threshold across classes is not meaningful even after normalization.

Report the specimen asymmetry when reporting sensitivity: positives are
*different specimens from one patient* (the harder case), while a cross-study
duplicate may be the same specimen reported twice (easier). Measured
sensitivity is therefore a **lower bound** for the same-specimen case.

**Step 7 — outputs.**

- Scored-pairs TSV above threshold — **stays in the restricted environment**.
- Summary JSON, aggregate-only and shareable: cohort sizes per tier, per-panel
  `|F_p|`, score distributions, per-class threshold, estimated sensitivity and
  FDR, putative duplicate-pair counts per tier.
- **Sensitivity-corrected impact.** Detected pairs are a lower bound, so report
  both the raw implied impact (change in per-OncoTree sample denominators, and
  the largest prevalence shift for any single variant) **and** the extrapolation
  `detected / measured_sensitivity`, per tier. Without the correction,
  "immaterial" is indistinguishable from "undetected" — which is the one
  conclusion this audit exists to separate.

**Step 8 — free number, no genomics.** GENIE's sample-per-`PATIENT_ID`
distribution across all of GENIE, computed on the **retained** cohort
(`prepared/AACR_genie/samples.tsv`, post-panel-dropout) as well as on the raw
clinical file — the atlas denominator is the retained one. Quantifies
within-study patient duplication directly from labels; costs one groupby.

**Step 9 — writeup.** A findings note alongside this one, matching the existing
notes format: what reconciles, what's open, recommended follow-ups.

## Files

- **Done:** `src/cancer_mutation_atlas/panels.py` — `FM_PANEL_SEQ_ASSAY_IDS`
  moved out of `workflow/rules/FM.smk` (which now imports it), plus the heme
  exclusions and `panel_tier()`. `.smk` files run in the Snakefile namespace and
  can't be imported, so the alternative was duplicating the IDs. The
  generation-mapping rationale stays where `FM.smk` and `workflow/README.md`
  already narrate it and is cross-referenced, not restated — the list now serves
  two different purposes (coverage reconstruction vs. cohort tiering) and they
  must not drift. **Tier 2 is matched by institution prefix, not an enumerated
  list**: the exact set of institution-specific panel names is a property of the
  GENIE release, so an enumeration here would rot silently against a data drop
  that adds one. Step 0(a) prints the actual Tier-2 names it finds.
- **Done:** `tests/test_panels.py` — locks the tiering decisions, including that
  the heme exclusion is checked *before* the `VICC-` prefix rule.
- **Done:** `scripts/duplicate_audit_feasibility.py` (Step 0, aggregate output)
- **Done:** `scripts/duplicate_patient_audit.py` (Steps 1–7). Rarity comes from
  `atlas.study.parquet`, whose per-variant `variant_count` / `sample_count` are
  already the carrier and covering-sample counts Step 3 needs — no
  `CoverageIndex` rebuild. Verified end-to-end on a fixture with two planted
  duplicates (same-specimen and different-specimen) plus a positive set: both
  plants and all 10 positives detected, no false positives.
- **Done:** `tests/test_duplicate_audit.py` — footprint algebra, score
  monotonicity, the penalty firing only on clonal variants, that a variant
  outside the shared footprint neither earns nor costs, and the two threshold
  regressions above.
- **New:** findings note (companion to this plan)
- **Reused unchanged:** `intervals.intersect_all`, `intervals.merge_intervals`,
  `model.CoverageIndex`, `prepared/atlas.per_sample.parquet`.

## Verification

- Unit tests alongside the existing suite for the scoring, footprint, and
  blocking functions: synthetic sample pairs with known shared-variant counts,
  asserting monotonic score behaviour, that the discordance penalty fires, and
  **that it does not fire for a locus outside the partner's panel footprint** —
  the specific bug a union footprint would introduce. Test-only helpers belong
  in `tests/`, following existing conventions there.
- **Variant-key harmonization spot-check.** FM is native hg38; GENIE is lifted
  hg19→hg38. Both run the same `validate_refs` anchor + left-normalize path
  (`ref_validation.py`), so keys should agree — but confirm rather than assume,
  by checking that known recurrent drivers carry identical
  `(contig, start, ref, alt)` keys on both sides (e.g. the APC frameshift
  chr5:112,839,514 `TAAAAG>T` from the FM QC note). A silent representation
  mismatch would depress sharing for true duplicates with no other symptom.
  Also report GENIE's liftover-drop count as a one-sided sensitivity loss.
- **Self-check on the positive set:** the score distribution for
  same-`PATIENT_ID` GENIE pairs must separate from the cross-patient null. If it
  does not, the method does not work on this data and the audit's finding is
  "not detectable at this variant density" — a legitimate and reportable
  outcome, not a failure to fix.
- **Sanity floor:** a sample scored against itself must produce the maximum
  attainable score; a sample against a random same-panel partner must sit in the
  null bulk.
- End-to-end run against a production base dir with `--studies AACR_genie,FM`,
  then reconcile cohort sizes against `prepared/FM/prep_stats.json` and the FM QC
  report's 18,004 cases.
- **Redaction check:** every file intended to leave the environment is
  aggregate-only. Assert it in the script, don't rely on review.

## Known risks

- **Step 0 may kill it** — F1 panels blacklisted out of the GENIE prep (0a), or
  too few same-patient GENIE pairs to calibrate sensitivity (0b), or no VAF for
  the discordance term (0c).
- **Low sensitivity is expected**, not a bug. At ~5 median usable variants per
  FM sample and a 3-shared-variant operating point, this bounds overlap
  magnitude; it does not guarantee a clean atlas. If the audit finds material
  overlap, the follow-up is policy exclusion (drop one side of the affected
  assay/site pairs), not a detector tuned until it looks clean.
- **Tier 3 will likely be underpowered per panel.** Report it as a per-panel
  bound. A wide, weak scan that says "no more than X% overlap detectable at this
  panel's footprint" is worth more than not scanning.
- The atlas-wide site blacklist has already removed the most recurrent GENIE
  variants. That is fine here — it removes exactly the low-information variants
  — but it means FM and GENIE call sets have had *different* filters applied,
  which depresses sharing for true duplicates. Moving to the germline-filtered
  table (Step 3) removes the germline half of this asymmetry; the site-blacklist
  half remains and should be quantified as part of the sensitivity story.

## Deferred (not in v1 scope)

Other study pairs. The regime splits sharply by variant density:

- **Exome/genome pairs** (TCGA ↔ CPTAC_open ↔ ALCHEMIST ↔ REBC): ~50–200+ mostly
  private variants per sample on a shared ~35 Mb footprint; a true duplicate
  scores in the hundreds of nats. Easy and reliable. **TCGA ↔ CPTAC_open has a
  high prior** — the legacy CPTAC proteogenomic cohorts were built on TCGA
  tumors, and TCGA barcodes are sometimes retained in the metadata, so a
  name-level check may settle it before any genomics.
- **Panel × panel within GENIE** (institution A's panel vs institution B's):
  same cross-assay regime as Tier 3 but without the FM prior. The per-panel
  footprint machinery built here generalizes to it directly.
