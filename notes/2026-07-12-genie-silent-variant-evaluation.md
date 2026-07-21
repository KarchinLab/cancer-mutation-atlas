# GENIE silent-variant evaluation (2026-07-12)

## Question

Do GENIE contributors omit silent (synonymous) variants from their submissions?
If so, prevalence estimates for silent variants are biased: samples from a
filtering panel can never report the variant, yet still count in the coverage
denominator. Two decisions depend on the answer -- which call sets to correct, and
whether the correction is precise enough to be worth applying (CMA-43).

## Method

A call set reporting all somatic coding calls contains a predictable fraction of
synonymous SNVs -- empirically 20-30% in unfiltered targeted panels and exomes,
since synonymous passengers remain common under driver selection. A call set that
omits them approaches 0%. The diagnostic measures the synonymous fraction of
coding SNVs per call set and compares it to an expected fraction.

Design choices:

- **Panel, not institution, is the unit.** Filtering is a per-assay reporting
  policy, so GENIE is split by `SEQ_ASSAY_ID`. A single GENIE-wide number would
  average filtering and non-filtering centers into an uninterpretable figure.
- **Two classification sources.** MAF studies carry `Variant_Classification`,
  which is direct and needs no annotation. OpenCravat re-annotation puts all
  studies on one footing, covers consequence-free VCF studies (REBC), and avoids
  relying on each submitter's transcript choice. Agreement between them is a check
  on both.
- **Matched baseline over a fixed threshold.** The synonymous share depends on
  which codons a panel covers and on the cohort's mutational signature, so the
  expectation `p0` is derived from unfiltered reference call sets rather than
  assumed, and panels are tested against it by a one-sided binomial test.
- **Distinct variants, not records.** Counting once per (contig, pos, ref, alt)
  per panel prevents recurrent drivers from dominating the ratio.
- **Exact zero is not required.** Filtered sets leak occasional silent calls
  through transcript disagreement; the test accommodates a small leak rate.

This run used Phase A (native classification): cross-tabulate the AACR-GENIE MAF's
`Variant_Classification` against `SEQ_ASSAY_ID`. Silent <=>
`Variant_Classification == "Silent"`; denominator = SNV-capable coding classes
(Silent, Missense, Nonsense, Nonstop, Translation_Start_Site). 162 panels,
1,485,780 distinct coding SNVs, 150,369 silent (pooled 10.1%).

Verdict labels in that run came from the default 2% absolute floor with no
baseline. That cut falls inside the intermediate band, so several labels are
threshold artifacts (e.g. `DFCI-F1-CF2` "RETAINS" on 1 silent of 37). The
distribution below, not the labels, carries the signal.

## Results

### Silent fraction is bimodal

Panels with >=200 coding SNVs (84 of 162):

| silent% band | panels | coding SNVs | % of mass |
|---|---:|---:|---:|
| <0.1% | 26 | 690,977 | 46.6% |
| 0.1-1% | 21 | 288,195 | 19.4% |
| 1-5% | 6 | 11,103 | 0.7% |
| 5-15% | 0 | 0 | 0.0% |
| 15-35% | 18 | 432,755 | 29.2% |
| >35% | 13 | 59,232 | 4.0% |

Highest filtering panel 4.64%; lowest retaining panel 19.18% -- a 4.1x gap
containing no panels. Any threshold in 5-15% yields identical classification.

Baseline from unfiltered matched-normal retainers (UCSF-\*-TN, UMIAMI-WES,
COLU-CSTP, JHU-50GP, VICC-02-XTV4, UHN-TSO500): 58,631/232,562 = **25.2%**
(range 23.0-27.5%), consistent with the 20-30% prior.

Roughly 66% of GENIE's coding-SNV mass comes from filtering panels.

### By institution

| institution | panels | coding SNVs | pooled silent% | status |
|---|---:|---:|---:|---|
| MSK | 7 | 426,109 | 0.021% | filters |
| DFCI | 7 | 277,114 | 0.461% | filters |
| PROV | 8 | 170,874 | 0.092% | filters |
| DUKE | 3 | 30,026 | 0.067% | filters |
| VHIO | 17 | 20,031 | 0.015% | filters |
| CRUK | 1 | 7,232 | 0.014% | filters |
| YALE | 3 | 4,970 | 0.946% | filters |
| CHOP | 6 | 3,943 | 0.254% | filters |
| MDA | 3 | 3,130 | 0.000% | filters |
| GRCC | 19 | 2,247 | 0.846% | filters (mostly tiny panels) |
| NKI | 5 | 1,374 | 1.310% | filters |
| UCSF | 4 | 235,885 | 29.2% | retains |
| UMIAMI | 5 | 154,278 | 25.0% | retains |
| UCHI | 5 | 8,738 | 29.5% | retains |
| JHU | 2 | 3,832 | 20.2% | retains |
| SCI | 1 | 1,220 | 21.9% | retains |
| UHN | 36 | 64,577 | 46.7% | mixed -- 555/TSO500 retain; HM/OCA/54 filter |
| VICC | 11 | 36,658 | 11.2% | mixed -- VICC-01 filters, VICC-02 retains |
| COLU | 5 | 21,596 | 14.1% | mixed -- CCCP filters, CSTP/TSACP retain |
| WAKE | 14 | 11,946 | 2.5% | mixed -- most filter, DX1/DX2 partial |

MSK-IMPACT reports 90 silent calls in 426,109 coding SNVs (0.021%) against a 25.2%
expectation -- a ~1,200-fold depletion, confirming the original report.

Five institutions host both filtering and retaining panels. Correction must key on
`SEQ_ASSAY_ID`, not on center.

### Cause of the low-but-nonzero fractions

The sub-1% floor and the 1-5% band have different causes.

**The floor (0.02-1%) is consistent with annotation disagreement.** GENIE
re-annotates centrally, so the MAF's classification is GENIE's, while each center
filtered on its own. Variants synonymous under GENIE's transcript but
protein-changing under the center's leak through. The predicted signature -- small,
stable, pipeline-determined -- is observed:

- Tight within assay family: MSK's 7 panels span 0.015-0.036%;
  DFCI-ONCOPANEL-2/3/3.1 = 0.465/0.545/0.511%; YALE = 0.877/0.967%.
- Reproducible across centers on the same Foundation Medicine assay, holding
  annotation constant while varying the submitter:

  | Foundation assay | DUKE | VICC | WAKE |
  |---|---:|---:|---:|
  | T7 | 0.048% | 0.120% | 0.080% |
  | T5A | 0.160% | 0.144% | 0.000% |

- MSK shows the lowest leak of any contributor (0.021%), and GENIE's central
  annotator (Genome Nexus with MSK isoform overrides) is MSK's own stack -- minimal
  disagreement between filtering and re-annotation is the predicted result.

**The 1-5% band is not transcript disagreement.** The same assay series breaks it:

| Foundation assay | DUKE | VICC | WAKE |
|---|---:|---:|---:|
| DX1 | 0.071% | 0.120% | 4.643% |

Same assay and annotation, with WAKE 40-65x above the other two. The
within-center contrasts show the same effect under a single submitter and
annotation path: WAKE T7 = 0.080% vs DX1 = 4.643% (58x), VICC-01 T7/D2/DX1
0.12-0.20% vs MYELOID 0.99% and SOLIDTUMOR 2.98%, PROV TSO500HT 0.071% vs
TRISEQ-V2 1.44%. Transcript ambiguity cannot produce a 58x swing between panels
sharing an annotator; a reporting policy can.

These six panels are partial reporters -- filtering with carve-outs, likely gene- or
hotspot-specific: `WAKE-CLINICAL-DX1`, `WAKE-CLINICAL-DX2`, `JHU-500STP`,
`VICC-01-SOLIDTUMOR`, `PROV-TRISEQ-V2`, `NKI-TSACP-MISEQ-NGS` (11,103 coding SNVs,
0.7% of mass).

**Foundation Medicine panels in GENIE.** Several centers submit data generated on
Foundation Medicine assays, identifiable from `SEQ_ASSAY_ID`. Some name the vendor
explicitly -- `DFCI-F1-*` and `DUKE-F1-*` (FoundationOne),
`PROV-FOUNDATIONONELIQUIDCDX` (FoundationOne Liquid CDx), `UMIAMI-FD-F1CDX`
(FoundationOne CDx), `UMIAMI-FD-F1H` (Heme), `UMIAMI-FD-F1L` (Liquid) -- while
others carry only the bait-set code (`VICC-01-T7`, `WAKE-CLINICAL-DX1`). The
shared codes `T7`, `T5A`, `DX1`, `D2`, `AB1`, `CF2` and `CF3` identify assay
versions common to DUKE, VICC, WAKE and DFCI, which is what makes the cross-center
comparisons above possible. Assay identity here is read from panel naming; the
audit output carries only `SEQ_ASSAY_ID`, and `assay_information.txt` in the GENIE
release gives the authoritative gene count and platform per assay.

Reporting behavior varies across centers on the same vendor platform:
`UMIAMI-FD-F1CDX` retains silents (28.6%, n=77) while `DFCI-F1-*`, `DUKE-F1-*` and
`PROV-FOUNDATIONONELIQUIDCDX` filter (0.04-0.35%). Identical assay output yielding
opposite behavior again indicates that the submitting center's processing sets
the policy. The UMIAMI counts are small, so this is suggestive only.

**Limit of this inference.** Both conclusions rest on marginals. The floor is shown
to be *consistent with* transcript disagreement, not proven to be it; a rival
explanation -- a few specific silent variants reported for clinical reasons --
predicts the same low stable per-assay rate. The discriminating test requires the
MAF: for each leaked silent call, whether OpenCravat's `base__all_mappings` gives a
non-silent consequence on an alternative transcript, and whether leaks concentrate
in few genes. Diffuse across genes => transcript disagreement; concentrated =>
clinical carve-out.

### Correction feasibility

The correction is well determined for nearly all mass:

- 99.3% of >=200-variant mass is unambiguous (66% below 1%, 33% above 15%).
- The ambiguous band is 0.7%; the 5-15% band is empty, so threshold placement
  within the gap does not affect results.
- Counting noise is negligible: SE at n=1,000 is ~1.4pp on a 25% fraction and
  ~0.2pp on a 0.5% fraction, against ~20pp band separation.

Three non-statistical risks remain:

1. **Variant mass != sample mass.** All figures count distinct variants; the
   denominator correction operates on samples. MSK is both a hard filter and a
   large sample contributor, so the correction may remove a substantial share of
   the denominator -- implying the atlas currently understates silent-variant
   prevalence, possibly severalfold. Not estimable from this output. Adding a
   per-panel `n_samples` column (from `data_clinical_sample.txt`, already read for
   the panel map) resolves it.
2. **78 panels are unclassifiable** (<200 coding SNVs). Low variant yield does not
   imply few samples, and center-level fallback is invalid given mixed centers.
3. **Partial reporters** (0.7% of mass) fit neither include nor exclude.

Proposed policy, keyed on `SEQ_ASSAY_ID`:

- `silent_fraction < 0.05` -> filters: exclude the panel's samples from the
  denominator of silent variants.
- `silent_fraction >= 0.15` -> retains: include.
- otherwise, or n < 200 -> unknown: exclude and flag.

An alternative to the hard cut is weighting each panel's samples by
`w = min(1, silent_fraction / 0.252)` (MSK 0.08, WAKE-DX1 0.18, UCSF-TN 0.95). This
assumes partial reporters emit a random subset of silents, which fails if carve-outs
are gene-specific. Given the band is 0.7% of mass, the hard cut suffices.

Residual error: excluding a filtering panel is wrong for the 0.02-1% of silent
variants it would have reported, and the atlas's own hg38 OpenCravat classification
may pick a different canonical transcript than the center used (same order). Both
are ~100x smaller than the bias corrected.

## Incidental findings (separate from CMA-43)

- **Germline leakage in tumor-only panels.** UCSF submits matched versions of the
  same panels: IDTV5 24.02% (TN) vs 29.98% (TO); NIMV4 26.53% vs 31.94%. Only the
  normal differs, giving ~5.5pp germline-synonymous inflation.
- **UHN-555 germline contamination.** Silent fractions 39-65% (`UHN-555-GYNE-V1`
  65.5%) with indel shares of 1-6% against a 12.9% median for panels >=1000
  variants. These panels retain silents, so the bias is in the numerator, not the
  denominator.

## Tool

[`scripts/silent_variant_audit.py`](../scripts/silent_variant_audit.py) -- a
diagnostic, not a production filter, following
[`scripts/rebc_artifact_audit.py`](../scripts/rebc_artifact_audit.py). Usage,
inputs and the genome constraint are documented in its docstring.

- **Phase A** -- native `Variant_Classification` x panel; no OpenCravat. Panels
  lacking the column are recorded `NEEDS_ANNOTATION`.
- **Phase B** -- OpenCravat re-annotation across all sources, panel-matched `p0`
  from `--baseline-study`, one-sided binomial test, per-panel concordance between
  OpenCravat and native labels.

The output sqlite `variant` table stores `base__so` as OpenCravat's short
consequence code, not the long sequence-ontology term returned by the MCP
interface, and `base__coding` as `Y`/`N` (codes in `cravat/vcfanno.py`). Silent
consequences are `SYN`, `STR` and `MRT`; the denominator is `base__coding == "Y"`
restricted to SNVs. Only the `hg38` base mapper is required.

GENIE is hg19 while TCGA and REBC are hg38 native, and `oc run -l` accepts one
genome, so GENIE cannot share an OpenCravat run with them. GENIE carries
`Variant_Classification` and needs none; OpenCravat is required only for REBC, with
TCGA as the hg38 baseline.

Validation before this run used a three-study MAF built from 1,194 real coding SNVs
labelled by OpenCravat (314 `SYN`, 880 non-silent) across TP53, EGFR and BRAF
windows. A synthetic filtering panel returned `FILTERS_SILENT` (0/60, p=3.4e-07)
against a TCGA-derived `p0` of 0.22, while retaining panels returned
`RETAINS_SILENT` at 22-28%.

## QC JSON

`--json PATH` writes a machine-readable artifact following the repository's
stats-JSON convention. It carries a `schema_version` as a cross-cutting contract:
the denominator correction reads `filters_silent`, and the QC report would render
`call_sets`.

```jsonc
{
  "schema_version": 1,
  "check": "silent_variant_filtering",
  "generated_by": "scripts/silent_variant_audit.py",
  "classifier": "opencravat",              // "native" (Phase A) | "opencravat" (Phase B)
  "parameters": {                          // thresholds used, for reproducibility
    "min_coding_snv": 20, "filter_frac": 0.02, "alpha": 1e-06,
    "oc_genome": "hg38"                    // only when classifier=opencravat
  },
  "baseline": {                            // null in Phase A
    "study": "TCGA",
    "source": "opencravat",                // "opencravat" | "literature_default"
    "expected_silent_fraction": 0.22
  },
  "call_sets": [                           // one object per study x panel
    {
      "study": "AACR_genie", "panel": "MSK-IMPACT468",
      "source": "opencravat",
      "n_variants": 12345, "n_indel": 234,
      "n_coding_snv": 8000, "n_silent": 12,
      "silent_fraction": 0.0015,           // null when n_coding_snv == 0
      "n_splice_snv": 0,
      "expected_fraction": 0.22,           // null in Phase A
      "binom_p": 3.35e-07,                 // null when not tested; kept lossless
      "oc_concordance": {"agree": 60, "comparable": 60},  // null when N/A
      "verdict": "FILTERS_SILENT"          // FILTERS_SILENT|RETAINS_SILENT|INSUFFICIENT_DATA|NEEDS_ANNOTATION
    }
  ],
  "filters_silent": [
    {"study": "AACR_genie", "panel": "MSK-IMPACT468"}
  ],
  "summary": {"n_call_sets": 4, "by_verdict": {"FILTERS_SILENT": 1, "RETAINS_SILENT": 2,
              "INSUFFICIENT_DATA": 1, "NEEDS_ANNOTATION": 0}}
}
```

Consumers key on `verdict` and `filters_silent`; the remaining fields are
supporting evidence. Undefined numeric fields are `null`, never `""` or `NaN`.

Pipeline wiring is not implemented. The GENIE-native check requires no OpenCravat
and is the natural default QC addition, mirroring `genie_panel_freq_stats`:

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

The hg38 OpenCravat run adds a full annotation pass to every build and belongs
behind a config flag. The long-term form is a `cma silent-variant-qc` subcommand
with a `SilentVariantStats` dataclass in `model.py` and a writer in `io.py`,
matching the other stats JSONs.

## Next steps

1. Add per-panel `n_samples` to the audit output -- blocking for sizing the
   correction and triaging the 78 unclassifiable panels.
2. Re-run with `--filter-frac 0.05`, or Phase B with `--baseline-frac 0.252`, to
   remove the 2%-floor artifacts.
3. Implement the denominator correction keyed on `SEQ_ASSAY_ID`.
4. File the germline findings separately.
