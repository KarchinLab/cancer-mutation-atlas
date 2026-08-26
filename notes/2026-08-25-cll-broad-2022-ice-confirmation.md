# cll_broad_2022's capture design: ICE confirmed (CMA-81)

**Verdict: keep `broad_ice_exome`, and stop calling it a proxy.** No document
names the kit, but the study's own calls rule out every plausible alternative
and are consistent with ICE to 8 calls in 40,401. No intersection design is
needed and no cohort has to be dropped.

**One thing does have to change before onboarding**: the design applies to 984
samples, not the 1,075 that cBioPortal labels `WXS`. See "Which samples" below.

Reproduce everything here with:

```bash
uv run python scripts/cll_broad_2022_capture_design_check.py
```

It reads only public data (cBioPortal datahub, Broad's reference bucket,
AstraZeneca-NGS/reference_data) and needs no `prepared/` tree.

## CMA-81's plan does not work: there is no kit column anywhere

The ticket's proposal was to check Supplementary Table 1 for a per-cohort
sequencing-platform/kit column. It has none — its columns are participant,
cohort, disease type, age, sex, IGHV status/identity, treatment status at
sampling, the four data-type flags (WES/WGS/RNA/RRBS/ARRAY450K), and the
analysis inclusion flags. Nor does anything else:

| source | what it actually says |
| --- | --- |
| Supplementary Table 1 | cohort, but no platform or kit |
| Supplementary Table 2a (WES metrics) | `NORMAL_MEAN_COVERAGE`, `TUMOR_MEAN_COVERAGE`, purity, ploidy — no kit |
| all 46 supplementary sheets | the only `PLATFORM` column in the workbook is Table 2c's *methylation* platform |
| Methods + Supplementary Note 1 | alignment (BWA-MEM 0.7.15, b37, Picard/GATK) and calling (MuTect/MuTect2/Strelka2, DeTiN, ContEst) are named in full; the capture kit never is |
| CLL-map portal (cllmap.org/downloads) | expression matrices and the iComut data only; no target file |
| cBioPortal `data_clinical_sample.txt` | has a `SEQUENCING_PLATFORM` column, but its values are `WES` / `WGS` / `WES/WGS` — assay type, not kit |

So the documentary path is exhausted. The calls answer instead.

## The test, and why it is allowed to conclude anything

A capture cannot produce a somatic call in territory it never baited. So a
design that fails to contain a cohort's calls is **ruled out** for that cohort;
a design that contains them is only *not* ruled out. The argument runs one way
only.

That asymmetry is enough here because the candidate designs are far apart in how
much CDS they bait. Against AstraZeneca-NGS's canonical CDS BED (hg19, the same
source as the comparator designs, so coordinates are consistent):

| design | Mb | canonical CDS bp covered |
| --- | ---: | ---: |
| **broad_ice_exome** | 37.7 | **99.50%** |
| Agilent SureSelect V2 | 38.8 | 81.14% |
| Agilent SureSelect V4 | 51.2 | 84.21% |
| Agilent SureSelect V5 | 50.4 | 88.09% |
| Agilent SureSelect V5+UTR | 74.6 | 88.50% |
| Agilent SureSelect V6 | 60.5 | 91.63% |
| IDT xGen V1 | 38.9 | 96.86% |
| NimbleGen MedExome | 65.6 | 94.51% |

A cohort captured with SureSelect V5 would be missing calls across ~12% of CDS.
That is a large enough hole to see in 40,401 calls.

Everything below stays on hg19/b37, which is what the study called against —
no liftover is involved, so no liftover artifact can be mistaken for a design
mismatch. Padding is the atlas's own `coverage_pad_bp` of 15 bp.

## Result: ICE fits every cohort, the alternatives fit none

Share of each cohort's coding calls the design contains, at 15 bp pad:

| design | ICGC | GCLLSG | DFCI | NHLBI | MDACC | UCSD | ALL |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **broad_ice_exome** | **99.97%** | **100.00%** | **100.00%** | **100.00%** | **100.00%** | **99.81%** | **99.98%** |
| Agilent V2 | 85.03% | 89.32% | 89.56% | 88.40% | 87.62% | 90.84% | 87.07% |
| Agilent V4 | 92.58% | 91.98% | 91.15% | 89.61% | 91.24% | 89.67% | 91.90% |
| Agilent V5 | 95.02% | 94.31% | 94.24% | 93.93% | 94.46% | 92.98% | 94.61% |
| Agilent V5+UTR | 95.22% | 94.56% | 94.53% | 94.23% | 94.90% | 93.57% | 94.86% |
| Agilent V6 | 95.97% | 95.38% | 95.58% | 95.16% | 95.35% | 94.74% | 95.68% |
| IDT xGen V1 | 99.41% | 99.49% | 99.55% | 99.67% | 99.55% | 99.03% | 99.47% |
| NimbleGen MedExome | 97.77% | 97.66% | 97.83% | 97.21% | 96.39% | 97.47% | 97.63% |

Read the gap in calls, not in percent: ICE leaves **8** calls unexplained, the
runner-up (IDT xGen V1) leaves **214**, and SureSelect V5 leaves **2,176**.

Unpadded, ICE still contains 99.34% of calls, and the shortfall is what an
unpadded target list always does to splice sites: of the 268 calls outside
unpadded ICE, 249 are `Splice_Site`/`Splice_Region`, sitting in the intron a few
bases past an exon boundary. 199 of those come back with a **single** base of
pad, and all but 20 calls are inside by 2 bp (99.95%).

Cohort comes from cBioPortal's patient-level `COHORT` column, and it reproduces
Supplementary Table 1's per-cohort WES counts exactly — 441 / 280 / 148 / 71 /
23 / 21 = 984 — which is the check that the attribution is right. Five samples
are edge cases from cross-centre duplicate sampling (a `P-CRC-*` patient with a
`DFCI-*` sample); only one of them, `DFCI-5088`, has WES calls, and it falls
back to its sample-id prefix because cBioPortal ships no patient row for it.

**No cohort deviates**, which is the specific worry CMA-81 raised. And no
*subset* of samples deviates either: counting calls that land in ICE-only
territory (ICE minus each alternative), the number of samples with zero such
calls tracks the Poisson expectation from their own call counts —
179 observed vs 188 expected against SureSelect V5, 811 vs 811 against IDT. A
group of samples secretly captured with another kit would sit far above that.

## The 8 residual calls are the NOTCH1 amplicon

| cohort | sample | position | gene | class |
| --- | --- | --- | --- | --- |
| ICGC | SCLL-0046, -0080, -0170, -0234, -0351 | chr9:139390152 | NOTCH1 | 3'UTR |
| ICGC | SCLL-0201 | chr9:139390143 | NOTCH1 | 3'UTR |
| ICGC | SCLL-0220 | chr9:139390145 | NOTCH1 | 3'UTR |
| UCSD | CRC-0016 | chr17:46657167 | HOXB4 | 5'UTR |

Seven of eight are the NOTCH1 3'UTR hotspot `chr9:139390152T>C` and two
neighbours, and they are outside ICE **because they did not come from the
exome**. Supplementary Note 1 says NOTCH1 calls were augmented by Sanger
sequencing, by targeted deep sequencing of the NOTCH1 3'UTR (a MiSeq amplicon,
primers in Supplementary Table 2), and by IGV review of RNA-seq — precisely
because "a subset of our WES data had reduced coverage in the GC-rich region of
NOTCH1". `meta_mutations.txt` repeats this: *"Mutation data from whole exome
sequencing (Publication shows augmented NOTCH1 calls)"*.

**This is a live issue for whoever onboards the study, not a defect in the
design.** Those seven calls have an amplicon behind them, not an exome, so under
an exome denominator the NOTCH1 3'UTR hotspot is reported over 984 patients when
far fewer were actually assayed there. The atlas either drops calls outside the
study's coverage BED (which handles it, and is what the existing coverage
filter does) or it has to special-case them. It should not silently keep them.

## Which samples the design covers: 984, not 1,075

cBioPortal marks the mutation profile of every sequenced sample with the generic
panel id `WXS`, and that label is wrong for 91 of them:

| assay (`SEQUENCING_PLATFORM`) | samples | labelled `WXS` | present in the MAF |
| --- | ---: | ---: | ---: |
| WES | 898 | 898 | 898 |
| WES/WGS | 86 | 86 | 86 |
| **WGS only** | **91** | **91** | **0** |
| NA (RNA/methylation only) | 79 | 0 | 0 |

The 91 WGS-only samples carry `WXS` in `data_gene_panel_matrix.txt` but have no
calls at all in `data_mutations.txt`, because that file is Supplementary Table 3a
— the **WES** MAF. (The independent check: the same 984/91/79 split falls out of
Supplementary Table 1's own WES and WGS flags.)

Attaching `broad_ice_exome` to everything labelled `WXS` would therefore add 91
patients to the denominator of every ICE-covered gene while contributing zero
numerator — an 8.5% deflation of every mutation frequency in the study. **Give
the design to the 984 WES and WES/WGS samples only.** The study's WGS calls are
not in cBioPortal at all, so those 91 patients have no data to contribute and
belong out of the study's `samples.tsv` entirely.

## What this does and does not establish

It establishes that ICE is consistent with all six cohorts and that the Agilent
series, IDT xGen V1 and NimbleGen MedExome are each ruled out for all six. It
does not prove ICE by construction: the test cannot separate ICE from a
hypothetical design that contains all of ICE and more, and the public MAF is
coding-only — the paper withheld 13,088 non-coding WES calls for controlled
access, and UTR/intronic calls are exactly where a larger design would have
shown itself. So a superset kit remains formally unexcluded.

That residual risk is small and it errs safe. Every sample was processed at the
Broad (`CENTER` is `Broad` for all 1,154), ICE has been the Broad's production
exome bait set for the whole period this data spans, and if the true design were
a superset of ICE, using ICE understates the covered territory — it shrinks the
denominator over regions where no call was reported anyway, rather than claiming
coverage the study did not have.
