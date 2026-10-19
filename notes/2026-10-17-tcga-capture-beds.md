# TCGA capture BEDs: exon edges, where the open-MAF calls fall, and per-MAF coverage (CMA-135)

The nine TCGA design BEDs disagree on how far they extend past an exon. But in
the open masked MAFs we use, 99.98% of calls lie inside Broad's `agilent_1.1`
target BED or within 100 bp of it, whatever design the case was captured on. So
each case's effective calling region is its design **intersected with
`agilent_1.1`**, not the design alone.

## Padding rules

The workflow handles every design the same way: the source BED is lifted to hg38
as-is, then padded by `coverage_pad_bp` (15 bp per side) in `tcga_coverage`.
`tcga_seqcap_bait_pad` is 0. It applied only to the old Synapse V3+UTR bait
file, which we no longer use. The differences below come from the source BEDs
themselves.

Edge = how far a BED interval reaches past the outermost RefSeq coding base it
overlaps, per side (negative: it stops inside the exon). "Coding" is RefSeq hg38
(`ncbiRefSeq`, all transcripts) coding exons, 35.9 Mb merged.

| Design | Mb | % in coding exons | Coding Mb covered | Typical edge | Shape |
| --- | --- | --- | --- | --- | --- |
| `agilent_1.1` | 32.9 | 96.0 | 31.6 | +2 bp (86%) | exon ±2 bp splice site |
| `agilent_designed_120` | 28.6 | 96.6 | 27.7 | +2 bp (98%) | same |
| `agilent_plus_tcga_6k` | 28.8 | 96.5 | 27.8 | +2 bp (91%) | same |
| `tcga_6k_genes` | 12.2 | 98.3 | 11.9 | 0 bp (98%) | exactly the coding exons |
| `nimblegen_2.1m` | 26.2 | 96.2 | 25.2 | 0 / −1 bp (83%) | exon-tight; the −1 looks like an off-by-one start |
| `seqcap_ez_v2` | 35.9 | 90.5 | 32.5 | 0 bp (65%), rest +3–50 | mostly exon-tight |
| `vcrome` | 37.2 | 88.0 | 32.8 | +1 bp (67%), rest +3–50 | mostly exon-tight |
| `agilent_v2` | 38.6 | 71.7 | 27.7 | flat +1 to +60 bp | probe-covered regions, not exon-snapped |
| `seqcap_ez_v3` | 63.4 | 54.0 | 34.2 | +10 to +100 bp | flanked into the intron; also UTR and other non-coding targets |

![Edge histograms](2026-10-17-tcga-capture-beds/edges.png)

## Where the calls fall

Sample: up to 25 open masked MAFs per design (8 to 25), restricted to MAFs whose
linked BAMs are all on that design; 21,877 calls in all. Each call's position is
compared with its own design's BED, unpadded.

| Design | MAFs | Calls | Inside own BED | > 1 kb outside it | In coding exons ±15 | In `agilent_1.1` ±15 |
| --- | --- | --- | --- | --- | --- | --- |
| `agilent_1.1` | 23 | 3,114 | 100.0% | 0.0% | 98.5% | 100.0% |
| `agilent_designed_120` | 25 | 1,711 | 98.4% | 1.5% | 98.7% | 100.0% |
| `agilent_plus_tcga_6k` | 24 | 1,686 | 94.7% | 4.8% | 98.5% | 100.0% |
| `agilent_v2` | 23 | 3,922 | 87.7% | 11.1% | 98.5% | 99.9% |
| `nimblegen_2.1m` | 25 | 2,240 | 96.0% | 2.0% | 99.1% | 100.0% |
| `seqcap_ez_v2` | 25 | 2,056 | 98.6% | 0.0% | 98.8% | 100.0% |
| `seqcap_ez_v3` | 25 | 2,863 | 100.0% | 0.0% | 97.3% | 100.0% |
| `tcga_6k_genes` | 8 | 170 | 96.5% | 1.8% | 95.9% | 100.0% |
| `vcrome` | 25 | 4,115 | 99.4% | 0.1% | 98.4% | 99.3% |

![Call distance from own BED](2026-10-17-tcga-capture-beds/calls.png)

Calls stop at ±15 bp of their design for the exon-tight designs: no padding
beyond `coverage_pad_bp` would recover any. The calls more than 1 kb outside their own
design are all inside `agilent_1.1` (for `agilent_v2`, 436 of 436).

**The open MAFs hold almost no calls outside `agilent_1.1`.** Coding regions a
design covers but `agilent_1.1` does not get almost no calls. "Expected" scales the design's
call density in coding exons ±15 bp to that region's size:

| Design | Coding ±15 not in `agilent_1.1` | Calls there | Expected |
| --- | --- | --- | --- |
| `seqcap_ez_v3` | 2.9 Mb | 0 | 204 |
| `vcrome` | 1.4 Mb | 12 | 161 |
| `seqcap_ez_v2` | 1.2 Mb | 0 | 73 |
| `agilent_v2` | 0.3 Mb | 1 | 36 |

`GDC_FILTER` agrees: across all 21,877 calls `bitgt` never appears, while
`NonExonic` appears on 276 calls that were kept.

The `agilent_1.1` ±15 column above compares against our hg38 *liftover* of the
Broad BED, which overstates how many calls lie outside it; see the next section.

## A random sample: what lies outside `agilent_1.1`

150 open TCGA masked MAFs drawn at random (seed 3, any design; one has no calls):
35,513 calls. 26 (0.07%) lie more than 15 bp outside our hg38 `agilent_1.1` BED.
Lifting those 26 back to hg19 and measuring against the original Broad BED:

| Group | Calls | What they are |
| --- | --- | --- |
| Inside the Broad BED in hg19 | 15 | liftover losses: the hg19 interval was dropped or moved when lifted to hg38. All in duplicated or repetitive genes: ZNF658B (5), MUC3A (4), AC242842.3 (2), NBPF9, FCGBP, CT45A10, SPANXC |
| 19–93 bp from a Broad target | 5 | splice-site and intron calls just past a target edge: HLA-A, STRA8, SFTPB, AP1S3, BUD23 |
| 0.6–43 kb from any Broad target | 6 | C1orf68, SDK2, LRRD1, C16orf96, EP400P1, WASHC2C. Five are inside MC3's GAF + Broad BED (below) |

None carries a `GDC_FILTER` flag. So 35,502 of 35,513 calls (99.97%) are inside
the Broad BED in its own coordinates or within 15 bp of it, and only 6 (0.02%)
are far from it. The 6 are plausibly calls GDC kept through its validated or
MC3-overlap steps (below), but the open MAFs drop the `GDC_Valid_Somatic` and
`MC3_Overlap` columns that would show it.

The 15 liftover losses are a real cost of the current build: collation drops
those calls because our hg38 `agilent_1.1` BED doesn't cover them (0.04% of calls
here). Measuring coverage in hg19, or lifting with liftOver's `-multiple`, would
recover them.

The `vcrome` row above (0.7% outside) is higher than this sample; see
[By sequencing centre](#by-sequencing-centre-mc3-against-gdc).

## By sequencing centre: MC3 against GDC

60 more random `vcrome` MAFs (seed 1) give 189 of 16,092 calls (1.2%) outside
the hg38 Broad BED, 151 of them more than 100 bp from it in hg19, and 150 of
those inside VCRome's own BED. They are concentrated: a TCGA-COAD sample has 91
(of its 1,314 calls) and a TCGA-KICH sample 41 (of 802); 50 of the 60 MAFs have
none.

MC3's public MAF (`mc3.v0.2.8.PUBLIC.maf.gz`, 3,600,963 calls, hg19) puts the
same samples in context. Per sequencing centre (the barcode's last field), over
all 210 sampled GDC MAFs, counting calls more than 100 bp from the Broad BED in
hg19:

| Centre | MAFs | In MC3 | MC3 calls that far | GDC calls that far |
| --- | --- | --- | --- | --- |
| Broad (08) | 80 | yes | 375 | 0 |
| Broad (08) | 4 | no | — | 0 |
| WashU (09) | 40 | yes | 6,759 | 1 |
| WashU (09) | 2 | no | — | 0 |
| Baylor (10) | 79 | yes | 2,171 | 65 |
| Baylor (10) | 4 | no | — | 91, all from TCGA-A6-6781-01B |

- **MC3 is not limited to the Broad BED.** 8.8% of MC3's public calls (317,301)
  lie more than 100 bp from it, but 99.69% are inside MC3's GAF + Broad BED and
  0.001% more than 100 bp from it. So MC3's open-access region is that 82 Mb
  file, not the Broad BED.
- **GDC's open MAFs are much tighter than MC3's.** Broad and WashU samples keep
  essentially no calls far from the Broad BED, including thousands that MC3
  itself kept. Whatever GDC flags as `bitgt` is narrower than MC3's region.
- **Baylor samples leak.** About 3% of MC3's far calls for Baylor samples survive
  in GDC's MAFs, and most of those survivors are calls MC3 also made (32 of 41
  for the KICH sample, 5 of 7 and 2 of 3 for two others). VCRome is Baylor's kit,
  which is why the `vcrome` row is higher.
- **A sample missing from MC3 can look unfiltered.** TCGA-A6-6781-01B keeps 6.9%
  of its calls far from the Broad BED, close to MC3's own rate for Baylor samples
  (median 9%). Not every non-MC3 MAF is like this: see the next section, where
  the 65 non-MC3 `agilent_1.1` MAFs keep 99.94% of their calls inside it.

Why Baylor samples leak, and why the non-MC3 sample isn't filtered, can't be
read from the open MAFs: the `GDC_Valid_Somatic` and `MC3_Overlap` columns that
GDC's rules use are stripped. For the atlas the effect is small: Baylor's far
calls are 156 of 21,787 sampled Baylor calls (0.7%), lost at collation with
`agilent_1.1` coverage. VCRome's own BED would instead count about 4 Mb where
GDC removed nearly all calls.

## MAFs in and out of MC3: a per-MAF coverage estimate

All 10,640 open TCGA masked MAFs, by whether the tumour sample (barcode to the
vial, e.g. TCGA-XX-XXXX-01A) is among MC3's 10,295 public tumours: 10,399 are,
241 are not. (12 TCGA-DLBC MAFs list only their normal aliquot and count as not
in MC3.) Every open MAF has a protected counterpart, GDC's controlled "Aggregated
Somatic Mutation" file from the same workflow and aliquot pair.

The MAFs not in MC3, by sequencing centre and case design:

| Design | Broad (08) | WashU (09) | Baylor (10) |
| --- | --- | --- | --- |
| `agilent_1.1` | 86 | 5 | 0 |
| `agilent_designed_120` | 3 | 0 | 0 |
| `tcga_6k_genes` | 4 | 0 | 0 |
| `agilent_v2` | 5 | 22 | 0 |
| `seqcap_ez_v2` | 0 | 12 | 8 |
| `seqcap_ez_v3` | 0 | 20 | 1 |
| `vcrome` | 3 | 0 | 40 |
| `intersection` | 1 | 15 | 4 |

The scheme tested: MAFs in MC3 use `agilent_1.1`; MAFs not in MC3 use their own
design BED, unclipped (the archived per-kit BEDs; `intersection` is the old
overlap of every exome design, 23.5 Mb). All BEDs padded 15 bp, hg38. **A** = calls
inside the MAF's scheme BED; **B** = calls inside both `agilent_1.1` and the case's
design BED. Calls: 248 random MC3 MAFs (the 150-MAF random sample plus 100 more,
seed 5) and every non-MC3 MAF (202 of the 241 have calls; the other 38 are empty).

| Group | MAFs | Calls | A | B |
| --- | --- | --- | --- | --- |
| In MC3 (random sample) | 248 | 65,272 | 99.92% | 99.60% |
| Not in MC3 (all with calls) | 202 | 37,312 | 96.52% | 96.04% |
| **Cohort, weighted by MAF count** | | | **99.86%** | **99.54%** |

MAFs not in MC3 are 1.6% of calls. By design:

| Not in MC3 | MAFs | Calls | A | B |
| --- | --- | --- | --- | --- |
| `vcrome` | 42 | 15,053 | 99.81% | 98.62% |
| `agilent_1.1` | 65 | 11,841 | 99.94% | 99.94% |
| `intersection` | 31 | 3,525 | 73.62% | 73.62% |
| `seqcap_ez_v3` | 21 | 3,086 | 100.00% | 99.97% |
| `agilent_v2` | 21 | 2,415 | 86.58% | 86.54% |
| `seqcap_ez_v2` | 20 | 1,237 | 99.51% | 99.51% |
| `agilent_designed_120` | 2 | 155 | 98.06% | 98.06% |

| In MC3 (random sample) | MAFs | Calls | A | B |
| --- | --- | --- | --- | --- |
| `agilent_1.1` | 137 | 18,300 | 99.96% | 99.96% |
| `seqcap_ez_v3` | 28 | 31,895 | 99.94% | 99.93% |
| `vcrome` | 28 | 8,281 | 99.70% | 99.58% |
| `seqcap_ez_v2` | 39 | 5,161 | 99.96% | 99.67% |
| `agilent_v2` | 11 | 1,348 | 99.93% | 87.76% |
| `agilent_designed_120` | 3 | 228 | 100.00% | 96.05% |
| `nimblegen_2.1m` | 1 | 39 | 100.00% | 100.00% |
| `intersection` | 1 | 20 | 100.00% | 80.00% |

The MC3 `seqcap_ez_v3` row is dominated by a few hypermutated tumours, and rows
with 1–3 MAFs are not reliable.

Read together:

- `agilent_1.1` covers MC3 MAFs almost completely, whatever their kit.
- (`agilent_v2` numbers in these tables use AstraZeneca's BED; see below for the
  figshare BED that replaces it.)
- Non-MC3 MAFs are covered by their own design BED for every design except two:
  `agilent_v2` (86.6%; AstraZeneca's BED evidently doesn't match these BAMs, and
  B for MC3 `agilent_v2` MAFs, 87.8%, says the same) and the `intersection`
  fallback (73.6%; conservative, not wrong — it only gives up coverage these
  cases may have had).

### Scheme (implemented at CMA-135)

1. Each MAF gets a coverage panel:
   - in MC3, design `agilent_1.1` or a larger exome (`agilent_v2`, `vcrome`,
     `seqcap_ez_v2`, `seqcap_ez_v3`, the `intersection` fallback): `agilent_1.1`;
   - in MC3, a smaller design (`agilent_designed_120`, `agilent_plus_tcga_6k`,
     `tcga_6k_genes`, `nimblegen_2.1m`): design ∩ `agilent_1.1` (they captured less
     than `agilent_1.1`; `tcga_6k_genes` covers 37% of it);
   - not in MC3: the design's own BED, unclipped.

   The design is the MAF's own: that of its tumour and normal BAMs when they
   agree, else the case's design (46 MAFs differ from their case's design).
2. Within a case, keep every MAF on the case's largest panel (Mb after padding;
   panels with identical BEDs count as one) and drop the rest.
3. Use the figshare SureSelect V2 BED for `agilent_v2` (see the next section).
4. Keep the `intersection` fallback as is, accepting its narrower coverage.

Rule 2 touches few cases: of 10,185 cases, 385 have more than one MAF and 46 of
them (109 MAFs) end up with more than one panel. The most common mix is an MC3
MAF on `agilent_1.1` with a non-MC3 MAF on a larger unclipped design (`vcrome` 13
cases, `seqcap_ez_v3` 7, `seqcap_ez_v2` 7, `agilent_v2` 4), where rule 2 keeps the
non-MC3 MAF; then `agilent_1.1` with a smaller Broad design ∩ `agilent_1.1` (12
cases), where it keeps the `agilent_1.1` MAF. Coverage is per MAF rather than per
case (`tcga_capture_panels`, `tcga_samples`).

On the full GDC set (10,640 MAFs): 10,394 non-excluded MAFs in MC3 (10,274 on
`agilent_1.1`, 120 on a clipped smaller design), 240 not in MC3 on their own
design, 6 excluded; 12 panels built; 10,573 tumour samples kept, 61 dropped as on
a smaller panel than another sample of their case, 6 for excluded designs.

### A better `agilent_v2` BED

Agilent no longer distributes SureSelect All Exon V2.0, and the AstraZeneca-NGS
`Exome-Agilent_V2.bed` used so far has no stated provenance. The only other copy
found is on figshare — an individual's upload, not an Agilent or consortium
source:

| | |
| --- | --- |
| Record | "Agilent_SureSelect_All_Exon_V2.bed.gz", [doi:10.6084/m9.figshare.19115102.v1](https://doi.org/10.6084/m9.figshare.19115102.v1) |
| Uploader | Panagiotis Moulos, 2022-02-03, MIT licence |
| Description | "The Agilent SureSelect All Exon v2.0 capture kit coordinates in BED format, which is no longer available from Agilent but required to re-analyze older 1000 genomes data." |
| File | `SureSelect_All_Exon_V2.bed.gz`, https://ndownloader.figshare.com/files/33961505, md5 `8c72b4f8518c1a6f2d7bfbc1def46117` |

It is GRCh37 without `chr` prefixes (it overlaps the hg19 Broad BED by 32.4 Mb,
the hg38 one by 2.2 Mb): 195,905 intervals, 46.2 Mb merged; 309 intervals don't
lift to hg38 (46.1 Mb after). It contains essentially all of AstraZeneca's BED
(38.59 of 38.63 Mb) and covers 98% of `agilent_1.1` (AstraZeneca's: 86%) and
31.5 Mb of RefSeq coding exons (AstraZeneca's: 27.7 Mb).

It fits the calls. Calls from `agilent_v2` cases inside each BED ±15 bp:

| `agilent_v2` MAFs | MAFs | Calls | figshare V2 | AstraZeneca V2 | `agilent_1.1` |
| --- | --- | --- | --- | --- | --- |
| Not in MC3 | 21 | 2,415 | 99.30% | 86.58% | 99.88% |
| In MC3 | 11 | 1,348 | 99.04% | 87.83% | 99.93% |

Of the 30 calls outside it, 26 are inside `agilent_1.1`; the lowest MAF has 96.2%
of its calls covered. The `agilent_v2` design also takes the SureSelect 50 Mb and
SureSelectXT V5 kits by name; these were not tested separately. The figshare
file and its hg38 liftover are in the CMA-135 capture-BED archive, with
AstraZeneca's kept as superseded.

### Protected MAFs requested

102 protected MAFs (33 MB), listed in
`2026-10-17-tcga-capture-beds/protected_sample.tsv`: the 4 open-data
outliers (TCGA-A6-6781-01B, KN-8428, EP-A2KA, A4-A48D), 40 MAFs not in MC3 across
designs, and 58 in MC3 across centre and design. The summary script
(`protected.py`, pandas only) writes counts only — per file, by distance to
`agilent_1.1`, own-design and MC3-region membership, the masking flags (`bitgt`,
`NonExonic`, `ndp`, `gdc_pon`), `MC3_Overlap`, `GDC_Valid_Somatic`, `FILTER`, and
whether GDC's documented masking rules would keep the call — so it can leave the
controlled environment. It aims to show exactly where `bitgt` cuts and whether the
documented rules explain the Baylor leakage. Results pending.

## Background: MC3's `bitgt` and GDC's masking

- **MC3** (Ellrott et al 2018) flagged `NonExonic` (outside GAF 4.0 exons, from
  GENCODE 19 Basic) and `bitgt` (outside "the subset of the genome that
  intersected with all of the capture kits"; "the exome capture was based on the
  Broad Target Bed"). Its open-access MAF dropped both, and its validation used
  only the `bitgt` region. The paper evaluated no padding and compared no kits.
  Its stated cost was 170 coding calls in MSK-IMPACT genes outside the Broad BED,
  including TERT promoter, CIC, CRLF2 splice and FOXP1 calls.
- **GDC's masked-MAF rules** remove `ndp`, `NonExonic`, `bitgt` and `gdc_pon` calls
  (step e), but only after steps that keep validated calls (`GDC_Valid_Somatic`)
  and calls overlapping MC3 (`MC3_Overlap`). That fits the data: some `NonExonic`
  calls survive, no call carries `bitgt`, and a few calls lie far from the Broad BED.
- **MC3's region file.** GDC's MC3 page serves
  `gaf_20111020+broad_wex_1.1_hg19.bed` (identical to the copy on MC3's Synapse
  project syn3241088): GAF exons plus the Broad BED, 82.3 Mb, containing all
  32.95 Mb of the Broad BED. MC3's public calls lie 99.69% inside it, so it is
  MC3's open-access region. It is not the region GDC's open MAFs keep calls in:
  67% of the coding exons where GDC's TCGA calls are 108× depleted (below) lie
  inside it. `mark_bitgt.txt`, MC3's list of `bitgt`-flagged calls, is listed on
  the page but not downloadable.
- **OpenPBTA** computes TMB with the WXS BED as denominator, and for coding-only
  TMB intersects it with GENCODE 27 CDS; no padding. It includes 319 TCGA cases
  (GBM/LGG subtypes and pheochromocytoma), which it called itself from GDC BAMs,
  not from GDC's MAFs. Its `pbta-tcga-manifest.tsv` `BED_In_Use`:

  | Capture kit (GDC target BED) | OpenPBTA BED | Cases |
  | --- | --- | --- |
  | `whole_exome_agilent_1.1_refseq_plus_3_boosters` | its `.Gh38.bed` liftover | 310 |
  | `whole_exome_agilent_plus_tcga_6k` | its `.Gh38.bed` | 3 |
  | `tcga_6k_genes` + `whole_exome_agilent_plus_tcga_6k` | intersection of the two | 3 |
  | `whole_exome_agilent_designed_120` | its `.Gh38.bed` | 2 |
  | `tcga_6k_genes` + `whole_exome_agilent_designed_120` | intersection of the two | 1 |

  For BAMs that list two designs it used their **intersection**, where our
  `bam_design` uses the exome (the union rule).

## Whole-cohort check

GDC's `/ssm_occurrences` API covers every open TCGA call. 300 random RefSeq
coding exons captured by SeqCap v3 or VCRome but more than 100 bp from
`agilent_1.1` (98 kb), against 300 exons inside it (79 kb):

| Program | Calls per kb inside `agilent_1.1` | Calls per kb outside | Inside ÷ outside |
| --- | --- | --- | --- |
| TCGA (~10,000 cases) | 78.0 | 0.72 | 108× |
| CPTAC (no MC3 filtering) | 18.6 | 13.7 | 1.4× |

Only about 40% of TCGA cases were on kits capturing the outside exons, so ~3,300
calls would be expected there at the inside rate; there are 71. CPTAC shows the
outside exons are not intrinsically quiet.

## Implications

1. Each TCGA design's coverage should be its BED ∩ `agilent_1.1` (both padded
   15 bp). Refined by the MC3 analysis below into per-MAF panels, implemented at
   CMA-135. As it stands, every non-Broad design counts patients as tested in
   regions where GDC removed their calls: 2.9 Mb of coding sequence for
   `seqcap_ez_v3`, plus its 30 Mb of non-coding targets, where calls are equally
   absent. Intersecting with `agilent_1.1` also covers the coding-only
   recommendation, since `agilent_1.1` is 96% coding.
2. `agilent_v2` (AstraZeneca's SureSelect V2 BED) misses 11% of its own cases'
   calls, all inside `agilent_1.1`, in 19 of 23 MAFs. The BED covers only 27.7 Mb
   of coding exons against 31.6 Mb for `agilent_1.1`, so it likely
   under-represents what these BAMs captured. `agilent_plus_tcga_6k` (4.8%) and
   `nimblegen_2.1m` (2.0%, mostly MAFs whose BAMs also list SureSelect) show the
   same thing on a smaller scale. Collation counts a carrier only where its own
   coverage includes the site, so these calls are lost.

## Caveats

- 8 to 25 MAFs per design; RefSeq rather than GENCODE as the exon set.
- GDC's `bitgt` region is not published, and it is narrower than MC3's public
  region. The match to `agilent_1.1` rests on where GDC's calls fall. Seeing
  exactly where `bitgt` flags fall would need the controlled MAFs.
- Baylor samples, and samples absent from MC3, are filtered less; the mechanism
  is not visible in open data.

## Reproduce

Inputs: the `prepared/TCGA/capture_kits/` BEDs, UCSC hg38 `ncbiRefSeq.txt.gz` and
`hg38.chrom.sizes`, and per-design call TSVs sampled from the open MAFs listed in
`capture_kits_by_maf.TCGA.csv` (fetched from the GDC API; seed 1):

```
uv run --extra test python notes/2026-10-17-tcga-capture-beds/fetch.py \
    prepared/metadata/capture_kits_by_maf.TCGA.csv calls/
uv run --extra test python notes/2026-10-17-tcga-capture-beds/exon_edges.py \
    prepared/TCGA/capture_kits ncbiRefSeq.txt.gz hg38.chrom.sizes calls/ \
    notes/2026-10-17-tcga-capture-beds
```

Writes `2026-10-17-tcga-capture-beds/edges.png`, `calls.png` and `exon_edges.tsv`.

The random-sample section (needs UCSC liftOver on `PATH`, the OpenPBTA hg19
Broad BED, UCSC's `hg38ToHg19.over.chain.gz` and MC3's GAF + Broad BED):

```
uv run --extra test python notes/2026-10-17-tcga-capture-beds/outside.py \
    --fetch 150 3 calls150.tsv.gz
uv run --extra test python notes/2026-10-17-tcga-capture-beds/outside.py \
    calls150.tsv.gz prepared/TCGA/capture_kits/agilent_1.1.bed \
    whole_exome_agilent_1.1_refseq_plus_3_boosters.targetIntervals.bed \
    hg38ToHg19.over.chain.gz gaf_20111020+broad_wex_1.1_hg19.bed > outside.tsv
```

The sequencing-centre section: the same two steps for 60 `vcrome` MAFs
(`--fetch 60 1 vcrome60.tsv.gz prepared/metadata/capture_kits_by_maf.TCGA.csv
vcrome`, then the classification into `outsideV.tsv`), then, with GDC's
`mc3.v0.2.8.PUBLIC.maf.gz` (file 1c8cfe5f-e52d-41ba-94da-f15ea1337efc):

```
uv run --extra test python notes/2026-10-17-tcga-capture-beds/mc3.py \
    mc3.v0.2.8.PUBLIC.maf.gz \
    whole_exome_agilent_1.1_refseq_plus_3_boosters.targetIntervals.bed \
    gaf_20111020+broad_wex_1.1_hg19.bed \
    calls150.tsv.gz outside.tsv vcrome60.tsv.gz outsideV.tsv
```

The MC3-membership section: per-MAF metadata, the non-MC3 and extra MC3 calls,
then the estimate (the 100 MC3 MAFs are `random.seed(5)` over the sorted MC3
file ids not in the 150-MAF sample):

```
uv run --extra test python notes/2026-10-17-tcga-capture-beds/mafmeta.py \
    mc3.v0.2.8.PUBLIC.maf.gz prepared/metadata/capture_kits.TCGA.csv \
    prepared/metadata/capture_kits_by_maf.TCGA.csv > maf_master.tsv
uv run --extra test python notes/2026-10-17-tcga-capture-beds/outside.py \
    --fetch-ids nonmc3_ids.txt nonmc3.tsv.gz
uv run --extra test python notes/2026-10-17-tcga-capture-beds/outside.py \
    --fetch-ids mc3_100_ids.txt mc3_100.tsv.gz
uv run --extra test python notes/2026-10-17-tcga-capture-beds/estimate.py \
    maf_master.tsv tcga_capture_beds/hg38 hg38.chrom.sizes \
    calls150.tsv.gz mc3_100.tsv.gz nonmc3.tsv.gz
```

The protected-MAF summary (run where the controlled files are):

```
python notes/2026-10-17-tcga-capture-beds/protected.py \
    notes/2026-10-17-tcga-capture-beds/protected_sample.tsv mafs/ beds/ \
    > protected_summary.tsv
```

Sources: [Ellrott et al 2018 (MC3)](https://escholarship.org/content/qt027191bc/qt027191bc.pdf);
[GDC Data User's Guide, Somatic MAF generation](https://docs.gdc.cancer.gov/Data/PDF/Data_UG.pdf);
[OpenPBTA snv-callers](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/snv-callers)
and its release-v23 `pbta-tcga-manifest.tsv`.
