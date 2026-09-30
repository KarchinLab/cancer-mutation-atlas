# AACR-GENIE exclusion audit

Date: 2026-09-28

Issue: [CMA-122](https://linear.app/vaske-genomics/issue/CMA-122/genie-per-panel-detection-of-bad-read-counts-and-ref-mismatches)

## Findings

1. **Every submitted ref allele matches hg19.** Of 3,326,283 checkable MAF
   rows, none mismatches the hg19 genome and none matches only on the opposite
   strand. Panel exclusion for ref mismatches is not needed. The later hg38
   check does flag 290 rows (195 strand flips, 95 drops), but those rows
   matched hg19, so liftover caused them, not the submitters. See
   [hg19 ref check](#hg19-ref-check-new-in-cma-122).
2. **Impossible read counts are rare.** 261 rows have a negative count, and
   218 of them survive every existing filter. 213 of the 261 are on one panel,
   `UHN-TSO500-V1` (3.6% of its rows). No panel is bad enough to exclude
   outright. A row-level drop fits this better.
3. **The depth-sum check mostly finds pipelines that count depth differently,
   not broken rows.** In 114 of the 154 panels that report all three counts,
   `t_depth` equals `t_alt_count + t_ref_count` for at least 95% of SNV rows.
   A few are offset across the board: in `UCSF-IDTV5-TN` the median SNV is 5.1% off. At the current 10%
   cutoff that flags 16% of that panel's rows, spread over 1,018 samples. The
   check should not drive panel exclusion as it stands.
4. **The site blacklist is built almost entirely from panels the pipeline
   already drops, and it removes 40–73% of the rows of several hotspot panels.**
   12,589 of the 12,798 panel-level variants above 5% carrier frequency (98%)
   come from dropped panels. The biggest sources are 43 panels with fewer than
   20 samples, where one carrier already exceeds 5%, and
   `UMIAMI-CA-HYBRID-WES`. This is the largest problem the audit found.
5. **Panel dropout removes 2% of samples but 28% of MAF rows.** Most of those
   rows (783,616 of 953,948) come from one panel, `UMIAMI-CA-HYBRID-WES`
   (by its name a whole-exome assay).

## Sourcing

Statements about what a rule does quote its docstring, config comment or code,
with the location given. Numbers come from the two data files saved next to
this note. Anything I could not check against data is marked as a prediction,
along with the check that would settle it.

## Inputs and method

`scripts/genie_exclusion_audit.py` was run in the restricted environment on
one full workflow run (3,458,550 MAF rows, 271,837 samples, 162 panels with
at least one MAF row). It reads the raw MAF, the clinical sample file, and the
`prepared/AACR_genie/` outputs of every GENIE filter step, and writes only
aggregates. Its output is saved here:

- `2026-09-28-genie-exclusion-audit-panels.tsv`: one row per panel
  (`SEQ_ASSAY_ID`). It has the panel-QC stats, `dropout_reason`, the bad-data
  counts from `panel_bad_data_stats.tsv`, and MAF rows removed at each step
  (`rows_removed_panel_dropout`, `rows_removed_site_blacklist`,
  `rows_liftover_unmapped`, `rows_removed_hg38_ref`, `rows_final`).
- `2026-09-28-genie-exclusion-audit.json`: the same table, plus the flagged-row
  breakdown (`bad_rows`), the depth-gap distribution (`depth_gap`), and the
  study-level stats JSONs, copied unchanged (`study_stats`).

The per-panel split of liftover and hg38 ref drops is new. The workflow
records those only per study, so the audit maps each dropped row's sample to
its panel through `data_clinical_sample.txt` (`SAMPLE_ID` → `SEQ_ASSAY_ID`).

## Where the rows go

| Step | MAF rows removed | Share of input |
| --- | ---: | ---: |
| Panel dropout (`genie_panel_dropout_list`) | 953,948 | 27.6% |
| Site blacklist (`genie_site_blacklist`) | 115,035 | 3.3% |
| Liftover unmapped (`genie_liftover_mutations`) | 4,247 | 0.12% |
| hg38 ref validation (`genie_validate_refs`) | 95 | 0.003% |
| **Output** (`mutations.tsv`) | 2,385,225 left | 69.0% |

Panel dropout also removes 5,704 of 271,837 samples (2.1%).

## Panel dropout

What the rules are, from `select_blacklisted_panels` in
`src/cancer_mutation_atlas/artifact_filter.py` and
`genie_artifact_filter.panel_dropout` in `workflow/config.yaml`:
- "Small panel without normal sequencing": `n_samples < 50` and
  `n_samples_with_normal == 0`.
- "High artifact ratio": `n_var_gt5pct / n_unique_variants > 0.01`.
- Hand-curated exclusions in `panel_dropout.curated`, tagged `curated:<reason>`.

88 panels are dropped:

| `dropout_reason` | Panels | Samples | MAF rows |
| --- | ---: | ---: | ---: |
| `high_artifact_ratio` | 27 | 4,412 | 937,451 |
| `small_no_normal+high_artifact_ratio` | 55 | 637 | 11,445 |
| `small_no_normal` | 4 | 173 | 320 |
| `curated:CMA-66 duplicate of FM-AD` (`VICC-01-T5A`, `DUKE-F1-T5A`) | 2 | 482 | 4,732 |

`UMIAMI-CA-HYBRID-WES` is 356 samples and 783,616 rows, about 2,200 rows per
sample. No kept panel has more than 33. It is dropped by the artifact
ratio (0.028). The next largest are the `UHN-555-*` panels (up to 142 rows per
sample), also dropped for `high_artifact_ratio`.

Eleven kept panels sit at half the artifact-ratio cutoff or above (0.005–0.0099),
including `UCHI-ONCOPLUS147-V1` (0.0090), `PROV-FOCUS-V1` (0.0092) and
`YALE-HSM-V1` (0.0098). A small change to `max_artifact_ratio` would move them.

## Site blacklist

What the rule does, quoting the `select_site_blacklist` docstring
(`src/cancer_mutation_atlas/artifact_filter.py`): "If a variant shows up at
carrier frequency > `freq_threshold` in **any** panel, it is almost certainly a
platform/analysis artifact. Panels with matched-normal sequencing will have
filtered it out at calling time; we propagate that filter to panels
*without* matched normals". `freq_threshold` is
`site_blacklist_freq_threshold: 0.05`.

What it is built from: `rule genie_site_blacklist` reads
`panel_freq_stats_variants.tsv` and `panel_freq_stats_summary.tsv`. Both come
from `genie_panel_freq_stats` over the raw MAF, which covers every panel,
dropped or not. Nothing removes dropped panels before the sites are chosen.

Result in this run: 8,986 sites, crossed with the 146 panels that have no
matched normals, gives the 1,311,956 entries recorded in
`artifact_filter_stats.json` (`computed_site_blacklist_entries`).

Where the sites come from. These counts are (panel, variant) pairs above 5%,
so they are an upper bound on distinct sites:

| Source panels | Variants above 5% |
| --- | ---: |
| Dropped panels | 12,589 |
| of which the 43 panels with fewer than 20 samples | 4,491 |
| of which `UMIAMI-CA-HYBRID-WES` | 5,222 |
| Kept panels | 209 |

In a panel with fewer than 20 samples, one carrier is already more than 5%.
So every variant those 43 panels report counts as an artifact site. All 43
are dropped from the atlas, but their variants still decide what is removed
from the panels that are kept.

Effect on kept panels: the 60 kept panels without normals lose 115,035 of
1,206,550 rows (9.5%). The 14 kept panels with normals lose none, as
designed. The heaviest losses:

| Panel | Rows | Removed by site blacklist |
| --- | ---: | ---: |
| `UCHI-ONCOPLUS147-V1` | 31,153 | 73.0% |
| `MDA-46-V1` | 1,489 | 54.6% |
| `JHU-500STP` | 2,093 | 50.2% |
| `NKI-CHPV2-SOCV2-NGS` | 4,331 | 45.2% |
| `NKI-TSACP-MISEQ-NGS` | 1,473 | 45.1% |
| `PROV-FOCUS-V1` | 676 | 44.4% |
| `VICC-01-SOLIDTUMOR` | 1,481 | 43.6% |
| `MDA-50-V1` | 2,286 | 42.1% |

**Prediction:** most of these removed rows are recurrent cancer hotspots
(e.g. KRAS G12, BRAF V600E). Small hotspot panels report little besides
hotspots, and a hotspot easily passes 5% in some panel. The rule has no
hotspot rescue. **Check:** count the 8,986 distinct sites in
`site_blacklist.tsv` that fall in Cancer Hotspots v3, and the rows each
removes, as an aggregate run in the restricted environment.

## Bad read counts (new in CMA-122)

The checks are in `bad_read_count_flags`
(`src/cancer_mutation_atlas/artifact_filter.py`). A missing count never
triggers a check.

| Check | Rows | Panels | Already removed | Reach the atlas |
| --- | ---: | ---: | ---: | ---: |
| `negative_count` | 261 | 11 | 43 site blacklist | 218 |
| `alt_gt_depth` | 260 | 10 | 43 site blacklist | 217 |
| `depth_sum_mismatch` (> 0.10) | 13,647 | 30 | 183 dropped panel, 72 site blacklist | 13,392 |

**Negative counts.** 260 of the 261 rows also fail `alt_gt_depth`. That
pattern fits a negative `t_depth`, but the audit doesn't record which column
is negative. Negative counts by panel: `UHN-TSO500-V1` 213 (3.6% of its
rows), `GRCC-MOSC4` 14, `GRCC-OCAV3` 13, `GRCC-MOSC3` 4, `MSK-IMPACT505` 4,
`VICC-01-MYELOID` 4, `MSK-IMPACT468` 3, `UHN-OCA-V3` 3, and one each in
`MSK-IMPACT410`, `UCSF-IDTV5-TO` and `VICC-01-SOLIDTUMOR`. Collation already
nulls the VAF of such rows (`collate.py`, `study_bad_read_counts`), but they
still count as carriers.

**Depth-sum gap**, `|t_alt_count + t_ref_count - t_depth| / t_depth`, for the
3,419,787 rows with all three counts and depth above 0:

| Rows with gap above | 0.02 | 0.05 | 0.10 | 0.20 | 0.50 |
| --- | ---: | ---: | ---: | ---: | ---: |
| SNV | 62,454 | 31,857 | 10,622 | 2,609 | 1,012 |
| Indel | 8,029 | 4,354 | 3,025 | 2,222 | 881 |

Cohort-wide the gap is small: SNV median 0, 95th percentile 0.005, 99th
percentile 0.053. The flagged rows are concentrated in a few panels:

| Panel (kept) | SNV rows | Median gap | 95th pct | Share above 0.10 |
| --- | ---: | ---: | ---: | ---: |
| `UCSF-IDTV5-TN` | 35,471 | 0.051 | 0.138 | 17.6% |
| `NKI-CHP-V2-PLUS` | 210 | 0.008 | 0.432 | 12.4% |
| `UCSF-NIMV4-TN` | 32,053 | 0.030 | 0.085 | 2.2% |
| `UCSF-IDTV5-TO` | 272,916 | 0.003 | 0.019 | 1.0% |

In each of these panels the flagged rows are spread over many samples. In
`UCSF-IDTV5-TN` they come from 1,018 samples, and no sample has more than 3%
of them. The one exception is `UHN-48-V1`: 34 rows, 59% from one sample.
Indel gaps run wider in some panels: in `VICC-02-XTV4`, 19.9% of 10,023 indel
rows are above 0.10.

Five kept panels have no row with all three counts, so these checks can't see
them: `COLU-CCCP-V1`, `COLU-CSTP-V1`, `COLU-TSACP-V1`, `MDA-409-V1`,
`UMIAMI-GD-360`.

## hg19 ref check (new in CMA-122)

`ref_allele_status` compares `Reference_Allele` with the hg19 FASTA at
`Start_Position`, before liftover. Insertions and MT rows are not checked.
Result: 3,326,283 rows checked, 0 `mismatch`, 0 `revcomp`.

After liftover, `genie_validate_refs` checks the same rows against hg38.
From `ref_validation_stats.json`:

| hg38 result | Rows | What happens |
| --- | ---: | --- |
| `kept` | 2,385,030 | Ref matches hg38 |
| `rc_fixed` | 195 | Ref matches only the opposite strand; ref and alt are reverse-complemented and kept |
| `dropped` | 95 | Ref matches neither strand, or the row is a MAF indel that can't be given an anchor base |

The 195 strand flips, and the `dropped` rows that are ref mismatches, all
matched hg19 before liftover. So liftover introduced them: the lifted
position has a different base in hg38, or sits in a region whose orientation
is reversed between the two builds. I haven't checked which of the two applies
to which rows.

The unanchorable indels are a separate cause. `anchor_maf_indel`
(`src/cancer_mutation_atlas/ref_validation.py`) drops a MAF indel when, for
example, both alleles are `-` or the inserted bases aren't A/C/G/T/N. The hg19
check skips such rows, so these drops may reflect submitter data.
`ref_validation_stats.json` doesn't split `dropped` between the two causes.

The 95 drops are spread over 18 kept panels, led by `PROV-TSO500HT-V2` (29)
and `UCSF-IDTV5-TO` (18).

## Liftover

4,247 rows fail liftover, and 3,654 of them (86%) are from `UCSF-IDTV5-TO`
(1.2% of its rows). `UCSF-IDTV5-TN` adds 353 (0.9%). Every other panel loses
0.08% or less. Its hg19 refs all match, so the positions are valid hg19. Why
this panel lands in unliftable regions is not explained by this audit.

## Corrections to the 2026-05-13 note

`notes/2026-05-13.md` describes the site blacklist as "a site blacklist for
any site that has >5% of samples with a variant at a site." That is wrong in
three ways:
- The 5% is measured within each panel separately, and one panel over 5% is
  enough. It is not 5% of the cohort's samples at that site.
- The panels that set the list include dropped ones, and panels with fewer
  than 20 samples, where one carrier is over 5%. These supply 98% of the
  over-5% variants (see above).
- The list is applied only to panels without matched normals. Panels with
  normals lose nothing to it.

Its attrition table (949,216 panel-dropout rows, 115,560 site-blacklist rows,
2,305,148 output rows) comes from an earlier run. This run gives 953,948,
115,035 and 2,385,225.

## Evaluation and next steps

My reading of the numbers above, not established facts:

- **Ref mismatches:** no panel needs excluding. The hg19 check can stay as a
  guard.
- **Negative counts:** too few, and too concentrated, to justify excluding a
  whole panel. Dropping those rows in `genie_filter_maf` (proposed part 3 of
  CMA-122) would handle them. `UHN-TSO500-V1` is the only panel where they
  exceed 1% of rows.
- **Depth-sum check:** as a panel-exclusion signal it mostly identifies
  pipeline conventions. Options: keep it report-only, or compare each row with
  its panel's own median gap rather than zero. `NKI-CHP-V2-PLUS` (wide spread,
  95th percentile 0.43, 236 samples) is the one panel worth a closer look.
- **Site blacklist:** the highest-value fix. Build the artifact sites only
  from kept panels with enough samples for 5% to mean more than one carrier,
  and add hotspot rescue. Run the hotspot check above first to size the
  problem.
