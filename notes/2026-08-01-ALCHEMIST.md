# ALCHEMIST onboarding QC — spot-check results (2026-08-01)

First run of the ALCHEMIST study (open-access WXS ensemble masked MAFs,
`ALCHEMIST-ALCH`, single `nextera_rapid_capture_exome` panel) through the CMA
pipeline, scoped to ALCHEMIST alone (`--config studies='["ALCHEMIST"]'`). This
note captures the QC spot-checks performed on that output before merging
ALCHEMIST into the full multi-study atlas.

## Pipeline run summary

| Metric | Value |
|---|---:|
| Samples (cases) | 1,148 |
| Mutation records in / out | 273,906 → 263,506 |
| ↳ dropped: low alt depth (`min_tumor_ad`=5) | 3,689 (1.3%) |
| ↳ dropped: duplicate variant across aliquots | 6,711 (2.5%) |
| Variant types (covered) | SNP 250,115 (97.2%), deletion 5,655 (2.2%), insertion 1,412 (0.5%), MNP 10 |
| Panel coverage | 45.31 Mb (`nextera_rapid_capture_exome`) |
| TMB (muts/Mb) | median 2.54, mean 4.99 |
| Germline filter | 260,796 → 257,192 (3,604 removed, 1.4%); dominant reason 1000 Genomes (2,820); 0 Cancer Hotspots rescues needed |
| Collation dropout | 317/261,113 (0.1%) outside panel; 6 carrier/coverage mismatches |

Germline-filter removal rate (1.4%) and mechanism mix are comparable to the
pan-cancer 1000G removal rate in the 2026-05-12 snapshot (1.7%) — no
ALCHEMIST-specific distortion there. Zero hotspot rescues is expected, not a
gap: real driver hotspots essentially never appear in population AF
databases, so nothing needs rescuing from that filter in the first place.

## Sample identity check

Verified that every ALCHEMIST file's internal MAF `Tumor_Sample_Barcode`
case-ID prefix matches the `submitter_id` GDC's files API reported for that
`file_id` in `metadata.ALCHEMIST.txt` — i.e. the sample label
`alchemist_mutations` assigns to each row is consistent with the file's own
data, not just trusted blindly from the API. Checked across all 1,183
non-empty files (of 1,188 total; the other 5 carry no variant rows -- audited
in 2026-08-18-alchemist-empty-maf-audit.md and confirmed intact, not
unreadable). **0 mismatches.**

## Multi-aliquot cases

Aliquots-per-case distribution: `{1: 1108, 2: 40}` — no case has more than
two. The 40 dual-aliquot cases account for the 6,711 across-aliquot dedup
records (~168/case), a high overlap rate that's more consistent with
technical/library replicates of the same tumor specimen than with
biologically distinct tumors (e.g. primary + metastatic) — some reassurance
against the mutation-burden-inflation tradeoff of merging rather than
picking one aliquot per case (see `workflow/rules/ALCHEMIST.smk`,
`alchemist_mutations`).

## EGFR exon 19 deletion hotspot — validated as real, not artifact

The LUAD "top 20 by frequency" chart showed several large deletions
clustered at chr7:55,174,771-55,174,774, initially flagged as a possible
artifact signature. Investigation:

- Every high-frequency site in the same LUAD top-20 list is a known NSCLC
  driver hotspot: EGFR L858R (chr7:55,191,822 T>G, 13.9% of 842 covered),
  KRAS codon 12 (chr12:25,245,350/351, several substitutions each), BRAF
  V600E (chr7:140,753,336 A>T), TP53 spread across chr17:76,737xx-76,759xx.
- Ref-allele validation passed for all 263,506 ALCHEMIST variants (0
  dropped) — rules out a coordinate/off-by-one artifact.
- Pulled the untruncated deletion lengths directly from `atlas.tsv`:

  | Position | Type | Length |
  |---|---|---:|
  | 55174771 | pure deletion | 9 bp |
  | 55174771 | pure deletion | 15 bp |
  | 55174772 | pure deletion | 9 bp |
  | 55174772 | pure deletion | 15 bp |
  | 55174773 | pure deletion | 15 bp |
  | 55174774 | pure deletion | 15 bp |
  | 55174774 | delins (17→5) | 12 bp net |
  | 55174774 | delins (19→1) | 18 bp net |
  | 55174774 | delins (20→2) | 18 bp net |

  Every one of the 9 alleles is an exact multiple of 3 — frame-preserving,
  as expected for a clonally-selected in-frame EGFR kinase-domain deletion,
  not what a mismapping artifact would produce.
- Confirmed the four nearby breakpoints (771/772/773/774) are not
  representational duplicates of one event: simulating the 771-anchored and
  774-anchored 15bp deletions over the same reference window produces
  genuinely different mutant sequences.
- Checked for classic MMEJ microhomology (an exact repeat flanking the
  breakpoint) at each junction: none found (0bp by strict definition at any
  of the 6 pure-deletion breakpoints). The local sequence is instead
  diffusely AT/purine-rich with short repeated motifs (`AAG`, `AG`, `AT`)
  scattered through the window — consistent with replication slippage in a
  degenerate repeat context rather than one clean 2-copy MMEJ repeat.

**Conclusion**: real, oncogene-selected EGFR exon 19 deletion/delins
alleles. The unusually high combined EGFR-mutant fraction in this cohort is
plausibly explained by ALCHEMIST-ALCH's design — a genomic screening
protocol that routes EGFR/ALK-actionable NSCLC cases into downstream
targeted-therapy trial arms, so ascertainment bias toward higher-than-general-population
EGFR mutation rates is expected.

## Coverage / panel-assignment spot checks

- Of 1,142 samples with any covered mutation, exactly 1 (`ALCH-AENG`) had
  every mutation fall outside panel coverage. `bedtools closest` on its
  mutation nearest the panel boundary returned a **2bp** gap — a
  boundary/padding precision issue in the coverage BED, not evidence this
  case used a different capture kit. Supports the single-panel
  (`nextera_rapid_capture_exome`) simplification currently used for all
  ALCHEMIST samples (see `workflow/rules/ALCHEMIST.smk`).
- One of that sample's calls (`WWP1`, `Splice_Site`, ref `CAAGGTTG` → alt
  `TTTTTTTT`, all 8 bases changed to a poly-T run) looks like a likely
  alignment artifact independent of the panel question — a candidate for a
  future ALCHEMIST/GDC-WXS artifact filter, not yet implemented.

## "No mutations" samples — mechanism confirmed

Two samples with zero mutations in the final `mutations.tsv` checked
directly against their raw MAFs:

- `ALCH-B36E`: zero variant rows in the ensemble-masked MAF at all.
- `ALCH-B1QL`: two raw calls (`PKD1`, `MED26`; both silent/synonymous), both
  `t_alt_count = 3`, below `min_tumor_ad = 5` — correctly dropped by the
  depth filter.

Both are expected, correct pipeline behavior, not bugs.

## Open items / follow-ups

- Generalize the sample-identity (barcode vs. metadata) check into a
  reusable script/rule applied to REBC and TCGA too, not just ALCHEMIST.
- Consider a filter for the WWP1-style homopolymer-flip MNP pattern in a
  future ALCHEMIST/GDC-WXS artifact filter.
- This run was ALCHEMIST-only; next step is a full merged-atlas run with
  `AACR_genie`, `REBC`, `TCGA`, and `ALCHEMIST` together, and confirming no
  sample-ID collisions across studies.
