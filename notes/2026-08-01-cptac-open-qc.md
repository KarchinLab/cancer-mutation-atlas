# CPTAC_open QC (2026-08-01)

First full build of the CPTAC_open study and the QC pass on it. CPTAC_open is
the open-access WXS masked-MAF subset of CPTAC (GDC programs CPTAC-2 +
CPTAC-3) — same ensemble pipeline as TCGA's masked MAFs, one Nextera Rapid
Capture Exome v1.2 coverage design for the whole study (manually downloaded
from Illumina, single kit consortium-wide rather than TCGA's per-kit system),
and a hand-built `oncotree_mapping.CPTAC_open.csv` since GDC doesn't populate
`diagnoses.oncotree_id` for CPTAC. Unlike TCGA's current one-MAF-per-case
selection, CPTAC_open combines every aliquot MAF for a case into one mutation
set.

## Final numbers

| | |
|---|---:|
| Samples | 1,967 |
| % with covered mutation | 98.5% |
| Coverage | 45.3 Mb |
| Covered variants | 546,341 |
| Ti/Tv | 1.45 |
| Median TMB | 1.83 mut/Mb |

Coverage lands almost exactly on the Nextera v1.2 spec (~45 Mb), which is a
decent check that the manual BED → liftOver → coverage.bed step worked and
isn't inflated by unmerged overlaps.

### Study prep stages (mutation records)

| Stage | Count |
|---|---:|
| **CPTAC_open — in** | 632,143 |
| ↳ duplicate variant across case MAFs | 38,011 (6.0%) |
| **CPTAC_open — out** | 594,132 |

The dedup here is real work now, not a safety net — 173/1967 cases have more
than one aliquot MAF (up to 13, for AML relapse/timepoint series), and
combining them means the same variant can get called more than once per
case.

### Collation (unique variants)

| Stage | Count |
|---|---:|
| **Collation — in** | 568,375 |
| ↳ outside panel coverage | 2,137 (0.4%) |
| ↳ carrier mismatch | 4 (0.0%) |
| **Collation — out** | 566,238 |

Collation counts unique genomic sites, prep stages count variant×sample
records, so "collation — in" being lower than "prep — out" is expected, not a
drop.

### Germline filter (unique variants)

| Stage | Count |
|---|---:|
| **Germline filter — in** | 566,238 |
| ↳ PoN — GATK | 193 (0.0%) |
| ↳ population freq — gnomAD4 | 356 (0.1%) |
| ↳ population freq — ALFA | 3,394 (0.6%) |
| ↳ population freq — Regeneron | 129 (0.0%) |
| ↳ population freq — All of Us | 128 (0.0%) |
| ↳ population freq — ESP6500 | 770 (0.1%) |
| ↳ population freq — 1000G | 14,927 (2.6%) |
| **Germline filter — out** | 546,341 |

### Sample attrition

| | |
|---|---:|
| Registered | 1,967 |
| Excluded — bad oncotree | 0 |
| No mutations | 30 |
| Mutations all outside panel | 0 |
| With covered mutation | 1,937 |

Only "excluded — bad oncotree" actually removes a sample from the coverage
index; `oncotree_mapping.CPTAC_open.csv` resolves every case, so that's 0.
"No mutations" and "mutations all outside panel" are just a breakdown of the
1,967 registered samples, all of which stay in the coverage/TMB denominator
— a zero-mutation sample still contributes its coverage bp and gets a TMB of
0, it just never carries a variant. The 30 zero-mutation cases are plausible
on their own; a few AML samples in particular can have very few detectable
exonic somatic calls.

### Ref-allele validation

594,132 / 594,132 variants matched hg38 at their recorded position, 0
dropped. That's a clean confirmation the `chr`-prefix handling and the
aliquot-barcode → case-ID substitution are both correct — a coordinate or
sample-ID bug would show up here as either mismatches or unknown-sample
records, and there are zero of either.

## Two things checked and ruled out

**Oncotree distribution chart undercounts total samples by ~8.** The chart
in `report.py` is deliberately capped at the top 25 oncotree codes by sample
count (`title="Samples by Oncotree Type (top 25)"`). CPTAC_open has more
than 25 distinct codes in `samples.tsv`, which itself sums to the full 1,967
— the chart is just not drawing the rarest ones. Not a bug.

**GSARC and DIFG have far fewer samples than files** (2 cases from 7
Gliosarcoma files, 2 cases from 9 Astrocytoma-NOS files). Worried this meant
a case had inconsistent `primary_diagnosis` across its files and
`cptac_open_samples`'s per-case dedup was picking one arbitrarily. Checked
`metadata.CPTAC_open.txt` directly: every file for each of the four affected
cases carries the same diagnosis, no mixing. The real explanation is that
these two diagnoses happen to concentrate in cases with unusually many
aliquots (3–5 files/case, vs. ~1.16 cohort-wide average) — plausible for
glioma/gliosarcoma patients with multiple resections across recurrences.
