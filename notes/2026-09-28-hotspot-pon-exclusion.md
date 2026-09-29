# Cancer Hotspots lost to the Panel of Normals filter

Date: 2026-09-28

Issue: [CMA-114](https://linear.app/vaske-genomics/issue/CMA-114/evaluate-presence-of-cancer-hotspot-mutations-egfr-eg-t790m)

## Finding

The QC report says 1,702 of 1,709 hotspot sites are present in the final atlas,
and only one site is "PoN excluded". That figure hides a large loss at the
variant level. **The PoN filter removes 221 hotspot-matching variants, carried by
19,411 patients (6.2% of all hotspot carriers).** At several of the best-known
cancer hotspots it removes most of the carriers:

| Site | PoN-excluded / all carriers | Share | Main excluded allele |
| --- | ---: | ---: | --- |
| TP53 codon 248 | 4,143 / 4,573 | 90.6% | chr17:7674220 C>T (R248Q) |
| TP53 codon 245 | 1,976 / 2,665 | 74.1% | chr17:7674230 C>T |
| TP53 codon 273 | 1,928 / 5,114 | 37.7% | chr17:7673803 G>A (R273H) |
| GNAS codon 201 | 1,735 / 1,791 | 96.9% | chr20:58909365 C>T |
| SF3B1 codon 700 | 1,569 / 1,596 | 98.3% | chr2:197402110 T>C (K700E) |
| SRSF2 codon 95 | 1,324 / 1,665 | 79.5% | chr17:76736877 G>T |
| IDH1 codon 132 | 959 / 3,100 | 30.9% | chr2:208248389 G>A (R132H) |
| DNMT3A codon 882 | 644 / 703 | 91.6% | chr2:25234373 C>T (R882H) |
| IDH2 codon 140 | 490 / 580 | 84.5% | chr15:90088702 C>T (R140Q) |
| EGFR codon 790 | 305 / 323 | 94.4% | chr7:55181378 C>T (T790M) |

EGFR T790M, the example that motivated CMA-114, is among them. In the final
atlas it has 18 carriers instead of 323.

The site table misses this because it gives each site the best status among its
variants. A site counts as "Found / retained" if any one variant there survived.
Of the 257 sites that contain a PoN-excluded variant, 240 are reported as
Found / retained and 16 as Rescued. Only MST1 codon 673, where the single
observed variant was excluded, is reported as PoN excluded.

## Inputs and method

- `hotspot_sites.tsv` and `hotspot_variants.tsv`, the supplements written by
  `cma report` (`hotspot_qc.write_hotspot_supplements`) from the full workflow
  output on the current branch.
- A variant's `status` comes from `resources/cancer_hotspots.outcomes.tsv`, which
  `germline.classify_variants` writes. `carriers` is the number of patients
  carrying the variant before germline filtering.
- [`2026-09-28-hotspot-pon-exclusion.py`](2026-09-28-hotspot-pon-exclusion.py)
  produces every number here. It writes the per-site table
  [`2026-09-28-hotspot-pon-exclusion.tsv`](2026-09-28-hotspot-pon-exclusion.tsv):
  one row for each of the 147 single-codon sites with a PoN-excluded carrier.

Per-site carrier totals use single-codon sites only (`<gene> codon <n>`).
Indel range sites such as "TP53 codons 243–255" overlap those codons and would
count the same carriers again. A variant's carriers are counted once per site,
never added across overlapping sites.

## Summary counts

| Variant status | Variants | SNVs | Indels | Carriers |
| --- | ---: | ---: | ---: | ---: |
| Found / retained | 24,052 | 8,641 | 15,411 | 294,258 |
| PoN excluded | 221 | 214 | 7 | 19,411 |
| Rescued | 54 | 48 | 6 | 548 |

PoN exclusion affects SNVs almost exclusively. Hotspot rescue (population
frequency) saves 548 carriers. The PoN removes 35 times as many, and PoN
exclusions cannot be rescued.

Of the 147 single-codon sites with any PoN-excluded carrier, 30 lose at least
half of their carriers. The TSV lists them all.

## Why the PoN catches these variants

`classify_variants` checks the GDC and GATK PoNs first and removes any match
unconditionally (`germline.py`, "PoN filter (no rescue)"). Hotspot rescue
applies only to the later population-frequency check.

The excluded alleles are canonical somatic mutations, not germline
polymorphisms. Two mechanisms plausibly put them into a PoN (not verified here):

- **Clonal hematopoiesis.** DNMT3A R882, SRSF2 P95, SF3B1 K700, IDH1/2,
  TP53, and GNAS R201 are among the most frequent CHIP or myeloid clonal
  mutations. Normals derived from blood carry them at low VAF.
- **Tumour-in-normal contamination.** Normals contaminated with tumour
  cells, especially from hematologic cases, would carry hotspot mutations.

This analysis does not identify which PoN listed each allele. The outcomes file
records only "PoN excluded". The pipeline counts GDC and GATK removals
separately but does not save them per variant.

Some excluded variants may be correct exclusions. The rarer indels (HNF1A
codon 288 `CG>C`, DAXX codon 457, ANKRD11 codon 1461, H1-2 codon 23) sit in
repetitive sequence, where a PoN can legitimately flag sequencing artifacts.
MST1 G673S, the one fully excluded site, is an unusual cancer hotspot and may
be germline or an artifact.

## Follow-up

To see which PoN lists each excluded allele, run this where the workflow
output and PoN files are available. `-T` streams the file and needs no index:

```sh
awk -F'\t' 'NR>1 && $2=="PoN excluded" {gsub(/[][" ]/,"",$1); split($1,k,","); print k[1]"\t"k[2]}' \
    hotspot_variants.tsv | sort -u > pon_hotspot_targets.tsv
for pon in $OUT/resources/gatk_pon.vcf.gz $BASE/tools/gdc_pon.gatk4_mutect2_4136.vcf.gz; do
    echo "== $pon"
    bcftools view -H -T pon_hotspot_targets.tsv "$pon" | cut -f1-5,8 | head -50
done
```

If the PoN VCFs have INFO fields with per-site normal counts or fractions,
those counts would show whether a hotspot appears in a few normals (consistent
with CHIP or contamination) or in many (consistent with an artifact).
