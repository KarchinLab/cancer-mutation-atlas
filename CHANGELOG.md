# CMA Change Log

## Releases

### Unreleased changes

- [CMA-135] TCGA coverage regions rebuilt.
  - Each BAM's capture design is now read from the target BED GDC records
    for it, with the kit name only as a fallback. Broad's "Custom V2 Exome
    Bait" name covered six different designs, so the name alone was wrong.
  - New design BEDs: Broad's four target BEDs (via OpenPBTA), SureSelect
    All Exon V2 (figshare, replacing AstraZeneca-NGS's file, which covered
    only about 87% of calls), SeqCap EZ v2/v3 target tracks, and NimbleGen 2.1M.
  - MAFs whose tumour sample is in MC3 (98% of them) went through MC3's
    masking, which leaves 99.9% of their calls inside Broad's agilent_1.1
    targets whatever kit was used. Their coverage is agilent_1.1, or the
    overlap with agilent_1.1 for a smaller design. Other MAFs use their own
    design, which covers 99.5-100% of their calls (74% for the
    `intersection` fallback, which is deliberately narrow).
  - MAFs called from a BAM on one of three Broad designs with no public BED
    are dropped. Within a case, only MAFs on the case's largest panel are
    kept.
  - Config: `tcga_seqcap_bed` and `tcga_seqcap_bait_pad` are removed.
    Put the two Roche SeqCap EZ files in `data/TCGA_capture_kits/`
    (`tcga_capture_source_dir`); see workflow/README.md.
- [CMA-114] Cancer Hotspot variant rescue added (wasn't working before)

### beta1

- initial public preview release
