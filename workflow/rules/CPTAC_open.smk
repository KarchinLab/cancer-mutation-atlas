# ===========================================================================
# Study 4: CPTAC_open (hg38 native, WXS ensemble masked MAFs, open access)
# ===========================================================================
#
# Same GDC "Aliquot Ensemble Somatic Variant Merging and Masking" pipeline as
# TCGA -- the masked MAFs are byte-identical in schema -- so MAF column
# extraction mirrors tcga_mutations.  Two things differ from TCGA, though:
#
#   * Coverage: CPTAC's WXS was sequenced with one capture kit
#     consortium-wide (Nextera Rapid Capture Exome v1.2), so there is a
#     single coverage.bed for the whole study rather than TCGA's per-kit
#     design system -- no capture_kits/capture_kit_beds/multi-design
#     assembly, just one manual BED (cptac_open_capture_bed) lifted hg19->hg38.
#   * OncoTree: no per-case vendored mapping exists for CPTAC (unlike TCGA's
#     cBioPortal CSV), so oncotree_mapping.CPTAC_open.csv (primary_diagnosis,
#     primary_site -> oncotree_code, REBC-style) is the sole source.
#
# Because coverage doesn't depend on a per-sample capture-kit assignment,
# cptac_open_samples and cptac_open_mutations are independent siblings off
# cptac_open_metadata (REBC's shape), not a TCGA-style samples -> mutations
# chain -- there is no dropout to gate mutations parsing on.

# --- Study-owned config -----------------------------------------------------
# Read from the Snakefile's namespace (config, BASE, OUT are already set by the
# time this include runs).  Lives here rather than in the shared preamble so
# that onboarding a study touches no file another study branch also edits.
# CPTAC_open coverage: manual Nextera Rapid Capture Exome v1.2 BED (hg19),
# lifted to hg38 by cptac_open_liftover_coverage. Unlike TCGA's per-kit
# designs, CPTAC used one capture kit consortium-wide, so this is the study's
# only coverage source -- required, not optional.
_CPTAC_OPEN_CAPTURE = config.get("cptac_open_capture_bed")
CPTAC_OPEN_CAPTURE_BED = f"{BASE}/{_CPTAC_OPEN_CAPTURE}" if _CPTAC_OPEN_CAPTURE else None

# --- Metadata: query GDC API, annotate oncotree codes ---------------------

rule cptac_open_metadata:
    """Query GDC API for CPTAC_open MAF file metadata and assign OncoTree codes.

    Like TCGA, GDC does not populate diagnoses.oncotree_id for CPTAC, and there
    is no vendored per-case mapping (cBioPortal has no unified CPTAC PanCancer
    freeze), so oncotree_mapping.CPTAC_open.csv -- a (primary_diagnosis,
    primary_site) -> oncotree_code table covering the ~49 distinct diagnosis/
    site combinations in the cohort -- is the sole source.  A case unresolved
    by it makes the script error and list it (see gdc-uuid-oncotree.py)."""
    group: "cptac_open"
    input:
        manifest=f"{MANIFEST_DIR}/gdc_manifest.CPTAC_open.txt",
        mapping=ancient(f"{workflow.basedir}/oncotree_mapping.CPTAC_open.csv"),
    output:
        metadata=f"{METADATA_DIR}/metadata.CPTAC_open.txt",
        dropped=f"{METADATA_DIR}/dropped.CPTAC_open.csv",
    shell:
        "python {SCRIPTS}/gdc-uuid-oncotree.py {input.manifest} {output.metadata}"
        " --mapping {input.mapping}"
        " --dropped {output.dropped}"


# --- Mutations: parse per-aliquot ensemble masked MAFs --------------------

rule cptac_open_mutations:
    """Parse CPTAC_open ensemble masked MAFs into CMA mutations.tsv -- ALL MAFs per case combined.

    A case (submitter_id) may have several aliquot MAFs -- e.g. AML primary +
    relapse timepoints, or a solid tumor's primary + metastatic samples
    (173/1967 cases have >1 file, up to 13) -- and every one of them is
    retained under their tumour sample IDs, rather than picking a single
    "best" sample. Replicate calls within a sample are deduplicated here;
    collation unions distinct samples under the case-level patient ID.

    Unlike tcga_mutations, this isn't gated on a prior samples.tsv filter --
    there is no capture-kit-based dropout for CPTAC_open (single coverage
    design for everyone), so every case in the metadata is attempted."""
    group: "cptac_open"
    input:
        metadata=f"{METADATA_DIR}/metadata.CPTAC_open.txt",
    output:
        tsv=temp(f"{OUT}/CPTAC_open/mutations_unvalidated.tsv"),
        drop_counts=f"{OUT}/CPTAC_open/mutations_drop_counts.json",
    params:
        min_tumor_ad=_MIN_TUMOR_AD,
    run:
        from cancer_mutation_atlas.study_prep import MafPrepSpec, prepare_maf

        prepare_maf(
            MafPrepSpec(STUDY_REGISTRY["CPTAC_open"], sort_files=True, file_counts="cases"),
            metadata=input.metadata,
            data_dir=CPTAC_OPEN_DATA_DIR,
            mutations=output.tsv,
            drop_counts=output.drop_counts,
            min_tumor_ad=params.min_tumor_ad,
        )


rule cptac_open_validate_refs:
    """Validate ref alleles for CPTAC_open ensemble MAF calls against hg38 FASTA."""
    group: "cptac_open"
    input:
        tsv=f"{OUT}/CPTAC_open/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/CPTAC_open/mutations.tsv",
        stats=f"{OUT}/CPTAC_open/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study CPTAC_open"


# --- Samples: one row per unique case --------------------------------------

rule cptac_open_samples:
    """Build CMA samples.tsv: one row per case with a CPTAC_open MAF.

    No panel column -- unlike TCGA/AACR_genie, CPTAC_open has a single
    coverage design for the whole study (see cptac_open_coverage), so there
    is no per-sample capture-kit dropout to apply here; every case in the
    metadata is kept (mirrors rebc_samples)."""
    group: "cptac_open"
    input:
        metadata=f"{METADATA_DIR}/metadata.CPTAC_open.txt",
    output:
        f"{OUT}/CPTAC_open/samples.tsv",
    run:
        from cancer_mutation_atlas.artifact_filter import gdc_sample_ids

        df = pd.read_csv(input.metadata)
        df["cma_sample"], _n_fallback = gdc_sample_ids(df)
        samples = df.drop_duplicates(subset="cma_sample")
        pd.DataFrame({
            # The tumour sample barcode; the GDC case is the patient it
            # belongs to (see artifact_filter.gdc_sample_ids).
            "sample":   samples["cma_sample"],
            "patient":  samples["submitter_id"],
            "oncotree": samples["oncotree_code"],
            "study":    "CPTAC_open",
        }).to_csv(output[0], sep="\t", index=False)


# --- Coverage: single hg38 WXS BED, lifted from the manual Nextera BED ----

rule cptac_open_coverage_hg19:
    """Clean the manual Illumina Nextera manifest BED to a plain hg19 BED3,
    padded by COVERAGE_PAD_BP (config coverage_pad_bp, default 15bp) per side
    and re-merged -- the same atlas-wide padding genie_coverage_hg19,
    tcga_coverage, fm_coverage_hg19 and alchemist_capture_bed_hg19 apply.

    The Nextera manifest lists exon-tight *targeted regions*, so without
    padding the denominator under-covers the flanking intron a hybrid-capture
    assay still calls accurately.  Single coverage design for the whole study,
    so plain pad_intervals (not the grouped variant) is correct.

    The Illumina manifest file may carry a header/comment line and extra
    columns (probe name, strand, ...); strip to chrom/start/end only so
    liftOver gets a well-formed BED3 (mirrors genie_coverage_hg19)."""
    group: "cptac_open"
    input:
        ancient(CPTAC_OPEN_CAPTURE_BED),
    output:
        temp(f"{OUT}/CPTAC_open/coverage_hg19.bed"),
    run:
        from cancer_mutation_atlas.intervals import pad_intervals

        df = pd.read_csv(
            input[0], sep="\t", header=None, comment="#", dtype=str,
            usecols=[0, 1, 2], names=["chrom", "start", "end"],
        )
        # Drop a possible header row ("chromosome\tstart\tend\t...") that
        # slipped past comment="#", identified by a non-numeric start.
        df = df[pd.to_numeric(df["start"], errors="coerce").notna()]

        intervals = list(
            df.astype({"start": int, "end": int})[["chrom", "start", "end"]]
            .itertuples(index=False, name=None)
        )
        if COVERAGE_PAD_BP:
            intervals = pad_intervals(intervals, COVERAGE_PAD_BP)

        pd.DataFrame(intervals).to_csv(output[0], sep="\t", index=False, header=False)


rule cptac_open_liftover_coverage:
    """Lift the Nextera Rapid Capture Exome v1.2 coverage BED hg19 -> hg38.

    CPTAC's WXS was sequenced with one capture kit consortium-wide (see
    workflow/README.md), so this single BED is the coverage denominator for
    every CPTAC_open sample -- no per-kit design assembly like TCGA."""
    group: "cptac_open"
    input:
        bed=f"{OUT}/CPTAC_open/coverage_hg19.bed",
        chain=ancient(LIFTOVER_CHAIN),
    output:
        mapped=f"{OUT}/CPTAC_open/coverage.bed",
        unmapped=temp(f"{OUT}/CPTAC_open/coverage_unmapped.bed"),
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


# --- Prep stats -----------------------------------------------------------

rule cptac_open_prep_stats:
    """Compute CPTAC_open prep-stage attrition: MAF-level drop counts and sample counts."""
    input:
        drop_counts=f"{OUT}/CPTAC_open/mutations_drop_counts.json",
        ref_validation=f"{OUT}/CPTAC_open/ref_validation_stats.json",
        mutations_out=f"{OUT}/CPTAC_open/mutations.tsv",
        samples_out=f"{OUT}/CPTAC_open/samples.tsv",
        metadata=f"{METADATA_DIR}/metadata.CPTAC_open.txt",
    output:
        f"{OUT}/CPTAC_open/prep_stats.json",
    run:
        import json
        from cancer_mutation_atlas.io import write_prep_stats
        from cancer_mutation_atlas.model import StudyPrepStats

        mutations_df = pd.read_csv(input.mutations_out, sep="\t")
        samples_df = pd.read_csv(input.samples_out, sep="\t")
        metadata_df = pd.read_csv(input.metadata)

        with open(input.drop_counts) as f:
            drops = json.load(f)
        with open(input.ref_validation) as f:
            ref_dropped = json.load(f).get("dropped", 0)

        dropped_mutation_records = {}
        if drops.get("dropped_low_depth", 0):
            dropped_mutation_records["low_alt_depth"] = drops["dropped_low_depth"]
        if drops.get("variants_deduped", 0):
            dropped_mutation_records["duplicate_variant_across_case_mafs"] = drops["variants_deduped"]
        if ref_dropped:
            dropped_mutation_records["ref_allele_mismatch"] = ref_dropped

        # cptac_open_samples keeps every case in the metadata, so an unreadable
        # MAF doesn't drop its sample -- it stays in the denominator with zero
        # mutations.  Warnings, not drops (see alchemist_prep_stats for the full
        # rationale and why the three conditions are reported separately).
        # Note these are FILE counts: a case with several aliquot MAFs can have
        # one fail while its other files still contribute.
        sample_warnings = {}
        if drops.get("files_missing", 0):
            sample_warnings["maf_missing_from_disk"] = drops["files_missing"]
        if drops.get("files_error", 0):
            sample_warnings["maf_read_error"] = drops["files_error"]

        write_prep_stats(output[0], StudyPrepStats(
            study="CPTAC_open",
            input_mutation_records=drops["variants_total_raw"],
            output_mutation_records=len(mutations_df),
            dropped_mutation_records=dropped_mutation_records,
            input_samples=metadata_df["submitter_id"].nunique(),
            output_samples=len(samples_df),
            dropped_samples={},
            sample_warnings=sample_warnings,
        ))
