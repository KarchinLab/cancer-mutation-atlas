# ===========================================================================
# Study 4: FM (Foundation Medicine Adult Cancer Clinical Dataset, hg38 native
#              mutations, targeted panel — coverage requires hg19->hg38 liftover)
# ===========================================================================

# GDC hosts no BAM/read-group metadata for FM-AD (only Aggregated/Annotated/
# Raw Somatic Mutation files plus Clinical/Biospecimen Supplements — no
# Aligned Reads at all), so which FoundationOne panel generation (T5a/T7/DX1)
# a given case was tested on cannot be recovered per-case.  Coverage is
# instead built as ONE conservative design: the intersection of the three
# generations' regions, each itself reconstructed as the union of the partial
# bait definitions independently disclosed to AACR GENIE by three
# institutions (DUKE/VICC/WAKE) that run FoundationOne clinically and submit
# results under their own SEQ_ASSAY_ID — no single institution's disclosure
# is a complete bait set, so unioning within a generation gets closer to its
# true footprint before intersecting across generations.  See
# workflow/README.md for the full rationale.
#
# Excludes VICC-01-D2/T6B (HemeComplete/HemeOnc — the blood-cancer assay;
# FM-AD's oncotree mapping has no leukemia/lymphoma cases) and VICC-01-T4B
# plus the WAKE-CLINICAL-AB*/CF*/R2D2 panels (institution-specific naming that
# doesn't map cleanly onto a T5a/T7/DX1 generation).
#
# fm_coverage_hg19 therefore depends on data/AACR_genie/genomic_information.txt
# even when AACR_genie is not among the selected studies — real cross-study
# data coupling, not just a build-graph artifact.
# The generation -> SEQ_ASSAY_ID mapping itself lives in
# cancer_mutation_atlas.panels so the standalone CMA-66 duplicate-detection
# scripts can import it (.smk files run in the Snakefile namespace and can't
# be imported).  The rationale for the mapping and its exclusions stays here;
# panels.py cross-references it rather than restating it.
from cancer_mutation_atlas.panels import FM_PANEL_SEQ_ASSAY_IDS


# --- Metadata: query GDC API, annotate oncotree codes ---------------------

rule fm_metadata:
    """Query GDC API for FM-AD file metadata and assign OncoTree codes.

    GDC does not populate diagnoses.oncotree_id for FM-AD (same gap as TCGA),
    so codes come entirely from workflow/oncotree_mapping.FM.csv, a
    (primary_diagnosis, primary_site) -> oncotree_code table hand-curated from
    the open-access FM-AD_Clinical.*.tsv diagnosis fields and validated
    against workflow/resources/oncotree.json."""
    group: "fm"
    input:
        manifest=f"{MANIFEST_DIR}/gdc_manifest.FM.txt",
        mapping=ancient(f"{workflow.basedir}/oncotree_mapping.FM.csv"),
    output:
        metadata=f"{METADATA_DIR}/metadata.FM.txt",
        dropped=f"{METADATA_DIR}/dropped.FM.csv",
    shell:
        "python {SCRIPTS}/gdc-uuid-oncotree.py {input.manifest} {output.metadata}"
        " --mapping {input.mapping} --dropped {output.dropped}"


# --- Mutations: parse per-case Aggregated Somatic Mutation MAFs -----------

rule fm_mutations:
    """Parse FM-AD aliquot MAFs ('Aggregated Somatic Mutation', workflow_type
    'FoundationOne Variant Aggregation and Masking') into CMA mutations.tsv —
    exactly one MAF per case (confirmed 1:1 across the cohort, unlike TCGA's
    multi-aliquot cases), so no aliquot-selection logic is needed.

    GDC_FILTER's germline/PoN flags (common_in_gnomAD, gdc_pon) are FM's own
    germline assessment, and are trusted here in preference to the shared
    germline_filter step: an audit (scripts/fm_germline_filter_audit.py)
    comparing FM's flags against the population-AF/PoN filter found them to
    already agree on the overwhelming majority of variants, so per-row
    filtering on FM's own call is preferred over relying solely on our
    generic threshold — mirrors rebc_mutations trusting the VCF's own FILTER
    field.  This is a per-row drop at prep time, not a study-wide opt-out:
    the shared germline_filter step still runs afterward as a backstop for
    whatever an FM-specific rule doesn't (e.g. AFs beyond FM's own PoN/gnomAD
    snapshot).  A row's other GDC_FILTER values (NonExonic, etc.) are left
    alone — that's a positional annotation, not a QC flag, and is handled for
    free by the coverage-BED overlap check in cma collate."""
    group: "fm"
    input:
        metadata=f"{METADATA_DIR}/metadata.FM.txt",
    output:
        tsv=temp(f"{OUT}/FM/mutations_unvalidated.tsv"),
        drop_counts=f"{OUT}/FM/mutations_drop_counts.json",
    params:
        min_tumor_ad=_MIN_TUMOR_AD,
    run:
        import json
        import sys

        from cancer_mutation_atlas.artifact_filter import gdc_sample_ids, min_alt_depth_mask

        df_meta = pd.read_csv(input.metadata)
        df_meta = df_meta[df_meta["data_type"] == "Aggregated Somatic Mutation"]
        # The tumour sample the file came from, not the case -- see gdc_sample_ids.
        # FM has exactly one MAF per case, so this is an identity in practice;
        # it is written the same way as the other GDC studies so they cannot drift.
        df_meta["cma_sample"], _n_fallback = gdc_sample_ids(df_meta)
        if df_meta.empty:
            raise ValueError(
                f"No 'Aggregated Somatic Mutation' rows found in {input.metadata} "
                "- check data_type values"
            )

        MAF_COLS = [
            "Chromosome", "Start_Position", "Reference_Allele",
            "Tumor_Seq_Allele2", "t_alt_count", "t_depth", "GDC_FILTER",
        ]
        # FM's own germline/PoN assessment. Priority order only matters for
        # which single reason a row with both flags gets attributed to.
        GERMLINE_FLAGS = ["gdc_pon", "common_in_gnomAD"]

        chunks = []
        n_missing = 0
        n_error = 0
        n_no_variant_rows = 0

        for row in df_meta.itertuples():
            path = Path(f"{FM_DATA_DIR}/{row.file_id}/{row.file_name}")
            if not path.exists():
                print(f"WARNING [fm_mutations]: missing {path}", file=sys.stderr)
                n_missing += 1
                continue
            try:
                chunk = pd.read_csv(
                    path, sep="\t", comment="#", compression="gzip",
                    usecols=MAF_COLS, dtype=str, low_memory=False,
                )
            except Exception as e:
                print(f"WARNING [fm_mutations]: error reading {path}: {e}", file=sys.stderr)
                n_error += 1
                continue
            # Header present, zero variant rows -- a real no-calls result.  A
            # file that is empty or headerless raises EmptyDataError and is
            # counted as files_error instead; see alchemist_mutations.
            if chunk.empty:
                n_no_variant_rows += 1
                continue
            chunk["sample"] = row.cma_sample
            chunks.append(chunk)

        if not chunks:
            raise ValueError(
                "No FM-AD MAF files could be read — check that files are downloaded"
                f" into {FM_DATA_DIR}/<file_id>/<file_name>"
            )

        df = pd.concat(chunks, ignore_index=True)
        n_total_raw = len(df)

        flags = df["GDC_FILTER"].fillna("").apply(lambda s: set(s.split(";")))

        # Census of every GDC_FILTER flag present, before any of them are acted
        # on.  GERMLINE_FLAGS is a hand-picked pair; without this the flags we
        # do NOT filter on are invisible, so a value that ought to be dropped
        # (or one that has silently disappeared from the source data) can't be
        # noticed from the pipeline's own output.  Row counts per flag, so a row
        # with 'NonExonic;common_in_gnomAD' is counted under both.
        flag_census = {}
        for flag_set in flags:
            for flag in flag_set:
                if flag:                      # '' from an empty GDC_FILTER cell
                    flag_census[flag] = flag_census.get(flag, 0) + 1
        flag_census = dict(sorted(flag_census.items(), key=lambda kv: -kv[1]))
        unhandled = sorted(set(flag_census) - set(GERMLINE_FLAGS))
        if unhandled:
            print(
                f"INFO [fm_mutations]: GDC_FILTER flags present but not filtered "
                f"on: {', '.join(f'{f}={flag_census[f]:,}' for f in unhandled)}. "
                f"Filtered flags: {', '.join(GERMLINE_FLAGS)}.  Full census in "
                f"{output.drop_counts}.",
                file=sys.stderr,
            )

        germline_reason = flags.apply(
            lambda s: next((f for f in GERMLINE_FLAGS if f in s), None)
        )
        n_gdc_pon = int((germline_reason == "gdc_pon").sum())
        n_common_in_gnomad = int((germline_reason == "common_in_gnomAD").sum())
        df = df[germline_reason.isna()]

        df = df.rename(columns={
            "Chromosome": "contig",
            "Start_Position": "start",
            "Reference_Allele": "ref",
            "Tumor_Seq_Allele2": "alt",
            "t_alt_count": "alt_depth",
            "t_depth": "total_depth",
        })[["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]]

        # Atlas-wide low-confidence-call floor (germline_filter.min_tumor_ad),
        # the same threshold REBC applies at VCF parsing and the GDC masked-MAF
        # studies apply to theirs.  Applied after FM's own germline flags above,
        # so a row that is both flagged and shallow is charged to the flag.
        keep = min_alt_depth_mask(df["alt_depth"], params.min_tumor_ad)
        n_low_depth = int((~keep).sum())
        df = df[keep]

        # Safety net: a single MAF shouldn't list a variant twice, but dedup
        # (contig, start, ref, alt, sample) in case it does.
        n_before_dedup = len(df)
        df = df.drop_duplicates(subset=["contig", "start", "ref", "alt", "sample"])
        n_dedup = n_before_dedup - len(df)

        df.to_csv(output.tsv, sep="\t", index=False)

        drop_counts = {
            "files_missing": n_missing,
            "files_error": n_error,
            "files_no_variant_rows": n_no_variant_rows,
            "variants_total_raw": n_total_raw,
            # Every GDC_FILTER flag seen and how many rows carried it, whether
            # or not fm_mutations filters on it -- the audit trail for the
            # GERMLINE_FLAGS choice.  Rows with multiple flags count once per flag.
            "gdc_filter_flag_census": flag_census,
            "gdc_filter_flags_filtered_on": GERMLINE_FLAGS,
            "fm_flagged_gdc_pon": n_gdc_pon,
            "fm_flagged_common_in_gnomad": n_common_in_gnomad,
            "dropped_low_depth": n_low_depth,
            "variants_before_dedup": n_before_dedup,
            "variants_deduped": n_dedup,
            "variants_output": len(df),
        }
        Path(output.drop_counts).write_text(json.dumps(drop_counts, indent=2) + "\n")


rule fm_validate_refs:
    """Validate ref alleles for FM-AD calls against hg38 FASTA.

    Also rewrites GDC MAF '-'-encoded indels (ref='-' for insertions, alt='-'
    for deletions) into anchored VCF form via anchor_maf_indel — FM-AD MAFs
    use this same encoding as AACR_genie's."""
    group: "fm"
    input:
        tsv=f"{OUT}/FM/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/FM/mutations.tsv",
        stats=f"{OUT}/FM/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study FM"


# --- Samples: derive from metadata -----------------------------------------

rule fm_samples:
    """Build CMA samples.tsv: one row per case that has an Aggregated Somatic
    Mutation MAF.  Cases whose only files are the Annotated/Raw mutation
    variants (no Aggregated MAF) are dropped here."""
    group: "fm"
    input:
        metadata=f"{METADATA_DIR}/metadata.FM.txt",
    output:
        f"{OUT}/FM/samples.tsv",
    run:
        from cancer_mutation_atlas.artifact_filter import gdc_sample_ids

        df = pd.read_csv(input.metadata)
        df = df[df["data_type"] == "Aggregated Somatic Mutation"]
        df["cma_sample"], _n_fallback = gdc_sample_ids(df)
        samples = df.drop_duplicates(subset="cma_sample")
        pd.DataFrame({
            # The tumour sample barcode; the GDC case is the patient it
            # belongs to (see artifact_filter.gdc_sample_ids).
            "sample": samples["cma_sample"],
            "patient": samples["submitter_id"],
            "oncotree": samples["oncotree_code"],
            "study": "FM",
        }).to_csv(output[0], sep="\t", index=False)


rule fm_prep_stats:
    """Compute FM prep-stage attrition: metadata filtering + MAF-level drop counts."""
    input:
        metadata_all=f"{METADATA_DIR}/metadata.FM.txt",
        drop_counts=f"{OUT}/FM/mutations_drop_counts.json",
        ref_validation=f"{OUT}/FM/ref_validation_stats.json",
        mutations_out=f"{OUT}/FM/mutations.tsv",
        samples_out=f"{OUT}/FM/samples.tsv",
    output:
        f"{OUT}/FM/prep_stats.json",
    run:
        import json
        from cancer_mutation_atlas.io import write_prep_stats
        from cancer_mutation_atlas.model import StudyPrepStats

        all_df = pd.read_csv(input.metadata_all)
        maf_df = all_df[all_df["data_type"] == "Aggregated Somatic Mutation"]

        with open(input.drop_counts) as f:
            drops = json.load(f)

        mutations_df = pd.read_csv(input.mutations_out, sep="\t")
        samples_df = pd.read_csv(input.samples_out, sep="\t")

        ref_dropped = json.load(open(input.ref_validation)).get("dropped", 0)

        output_records = len(mutations_df)
        input_records = drops["variants_total_raw"]

        input_samples = all_df["submitter_id"].nunique()
        excluded_samples = all_df[
            ~all_df["submitter_id"].isin(maf_df["submitter_id"])
        ]["submitter_id"].nunique()

        dropped_mutation_records = {}
        if drops.get("fm_flagged_gdc_pon", 0):
            dropped_mutation_records["fm_flagged_gdc_pon"] = drops["fm_flagged_gdc_pon"]
        if drops.get("fm_flagged_common_in_gnomad", 0):
            dropped_mutation_records["fm_flagged_common_in_gnomad"] = drops["fm_flagged_common_in_gnomad"]
        if drops.get("dropped_low_depth", 0):
            dropped_mutation_records["low_alt_depth"] = drops["dropped_low_depth"]
        if drops.get("variants_deduped", 0):
            dropped_mutation_records["duplicate_variant_in_maf"] = drops["variants_deduped"]
        if ref_dropped:
            dropped_mutation_records["ref_allele_mismatch"] = ref_dropped

        # A case with no Aggregated MAF is genuinely removed by fm_samples, so
        # it is a real drop.  A case whose MAF exists in the metadata but could
        # not be read is NOT removed -- it stays in the denominator with zero
        # mutations, so it is a warning (see alchemist_prep_stats).
        dropped_samples = {}
        if excluded_samples:
            dropped_samples["no_aggregated_maf"] = excluded_samples

        sample_warnings = {}
        if drops.get("files_missing", 0):
            sample_warnings["maf_missing_from_disk"] = drops["files_missing"]
        if drops.get("files_error", 0):
            sample_warnings["maf_read_error"] = drops["files_error"]

        write_prep_stats(output[0], StudyPrepStats(
            study="FM",
            input_mutation_records=input_records,
            output_mutation_records=output_records,
            dropped_mutation_records=dropped_mutation_records,
            input_samples=input_samples,
            output_samples=len(samples_df),
            dropped_samples=dropped_samples,
            sample_warnings=sample_warnings,
        ))


# --- Coverage: intersection of FMI panel generations' bait regions --------

def _fm_panel_generation_bed(genomic_info, seq_assay_ids):
    """Union one FMI panel generation's regions across the institutions that
    disclosed a (partial) definition of it to AACR GENIE."""
    from cancer_mutation_atlas.intervals import merge_intervals

    sub = genomic_info[
        genomic_info["SEQ_ASSAY_ID"].isin(seq_assay_ids)
        & (genomic_info["includeInPanel"].str.strip().str.lower() == "true")
    ]
    intervals = [
        ("chr" + str(row.Chromosome), int(row.Start_Position) - 1, int(row.End_Position))
        for row in sub.itertuples()
    ]
    return merge_intervals(intervals)


rule fm_coverage_hg19:
    """Build the FM-AD coverage design in native hg19: the intersection of the
    three FoundationOne panel generations (T5a/T7/DX1) used across FM-AD's
    collection period, padded by COVERAGE_PAD_BP (config coverage_pad_bp,
    default 15bp) per side and re-merged -- the same atlas-wide padding
    genie_coverage_hg19 and tcga_coverage apply to their own designs.

    The intersection itself is built from GENIE's exon-targeted panel
    disclosures, so without padding it is tight to the coding exons.  Hybrid
    capture reads routinely extend a short way past a bait/exon boundary into
    flanking intron and are reliably called there (FoundationOne's own MAFs
    include a meaningful fraction of GDC_FILTER=NonExonic calls right at exon
    edges), so a small pad recovers those without weakening the
    intersection's own conservative "tested regardless of generation" logic.

    See the module docstring at the top of this file for the full
    intersection rationale and the excluded SEQ_ASSAY_IDs."""
    group: "fm"
    input:
        f"{GENIE_DIR}/genomic_information.txt",
    output:
        temp(f"{OUT}/FM/coverage_hg19.bed"),
    run:
        from cancer_mutation_atlas.intervals import intersect_all, pad_intervals

        genomic_info = pd.read_csv(input[0], sep="\t", dtype=str)

        generations = [
            _fm_panel_generation_bed(genomic_info, ids)
            for ids in FM_PANEL_SEQ_ASSAY_IDS.values()
        ]
        intersected = intersect_all(generations)
        if not intersected:
            raise ValueError(
                "FM panel-generation intersection is empty — check "
                "FM_PANEL_SEQ_ASSAY_IDS against genomic_information.txt SEQ_ASSAY_ID values"
            )
        if COVERAGE_PAD_BP:
            intersected = pad_intervals(intersected, COVERAGE_PAD_BP)

        pd.DataFrame(intersected, columns=["chrom", "start0", "end"]).to_csv(
            output[0], sep="\t", index=False, header=False,
        )


rule fm_liftover_coverage:
    """Lift the FM-AD coverage intersection from hg19 to hg38."""
    group: "fm"
    input:
        bed=f"{OUT}/FM/coverage_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=f"{OUT}/FM/coverage.bed",
        unmapped=temp(f"{OUT}/FM/coverage_unmapped.bed"),
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


rule fm_liftover_stats:
    """Compute FM coverage bp before/after liftover."""
    group: "fm"
    input:
        before=f"{OUT}/FM/coverage_hg19.bed",
        unmapped=f"{OUT}/FM/coverage_unmapped.bed",
    output:
        f"{OUT}/FM/liftover_stats.json",
    shell:
        "cma compute-liftover-stats"
        " --study FM"
        " --before {input.before}"
        " --unmapped {input.unmapped}"
        " --output {output}"
