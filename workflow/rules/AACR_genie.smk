# ===========================================================================
# Study 1: AACR-GENIE (hg19 input — requires liftover)
# ===========================================================================

# --- Study-owned config -----------------------------------------------------
# Read from the Snakefile's namespace (config, BASE, OUT are already set by the
# time this include runs).  Lives here rather than in the shared preamble so
# that onboarding a study touches no file another study branch also edits.
_GAF = config.get("genie_artifact_filter", {})
GENIE_BLACKLIST = f"{workflow.basedir}/{_GAF.get('panel_blacklist', 'resources/genie_panel_blacklist.tsv')}"
_GAF_PANEL_DROPOUT = _GAF.get("panel_dropout", {}) or {}
GENIE_PANEL_DROPOUT_MIN_SAMPLES = int(_GAF_PANEL_DROPOUT.get("min_samples", 50))
GENIE_PANEL_DROPOUT_MAX_ARTIFACT_RATIO = float(_GAF_PANEL_DROPOUT.get("max_artifact_ratio", 0.01))
GENIE_PANEL_DROPOUT_CURATED = dict(_GAF_PANEL_DROPOUT.get("curated", {}) or {})
GENIE_SITE_BLACKLIST_FREQ_THRESHOLD = float(_GAF.get("site_blacklist_freq_threshold", 0.05))
GENIE_MAX_DEPTH_DISCREPANCY = float(
    (_GAF.get("bad_data", {}) or {}).get("max_depth_discrepancy", 0.10)
)

# --- Mutations: extract from MAF, liftover hg19 → hg38 --------------------

rule genie_panel_freq_stats:
    """Compute per-panel variant frequency statistics for artifact blacklist curation.

    Outputs a per-panel summary TSV (one row per panel) and a per-variant detail TSV
    (one row per panel × variant at ≥1% carrier frequency) to help decide which sites
    to add to the panel blacklist."""
    group: "genie"
    input:
        maf=f"{GENIE_DIR}/data_mutations_extended.txt",
        clinical=f"{GENIE_DIR}/data_clinical_sample.txt",
    output:
        summary=f"{OUT}/AACR_genie/panel_freq_stats_summary.tsv",
        variants=f"{OUT}/AACR_genie/panel_freq_stats_variants.tsv",
    run:
        from cancer_mutation_atlas.artifact_filter import compute_panel_freq_stats

        maf = pd.read_csv(input.maf, sep="\t", dtype=str)
        clinical = pd.read_csv(input.clinical, sep="\t", comment="#")

        sample_to_panel = clinical.set_index("SAMPLE_ID")["SEQ_ASSAY_ID"].to_dict()
        panel_total_samples = clinical.groupby("SEQ_ASSAY_ID")["SAMPLE_ID"].nunique().to_dict()

        maf["_panel"] = maf["Tumor_Sample_Barcode"].map(sample_to_panel)
        normal_alt_col = "n_alt_count" if "n_alt_count" in maf.columns else None

        summary, detail = compute_panel_freq_stats(
            maf,
            contig_col="Chromosome",
            pos_col="Start_Position",
            ref_col="Reference_Allele",
            alt_col="Tumor_Seq_Allele2",
            sample_col="Tumor_Sample_Barcode",
            panel_col="_panel",
            panel_total_samples=panel_total_samples,
            normal_alt_col=normal_alt_col,
        )
        summary.to_csv(output.summary, sep="\t", index=False)
        detail.to_csv(output.variants, sep="\t", index=False)


rule genie_panel_bad_data_stats:
    """Count bad read counts and hg19 ref mismatches per panel, for exclusion review.

    Reads the raw hg19 MAF and checks each row's Reference_Allele against the
    hg19 FASTA -- before liftover, so an hg19->hg38 base change isn't mistaken
    for bad submitter data.  The summary (one row per SEQ_ASSAY_ID) is
    aggregate-only and safe to carry out of the protected environment; the
    flagged-rows file carries sample ids and is for spot-checking in place.
    Not an input to panel dropout: offending panels are excluded by hand via
    genie_artifact_filter.panel_dropout.curated."""
    group: "genie"
    input:
        maf=f"{GENIE_DIR}/data_mutations_extended.txt",
        clinical=f"{GENIE_DIR}/data_clinical_sample.txt",
        fasta=REFERENCE_FASTA_HG19,
    output:
        summary=f"{OUT}/AACR_genie/panel_bad_data_stats.tsv",
        rows=f"{OUT}/AACR_genie/panel_bad_data_rows.tsv",
    run:
        from cancer_mutation_atlas.artifact_filter import compute_panel_bad_data_stats

        maf = pd.read_csv(input.maf, sep="\t", dtype=str)
        clinical = pd.read_csv(input.clinical, sep="\t", comment="#")

        sample_to_panel = clinical.set_index("SAMPLE_ID")["SEQ_ASSAY_ID"].to_dict()
        maf["_panel"] = maf["Tumor_Sample_Barcode"].map(sample_to_panel)
        # Same tolerance as genie_mutations_hg19: absent depth columns are
        # missing counts, never bad ones.
        for col in ("t_alt_count", "t_ref_count", "t_depth"):
            if col not in maf.columns:
                maf[col] = pd.NA

        summary, rows = compute_panel_bad_data_stats(
            maf,
            contig_col="Chromosome",
            pos_col="Start_Position",
            ref_col="Reference_Allele",
            alt_col="Tumor_Seq_Allele2",
            sample_col="Tumor_Sample_Barcode",
            panel_col="_panel",
            alt_depth_col="t_alt_count",
            ref_depth_col="t_ref_count",
            total_depth_col="t_depth",
            fasta_path=input.fasta,
            max_depth_discrepancy=GENIE_MAX_DEPTH_DISCREPANCY,
        )
        summary.to_csv(output.summary, sep="\t", index=False)
        rows.to_csv(output.rows, sep="\t", index=False)


rule genie_panel_dropout_list:
    """Compute the data-driven list of panels to drop from per-panel stats.

    Applies the thresholds from genie_artifact_filter.panel_dropout in
    config.yaml.  Output is consumed by genie_samples (to drop affected
    samples) and genie_filter_maf (to drop their mutations)."""
    group: "genie"
    input:
        summary=f"{OUT}/AACR_genie/panel_freq_stats_summary.tsv",
    output:
        tsv=f"{OUT}/AACR_genie/panel_dropout_list.tsv",
    run:
        import sys
        from cancer_mutation_atlas.artifact_filter import (
            add_curated_panel_dropouts, select_blacklisted_panels,
        )

        summary = pd.read_csv(input.summary, sep="\t")
        dropout = select_blacklisted_panels(
            summary,
            min_samples=GENIE_PANEL_DROPOUT_MIN_SAMPLES,
            max_artifact_ratio=GENIE_PANEL_DROPOUT_MAX_ARTIFACT_RATIO,
        )
        dropout, unknown = add_curated_panel_dropouts(
            dropout, summary, GENIE_PANEL_DROPOUT_CURATED
        )
        if unknown:
            # A typo'd exclusion silently no-ops, leaving in the atlas exactly
            # the samples it was meant to remove.  Same guard as the curated
            # site blacklist in genie_filter_maf.
            print(
                f"WARNING [genie_panel_dropout_list]: curated panel_dropout "
                f"references {len(unknown)} panel(s) not present in "
                f"panel_freq_stats_summary.tsv: {sorted(unknown)}",
                file=sys.stderr,
            )
        dropout.to_csv(output.tsv, sep="\t", index=False)


rule genie_site_blacklist:
    """Compute the data-driven site-level blacklist from per-panel variant freqs.

    Any variant seen at carrier frequency above site_blacklist_freq_threshold
    in any one panel is treated as a platform artifact and propagated to all
    panels lacking matched-normal sequencing (see select_site_blacklist for
    the rationale).  The output is consumed by genie_filter_maf alongside the
    curated TSV in workflow/resources/genie_panel_blacklist.tsv."""
    group: "genie"
    input:
        variants=f"{OUT}/AACR_genie/panel_freq_stats_variants.tsv",
        summary=f"{OUT}/AACR_genie/panel_freq_stats_summary.tsv",
    output:
        tsv=f"{OUT}/AACR_genie/site_blacklist.tsv",
    run:
        from cancer_mutation_atlas.artifact_filter import select_site_blacklist

        # Read pos/contig/ref/alt as strings so the blacklist round-trips
        # through TSV without dtype drift (the MAF is also read dtype=str
        # downstream in genie_filter_maf).
        variants = pd.read_csv(
            input.variants, sep="\t",
            dtype={"contig": str, "pos": str, "ref": str, "alt": str, "panel": str},
        )
        summary = pd.read_csv(input.summary, sep="\t")
        bl = select_site_blacklist(
            variants, summary,
            freq_threshold=GENIE_SITE_BLACKLIST_FREQ_THRESHOLD,
        )
        bl.to_csv(output.tsv, sep="\t", index=False)


rule genie_panel_blacklist_analysis:
    """Execute the panel-blacklist analysis notebook against the latest stats.

    Renders both an executed .ipynb (kept for re-inspection) and an HTML report.
    cwd is set to the AACR_genie output directory so the notebook can reference
    panel_freq_stats_summary.tsv, panel_dropout_list.tsv, site_blacklist.tsv,
    and panel_bad_data_stats.tsv by relative filename."""
    group: "genie"
    input:
        template=workflow.source_path("../notebooks/genie_panel_blacklist_analysis.ipynb"),
        summary=f"{OUT}/AACR_genie/panel_freq_stats_summary.tsv",
        variants=f"{OUT}/AACR_genie/panel_freq_stats_variants.tsv",
        dropout_list=f"{OUT}/AACR_genie/panel_dropout_list.tsv",
        site_blacklist=f"{OUT}/AACR_genie/site_blacklist.tsv",
        bad_data=f"{OUT}/AACR_genie/panel_bad_data_stats.tsv",
    output:
        notebook=f"{OUT}/AACR_genie/panel_blacklist_analysis.ipynb",
        html=f"{OUT}/AACR_genie/panel_blacklist_analysis.html",
    shell:
        "cp {input.template} {output.notebook} && "
        "jupyter nbconvert --to html --execute {output.notebook} "
        "--output-dir $(dirname {output.html}) "
        "--ExecutePreprocessor.cwd=$(dirname {output.notebook})"


rule genie_filter_maf:
    """Apply panel-level and site-level blacklists to the GENIE MAF (pre-liftover).

    Order of operations:
    1. Whole-panel dropout (panel_dropout_list.tsv).  Drops every row whose
       sample is on a panel that failed panel-level QC.
    2. Site-level blacklist, applied to rows that survived step 1.  The site
       blacklist is the union of:
        a. the curated TSV in workflow/resources/genie_panel_blacklist.tsv
           (manual entries — a row with panel='*' blacklists a site across all
           panels, otherwise only for the named panel), and
        b. the data-driven site_blacklist.tsv computed by genie_site_blacklist.

    The order matters for stats attribution: rows_removed_blacklisted_panel
    counts all step-1 drops, and rows_removed_site_blacklist counts only the
    rows that passed step 1 but failed step 2.  A row that would have failed
    both filters is therefore charged entirely to the panel-level drop, not
    double-counted.

    Outputs the filtered MAF and a JSON stats file."""
    group: "genie"
    input:
        maf=f"{GENIE_DIR}/data_mutations_extended.txt",
        clinical=f"{GENIE_DIR}/data_clinical_sample.txt",
        dropout_list=f"{OUT}/AACR_genie/panel_dropout_list.tsv",
        curated_blacklist=ancient(GENIE_BLACKLIST),
        computed_blacklist=f"{OUT}/AACR_genie/site_blacklist.tsv",
    output:
        maf=f"{OUT}/AACR_genie/mutations_artifact_filtered.txt",
        stats=f"{OUT}/AACR_genie/artifact_filter_stats.json",
    run:
        import json
        import sys
        from cancer_mutation_atlas.artifact_filter import (
            panel_blacklist_filter, panel_dropout_mask,
        )

        maf = pd.read_csv(input.maf, sep="\t", dtype=str)
        clinical = pd.read_csv(input.clinical, sep="\t", comment="#")

        sample_to_panel = clinical.set_index("SAMPLE_ID")["SEQ_ASSAY_ID"].to_dict()
        maf["_panel"] = maf["Tumor_Sample_Barcode"].map(sample_to_panel)

        # Step 1: drop mutations on whole-panel-blacklisted panels.
        dropout_list = pd.read_csv(input.dropout_list, sep="\t")
        blacklist_panels = dropout_list["panel"].tolist()
        keep_panel = panel_dropout_mask(maf["_panel"], blacklist_panels)

        # Step 2: union the curated + computed site blacklists.  Both are read
        # dtype=str so concat preserves string types on the merge keys.
        curated = pd.read_csv(input.curated_blacklist, sep="\t", dtype=str)
        computed = pd.read_csv(input.computed_blacklist, sep="\t", dtype=str)

        # Surface typos in the curated TSV: any panel name that doesn't appear
        # in the cohort silently no-ops in the filter, which is dangerous for
        # hand-edited entries.  '*' is the cross-panel wildcard so skip it.
        seen_panels = set(clinical["SEQ_ASSAY_ID"].dropna().unique())
        curated_panels = set(curated["panel"].dropna().unique()) - {"*"}
        unknown_curated = curated_panels - seen_panels
        if unknown_curated:
            print(
                f"WARNING [genie_filter_maf]: curated blacklist references "
                f"{len(unknown_curated)} panel name(s) not present in "
                f"data_clinical_sample.txt SEQ_ASSAY_ID: "
                f"{sorted(unknown_curated)}",
                file=sys.stderr,
            )

        blacklist_df = pd.concat([curated, computed], ignore_index=True)

        keep_site = panel_blacklist_filter(
            maf,
            contig_col="Chromosome",
            pos_col="Start_Position",
            ref_col="Reference_Allele",
            alt_col="Tumor_Seq_Allele2",
            panel_col="_panel",
            blacklist_df=blacklist_df,
        )

        keep = keep_panel & keep_site
        filtered = maf.loc[keep].drop(columns=["_panel"])
        filtered.to_csv(output.maf, sep="\t", index=False)

        stats = {
            "total_rows": len(maf),
            "rows_removed_blacklisted_panel": int((~keep_panel).sum()),
            "rows_removed_site_blacklist": int(keep_panel.sum() - (keep_panel & keep_site).sum()),
            "rows_kept": int(keep.sum()),
            "curated_site_blacklist_entries": len(curated),
            "computed_site_blacklist_entries": len(computed),
            "n_blacklisted_panels": len(blacklist_panels),
        }
        Path(output.stats).write_text(json.dumps(stats, indent=2))


rule genie_mutations_hg19:
    """Extract mutation data from GENIE MAF into a BED for liftOver (0-based).
    Extra columns (ref, alt, sample, depth) are passed through liftOver unchanged."""
    group: "genie"
    input:
        maf=f"{OUT}/AACR_genie/mutations_artifact_filtered.txt",
    output:
        bed=temp(f"{OUT}/AACR_genie/mutations_hg19.bed"),
    run:
        df = pd.read_csv(input.maf, sep="\t", dtype=str)
        pos = df["Start_Position"].astype(int)
        # Pack extra fields into BED name column (col 4) so liftOver doesn't
        # interpret them as typed BED fields (thickStart, thickEnd, etc.)
        alt_depth   = df["t_alt_count"].fillna("") if "t_alt_count" in df.columns else ""
        total_depth = df["t_depth"].fillna("")     if "t_depth"     in df.columns else ""
        bed = pd.DataFrame({
            "chrom":  "chr" + df["Chromosome"],
            "start0": pos - 1,
            "end":    pos,
            "name":   df["Reference_Allele"] + "|" + df["Tumor_Seq_Allele2"] + "|"
                      + df["Tumor_Sample_Barcode"] + "|" + alt_depth + "|" + total_depth,
        })
        bed.to_csv(output.bed, sep="\t", index=False, header=False)


rule genie_liftover_mutations:
    """Lift mutation positions from hg19 to hg38."""
    group: "genie"
    input:
        bed=f"{OUT}/AACR_genie/mutations_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=temp(f"{OUT}/AACR_genie/mutations_hg38.bed"),
        unmapped=f"{OUT}/AACR_genie/mutations_unmapped.bed",
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


rule genie_mutations_tsv:
    """Convert lifted BED to CMA mutations.tsv (1-based, hg38)."""
    group: "genie"
    input:
        bed=f"{OUT}/AACR_genie/mutations_hg38.bed",
    output:
        temp(f"{OUT}/AACR_genie/mutations_unvalidated.tsv"),
    run:
        df = pd.read_csv(
            input.bed, sep="\t", header=None,
            names=["contig", "start0", "end", "name"],
        )
        df[["ref", "alt", "sample", "alt_depth", "total_depth"]] = df["name"].str.split("|", expand=True)
        df["start"] = df["start0"] + 1  # back to 1-based
        df[["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]].to_csv(
            output[0], sep="\t", index=False,
        )


rule genie_validate_refs:
    """Validate ref alleles against hg38 FASTA after liftover; RC-fix or drop mismatches."""
    group: "genie"
    input:
        tsv=f"{OUT}/AACR_genie/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/AACR_genie/mutations.tsv",
        stats=f"{OUT}/AACR_genie/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study AACR_genie"


# --- Coverage: filter includeInPanel, chr-prefix, liftover -----------------

rule genie_coverage_hg19:
    """Convert GENIE genomic_information.txt to BED4 (chrom, start0, end,
    panel) filtered to includeInPanel == True, then pad each panel's
    intervals by COVERAGE_PAD_BP (config coverage_pad_bp, default 15bp) per
    side and re-merge -- exon-targeted panel designs under-cover the flanking
    intron a hybrid-capture assay still calls accurately; padding is per-panel
    (via pad_intervals_grouped) so two different panels' regions are never
    merged together even if padding makes them overlap."""
    group: "genie"
    input:
        f"{GENIE_DIR}/genomic_information.txt",
    output:
        temp(f"{OUT}/AACR_genie/coverage_hg19.bed"),
    run:
        from cancer_mutation_atlas.intervals import pad_intervals_grouped

        df = pd.read_csv(input[0], sep="\t", dtype=str)
        df = df[df["includeInPanel"].str.strip().str.lower() == "true"]
        # Convert to BED 0-based coordinates
        df["start0"] = df["Start_Position"].astype(int) - 1
        df["chrom"] = "chr" + df["Chromosome"].astype(str)

        intervals = list(
            df[["chrom", "start0", "End_Position", "SEQ_ASSAY_ID"]]
            .astype({"End_Position": int})
            .itertuples(index=False, name=None)
        )
        if COVERAGE_PAD_BP:
            intervals = pad_intervals_grouped(intervals, COVERAGE_PAD_BP)

        pd.DataFrame(intervals).to_csv(output[0], sep="\t", index=False, header=False)


rule genie_liftover_coverage:
    """Lift coverage intervals from hg19 to hg38.
    liftOver preserves the 4th column (panel name) in BED4."""
    group: "genie"
    input:
        bed=f"{OUT}/AACR_genie/coverage_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=f"{OUT}/AACR_genie/coverage.bed",
        unmapped=temp(f"{OUT}/AACR_genie/coverage_unmapped.bed"),
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


rule genie_liftover_stats:
    """Compute per-panel bp before/after liftover from hg19 BED and unmapped BED."""
    group: "genie"
    input:
        before=f"{OUT}/AACR_genie/coverage_hg19.bed",
        unmapped=f"{OUT}/AACR_genie/coverage_unmapped.bed",
    output:
        f"{OUT}/AACR_genie/liftover_stats.json",
    shell:
        "cma compute-liftover-stats"
        " --study AACR_genie"
        " --before {input.before}"
        " --unmapped {input.unmapped}"
        " --output {output}"


# --- Samples: skip comment lines, extract columns -------------------------

rule genie_samples:
    """Convert GENIE clinical sample file to CMA samples.tsv with panel.

    Samples on panels selected by genie_panel_dropout_list are dropped from
    the cohort entirely (so they affect neither numerator nor denominator of
    prevalence calculations).  The drop count is recorded in
    samples_dropout_stats.json for the prep-stats report."""
    group: "genie"
    input:
        clinical=f"{GENIE_DIR}/data_clinical_sample.txt",
        dropout_list=f"{OUT}/AACR_genie/panel_dropout_list.tsv",
    output:
        samples=f"{OUT}/AACR_genie/samples.tsv",
        stats=f"{OUT}/AACR_genie/samples_dropout_stats.json",
    run:
        import json
        from cancer_mutation_atlas.artifact_filter import panel_dropout_mask

        df = pd.read_csv(input.clinical, sep="\t", comment="#")
        n_in = len(df)

        dropout_list = pd.read_csv(input.dropout_list, sep="\t")
        blacklist_panels = dropout_list["panel"].tolist()

        keep = panel_dropout_mask(df["SEQ_ASSAY_ID"], blacklist_panels)
        df_kept = df.loc[keep]

        pd.DataFrame({
            "sample": df_kept["SAMPLE_ID"],
            "patient": df_kept["PATIENT_ID"],
            "oncotree": df_kept["ONCOTREE_CODE"],
            "study": "AACR_genie",
            "panel": df_kept["SEQ_ASSAY_ID"],
        }).to_csv(output.samples, sep="\t", index=False)

        stats = {
            "input_samples": int(n_in),
            "output_samples": int(len(df_kept)),
            "dropped_blacklisted_panel": int((~keep).sum()),
            "n_blacklisted_panels": len(blacklist_panels),
        }
        Path(output.stats).write_text(json.dumps(stats, indent=2))


rule genie_prep_stats:
    """Compute GENIE prep-stage attrition: mutation records and samples in vs. out."""
    input:
        raw_maf=f"{GENIE_DIR}/data_mutations_extended.txt",
        artifact_stats=f"{OUT}/AACR_genie/artifact_filter_stats.json",
        samples_dropout=f"{OUT}/AACR_genie/samples_dropout_stats.json",
        unmapped=f"{OUT}/AACR_genie/mutations_unmapped.bed",
        ref_validation=f"{OUT}/AACR_genie/ref_validation_stats.json",
        mutations_out=f"{OUT}/AACR_genie/mutations.tsv",
        samples_in=f"{GENIE_DIR}/data_clinical_sample.txt",
        samples_out=f"{OUT}/AACR_genie/samples.tsv",
    output:
        f"{OUT}/AACR_genie/prep_stats.json",
    run:
        import json as _json
        from cancer_mutation_atlas.io import write_prep_stats
        from cancer_mutation_atlas.model import StudyPrepStats

        raw_df = pd.read_csv(input.raw_maf, sep="\t", dtype=str, usecols=["Tumor_Sample_Barcode"])
        input_records = len(raw_df)

        artifact_stats = _json.loads(Path(input.artifact_stats).read_text())
        samples_dropout = _json.loads(Path(input.samples_dropout).read_text())

        dropped_blacklisted_panel = artifact_stats.get("rows_removed_blacklisted_panel", 0)
        dropped_site_blacklist = artifact_stats.get("rows_removed_site_blacklist", 0)

        unmapped_count = sum(
            1 for line in open(input.unmapped)
            if line.strip() and not line.startswith("#")
        )

        out_df = pd.read_csv(input.mutations_out, sep="\t")
        output_records = len(out_df)

        # data_clinical_sample.txt has comment lines starting with '#'
        samples_in_df = pd.read_csv(input.samples_in, sep="\t", comment="#")
        samples_out_df = pd.read_csv(input.samples_out, sep="\t")

        ref_dropped = _json.loads(Path(input.ref_validation).read_text()).get("dropped", 0)

        dropped_mutations = {
            "blacklisted_panel": dropped_blacklisted_panel,
            "site_blacklist": dropped_site_blacklist,
            "liftover_unmapped": unmapped_count,
            "ref_allele_mismatch": ref_dropped,
        }
        dropped_samples = {
            "blacklisted_panel": samples_dropout.get("dropped_blacklisted_panel", 0),
        }

        write_prep_stats(output[0], StudyPrepStats(
            study="AACR_genie",
            input_mutation_records=input_records,
            output_mutation_records=output_records,
            dropped_mutation_records={k: v for k, v in dropped_mutations.items() if v > 0},
            input_samples=len(samples_in_df),
            output_samples=len(samples_out_df),
            dropped_samples={k: v for k, v in dropped_samples.items() if v > 0},
        ))
