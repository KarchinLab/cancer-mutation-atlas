# ===========================================================================
# Study 3: TCGA (hg38 native, WXS ensemble masked MAFs)
# ===========================================================================

# --- Study-owned config -----------------------------------------------------
# Read from the Snakefile's namespace (config, BASE, OUT are already set by the
# time this include runs).  Lives here rather than in the shared preamble so
# that onboarding a study touches no file another study branch also edits.
# TCGA coverage BEDs are built by the tcga_capture_kit_beds rule into the
# prepared/ output tree (one <panel>.bed per coverage panel).
TCGA_KIT_DIR   = f"{OUT}/TCGA/capture_kits"
TCGA_PANELS = f"{METADATA_DIR}/capture_panels_by_maf.TCGA.csv"
# Capture-design source files for tcga_capture_kit_beds: the downloadable ones,
# pre-fetched (scripts/fetch_tcga_capture_sources.py), and the manual Roche SeqCap
# EZ files.  hg18ToHg38 chain for NimbleGen 2.1M (tools/, like the hg19 chain).
TCGA_CAPTURE_SOURCE_DIR = f"{BASE}/{config.get('tcga_capture_source_dir', 'data/TCGA_capture_kits')}"
LIFTOVER_CHAIN_HG18 = f"{BASE}/{config.get('liftover_chain_hg18', 'tools/hg18ToHg38.over.chain.gz')}"

# --- Metadata: query GDC API, annotate oncotree codes ---------------------

rule tcga_metadata:
    """Query GDC API for TCGA MAF file metadata and assign OncoTree codes.

    GDC does not populate diagnoses.oncotree_id for TCGA, so codes come from two
    vendored mappings, applied in priority order:
      1. resources/tcga_oncotree_cbioportal.csv — authoritative MSK-curated
         per-case codes (submitter_id -> oncotree_code), from cBioPortal's TCGA
         PanCancer Atlas (refresh with scripts/fetch_tcga_oncotree_cbioportal.py).
      2. oncotree_mapping.TCGA.csv — project-level fallback for any case not in
         cBioPortal (project_id[, primary_diagnosis] -> oncotree_code).
    If a case is still unresolved the script errors and lists it."""
    group: "tcga"
    input:
        manifest=f"{MANIFEST_DIR}/gdc_manifest.TCGA.txt",
        cbioportal=ancient(f"{workflow.basedir}/resources/tcga_oncotree_cbioportal.csv"),
        mapping=ancient(f"{workflow.basedir}/oncotree_mapping.TCGA.csv"),
    output:
        metadata=f"{METADATA_DIR}/metadata.TCGA.txt",
        dropped=f"{METADATA_DIR}/dropped.TCGA.csv",
    shell:
        "python {SCRIPTS}/gdc-uuid-oncotree.py {input.manifest} {output.metadata}"
        " --mapping {input.cbioportal} --mapping {input.mapping}"
        " --dropped {output.dropped}"


# --- Mutations: parse per-aliquot ensemble masked MAFs --------------------

rule tcga_mutations:
    """Parse TCGA ensemble masked MAFs into CMA mutations.tsv, reading every
    aliquot MAF a case has.

    The patient is the case (submitter_id); the sample is the tumour sample the
    file came from (tumor_sample_barcode).  GDC may hold several aliquot MAFs per
    case -- replicate aliquots of one sample, or genuinely distinct tumour samples
    (primary vs metastatic/recurrent) -- so rows are stamped with the sample
    barcode and it is collation that unions a patient's samples.

    This rule used to select one MAF per case by tumour-sample priority, because
    unioning disparate tumours' calls inflated that sample's apparent mutation
    count.  Counting patients (collate.collapse_to_patients) removes the reason:
    a variant counts once per patient however many of their samples report it, so
    selecting one file only discarded real variants.  Two passes, as ALCHEMIST and
    CPTAC_open use:

      1. Depth filter -- each aliquot's rows are filtered on minimum tumor
         alt-depth (germline_filter.min_tumor_ad) BEFORE anything is merged, so a
         low-confidence call in one aliquot can't be rescued by deduplicating
         against a passing call in another.
      2. Union + dedupe -- surviving rows are concatenated and deduplicated on
         (contig, start, ref, alt, sample) via artifact_filter.dedupe_case_variants.
         Replicate aliquots of ONE sample collapse here; two different samples of
         one patient stay separate rows and collapse later, at collation.

    Only MAFs for samples kept by tcga_samples are considered, and only the MAFs
    it selected (maf_selection.tsv): a MAF called from a BAM on an excluded
    capture design, or not on its case's largest coverage panel, is never opened,
    even when another MAF keeps its sample."""
    group: "tcga"
    input:
        metadata=f"{METADATA_DIR}/metadata.TCGA.txt",
        samples=f"{OUT}/TCGA/samples.tsv",
        maf_selection=f"{OUT}/TCGA/maf_selection.tsv",
    output:
        tsv=temp(f"{OUT}/TCGA/mutations_unvalidated.tsv"),
        drop_counts=f"{OUT}/TCGA/mutations_drop_counts.json",
    params:
        min_tumor_ad=_MIN_TUMOR_AD,
    run:
        from cancer_mutation_atlas.study_prep import MafPrepSpec, prepare_maf

        selection = pd.read_csv(input.maf_selection, sep="\t")
        prepare_maf(
            MafPrepSpec(STUDY_REGISTRY["TCGA"], unique_files=True, nullable_depths=True, file_counts="replicates"),
            metadata=input.metadata,
            data_dir=TCGA_DATA_DIR,
            mutations=output.tsv,
            drop_counts=output.drop_counts,
            min_tumor_ad=params.min_tumor_ad,
            samples=input.samples,
            exclude_files=set(selection.loc[~selection["selected"].astype(bool), "file_id"]),
        )


rule tcga_validate_refs:
    """Validate ref alleles for TCGA ensemble MAF calls against hg38 FASTA."""
    group: "tcga"
    input:
        tsv=f"{OUT}/TCGA/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/TCGA/mutations.tsv",
        stats=f"{OUT}/TCGA/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study TCGA"


# --- Capture kits: query GDC BAM metadata for kit-per-case assignment -----

rule tcga_capture_kits:
    """Query GDC WXS Aligned Reads to get capture kit name per TCGA case.

    Capture kit metadata lives on the source BAM files, not the derived MAFs;
    each MAF is linked to its tumour and normal BAMs by aliquot id, and each BAM's
    design is read from its target-BED URL, falling back to its kit name.
    capture_kits.TCGA.csv maps every case to a coverage *design*
    (kit_safe_name): one of the designs prepare_tcga_capture_kits.py knows, the
    'intersection' fallback for cases with no resolvable single design, or
    'excluded' when all its MAFs are excluded.  capture_kits_by_maf.TCGA.csv
    gives each MAF's BAM designs and flags the MAFs called from a BAM on a
    design with no BED (excluded=True), which are never opened.  capture_kits_table.TCGA.tsv is
    the audit view: cases per (design, how it was decided, target BED, kit
    name).

    tcga_capture_panels then gives each MAF a coverage panel, and
    tcga_capture_kit_beds builds one hg38 BED per panel at
    prepared/TCGA/capture_kits/<panel>.bed."""
    group: "tcga"
    input:
        metadata=f"{METADATA_DIR}/metadata.TCGA.txt",
    output:
        kits=f"{METADATA_DIR}/capture_kits.TCGA.csv",
        by_maf=f"{METADATA_DIR}/capture_kits_by_maf.TCGA.csv",
        table=f"{METADATA_DIR}/capture_kits_table.TCGA.tsv",
    shell:
        "python {SCRIPTS}/gdc_tcga_capture_kits.py {input.metadata} {output.kits}"
        " --by-maf {output.by_maf} --table {output.table}"


# --- Panels: the region each MAF's calls can lie in -------------------------

rule tcga_capture_panels:
    """Give every TCGA MAF a coverage panel (cancer_mutation_atlas.tcga_panels).

    GDC's open masked MAFs went through MC3's masking: for a MAF whose tumour
    sample is in MC3 (resources/mc3_tumor_samples.txt), calls outside Broad's
    agilent_1.1 target region are almost all removed, so its panel is
    agilent_1.1, or '<design>_x_agilent_1.1' for a design smaller than
    agilent_1.1.  A MAF not in MC3 keeps its own capture design as its panel.
    A MAF's design is that of its tumour and normal BAMs when they name one,
    else its case's design.  See notes/2026-10-17-tcga-capture-beds.md."""
    group: "tcga"
    input:
        metadata=f"{METADATA_DIR}/metadata.TCGA.txt",
        kits=f"{METADATA_DIR}/capture_kits.TCGA.csv",
        by_maf=f"{METADATA_DIR}/capture_kits_by_maf.TCGA.csv",
        mc3=ancient(f"{workflow.basedir}/resources/mc3_tumor_samples.txt"),
    output:
        TCGA_PANELS,
    run:
        from cancer_mutation_atlas.tcga_panels import assign_panels

        panels = assign_panels(
            pd.read_csv(input.by_maf, dtype={"excluded_target": str}),
            pd.read_csv(input.kits),
            pd.read_csv(input.metadata),
            pd.read_csv(input.mc3)["tumor_sample"],
        )
        panels.to_csv(output[0], index=False)


# --- Samples: one row per tumour sample, with its coverage panel ------------

rule tcga_samples:
    """Build CMA samples.tsv: one row per tumour sample, panel = coverage panel.

    MAFs flagged excluded (called from a BAM on a capture design with no BED)
    are removed first.  Then, per case, only the MAFs on the case's largest
    panel (by bp in coverage.bed) are kept, so every sample of a case shares
    one panel; maf_selection.tsv records which MAFs tcga_mutations may open.  A
    sample with no MAF left is dropped and counted: dropped_excluded_design
    (all its MAFs excluded), dropped_smaller_panel (its MAFs were on a smaller
    panel than another sample of its case), or dropped_by_kit (its panel has
    no BED)."""
    group: "tcga"
    input:
        metadata=f"{METADATA_DIR}/metadata.TCGA.txt",
        panels=TCGA_PANELS,
        coverage=f"{OUT}/TCGA/coverage.bed",
    output:
        samples=f"{OUT}/TCGA/samples.tsv",
        stats=f"{OUT}/TCGA/samples_dropout_stats.json",
        maf_selection=f"{OUT}/TCGA/maf_selection.tsv",
    run:
        import json

        from cancer_mutation_atlas.artifact_filter import gdc_sample_ids
        from cancer_mutation_atlas.tcga_panels import FALLBACK_DESIGN, select_largest_panel

        meta = pd.read_csv(input.metadata)
        # One row per tumour SAMPLE, keyed by its barcode; the case is the patient.
        meta["cma_sample"], n_no_barcode = gdc_sample_ids(meta)
        n_input_samples = int(meta["cma_sample"].nunique())
        n_input_patients = int(meta["submitter_id"].nunique())

        panels = pd.read_csv(input.panels, dtype={"panel": str, "excluded_target": str},
                             keep_default_na=False)
        df = meta.merge(panels[["file_id", "panel", "excluded", "excluded_target"]],
                        on="file_id", how="left")
        # A MAF missing from the panel table (stale vs. metadata) gets the
        # fallback design's panel.
        df["panel"] = df["panel"].fillna(FALLBACK_DESIGN)
        df["excluded"] = df["excluded"].astype(str).str.lower().isin({"true", "1"})

        # Panel sizes = bp of each panel in coverage.bed (padded, merged).
        cov = pd.read_csv(input.coverage, sep="\t", header=None, dtype={0: str},
                          names=["chrom", "start", "end", "panel"])
        panel_bp = (cov["end"] - cov["start"]).groupby(cov["panel"]).sum().to_dict()

        live = df[~df["excluded"]]
        df["selected"] = False
        df.loc[live.index, "selected"] = select_largest_panel(live, panel_bp)

        kept = df[df["selected"]].drop_duplicates(subset="cma_sample")
        gone = df[~df["cma_sample"].isin(kept["cma_sample"])].drop_duplicates(subset="cma_sample")
        all_excluded = gone["cma_sample"].isin(
            df.groupby("cma_sample")["excluded"].all().loc[lambda x: x].index)
        no_bed = ~all_excluded & ~gone["panel"].isin(panel_bp)
        smaller = ~all_excluded & ~no_bed

        pd.DataFrame({
            # The tumour sample barcode; the GDC case is the patient it belongs to.
            "sample":  kept["cma_sample"],
            "patient": kept["submitter_id"],
            "oncotree": kept["oncotree_code"],
            "study":   "TCGA",
            "panel":   kept["panel"],
        }).to_csv(output.samples, sep="\t", index=False)
        df.drop_duplicates(subset="file_id")[["file_id", "panel", "selected"]].to_csv(
            output.maf_selection, sep="\t", index=False)

        def counts(series):
            return {str(k): int(v) for k, v in series.value_counts().items()}

        stats = {
            "input_samples": n_input_samples,
            "input_patients": n_input_patients,
            "samples_without_barcode": int(n_no_barcode),
            "output_samples": int(len(kept)),
            "excluded_design_mafs": int(df.drop_duplicates("file_id")["excluded"].sum()),
            "dropped_excluded_design": int(all_excluded.sum()),
            "dropped_excluded_design_by_target": counts(gone.loc[all_excluded, "excluded_target"]),
            "mafs_not_on_largest_panel": int((~df["excluded"] & ~df["selected"]).sum()),
            "dropped_smaller_panel": int(smaller.sum()),
            "dropped_uncovered_kit": int(no_bed.sum()),
            "dropped_by_kit": counts(gone.loc[no_bed, "panel"]),
            "output_samples_by_panel": counts(kept["panel"]),
        }
        Path(output.stats).write_text(json.dumps(stats, indent=2) + "\n")


# --- Coverage: per-panel BED4 (a design, or a design clipped to agilent_1.1)

rule tcga_capture_kit_beds:
    """Build one hg38 BED per coverage panel into prepared/TCGA/capture_kits/.

    For each panel in capture_panels_by_maf.TCGA.csv: a capture design's BED
    (Broad's from OpenPBTA, SureSelect V2 from figshare, VCRome from GitHub,
    NimbleGen 2.1M from the Internet Archive; SeqCap EZ v2/v3 from manual Roche
    files; all md5-checked), the
    'intersection' fallback (the overlap of every exome design), or a design
    intersected with agilent_1.1.  Lifted to hg38.  See
    prepare_tcga_capture_kits.py.

    Each source is read from TCGA_CAPTURE_SOURCE_DIR (config
    tcga_capture_source_dir) when present, else downloaded over HTTPS
    (s3.amazonaws.com, ndownloader.figshare.com, raw.githubusercontent.com,
    web.archive.org); the two SeqCap EZ files must be there.  The hg18 chain is
    LIFTOVER_CHAIN_HG18 (tools/), downloaded from UCSC if absent.  All
    md5-checked.  On a host without internet access, fill the source directory
    with scripts/fetch_tcga_capture_sources.py and run workflow/bootstrap_tools.sh."""
    group: "tcga"
    input:
        panels=TCGA_PANELS,
        liftover=ancient(LIFTOVER_BIN),
        chain=ancient(LIFTOVER_CHAIN),
    output:
        directory(TCGA_KIT_DIR),
    params:
        source_dir=TCGA_CAPTURE_SOURCE_DIR,
        chain_hg18=LIFTOVER_CHAIN_HG18,
    shell:
        "python {SCRIPTS}/prepare_tcga_capture_kits.py {input.panels} {output}"
        " --liftover {input.liftover} --chain {input.chain}"
        " --chain-hg18 {params.chain_hg18} --source-dir {params.source_dir}"


rule tcga_coverage:
    """Assemble per-panel WXS coverage BED4 from the panel BEDs in TCGA_KIT_DIR.

    Reads capture_panels_by_maf.TCGA.csv for the panels of non-excluded MAFs,
    then prepared/TCGA/capture_kits/<panel>.bed (built by tcga_capture_kit_beds)
    for each.  Each interval gets a 4th column (the panel id) so collation can
    match each sample to its panel's intervals (coverage_panel_col /
    sample_panel_col in the manifest).  A panel with no BED is omitted with a
    warning; tcga_samples then drops the samples on it.

    Each panel's intervals are padded by COVERAGE_PAD_BP (config
    coverage_pad_bp, default 15bp) per side and re-merged, per panel (via
    pad_intervals_grouped, never merging two panels together) -- the same
    atlas-wide padding genie_coverage_hg19/fm_coverage_hg19 apply."""
    group: "tcga"
    input:
        panels=TCGA_PANELS,
        kit_beds=TCGA_KIT_DIR,
    output:
        f"{OUT}/TCGA/coverage.bed",
    run:
        import sys

        from cancer_mutation_atlas.intervals import pad_intervals_grouped

        panels_df = pd.read_csv(input.panels, dtype={"panel": str}, keep_default_na=False)
        live = ~panels_df["excluded"].astype(str).str.lower().isin({"true", "1"})
        wanted = sorted(set(panels_df.loc[live, "panel"]) - {""})

        chunks = []
        missing = []
        for panel in wanted:
            bed_path = Path(f"{TCGA_KIT_DIR}/{panel}.bed")
            if not bed_path.exists():
                missing.append(panel)
                continue
            bed = pd.read_csv(
                bed_path, sep="\t", header=None, comment="#",
                usecols=[0, 1, 2], names=["chrom", "start", "end"], dtype=str,
            )
            bed["panel"] = panel
            chunks.append(bed)

        if missing:
            print(
                f"WARNING [tcga_coverage]: no BED for panel(s): {missing}\n"
                f"  Samples on these will be DROPPED by tcga_samples.",
                file=sys.stderr,
            )
        if not chunks:
            raise FileNotFoundError(
                f"No coverage panel BED files in {TCGA_KIT_DIR}. "
                "tcga_capture_kit_beds should have built them."
            )

        cov = pd.concat(chunks, ignore_index=True)
        intervals = list(
            cov.astype({"start": int, "end": int})[["chrom", "start", "end", "panel"]]
            .itertuples(index=False, name=None)
        )
        if COVERAGE_PAD_BP:
            intervals = pad_intervals_grouped(intervals, COVERAGE_PAD_BP)

        pd.DataFrame(intervals).to_csv(output[0], sep="\t", index=False, header=False)


# --- Prep stats -----------------------------------------------------------

rule tcga_prep_stats:
    """Compute TCGA prep-stage attrition: MAF-level drop counts and sample counts."""
    input:
        drop_counts=f"{OUT}/TCGA/mutations_drop_counts.json",
        samples_dropout=f"{OUT}/TCGA/samples_dropout_stats.json",
        ref_validation=f"{OUT}/TCGA/ref_validation_stats.json",
        mutations_out=f"{OUT}/TCGA/mutations.tsv",
        samples_out=f"{OUT}/TCGA/samples.tsv",
    output:
        f"{OUT}/TCGA/prep_stats.json",
    run:
        import json
        from cancer_mutation_atlas.io import write_prep_stats
        from cancer_mutation_atlas.model import StudyPrepStats

        mutations_df = pd.read_csv(input.mutations_out, sep="\t")
        samples_df = pd.read_csv(input.samples_out, sep="\t")

        with open(input.drop_counts) as f:
            drops = json.load(f)
        with open(input.samples_dropout) as f:
            samples_dropout = json.load(f)

        with open(input.ref_validation) as f:
            ref_dropped = json.load(f).get("dropped", 0)

        dropped_mutation_records = {}
        if drops.get("dropped_low_depth", 0):
            dropped_mutation_records["low_alt_depth"] = drops["dropped_low_depth"]
        if drops.get("variants_deduped", 0):
            # a variant called in more than one of a case's aliquot MAFs (or
            # listed twice within one) collapses to a single record.
            dropped_mutation_records["duplicate_variant_across_aliquots"] = drops["variants_deduped"]
        if ref_dropped:
            # variants whose ref allele didn't match hg38 (dropped by validate-refs).
            dropped_mutation_records["ref_allele_mismatch"] = ref_dropped

        # Samples dropped because their coverage panel has no hg38 BED.  These and
        # the excluded-design drops below are the only real sample-level
        # attrition for TCGA: tcga_samples runs
        # BEFORE tcga_mutations (it gates which MAFs are opened), so it cannot
        # know which of those files later turned out to be unreadable.
        dropped_samples = {
            f"no_bed_for_kit:{kit}": count
            for kit, count in samples_dropout.get("dropped_by_kit", {}).items()
        }
        # Samples whose MAFs were all on a smaller coverage panel than another
        # sample of the same case (tcga_samples keeps the case's largest panel).
        if samples_dropout.get("dropped_smaller_panel", 0):
            dropped_samples["smaller_coverage_panel_than_case"] = samples_dropout["dropped_smaller_panel"]
        # Samples whose every MAF came from a BAM on a capture design we have no
        # BED for (EXCLUDED_TARGETS in gdc_tcga_capture_kits.py).
        for target, count in samples_dropout.get("dropped_excluded_design_by_target", {}).items():
            dropped_samples[f"excluded_capture_design:{target}"] = count

        # Cases kept by tcga_samples whose MAF then failed to yield data -- still
        # in the denominator, contributing zero mutations (see
        # alchemist_prep_stats for why these are warnings rather than drops).
        # With every aliquot read, a case is only mutation-less if all of its
        # files failed, so these counts are files, an upper bound on cases.
        sample_warnings = {}
        if drops.get("files_missing", 0):
            sample_warnings["maf_missing_from_disk"] = drops["files_missing"]
        if drops.get("files_error", 0):
            sample_warnings["maf_read_error"] = drops["files_error"]

        write_prep_stats(output[0], StudyPrepStats(
            study="TCGA",
            input_mutation_records=drops["variants_total_raw"],
            output_mutation_records=len(mutations_df),
            dropped_mutation_records=dropped_mutation_records,
            input_samples=samples_dropout["input_samples"],
            output_samples=len(samples_df),
            dropped_samples=dropped_samples,
            sample_warnings=sample_warnings,
        ))
