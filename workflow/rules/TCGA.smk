# ===========================================================================
# Study 3: TCGA (hg38 native, WXS ensemble masked MAFs)
# ===========================================================================

# --- Study-owned config -----------------------------------------------------
# Read from the Snakefile's namespace (config, BASE, OUT are already set by the
# time this include runs).  Lives here rather than in the shared preamble so
# that onboarding a study touches no file another study branch also edits.
# TCGA capture-kit BEDs are built by the tcga_capture_kit_beds rule into the
# prepared/ output tree (one <design>.bed per kit design, plus intersection.bed).
TCGA_KIT_DIR   = f"{OUT}/TCGA/capture_kits"
# hg38-lifted SeqCap EZ Exome V3+UTR BED (Synapse syn63181687, manual download).
_TCGA_SEQCAP = config.get("tcga_seqcap_bed")
TCGA_SEQCAP_BED = f"{BASE}/{_TCGA_SEQCAP}" if _TCGA_SEQCAP else None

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

    Only MAFs for samples kept by tcga_samples are considered -- samples whose
    capture design has no BED are dropped upstream, so their files aren't opened."""
    group: "tcga"
    input:
        metadata=f"{METADATA_DIR}/metadata.TCGA.txt",
        samples=f"{OUT}/TCGA/samples.tsv",
    output:
        tsv=temp(f"{OUT}/TCGA/mutations_unvalidated.tsv"),
        drop_counts=f"{OUT}/TCGA/mutations_drop_counts.json",
    params:
        min_tumor_ad=_MIN_TUMOR_AD,
    run:
        import json
        import sys

        from cancer_mutation_atlas.artifact_filter import (
            dedupe_case_variants,
            gdc_sample_ids,
            min_alt_depth_mask,
        )

        df_meta = pd.read_csv(input.metadata)
        # The tumour sample the file came from, not the case -- see tcga_samples.
        df_meta["cma_sample"], _n_fallback = gdc_sample_ids(df_meta)

        # Keep only files for samples that survived the capture-kit filter.
        kept_samples = set(pd.read_csv(input.samples, sep="\t")["sample"])
        df_meta = df_meta[df_meta["cma_sample"].isin(kept_samples)]

        # Read every aliquot MAF a case has; the sample-level merge happens below.
        df_meta = df_meta.drop_duplicates(subset="file_id")
        n_files = len(df_meta)
        n_samples = df_meta["cma_sample"].nunique()
        n_extra_alia = n_files - n_samples
        if n_extra_alia:
            print(f"INFO [tcga_mutations]: {n_files} MAF(s) for {n_samples} tumour "
                  f"sample(s) in {df_meta['submitter_id'].nunique()} case(s) -- merging "
                  f"{n_extra_alia} replicate aliquot MAF(s)", file=sys.stderr)

        MAF_COLS = [
            "Chromosome", "Start_Position", "Reference_Allele",
            "Tumor_Seq_Allele2", "t_alt_count", "t_depth",
        ]

        chunks = []
        n_missing = 0
        n_error = 0
        n_no_variant_rows = 0
        n_total_raw = 0
        n_low_depth = 0

        for row in df_meta.itertuples():
            path = Path(f"{TCGA_DATA_DIR}/{row.file_id}/{row.file_name}")
            if not path.exists():
                print(f"WARNING [tcga_mutations]: missing {path}", file=sys.stderr)
                n_missing += 1
                continue
            try:
                chunk = pd.read_csv(
                    path, sep="\t", comment="#", compression="gzip",
                    usecols=MAF_COLS, dtype=str, low_memory=False,
                )
            except Exception as e:
                print(f"WARNING [tcga_mutations]: error reading {path}: {e}", file=sys.stderr)
                n_error += 1
                continue
            # Header present, zero variant rows -- a real no-calls result.  A
            # file that is empty or headerless raises EmptyDataError and is
            # counted as files_error instead; see alchemist_mutations.
            if chunk.empty:
                n_no_variant_rows += 1
                continue

            chunk = chunk.rename(columns={
                "Chromosome": "contig",
                "Start_Position": "start",
                "Reference_Allele": "ref",
                "Tumor_Seq_Allele2": "alt",
                "t_alt_count": "alt_depth",
                "t_depth": "total_depth",
            })
            chunk["alt_depth"] = pd.to_numeric(chunk["alt_depth"], errors="coerce")
            chunk["total_depth"] = pd.to_numeric(chunk["total_depth"], errors="coerce")
            chunk["sample"] = row.cma_sample

            n_total_raw += len(chunk)
            # Pass 1: per-aliquot depth filter (germline_filter.min_tumor_ad, the
            # same threshold REBC applies at VCF parsing), applied before the
            # case's aliquots are merged below.
            keep = min_alt_depth_mask(chunk["alt_depth"], params.min_tumor_ad)
            n_low_depth += int((~keep).sum())
            chunk = chunk[keep]

            chunks.append(chunk)

        if not chunks:
            raise ValueError(
                "No TCGA MAF files could be read — check that files are downloaded"
                f" into {TCGA_DATA_DIR}/<file_id>/<file_name>"
            )

        df = pd.concat(chunks, ignore_index=True)

        # GDC MAF chromosomes lack the chr prefix; add it for CMA consistency.
        df["contig"] = df["contig"].apply(
            lambda c: c if str(c).startswith("chr") else f"chr{c}"
        )

        # Pass 2: union a case's (now depth-filtered) aliquots and dedupe.  The
        # tie-break lives in artifact_filter so TCGA, ALCHEMIST and CPTAC_open
        # resolve a repeated variant identically, and the same way collation
        # later resolves one repeated across a patient's samples.
        n_before_dedup = len(df)
        df, n_dedup = dedupe_case_variants(df)

        # Nullable ints, so a column carrying any missing depth still writes
        # "10" rather than float-formatted "10.0" (which read_mutations rejects).
        df["alt_depth"] = df["alt_depth"].astype("Int64")
        df["total_depth"] = df["total_depth"].astype("Int64")
        df = df[["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]]
        df.to_csv(output.tsv, sep="\t", index=False)

        drop_counts = {
            "files_read": n_files,
            "extra_aliquot_mafs_merged": n_extra_alia,
            "files_missing": n_missing,
            "files_error": n_error,
            "files_no_variant_rows": n_no_variant_rows,
            "variants_total_raw": n_total_raw,
            "dropped_low_depth": n_low_depth,
            "variants_before_dedup": n_before_dedup,
            "variants_deduped": n_dedup,
            "variants_output": len(df),
        }
        Path(output.drop_counts).write_text(json.dumps(drop_counts, indent=2) + "\n")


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

    Capture kit metadata lives on the source BAM files, not the derived MAFs.
    Output CSV (submitter_id, kit_name, kit_safe_name) maps every case to a
    coverage *design* (kit_safe_name): agilent_v2, vcrome, seqcap_ez_v3, or the
    'intersection' fallback for cases with no resolvable single design.  Used by
    tcga_samples (panel column) and tcga_coverage (BED assembly).

    The tcga_capture_kit_beds rule then builds one hg38 BED per design at
    prepared/TCGA/capture_kits/<design>.bed (including intersection.bed)."""
    group: "tcga"
    input:
        metadata=f"{METADATA_DIR}/metadata.TCGA.txt",
    output:
        f"{METADATA_DIR}/capture_kits.TCGA.csv",
    shell:
        "python {SCRIPTS}/gdc_tcga_capture_kits.py {input.metadata} {output}"


# --- Samples: one row per unique case, with kit as panel ------------------

rule tcga_samples:
    """Build CMA samples.tsv: one row per case, panel = capture design.

    A sample is kept iff its design (kit_safe_name) appears as a panel (col 4)
    in coverage.bed — i.e. that design has a BED.  Cases with no resolvable kit,
    and any sample missing from capture_kits.TCGA.csv, use the 'intersection'
    fallback design, so in practice nothing is dropped.  A sample is dropped only
    if its design's BED is genuinely absent (e.g. seqcap_ez_v3 when --seqcap-bed
    was skipped); those counts go to samples_dropout_stats.json."""
    group: "tcga"
    input:
        metadata=f"{METADATA_DIR}/metadata.TCGA.txt",
        kits=f"{METADATA_DIR}/capture_kits.TCGA.csv",
        coverage=f"{OUT}/TCGA/coverage.bed",
    output:
        samples=f"{OUT}/TCGA/samples.tsv",
        stats=f"{OUT}/TCGA/samples_dropout_stats.json",
    run:
        import json

        from cancer_mutation_atlas.artifact_filter import gdc_sample_ids

        meta = pd.read_csv(input.metadata)
        # One row per tumour SAMPLE, keyed by its barcode; the case is the patient.
        meta["cma_sample"], n_no_barcode = gdc_sample_ids(meta)
        meta = meta.drop_duplicates(subset="cma_sample")
        # Kits are resolved per case (gdc_tcga_capture_kits.py), so every sample
        # of a case inherits its case's design.
        kits = pd.read_csv(input.kits)[["submitter_id", "kit_safe_name"]].drop_duplicates()
        df = meta.merge(kits, on="submitter_id", how="left")
        # A sample with no row in capture_kits.TCGA.csv (CSV stale vs. metadata)
        # gets the same conservative fallback as a case with no resolvable kit:
        # the 'intersection' design (must match FALLBACK_DESIGN in
        # gdc_tcga_capture_kits.py), kept iff that panel has a BED in coverage.bed.
        df["kit_safe_name"] = df["kit_safe_name"].fillna("intersection")

        # Panels we actually have a BED for = 4th column of coverage.bed.
        cov = pd.read_csv(input.coverage, sep="\t", header=None, dtype=str)
        covered_panels = set(cov[3].unique())

        keep = df["kit_safe_name"].isin(covered_panels)
        kept = df[keep]
        dropped = df[~keep]

        pd.DataFrame({
            # The tumour sample barcode; the GDC case is the patient it belongs to.
            "sample":  kept["cma_sample"],
            "patient": kept["submitter_id"],
            "oncotree": kept["oncotree_code"],
            "study":   "TCGA",
            "panel":   kept["kit_safe_name"],
        }).to_csv(output.samples, sep="\t", index=False)

        dropped_by_kit = {
            str(k): int(v) for k, v in dropped["kit_safe_name"].value_counts().items()
        }
        stats = {
            "input_samples": int(len(df)),
            "input_patients": int(df["submitter_id"].nunique()),
            "samples_without_barcode": int(n_no_barcode),
            "output_samples": int(len(kept)),
            "dropped_uncovered_kit": int(len(dropped)),
            "dropped_by_kit": dropped_by_kit,
        }
        Path(output.stats).write_text(json.dumps(stats, indent=2) + "\n")


# --- Coverage: per-kit BED4 assembled from user-supplied hg38 BED files ---

def _tcga_seqcap_bed_input(wildcards):
    """The Synapse SeqCap BED is an input only when configured (tcga_seqcap_bed).
    Manual download (auth-gated); see workflow/README.md."""
    return [ancient(TCGA_SEQCAP_BED)] if TCGA_SEQCAP_BED else []


rule tcga_capture_kit_beds:
    """Build one hg38 BED per capture design into prepared/TCGA/capture_kits/.

    Downloads the public designs (Agilent V2, VCRome from GitHub), lifts the
    hg19 ones to hg38, takes the Synapse SeqCap EZ V3 file (hg19 baits, configured
    via tcga_seqcap_bed; manual download — see README) and lifts + pads/merges its
    baits to target-like regions (tcga_seqcap_bait_pad), and computes
    intersection.bed for the fallback design.  Replaces the manual prepare step.

    Needs outbound HTTPS to GitHub at run time (same as rebc_coverage → UCSC).
    The Synapse file is auth-gated and cannot be auto-downloaded; set
    tcga_seqcap_bed in config.yaml to its local path under tools/."""
    group: "tcga"
    input:
        kits=f"{METADATA_DIR}/capture_kits.TCGA.csv",
        liftover=ancient(LIFTOVER_BIN),
        chain=ancient(LIFTOVER_CHAIN),
        seqcap=_tcga_seqcap_bed_input,
    output:
        directory(TCGA_KIT_DIR),
    params:
        seqcap_arg=lambda wildcards, input: (
            f"--seqcap-bed {input.seqcap}" if TCGA_SEQCAP_BED else ""
        ),
        bait_pad=config.get("tcga_seqcap_bait_pad", 50),
    shell:
        "python {SCRIPTS}/prepare_tcga_capture_kits.py {input.kits} {output}"
        " --liftover {input.liftover} --chain {input.chain} {params.seqcap_arg}"
        " --seqcap-bait-pad {params.bait_pad}"


rule tcga_coverage:
    """Assemble per-design WXS coverage BED4 from the design BEDs in TCGA_KIT_DIR.

    Reads capture_kits.TCGA.csv to discover which designs are present, then reads
    prepared/TCGA/capture_kits/<design>.bed (built by tcga_capture_kit_beds) for
    each.  Each interval gets a 4th column (the design = panel id) so collation
    can match each sample to its design's intervals (coverage_panel_col /
    sample_panel_col in the manifest).

    A design with no BED is omitted from coverage; tcga_samples then drops the
    samples on it (see its docstring).  A warning is printed for each omitted
    design.

    Each design's intervals are padded by COVERAGE_PAD_BP (config
    coverage_pad_bp, default 15bp) per side and re-merged, per-design (via
    pad_intervals_grouped, never merging two designs together) -- the same
    atlas-wide padding genie_coverage_hg19/fm_coverage_hg19 apply.  This is on
    top of, not instead of, seqcap_ez_v3's own tcga_seqcap_bait_pad (a
    separate, narrower bait -> target correction applied upstream in
    tcga_capture_kit_beds)."""
    group: "tcga"
    input:
        kits=f"{METADATA_DIR}/capture_kits.TCGA.csv",
        kit_beds=TCGA_KIT_DIR,
    output:
        f"{OUT}/TCGA/coverage.bed",
    run:
        import sys

        from cancer_mutation_atlas.intervals import pad_intervals_grouped

        kit_df = pd.read_csv(input.kits)
        unique_kits = kit_df["kit_safe_name"].dropna().unique().tolist()
        if kit_df["kit_safe_name"].isna().any():
            unique_kits.append("unknown")

        chunks = []
        missing = []
        for kit in unique_kits:
            bed_path = Path(f"{TCGA_KIT_DIR}/{kit}.bed")
            if not bed_path.exists():
                missing.append(kit)
                continue
            bed = pd.read_csv(
                bed_path, sep="\t", header=None, comment="#",
                usecols=[0, 1, 2], names=["chrom", "start", "end"], dtype=str,
            )
            bed["panel"] = kit
            chunks.append(bed)

        if missing:
            print(
                f"WARNING [tcga_coverage]: no BED for design(s): {missing}\n"
                f"  Samples on these will be DROPPED by tcga_samples.  A design is\n"
                f"  missing if its source wasn't available to tcga_capture_kit_beds\n"
                f"  (e.g. seqcap_ez_v3 when tcga_seqcap_bed is unset).",
                file=sys.stderr,
            )
        if not chunks:
            raise FileNotFoundError(
                f"No capture design BED files in {TCGA_KIT_DIR}. "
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

        # Samples dropped because their capture kit has no hg38 BED.  This is
        # the only real sample-level attrition for TCGA: tcga_samples runs
        # BEFORE tcga_mutations (it gates which MAFs are opened), so it cannot
        # know which of those files later turned out to be unreadable.
        dropped_samples = {
            f"no_bed_for_kit:{kit}": count
            for kit, count in samples_dropout.get("dropped_by_kit", {}).items()
        }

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
