# ===========================================================================
# Study 4: ALCHEMIST (hg38 native mutations, WXS ensemble masked MAFs)
# ===========================================================================
#
# Uses the open-access ensemble masked MAFs (GDC workflow "Aliquot Ensemble
# Somatic Variant Merging and Masking") -- the same pipeline TCGA's masked MAFs
# come from, so no GDC token is needed for this arm.  Differs from tcga_mutations
# in one deliberate way: instead of picking ONE MAF per case (TCGA's approach,
# to avoid conflating primary/metastatic tumors), alchemist_mutations merges ALL
# of a case's aliquot MAFs, since ALCHEMIST cases can have >1 tumor aliquot and
# we want every variant seen in that patient represented.  See that rule's
# docstring for the depth-filter-before-merge ordering and its tradeoffs.
#
# Unlike the mutation calls, the WXS capture-design BED (Nextera Rapid Capture
# Exome v1.2) is hg19 -- see alchemist_capture_bed_hg19 / alchemist_liftover_coverage.

# --- Study-owned config -----------------------------------------------------
# Read from the Snakefile's namespace (config, BASE, OUT are already set by the
# time this include runs).  Lives here rather than in the shared preamble so
# that onboarding a study touches no file another study branch also edits.
# ALCHEMIST WXS uses a single capture design (Nextera Rapid Capture Exome).
# No redistributable hg38 BED is auto-fetchable for this kit (unlike TCGA's
# Agilent V2 / VCRome), so it's a manual download like tcga_seqcap_bed -- see
# workflow/README.md.
ALCHEMIST_PANEL = "nextera_rapid_capture_exome"
_ALCHEMIST_CAPTURE_BED = config.get("alchemist_capture_bed")
ALCHEMIST_CAPTURE_BED = f"{BASE}/{_ALCHEMIST_CAPTURE_BED}" if _ALCHEMIST_CAPTURE_BED else None

# --- Metadata: query GDC API, annotate oncotree codes ---------------------

rule alchemist_metadata:
    """Query GDC API for ALCHEMIST masked-MAF file metadata and assign OncoTree codes.

    Like TCGA, GDC does not populate diagnoses.oncotree_id for ALCHEMIST.  Unlike
    TCGA there's no per-case curated mapping (cBioPortal doesn't carry ALCHEMIST),
    and both primary_site and disease_type are "not reported" for every case, so
    the fallback is keyed purely on primary_diagnosis:
    workflow/oncotree_mapping.ALCHEMIST.csv (project_id + primary_diagnosis ->
    oncotree_code, same two-tier schema as the TCGA fallback CSV). A case whose
    primary_diagnosis isn't in that CSV makes gdc-uuid-oncotree.py error and list
    it -- add a row rather than guessing."""
    group: "alchemist"
    input:
        # _open suffix: distinct from gdc_manifest.ALCHEMIST.txt, which names the
        # controlled raw-VCF arm this study does not use.
        manifest=f"{MANIFEST_DIR}/gdc_manifest.ALCHEMIST_open.txt",
        mapping=ancient(f"{workflow.basedir}/oncotree_mapping.ALCHEMIST.csv"),
    output:
        metadata=f"{METADATA_DIR}/metadata.ALCHEMIST.txt",
        dropped=f"{METADATA_DIR}/dropped.ALCHEMIST.csv",
    shell:
        "python {SCRIPTS}/gdc-uuid-oncotree.py {input.manifest} {output.metadata}"
        " --mapping {input.mapping} --dropped {output.dropped}"


# --- Mutations: parse per-aliquot ensemble masked MAFs, merged per case ---

rule alchemist_mutations:
    """Parse ALCHEMIST ensemble masked MAFs into CMA mutations.tsv, merging ALL
    of a case's aliquot MAFs (unlike tcga_mutations, which keeps only one).

    Two independent passes, in this order:
      1. Depth filter -- each aliquot's rows are filtered on minimum tumor
         alt-depth (germline_filter.min_tumor_ad) BEFORE cases are merged, so a
         low-confidence call from one aliquot can't be "rescued" by deduplicating
         against a higher-depth duplicate call from a different aliquot.
      2. Union + dedupe -- a case's surviving rows across all its aliquots are
         concatenated and deduplicated on (contig, start, ref, alt, sample); if a
         variant passed the filter in more than one aliquot, the highest
         total_depth observation is kept in the output.

    Tradeoff vs. tcga_mutations: pooling a case's tumor aliquots (e.g. primary +
    recurrent/metastatic) into one sample record maximizes per-patient sensitivity
    but can inflate that case's apparent mutation burden relative to a
    single-biopsy case, since variants from biologically distinct tumors are
    combined under one sample id -- see workflow/README.md."""
    group: "alchemist"
    input:
        metadata=f"{METADATA_DIR}/metadata.ALCHEMIST.txt",
    output:
        tsv=temp(f"{OUT}/ALCHEMIST/mutations_unvalidated.tsv"),
        drop_counts=f"{OUT}/ALCHEMIST/mutations_drop_counts.json",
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

        df_meta = pd.read_csv(input.metadata).drop_duplicates(subset="file_id")
        # The tumour sample the file came from, not the case -- see gdc_sample_ids.
        df_meta["cma_sample"], _n_fallback = gdc_sample_ids(df_meta)

        MAF_COLS = [
            "Chromosome", "Start_Position", "Reference_Allele",
            "Tumor_Seq_Allele2", "t_alt_count", "t_depth",
        ]

        n_missing = 0
        n_error = 0
        n_no_variant_rows = 0
        n_total_raw = 0
        n_low_depth = 0
        chunks = []

        for row in df_meta.itertuples():
            path = Path(f"{ALCHEMIST_DATA_DIR}/{row.file_id}/{row.file_name}")
            if not path.exists():
                print(f"WARNING [alchemist_mutations]: missing {path}", file=sys.stderr)
                n_missing += 1
                continue
            try:
                chunk = pd.read_csv(
                    path, sep="\t", comment="#", compression="gzip",
                    usecols=MAF_COLS, dtype=str, low_memory=False,
                )
            except Exception as e:
                print(f"WARNING [alchemist_mutations]: error reading {path}: {e}", file=sys.stderr)
                n_error += 1
                continue
            # A file with a header and no variant rows -- the sample genuinely
            # has no calls.  NOT the same as an empty file: a 0-byte file, an
            # empty gzip stream, or one holding only "#" comment lines has no
            # header for pandas to read, raises EmptyDataError, and is counted
            # above as files_error.  That split is why files_error warns in the
            # report while this counter does not (see alchemist_prep_stats).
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
            # Pass 1: per-aliquot depth filter, applied before any merging across
            # a case's aliquots (a low-depth call in aliquot A must not survive by
            # deduplicating against a passing call in aliquot B).
            keep = min_alt_depth_mask(chunk["alt_depth"], params.min_tumor_ad)
            n_low_depth += int((~keep).sum())
            chunk = chunk[keep]

            chunks.append(chunk)

        if not chunks:
            raise ValueError(
                "No ALCHEMIST MAF files could be read -- check that files are downloaded"
                f" into {ALCHEMIST_DATA_DIR}/<file_id>/<file_name>"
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
        n_before_case_dedup = len(df)
        df, n_case_dedup = dedupe_case_variants(df)

        # Nullable ints, so a column carrying any missing depth still writes
        # "10" rather than float-formatted "10.0" (which read_mutations rejects).
        df["alt_depth"] = df["alt_depth"].astype("Int64")
        df["total_depth"] = df["total_depth"].astype("Int64")
        df = df[["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]]
        df.to_csv(output.tsv, sep="\t", index=False)

        drop_counts = {
            "files_missing": n_missing,
            "files_error": n_error,
            "files_no_variant_rows": n_no_variant_rows,
            "variants_total_raw": n_total_raw,
            "dropped_low_depth": n_low_depth,
            "variants_before_dedup": n_total_raw - n_low_depth,
            "variants_deduped_across_aliquots": n_case_dedup,
            "variants_output": len(df),
        }
        Path(output.drop_counts).write_text(json.dumps(drop_counts, indent=2) + "\n")


rule alchemist_validate_refs:
    """Validate ref alleles for ALCHEMIST masked-MAF calls against hg38 FASTA."""
    group: "alchemist"
    input:
        tsv=f"{OUT}/ALCHEMIST/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/ALCHEMIST/mutations.tsv",
        stats=f"{OUT}/ALCHEMIST/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study ALCHEMIST"


# --- Samples: one row per case, panel = capture design ---------------------

rule alchemist_samples:
    """Build CMA samples.tsv: one row per case, panel = ALCHEMIST_PANEL.

    ALCHEMIST's WXS read-group metadata resolves to one named kit ("Nextera Rapid
    Capture Exome") for the cases that report a kit at all, with a large fraction
    reporting no target_capture_kit_name -- unlike TCGA, no per-case kit-resolution
    script (mirroring gdc_tcga_capture_kits.py) has been built yet, so every case
    is provisionally assigned to the single panel this study has a BED for
    (alchemist_coverage).  Revisit (real per-case kit assignment, an
    'intersection' fallback a la TCGA) if a second design turns out to matter."""
    group: "alchemist"
    input:
        metadata=f"{METADATA_DIR}/metadata.ALCHEMIST.txt",
    output:
        f"{OUT}/ALCHEMIST/samples.tsv",
    run:
        from cancer_mutation_atlas.artifact_filter import gdc_sample_ids

        samples = pd.read_csv(input.metadata)
        samples["cma_sample"], _n_fallback = gdc_sample_ids(samples)
        samples = samples.drop_duplicates(subset="cma_sample")
        pd.DataFrame({
            # The tumour sample barcode; the GDC case is the patient it
            # belongs to (see artifact_filter.gdc_sample_ids).
            "sample": samples["cma_sample"],
            "patient": samples["submitter_id"],
            "oncotree": samples["oncotree_code"],
            "study": "ALCHEMIST",
            "panel": ALCHEMIST_PANEL,
        }).to_csv(output[0], sep="\t", index=False)


# --- Coverage: single manually-supplied hg19 WXS design BED, lifted to hg38 --

def _alchemist_capture_bed_input(wildcards):
    """The manual capture BED is an input only when configured, so an unset
    alchemist_capture_bed doesn't break the Snakefile parse for runs that don't
    request ALCHEMIST at all -- the clear failure happens inside the rule body,
    only when alchemist_capture_bed_hg19 is actually scheduled."""
    return [ancient(ALCHEMIST_CAPTURE_BED)] if ALCHEMIST_CAPTURE_BED else []


rule alchemist_capture_bed_hg19:
    """Build BED4 (chrom, start, end, panel) from the manually-downloaded Nextera
    Rapid Capture Exome v1.2 design BED, padded by COVERAGE_PAD_BP (config
    coverage_pad_bp, default 15bp) per side and re-merged -- the same atlas-wide
    padding genie_coverage_hg19, tcga_coverage, fm_coverage_hg19 and
    cptac_open_coverage_hg19 apply to their own designs.  The Nextera manifest
    lists exon-tight targeted regions, so without padding the denominator
    under-covers the flanking intron a hybrid-capture assay still calls
    accurately.  Padding is via pad_intervals_grouped for consistency with the
    other BED4 designs, though this study has only the one panel.

    MANUAL DOWNLOAD STEP, like TCGA's seqcap_ez_v3 SeqCap EZ BED: GDC/Illumina
    don't offer this kit's target-region BED anywhere it can be auto-fetched at
    run time (unlike TCGA's Agilent V2 / VCRome, pulled from GitHub), so it must
    be fetched by hand from Illumina and placed under tools/, then pointed to via
    alchemist_capture_bed in config.yaml.  GDC read-group metadata for ALCHEMIST's
    WXS BAMs confirms the exact source: catalog FC-140-1003, target region
    nexterarapidcapture_exome_targetedregions_v1.2.bed -- i.e. v1.2, NOT the
    original Nextera Rapid Capture Exome design.  Illumina distributes this BED in
    hg19; alchemist_liftover_coverage lifts it to hg38, same as
    genie_liftover_coverage."""
    group: "alchemist"
    input:
        bed=_alchemist_capture_bed_input,
    output:
        temp(f"{OUT}/ALCHEMIST/coverage_hg19.bed"),
    run:
        from cancer_mutation_atlas.intervals import pad_intervals_grouped

        if not ALCHEMIST_CAPTURE_BED:
            raise FileNotFoundError(
                "config['alchemist_capture_bed'] is unset -- set it to the manually "
                "downloaded hg19 Nextera Rapid Capture Exome v1.2 BED (see "
                "workflow/README.md). ALCHEMIST has no auto-fetchable coverage "
                "source, so this rule cannot run without it."
            )
        bed = pd.read_csv(
            input.bed[0], sep="\t", header=None, comment="#",
            usecols=[0, 1, 2], names=["chrom", "start", "end"], dtype=str,
        )
        # Drop a possible header row that slipped past comment="#", identified
        # by a non-numeric start (same guard as cptac_open_coverage_hg19 --
        # both studies read the same Illumina manifest BED).
        bed = bed[pd.to_numeric(bed["start"], errors="coerce").notna()]
        bed["panel"] = ALCHEMIST_PANEL

        intervals = list(
            bed.astype({"start": int, "end": int})[["chrom", "start", "end", "panel"]]
            .itertuples(index=False, name=None)
        )
        if COVERAGE_PAD_BP:
            intervals = pad_intervals_grouped(intervals, COVERAGE_PAD_BP)

        pd.DataFrame(intervals).to_csv(output[0], sep="\t", index=False, header=False)


rule alchemist_liftover_coverage:
    """Lift the Nextera Rapid Capture Exome coverage BED from hg19 to hg38.
    liftOver preserves the 4th column (panel name) in BED4, same as
    genie_liftover_coverage."""
    group: "alchemist"
    input:
        bed=f"{OUT}/ALCHEMIST/coverage_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=f"{OUT}/ALCHEMIST/coverage.bed",
        unmapped=temp(f"{OUT}/ALCHEMIST/coverage_unmapped.bed"),
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


# --- Prep stats -------------------------------------------------------------

rule alchemist_prep_stats:
    """Compute ALCHEMIST prep-stage attrition: MAF-level drop counts and sample counts."""
    input:
        drop_counts=f"{OUT}/ALCHEMIST/mutations_drop_counts.json",
        ref_validation=f"{OUT}/ALCHEMIST/ref_validation_stats.json",
        metadata=f"{METADATA_DIR}/metadata.ALCHEMIST.txt",
        mutations_out=f"{OUT}/ALCHEMIST/mutations.tsv",
        samples_out=f"{OUT}/ALCHEMIST/samples.tsv",
    output:
        f"{OUT}/ALCHEMIST/prep_stats.json",
    run:
        import json
        from cancer_mutation_atlas.io import write_prep_stats
        from cancer_mutation_atlas.model import StudyPrepStats

        mutations_df = pd.read_csv(input.mutations_out, sep="\t")
        samples_df = pd.read_csv(input.samples_out, sep="\t")
        meta_df = pd.read_csv(input.metadata)

        with open(input.drop_counts) as f:
            drops = json.load(f)
        with open(input.ref_validation) as f:
            ref_dropped = json.load(f).get("dropped", 0)

        dropped_mutation_records = {}
        if drops.get("dropped_low_depth", 0):
            dropped_mutation_records["low_alt_depth"] = drops["dropped_low_depth"]
        if drops.get("variants_deduped_across_aliquots", 0):
            dropped_mutation_records["duplicate_variant_across_aliquots"] = (
                drops["variants_deduped_across_aliquots"]
            )
        if ref_dropped:
            dropped_mutation_records["ref_allele_mismatch"] = ref_dropped

        # alchemist_samples builds samples.tsv from the metadata alone, so a case
        # whose MAF couldn't be read is NOT dropped -- it stays in the cohort
        # contributing zero mutations.  These are warnings, not drops; folding
        # them into dropped_samples used to contradict the In/Out totals (In ==
        # Out, yet "unreadable maf 5" listed as dropped).
        #
        # Only files_missing and files_error are warnings, and they are kept
        # apart because they differ in kind: missing = incomplete download,
        # read error = a file that could not be parsed at all, which includes
        # the truly empty ones (0 bytes / empty gzip / comments-only, all of
        # which raise EmptyDataError -- see alchemist_mutations).  Both mean the
        # sample's mutation count is UNKNOWN while it sits in the denominator.
        #
        # files_no_variant_rows is deliberately NOT reported here, and that is
        # the whole distinction: that MAF parsed fine and says the sample has no
        # somatic calls -- a real zero, not a fault, and nothing for a reader to
        # act on.  CMA-68 checked all 5 of ALCHEMIST's against the GDC manifest
        # md5: intact files, header present, zero variant rows.  The count stays
        # in mutations_drop_counts.json, and those samples remain visible in the
        # report's "No mutations" attrition column, which implies no problem.
        sample_warnings = {}
        if drops.get("files_missing", 0):
            sample_warnings["maf_missing_from_disk"] = drops["files_missing"]
        if drops.get("files_error", 0):
            sample_warnings["maf_read_error"] = drops["files_error"]

        write_prep_stats(output[0], StudyPrepStats(
            study="ALCHEMIST",
            input_mutation_records=drops["variants_total_raw"],
            output_mutation_records=len(mutations_df),
            dropped_mutation_records=dropped_mutation_records,
            input_samples=meta_df["submitter_id"].nunique(),
            output_samples=len(samples_df),
            dropped_samples={},
            sample_warnings=sample_warnings,
        ))
