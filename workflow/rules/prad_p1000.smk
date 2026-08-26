# ===========================================================================
# Study 7: prad_p1000 (cBioPortal REST API, WES matched tumor-normal)
# ===========================================================================
#
# The first cBioPortal-sourced study (CMA-82). No study in the atlas had ever
# used cBioPortal as a mutation/sample source before this one -- see
# cancer_mutation_atlas.cbioportal_prep and scripts/cbioportal_download.py for
# the shared download/parse half every cBioPortal study behind this one
# (mds_iwg_2022, cll_broad_2022, ...) reuses.
#
# Download: the datahub tarball (cbioportal-datahub.s3.amazonaws.com) returns
# 403 for this study (checked live while building this rule, same as CMA-76's
# finding for mds_iwg_2022), so the public REST API is the one mechanism used
# for every cBioPortal study, not just this one -- see
# scripts/cbioportal_download.py's module docstring.
#
# Mutations: NCBI_Build is per-ROW here, not per-file. Of prad_p1000's 61,495
# mutation records, 61,441 are GRCh37, 52 are already GRCh38, and 2 are unset.
# prad_p1000_mutations_prep splits on it (cbioportal_prep.split_by_build) so
# the 52 native-hg38 rows are never lifted a second time, and the 2 unset rows
# are dropped and counted rather than guessed at.
#
# Coverage: the authors' own intersected WES target BED
# (prad_p1000_wes_intersect -- the file that literally generated Armenia et
# al.'s published calls, not a proxy design), banked in hg38 by CMA-76
# (scripts/fetch_cbioportal_panel_beds.py). That banked BED is deliberately
# unpadded; prad_p1000_coverage_panel regenerates it with coverage_pad_bp
# applied pre-liftover, per the atlas-wide padding design (see "Padding is
# deliberately not applied" in notes/2026-08-25-cbioportal-panel-coverage.md
# and "Intron padding" in workflow/README.md) rather than padding the banked
# post-liftover BED and accepting the ordering difference.

# --- Download: cBioPortal REST API -----------------------------------------

rule prad_p1000_download:
    """Fetch prad_p1000's mutation and clinical-sample data from the public
    cBioPortal REST API, reconstructing data_mutations.txt /
    data_clinical_sample.txt in the same real-MAF/clinical shape a datahub
    tarball checkout would have (see scripts/cbioportal_download.py)."""
    group: "prad_p1000"
    output:
        mutations=f"{PRAD_P1000_DATA_DIR}/data_mutations.txt",
        clinical=f"{PRAD_P1000_DATA_DIR}/data_clinical_sample.txt",
        manifest=f"{PRAD_P1000_DATA_DIR}/download_manifest.json",
    shell:
        "python {SCRIPTS}/cbioportal_download.py prad_p1000 {PRAD_P1000_DATA_DIR}"
        " --manifest {output.manifest}"


# --- Samples: one row per case, no panel column -----------------------------

rule prad_p1000_samples:
    """Build CMA samples.tsv from data_clinical_sample.txt.

    No panel column -- like CPTAC_open, this study has a single coverage
    design for the whole cohort (see prad_p1000_coverage), so there is no
    per-sample dropout to apply here.  SAMPLE_ID and PATIENT_ID are identical
    strings for every case in this study (one tumour sample per patient,
    confirmed against the live API), which is exactly what
    read_data_clinical_sample passes through -- no derivation needed."""
    group: "prad_p1000"
    input:
        clinical=f"{PRAD_P1000_DATA_DIR}/data_clinical_sample.txt",
    output:
        f"{OUT}/prad_p1000/samples.tsv",
    run:
        from cancer_mutation_atlas.cbioportal_prep import read_data_clinical_sample

        df = read_data_clinical_sample(Path(input.clinical))
        pd.DataFrame({
            "sample": df["sample"],
            "patient": df["patient"],
            "oncotree": df["oncotree"],
            "study": "prad_p1000",
        }).to_csv(output[0], sep="\t", index=False)


# --- Mutations: MAF-shaped rows, split by per-row NCBI_Build ----------------

rule prad_p1000_mutations_prep:
    """Parse data_mutations.txt, apply the atlas-wide depth floor and a
    duplicate-row safety net, then split rows by their own NCBI_Build into an
    hg19 bucket (packed as a BED for liftOver) and an hg38 bucket (already
    native, passed straight through -- see the module docstring for why this
    split exists and its real counts for this study)."""
    group: "prad_p1000"
    input:
        mutations=f"{PRAD_P1000_DATA_DIR}/data_mutations.txt",
    output:
        hg19_bed=temp(f"{OUT}/prad_p1000/mutations_hg19.bed"),
        hg38_native=temp(f"{OUT}/prad_p1000/mutations_hg38_native.tsv"),
        drop_counts=f"{OUT}/prad_p1000/mutations_drop_counts.json",
    params:
        min_tumor_ad=_MIN_TUMOR_AD,
    run:
        import json

        from cancer_mutation_atlas.artifact_filter import dedupe_case_variants, min_alt_depth_mask
        from cancer_mutation_atlas.cbioportal_prep import (
            pack_liftover_bed, read_data_mutations, split_by_build,
        )

        n_raw = len(pd.read_csv(input.mutations, sep="\t", dtype=str))

        df = read_data_mutations(Path(input.mutations))
        n_dropped_contig = n_raw - len(df)

        # Atlas-wide low-confidence-call floor (germline_filter.min_tumor_ad),
        # applied before the build split -- a shallow call is shallow
        # regardless of which assembly its coordinates are in.
        keep = min_alt_depth_mask(df["alt_depth"], params.min_tumor_ad)
        n_low_depth = int((~keep).sum())
        df = df[keep]

        # Safety net: dedupe_case_variants is the same tie-break every other
        # MAF-based study uses (best-supported row wins); nothing here should
        # produce true duplicates since aliquot_policy is "single" (one MAF
        # per sample), but a repeated JSON record from the API is possible.
        n_before_dedup = len(df)
        df, n_dedup = dedupe_case_variants(df)

        hg19, hg38, n_unknown_build = split_by_build(df)

        pack_liftover_bed(hg19).to_csv(output.hg19_bed, sep="\t", index=False, header=False)
        hg38.to_csv(output.hg38_native, sep="\t", index=False)

        drop_counts = {
            "variants_total_raw": n_raw,
            "dropped_non_canonical_contig": n_dropped_contig,
            "dropped_low_depth": n_low_depth,
            "variants_before_dedup": n_before_dedup,
            "variants_deduped": n_dedup,
            "hg19_rows_for_liftover": len(hg19),
            "hg38_native_rows_passthrough": len(hg38),
            "dropped_unknown_ncbi_build": n_unknown_build,
        }
        Path(output.drop_counts).write_text(json.dumps(drop_counts, indent=2) + "\n")


rule prad_p1000_liftover_mutations:
    """Lift the GRCh37-origin mutation rows from hg19 to hg38.  The 52 rows
    already reported in GRCh38 (mutations_hg38_native.tsv) bypass this rule
    entirely."""
    group: "prad_p1000"
    input:
        bed=f"{OUT}/prad_p1000/mutations_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=temp(f"{OUT}/prad_p1000/mutations_hg38_lifted.bed"),
        unmapped=f"{OUT}/prad_p1000/mutations_unmapped.bed",
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


rule prad_p1000_mutations_tsv:
    """Recombine the lifted (GRCh37-origin) and native (GRCh38-origin)
    mutation rows into one CMA mutations TSV, both now in hg38."""
    group: "prad_p1000"
    input:
        lifted=f"{OUT}/prad_p1000/mutations_hg38_lifted.bed",
        native=f"{OUT}/prad_p1000/mutations_hg38_native.tsv",
    output:
        temp(f"{OUT}/prad_p1000/mutations_unvalidated.tsv"),
    run:
        from cancer_mutation_atlas.cbioportal_prep import unpack_liftover_bed

        lifted_bed = pd.read_csv(
            input.lifted, sep="\t", header=None,
            names=["contig", "start0", "end", "name"],
        )
        lifted = unpack_liftover_bed(lifted_bed)
        native = pd.read_csv(input.native, sep="\t", dtype=str)

        cols = ["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]
        pd.concat([lifted[cols], native[cols]], ignore_index=True).to_csv(
            output[0], sep="\t", index=False,
        )


rule prad_p1000_validate_refs:
    """Validate ref alleles for prad_p1000 calls against hg38 FASTA (both the
    lifted and the already-native rows go through this identically)."""
    group: "prad_p1000"
    input:
        tsv=f"{OUT}/prad_p1000/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/prad_p1000/mutations.tsv",
        stats=f"{OUT}/prad_p1000/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study prad_p1000"


# --- Coverage: the authors' own intersected WES BED, banked by CMA-76 ------

rule prad_p1000_coverage_panel:
    """Regenerate the prad_p1000_wes_intersect hg38 BED with coverage_pad_bp
    applied pre-liftover (config coverage_pad_bp, default 15bp) -- the CMA-76
    banked copy under prepared/resources/panels/ is deliberately unpadded (a
    committed-resource choice, not a policy one), and padding must happen
    before liftover per the atlas-wide design, so this study's own coverage
    rule re-runs scripts/fetch_cbioportal_panel_beds.py with --pad rather than
    padding the banked post-liftover BED (see the module docstring above and
    "Padding is deliberately not applied" in
    notes/2026-08-25-cbioportal-panel-coverage.md)."""
    group: "prad_p1000"
    input:
        liftover=ancient(LIFTOVER_BIN),
        chain=ancient(LIFTOVER_CHAIN),
    output:
        bed_gz=f"{OUT}/resources/panels/prad_p1000_wes_intersect.hg38.bed.gz",
        manifest=f"{OUT}/prad_p1000/coverage_panel_manifest.json",
    params:
        pad=COVERAGE_PAD_BP,
    shell:
        "python {SCRIPTS}/fetch_cbioportal_panel_beds.py {OUT}/resources/panels"
        " --only prad_p1000_wes_intersect --pad {params.pad}"
        " --liftover {input.liftover} --chain {input.chain}"
        " --manifest {output.manifest}"


rule prad_p1000_coverage:
    """Decompress the padded prad_p1000_wes_intersect BED to plain BED3 --
    coverage.bed is read as plain text (io.read_coverage), not gzip."""
    group: "prad_p1000"
    input:
        f"{OUT}/resources/panels/prad_p1000_wes_intersect.hg38.bed.gz",
    output:
        f"{OUT}/prad_p1000/coverage.bed",
    shell:
        "gunzip -c {input} > {output}"


# --- Prep stats --------------------------------------------------------------

rule prad_p1000_prep_stats:
    """Compute prad_p1000 prep-stage attrition: MAF-level drop counts,
    liftover attrition, and sample counts."""
    input:
        drop_counts=f"{OUT}/prad_p1000/mutations_drop_counts.json",
        unmapped=f"{OUT}/prad_p1000/mutations_unmapped.bed",
        ref_validation=f"{OUT}/prad_p1000/ref_validation_stats.json",
        mutations_out=f"{OUT}/prad_p1000/mutations.tsv",
        samples_out=f"{OUT}/prad_p1000/samples.tsv",
        download_manifest=f"{PRAD_P1000_DATA_DIR}/download_manifest.json",
    output:
        f"{OUT}/prad_p1000/prep_stats.json",
    run:
        import json

        from cancer_mutation_atlas.io import write_prep_stats
        from cancer_mutation_atlas.model import StudyPrepStats

        mutations_df = pd.read_csv(input.mutations_out, sep="\t")
        samples_df = pd.read_csv(input.samples_out, sep="\t")

        with open(input.drop_counts) as f:
            drops = json.load(f)
        with open(input.ref_validation) as f:
            ref_dropped = json.load(f).get("dropped", 0)
        with open(input.download_manifest) as f:
            dl_manifest = json.load(f)

        # liftOver's own unmapped-interval count for the GRCh37-origin bucket
        # -- these rows are genuinely dropped, distinct from the 52 rows that
        # were already GRCh38 and never entered liftOver at all.
        n_liftover_unmapped = sum(
            1 for ln in open(input.unmapped) if ln.strip() and not ln.startswith("#")
        )

        dropped_mutation_records = {}
        if drops.get("dropped_non_canonical_contig", 0):
            dropped_mutation_records["non_canonical_contig"] = drops["dropped_non_canonical_contig"]
        if drops.get("dropped_low_depth", 0):
            dropped_mutation_records["low_alt_depth"] = drops["dropped_low_depth"]
        if drops.get("variants_deduped", 0):
            dropped_mutation_records["duplicate_variant_in_source"] = drops["variants_deduped"]
        if drops.get("dropped_unknown_ncbi_build", 0):
            dropped_mutation_records["unknown_ncbi_build"] = drops["dropped_unknown_ncbi_build"]
        if n_liftover_unmapped:
            dropped_mutation_records["liftover_unmapped"] = n_liftover_unmapped
        if ref_dropped:
            dropped_mutation_records["ref_allele_mismatch"] = ref_dropped

        # prad_p1000_samples keeps every case from data_clinical_sample.txt, so
        # a sample with no ONCOTREE_CODE (none, for this study -- see
        # download_manifest.json) stays in the cohort with a blank code rather
        # than being dropped here; collation is what acts on an unresolvable
        # code. Flagged as a warning so a future cBioPortal study that does
        # have gaps doesn't have them pass silently.
        sample_warnings = {}
        n_no_oncotree = dl_manifest.get("n_samples_without_oncotree_code", 0)
        if n_no_oncotree:
            sample_warnings["missing_oncotree_code"] = n_no_oncotree

        write_prep_stats(output[0], StudyPrepStats(
            study="prad_p1000",
            input_mutation_records=drops["variants_total_raw"],
            output_mutation_records=len(mutations_df),
            dropped_mutation_records=dropped_mutation_records,
            input_samples=dl_manifest["n_samples"],
            output_samples=len(samples_df),
            dropped_samples={},
            sample_warnings=sample_warnings,
        ))
