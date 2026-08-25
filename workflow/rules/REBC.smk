# ===========================================================================
# Study 2: REBC (hg38 native, WGS)
# ===========================================================================

# --- Metadata: query GDC API, annotate oncotree codes ---------------------

rule rebc_metadata:
    """Query GDC API for file metadata and map disease types to OncoTree."""
    group: "rebc"
    input:
        manifest=f"{MANIFEST_DIR}/gdc_manifest.REBC.txt",
        mapping=ancient(f"{workflow.basedir}/oncotree_mapping.REBC.csv"),
    output:
        metadata=f"{METADATA_DIR}/metadata.REBC.txt",
        dropped=f"{METADATA_DIR}/dropped.REBC.csv",
    shell:
        "python {SCRIPTS}/gdc-uuid-oncotree.py {input.manifest} {output.metadata}"
        " --mapping {input.mapping} --dropped {output.dropped}"


# --- Filter for MuTect2 raw SNV VCFs --------------------------------------

rule rebc_mutect2_list:
    """Filter metadata to GATK4 MuTect2 raw somatic mutation rows (header preserved)."""
    group: "rebc"
    input:
        f"{METADATA_DIR}/metadata.REBC.txt",
    output:
        f"{METADATA_DIR}/mutect2.rawsnv.REBC.csv",
    shell:
        r"""awk -F, 'NR==1 || ($3 == "GATK4 MuTect2" && $4 == "Raw Simple Somatic Mutation")' {input} > {output}"""


# --- Mutations: run cma vcf2mutations on downloaded VCFs -------------------

rule rebc_mutations:
    """Convert MuTect2 VCFs to CMA mutations.tsv.

    Rewrites each VCF's aliquot-level ##tumor_sample= barcode to the tumour
    SAMPLE barcode the metadata carries, which is what rebc_samples writes.  The
    override exists because the two must agree exactly -- a mismatch makes every
    REBC mutation an unknown sample -- and it is metadata, not the VCF header,
    that both sides can be keyed from.

    Until CMA-44 it rewrote them to the case submitter_id instead, which merged a
    case's several VCFs into one apparent sample: the variants they shared then
    turned up at collation as duplicate (sample, variant) records for one patient
    rather than as a patient with two samples.
    """
    group: "rebc"
    input:
        csv=f"{METADATA_DIR}/mutect2.rawsnv.REBC.csv",
    output:
        tsv=temp(f"{OUT}/REBC/mutations_unvalidated.tsv"),
        vcf_drop_counts=f"{OUT}/REBC/mutations_vcf_drop_counts.json",
    run:
        import json
        from pathlib import Path
        from cancer_mutation_atlas.artifact_filter import gdc_sample_ids
        from cancer_mutation_atlas.vcf import vcfs_to_mutations

        df = pd.read_csv(input.csv)  # header preserved by updated awk rule
        if df.empty:
            raise ValueError(
                f"No GATK4 MuTect2 / Raw Simple Somatic Mutation rows found in "
                f"{METADATA_DIR}/metadata.REBC.txt - check workflow_type and data_type values"
            )

        vcf_paths = [
            Path(f"{REBC_DATA_DIR}/{row.file_id}/{row.file_name}")
            for row in df.itertuples()
        ]
        # Override the VCF's aliquot barcode with the tumour sample barcode, the
        # same id rebc_samples writes (see artifact_filter.gdc_sample_ids).
        df["cma_sample"], _n_fallback = gdc_sample_ids(df)
        sample_id_override = {
            Path(f"{REBC_DATA_DIR}/{row.file_id}/{row.file_name}"): row.cma_sample
            for row in df.itertuples()
        }
        drop_counts = vcfs_to_mutations(
            vcf_paths, output.tsv,
            min_tumor_ad=_MIN_TUMOR_AD,
            sample_id_override=sample_id_override,
            on_vcf_error="warn",
        )
        with open(output.vcf_drop_counts, "w") as f:
            json.dump(drop_counts, f, indent=2)
            f.write("\n")


rule rebc_validate_refs:
    """Validate ref alleles for REBC MuTect2 calls against hg38 FASTA.

    Output feeds rebc_artifact_filter, which produces the final mutations.tsv.
    """
    group: "rebc"
    input:
        tsv=f"{OUT}/REBC/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/REBC/mutations_refvalidated.tsv",
        stats=f"{OUT}/REBC/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study REBC"


# --- Artifact filter: GDC WGS three-filter + hotspot rescue ---------------

rule gdc_wgs_repeat_track:
    """Fetch UCSC hg38 RepeatMasker and reduce to a BED (contig, start, end, class).

    Runtime download (~200 MB source); reduced to the four columns the mismapping
    filter needs.  Coordinates are 0-based half-open (UCSC/BED convention);
    standard chromosomes only.  Shared by any GDC-WGS study's artifact filter.
    """
    output:
        f"{OUT}/resources/hg38.rmsk.reduced.bed.gz",
    params:
        url=GWAF_RMSK_URL,
    run:
        import urllib.request, gzip

        with urllib.request.urlopen(params.url) as r:
            raw = gzip.decompress(r.read()).decode()
        with gzip.open(output[0], "wt") as out:
            for line in raw.splitlines():
                p = line.split("\t")
                # UCSC rmsk.txt cols: 5=genoName, 6=genoStart, 7=genoEnd, 11=repClass
                if len(p) < 12:
                    continue
                chrom, start, end, cls = p[5], p[6], p[7], p[11]
                if chrom in STANDARD_CHROMS:
                    out.write(f"{chrom}\t{start}\t{end}\t{cls}\n")


rule rebc_artifact_filter:
    """Apply the GDC WGS artifact filter to REBC MuTect2 calls.

    Three filters (mismapping, slippage, unsupported recurrence) plus a hotspot
    rescue override; see cancer_mutation_atlas.artifact_filter.  Thresholds come
    from the shared gdc_wgs_artifact_filter config block.  Produces the final
    REBC mutations.tsv (collate input) and a stats JSON.
    """
    group: "rebc"
    input:
        tsv=f"{OUT}/REBC/mutations_refvalidated.tsv",
        repeat_track=f"{OUT}/resources/hg38.rmsk.reduced.bed.gz",
        hotspots=f"{OUT}/resources/cancer_hotspots.tsv",
        samples=f"{OUT}/REBC/samples.tsv",
    output:
        tsv=f"{OUT}/REBC/mutations.tsv",
        stats=f"{OUT}/REBC/artifact_filter_stats.json",
    run:
        import json
        from pathlib import Path

        from cancer_mutation_atlas.artifact_filter import (
            GDC_WGS_MUTATION_COLUMNS,
            apply_gdc_wgs_artifact_filters,
            load_repeat_intervals,
        )
        from cancer_mutation_atlas.germline import load_cancer_hotspots

        muts = pd.read_csv(input.tsv, sep="\t", dtype={"contig": str})
        n_samples = int(pd.read_csv(input.samples, sep="\t")["sample"].nunique())

        filtered, stats = apply_gdc_wgs_artifact_filters(
            muts,
            **GDC_WGS_MUTATION_COLUMNS,
            **GWAF_KWARGS,
            hotspots=load_cancer_hotspots(Path(input.hotspots)),
            repeat_intervals=load_repeat_intervals(input.repeat_track),
            total_samples=n_samples,
        )
        filtered.to_csv(output.tsv, sep="\t", index=False)
        with open(output.stats, "w") as fh:
            json.dump(stats.to_dict(), fh, indent=2)
            fh.write("\n")


# --- Samples: derive from metadata ----------------------------------------

rule rebc_samples:
    """Build CMA samples.tsv: one row per tumour SAMPLE with a MuTect2 raw-SNV VCF.

    Submitters whose only files are from other callers (MuSE, VarScan2, Strelka, ...)
    are dropped here, matching the 'not_mutect2_data_type' drop counted in
    rebc_prep_stats.  The drop count for that reason will equal
    metadata.REBC.txt submitter_ids minus samples.tsv rows."""
    group: "rebc"
    input:
        metadata=f"{METADATA_DIR}/metadata.REBC.txt",
        mutect2=f"{METADATA_DIR}/mutect2.rawsnv.REBC.csv",
    output:
        f"{OUT}/REBC/samples.tsv",
    run:
        from cancer_mutation_atlas.artifact_filter import gdc_sample_ids

        # Built from the MuTect2 rows themselves, not from every metadata row of a
        # case that happens to have one: those rows are the VCFs rebc_mutations
        # reads, so the sample ids on the two sides cannot disagree.
        df = pd.read_csv(input.mutect2)
        df["cma_sample"], _n_fallback = gdc_sample_ids(df)
        samples = df.drop_duplicates(subset="cma_sample")
        pd.DataFrame({
            # The tumour sample barcode; the GDC case is the patient it
            # belongs to (see artifact_filter.gdc_sample_ids).
            "sample": samples["cma_sample"],
            "patient": samples["submitter_id"],
            "oncotree": samples["oncotree_code"],
            "study": "REBC",
        }).to_csv(output[0], sep="\t", index=False)


rule rebc_prep_stats:
    """Compute REBC prep-stage attrition: metadata filtering + VCF-level drop counts."""
    input:
        metadata_all=f"{METADATA_DIR}/metadata.REBC.txt",
        metadata_mutect2=f"{METADATA_DIR}/mutect2.rawsnv.REBC.csv",
        vcf_drop_counts=f"{OUT}/REBC/mutations_vcf_drop_counts.json",
        ref_validation=f"{OUT}/REBC/ref_validation_stats.json",
        artifact_stats=f"{OUT}/REBC/artifact_filter_stats.json",
        mutations_out=f"{OUT}/REBC/mutations.tsv",
        samples_out=f"{OUT}/REBC/samples.tsv",
    output:
        f"{OUT}/REBC/prep_stats.json",
    run:
        import json
        from cancer_mutation_atlas.io import write_prep_stats
        from cancer_mutation_atlas.model import StudyPrepStats

        all_df = pd.read_csv(input.metadata_all)
        mutect2_df = pd.read_csv(input.metadata_mutect2)

        with open(input.vcf_drop_counts) as f:
            vcf_drops = json.load(f)

        mutations_df = pd.read_csv(input.mutations_out, sep="\t")
        samples_df = pd.read_csv(input.samples_out, sep="\t")

        ref_dropped = json.load(open(input.ref_validation)).get("dropped", 0)
        art = json.load(open(input.artifact_stats))
        artifact_drops = {
            "artifact_mismapping": art.get("rows_removed_mismapping", 0),
            "artifact_slippage": art.get("rows_removed_slippage", 0),
            "artifact_unsupported_recurrence": art.get(
                "rows_removed_unsupported_recurrence", 0
            ),
        }
        artifact_dropped_total = sum(artifact_drops.values())

        # input_mutation_records = passed variants + all VCF-level drops + the
        # ref-mismatch drops from validate-refs + the artifact-filter drops
        # (output_records is post-artifact-filter, the final mutations.tsv).
        # The non-MuTect2 file rows in all_df are file metadata, not variant records;
        # those files are never opened, so they don't contribute to mutation-record
        # accounting.  The samples whose only files were non-MuTect2 are tracked
        # under dropped_samples instead.
        output_records = len(mutations_df)
        # vcf_parse_error counts FILES, not variant records -- a whole VCF that
        # couldn't be opened, whose record count is unknowable.  Summing it into
        # the record totals (or listing it as a mutation-drop reason) mixes two
        # different units; it is reported under sample_warnings instead.
        vcf_record_drops = {k: v for k, v in vcf_drops.items() if k != "vcf_parse_error"}
        vcf_dropped_total = sum(vcf_record_drops.values())
        input_records = (
            output_records + vcf_dropped_total + ref_dropped + artifact_dropped_total
        )

        # Samples: unique submitter_ids in all metadata vs. those with a MuTect2 VCF
        input_samples = all_df["submitter_id"].nunique()
        excluded_samples = all_df[
            ~all_df["submitter_id"].isin(mutect2_df["submitter_id"])
        ]["submitter_id"].nunique()

        dropped_mutation_records = {k: v for k, v in vcf_record_drops.items() if v > 0}
        if ref_dropped:
            dropped_mutation_records["ref_allele_mismatch"] = ref_dropped
        for reason, n in artifact_drops.items():
            if n:
                dropped_mutation_records[reason] = n
        # Submitters whose only files are from other callers are genuinely
        # removed by rebc_samples -- a real drop.  A VCF that failed to parse is
        # not: rebc_samples is built from the metadata, so that sample stays in
        # the denominator contributing zero mutations (see alchemist_prep_stats).
        dropped_samples = {}
        if excluded_samples:
            dropped_samples["not_mutect2_data_type"] = excluded_samples

        sample_warnings = {}
        if vcf_drops.get("vcf_parse_error", 0):
            sample_warnings["vcf_parse_error"] = vcf_drops["vcf_parse_error"]

        write_prep_stats(output[0], StudyPrepStats(
            study="REBC",
            input_mutation_records=input_records,
            output_mutation_records=output_records,
            dropped_mutation_records=dropped_mutation_records,
            input_samples=input_samples,
            output_samples=len(samples_df),
            dropped_samples=dropped_samples,
            sample_warnings=sample_warnings,
        ))


# --- Coverage: hg38 whole-genome minus UCSC gaps --------------------------

rule rebc_coverage:
    """WGS coverage BED: hg38 autosomes + X/Y minus UCSC assembly gap regions."""
    group: "rebc"
    output:
        f"{OUT}/REBC/coverage.bed",
    run:
        import urllib.request, gzip
        from collections import defaultdict

        STANDARD = STANDARD_CHROMS

        def chrom_key(c):
            n = c[3:]  # strip "chr"
            return (0, int(n), "") if n.isdigit() else (1, 0, n)

        with urllib.request.urlopen(
            "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes"
        ) as r:
            chrom_sizes = {}
            for line in r.read().decode().splitlines():
                chrom, size = line.split()
                if chrom in STANDARD:
                    chrom_sizes[chrom] = int(size)

        gaps = defaultdict(list)
        with urllib.request.urlopen(
            "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/gap.txt.gz"
        ) as r:
            for line in gzip.decompress(r.read()).decode().splitlines():
                fields = line.split("\t")
                chrom, start, end = fields[1], int(fields[2]), int(fields[3])
                if chrom in STANDARD:
                    gaps[chrom].append((start, end))

        with open(output[0], "w") as f:
            for chrom in sorted(chrom_sizes, key=chrom_key):
                regions = [(0, chrom_sizes[chrom])]
                for gstart, gend in sorted(gaps[chrom]):
                    clipped = []
                    for rstart, rend in regions:
                        if gend <= rstart or gstart >= rend:
                            clipped.append((rstart, rend))
                        else:
                            if rstart < gstart:
                                clipped.append((rstart, gstart))
                            if gend < rend:
                                clipped.append((gend, rend))
                    regions = clipped
                for start, end in regions:
                    f.write(f"{chrom}\t{start}\t{end}\n")
