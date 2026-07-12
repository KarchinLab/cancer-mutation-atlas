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

    Uses the case-level submitter_id from the metadata as the sample name so
    that it matches rebc_samples, which also uses submitter_id.  GDC MuTect2
    VCFs carry an aliquot-level ##tumor_sample= barcode that would otherwise
    mismatch and cause every REBC mutation to be counted as unknown.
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
        # Override the aliquot-level ##tumor_sample barcode with the case-level
        # submitter_id so mutations match the sample IDs in rebc_samples.
        sample_id_override = {
            Path(f"{REBC_DATA_DIR}/{row.file_id}/{row.file_name}"): row.submitter_id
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
    """Validate ref alleles for REBC MuTect2 calls against hg38 FASTA."""
    group: "rebc"
    input:
        tsv=f"{OUT}/REBC/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/REBC/mutations.tsv",
        stats=f"{OUT}/REBC/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study REBC"


# --- Samples: derive from metadata ----------------------------------------

rule rebc_samples:
    """Build CMA samples.tsv: one row per submitter_id that has a MuTect2 raw-SNV VCF.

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
        df = pd.read_csv(input.metadata)
        m2 = pd.read_csv(input.mutect2)
        df = df[df["submitter_id"].isin(m2["submitter_id"])]
        samples = df.drop_duplicates(subset="submitter_id")
        pd.DataFrame({
            "sample": samples["submitter_id"],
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

        # input_mutation_records = passed variants + all VCF-level drops + the
        # ref-mismatch drops from validate-refs (output_records is post-validation).
        # The non-MuTect2 file rows in all_df are file metadata, not variant records;
        # those files are never opened, so they don't contribute to mutation-record
        # accounting.  The samples whose only files were non-MuTect2 are tracked
        # under dropped_samples instead.
        output_records = len(mutations_df)
        vcf_dropped_total = sum(vcf_drops.values())
        input_records = output_records + vcf_dropped_total + ref_dropped

        # Samples: unique submitter_ids in all metadata vs. those with a MuTect2 VCF
        input_samples = all_df["submitter_id"].nunique()
        excluded_samples = all_df[
            ~all_df["submitter_id"].isin(mutect2_df["submitter_id"])
        ]["submitter_id"].nunique()

        dropped_mutation_records = {k: v for k, v in vcf_drops.items() if v > 0}
        if ref_dropped:
            dropped_mutation_records["ref_allele_mismatch"] = ref_dropped
        dropped_samples = {}
        if excluded_samples:
            dropped_samples["not_mutect2_data_type"] = excluded_samples
        if vcf_drops.get("vcf_parse_error", 0):
            dropped_samples["vcf_parse_error"] = vcf_drops["vcf_parse_error"]

        write_prep_stats(output[0], StudyPrepStats(
            study="REBC",
            input_mutation_records=input_records,
            output_mutation_records=output_records,
            dropped_mutation_records=dropped_mutation_records,
            input_samples=input_samples,
            output_samples=len(samples_df),
            dropped_samples=dropped_samples,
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

        STANDARD = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}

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
