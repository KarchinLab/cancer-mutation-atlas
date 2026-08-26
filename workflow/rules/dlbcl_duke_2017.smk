# dlbcl_duke_2017: cBioPortal, tumor-only-shaped WES MAF, Agilent V5 coverage
#
# Reddy et al. 2017 (Cell): 1,001 DLBCL cases, all WXS on one design per the
# live data_gene_panel_matrix.txt/case lists (confirmed at onboarding, not
# assumed -- see nbl_target_2018_pub for a study where that turned out false).
# The MAF carries no depth columns at all (t_ref_count/t_alt_count and
# Matched_Norm_Sample_Barcode are blank on every row), so the atlas depth
# floor is a no-op here and germline removal is entirely the shared
# germline_filter. NCBI_Build is per-row, not per-file -- of 6,936 REST
# records, 6,935 are GRCh37 and 1 is native GRCh38 -- so mutations_prep splits
# by row like prad_p1000/pan_origimed_2020, not a single hard liftover.

rule dlbcl_duke_2017_download:
    """Fetch mutation and clinical-sample data; ONCOTREE_CODE is already
    uniform (DLBCLNOS) in the source, so no extra --clinical-attribute or
    OncoTree crosswalk is needed."""
    group: "dlbcl_duke_2017"
    output:
        mutations=f"{DLBCL_DUKE_2017_DATA_DIR}/data_mutations.txt",
        clinical=f"{DLBCL_DUKE_2017_DATA_DIR}/data_clinical_sample.txt",
        manifest=f"{DLBCL_DUKE_2017_DATA_DIR}/download_manifest.json",
    shell:
        "uv run {SCRIPTS}/cbioportal_download.py dlbcl_duke_2017 {DLBCL_DUKE_2017_DATA_DIR}"
        " --manifest {output.manifest}"


rule dlbcl_duke_2017_samples:
    """Pass through sample-level OncoTree and source patient identifiers."""
    group: "dlbcl_duke_2017"
    input:
        f"{DLBCL_DUKE_2017_DATA_DIR}/data_clinical_sample.txt",
    output:
        f"{OUT}/dlbcl_duke_2017/samples.tsv",
    run:
        from cancer_mutation_atlas.cbioportal_prep import read_data_clinical_sample

        df = read_data_clinical_sample(Path(input[0]))
        pd.DataFrame({
            "sample": df["sample"],
            "patient": df["patient"],
            "oncotree": df["oncotree"],
            "study": "dlbcl_duke_2017",
        }).to_csv(output[0], sep="\t", index=False)


rule dlbcl_duke_2017_mutations_prep:
    """Filter calls and split each row by NCBI_Build before liftOver.

    Not uniformly GRCh37: the live REST profile carries 6,935 GRCh37 rows and
    1 native-GRCh38 row (an IRF4 call), so this follows prad_p1000/
    pan_origimed_2020's per-row split rather than a hard single-build
    assumption -- see cbioportal_prep's module docstring for why "commonly
    hg19" must never be assumed to mean "always". No depth-floor call: the
    source has no t_ref_count/t_alt_count at all, so min_alt_depth_mask would
    be a no-op (StudyPolicy.has_depth_data=False) -- skipped outright rather
    than invoked for show.
    """
    group: "dlbcl_duke_2017"
    input:
        mutations=f"{DLBCL_DUKE_2017_DATA_DIR}/data_mutations.txt",
    output:
        hg19_bed=temp(f"{OUT}/dlbcl_duke_2017/mutations_hg19.bed"),
        hg38_native=temp(f"{OUT}/dlbcl_duke_2017/mutations_hg38_native.tsv"),
        drop_counts=f"{OUT}/dlbcl_duke_2017/mutations_drop_counts.json",
    run:
        import json

        from cancer_mutation_atlas.artifact_filter import dedupe_case_variants
        from cancer_mutation_atlas.cbioportal_prep import pack_liftover_bed, read_data_mutations, split_by_build

        raw = pd.read_csv(input.mutations, sep="\t", dtype=str)
        df = read_data_mutations(Path(input.mutations))
        n_dropped_contig = len(raw) - len(df)
        n_before_dedup = len(df)
        df, n_dedup = dedupe_case_variants(df)
        hg19, hg38, n_unknown = split_by_build(df)
        pack_liftover_bed(hg19).to_csv(output.hg19_bed, sep="\t", index=False, header=False)
        hg38.to_csv(output.hg38_native, sep="\t", index=False)
        Path(output.drop_counts).write_text(json.dumps({
            "variants_total_raw": len(raw),
            "dropped_non_canonical_contig": n_dropped_contig,
            "dropped_low_depth": 0,
            "variants_before_dedup": n_before_dedup,
            "variants_deduped": n_dedup,
            "hg19_rows_for_liftover": len(hg19),
            "hg38_native_rows_passthrough": len(hg38),
            "dropped_unknown_ncbi_build": n_unknown,
        }, indent=2) + "\n")


rule dlbcl_duke_2017_liftover_mutations:
    group: "dlbcl_duke_2017"
    input:
        bed=f"{OUT}/dlbcl_duke_2017/mutations_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=temp(f"{OUT}/dlbcl_duke_2017/mutations_hg38_lifted.bed"),
        unmapped=f"{OUT}/dlbcl_duke_2017/mutations_unmapped.bed",
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


rule dlbcl_duke_2017_mutations_tsv:
    """Combine the lifted GRCh37 calls with the 1 native-GRCh38 call."""
    group: "dlbcl_duke_2017"
    input:
        lifted=f"{OUT}/dlbcl_duke_2017/mutations_hg38_lifted.bed",
        native=f"{OUT}/dlbcl_duke_2017/mutations_hg38_native.tsv",
    output:
        temp(f"{OUT}/dlbcl_duke_2017/mutations_unvalidated.tsv"),
    run:
        from cancer_mutation_atlas.cbioportal_prep import unpack_liftover_bed

        bed = pd.read_csv(
            input.lifted, sep="\t", header=None,
            names=["contig", "start0", "end", "name"],
        )
        lifted = unpack_liftover_bed(bed)
        native = pd.read_csv(input.native, sep="\t", dtype=str)
        cols = ["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]
        pd.concat([lifted[cols], native[cols]], ignore_index=True).to_csv(
            output[0], sep="\t", index=False,
        )


rule dlbcl_duke_2017_validate_refs:
    group: "dlbcl_duke_2017"
    input:
        tsv=f"{OUT}/dlbcl_duke_2017/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/dlbcl_duke_2017/mutations.tsv",
        stats=f"{OUT}/dlbcl_duke_2017/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study dlbcl_duke_2017"


rule dlbcl_duke_2017_coverage_panel:
    """Fetch native-hg38 Agilent V5 and apply the shared target padding."""
    group: "dlbcl_duke_2017"
    output:
        bed_gz=f"{OUT}/resources/panels/agilent_v5.hg38.bed.gz",
        manifest=f"{OUT}/dlbcl_duke_2017/coverage_panel_manifest.json",
    params:
        pad=COVERAGE_PAD_BP,
    shell:
        "uv run {SCRIPTS}/fetch_cbioportal_panel_beds.py {OUT}/resources/panels"
        " --only agilent_v5 --pad {params.pad} --manifest {output.manifest}"


rule dlbcl_duke_2017_coverage:
    input:
        f"{OUT}/resources/panels/agilent_v5.hg38.bed.gz",
    output:
        f"{OUT}/dlbcl_duke_2017/coverage.bed",
    shell:
        "gunzip -c {input} > {output}"


rule dlbcl_duke_2017_prep_stats:
    input:
        drops=f"{OUT}/dlbcl_duke_2017/mutations_drop_counts.json",
        unmapped=f"{OUT}/dlbcl_duke_2017/mutations_unmapped.bed",
        ref_validation=f"{OUT}/dlbcl_duke_2017/ref_validation_stats.json",
        mutations=f"{OUT}/dlbcl_duke_2017/mutations.tsv",
        samples=f"{OUT}/dlbcl_duke_2017/samples.tsv",
        download_manifest=f"{DLBCL_DUKE_2017_DATA_DIR}/download_manifest.json",
    output:
        f"{OUT}/dlbcl_duke_2017/prep_stats.json",
    run:
        import json

        from cancer_mutation_atlas.io import write_prep_stats
        from cancer_mutation_atlas.model import StudyPrepStats

        drops = json.loads(Path(input.drops).read_text())
        ref_dropped = json.loads(Path(input.ref_validation).read_text()).get("dropped", 0)
        dl = json.loads(Path(input.download_manifest).read_text())
        n_unmapped = sum(
            1 for line in open(input.unmapped) if line.strip() and not line.startswith("#")
        )
        reasons = {
            key: value for key, value in {
                "non_canonical_contig": drops["dropped_non_canonical_contig"],
                "duplicate_variant_in_source": drops["variants_deduped"],
                "unknown_ncbi_build": drops["dropped_unknown_ncbi_build"],
                "liftover_unmapped": n_unmapped,
                "ref_allele_mismatch": ref_dropped,
            }.items() if value
        }
        write_prep_stats(output[0], StudyPrepStats(
            study="dlbcl_duke_2017",
            input_mutation_records=drops["variants_total_raw"],
            output_mutation_records=len(pd.read_csv(input.mutations, sep="\t")),
            dropped_mutation_records=reasons,
            input_samples=dl["n_samples"],
            output_samples=len(pd.read_csv(input.samples, sep="\t")),
            dropped_samples={},
            sample_warnings={},
        ))
