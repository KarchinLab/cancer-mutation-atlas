# Study 8: mds_iwg_2022 (cBioPortal, tumour-only IWG-PM targeted panel)

rule mds_iwg_2022_download:
    """Fetch mutation data plus the two reviewed OncoTree input attributes."""
    group: "mds_iwg_2022"
    output:
        mutations=f"{MDS_IWG_2022_DATA_DIR}/data_mutations.txt",
        clinical=f"{MDS_IWG_2022_DATA_DIR}/data_clinical_sample.txt",
        manifest=f"{MDS_IWG_2022_DATA_DIR}/download_manifest.json",
    shell:
        "uv run {SCRIPTS}/cbioportal_download.py mds_iwg_2022 {MDS_IWG_2022_DATA_DIR}"
        " --clinical-attribute WHO_2016 --clinical-attribute MDS_TYPE"
        " --manifest {output.manifest}"


rule mds_iwg_2022_samples:
    """Map reviewed WHO 2016/MDS type pairs onto OncoTree codes.

    The source has neither ONCOTREE_CODE nor CANCER_TYPE. The CSV is a
    checked-in extraction of the human-reviewed recommended_code column in
    the mds_iwg_2022 sheet of CMA Cancer Type Mappings.crosswalk.xlsx.
    """
    group: "mds_iwg_2022"
    input:
        clinical=f"{MDS_IWG_2022_DATA_DIR}/data_clinical_sample.txt",
        mapping=ancient(f"{workflow.basedir}/oncotree_mapping.MDS_IWG.csv"),
    output:
        f"{OUT}/mds_iwg_2022/samples.tsv",
    run:
        from cancer_mutation_atlas.cbioportal_prep import map_oncotree_from_clinical

        clinical = pd.read_csv(input.clinical, sep="\t", comment="#", dtype=str)
        mapping = pd.read_csv(input.mapping, dtype=str).rename(
            columns={"recommended_code": "oncotree_code"},
        )
        # 87/3323 live samples have no WHO_2016 value. They cannot be subtype-
        # mapped, so use the study's own cancerTypeId "mds" at its matching
        # OncoTree parent. Any *present* but unreviewed subtype/context remains
        # a hard error in map_oncotree_from_clinical.
        has_who = clinical["WHO_2016"].fillna("").str.strip().ne("")
        codes = pd.Series("MDS", index=clinical.index, dtype=str)
        codes.loc[has_who] = map_oncotree_from_clinical(
            clinical.loc[has_who].reset_index(drop=True), mapping,
            diagnosis_col="WHO_2016", context_col="MDS_TYPE",
        ).to_numpy()
        pd.DataFrame({
            "sample": clinical["SAMPLE_ID"],
            "patient": clinical["PATIENT_ID"],
            "oncotree": codes,
            "study": "mds_iwg_2022",
        }).to_csv(output[0], sep="\t", index=False)


rule mds_iwg_2022_mutations_prep:
    """Parse GRCh37 MAF rows, apply the shared depth floor, and pack liftOver BED."""
    group: "mds_iwg_2022"
    input:
        mutations=f"{MDS_IWG_2022_DATA_DIR}/data_mutations.txt",
    output:
        bed=temp(f"{OUT}/mds_iwg_2022/mutations_hg19.bed"),
        drop_counts=f"{OUT}/mds_iwg_2022/mutations_drop_counts.json",
    params:
        min_tumor_ad=_MIN_TUMOR_AD,
    run:
        import json
        from cancer_mutation_atlas.artifact_filter import dedupe_case_variants, min_alt_depth_mask
        from cancer_mutation_atlas.cbioportal_prep import pack_liftover_bed, read_data_mutations, split_by_build

        raw = pd.read_csv(input.mutations, sep="\t", dtype=str)
        df = read_data_mutations(Path(input.mutations))
        n_dropped_contig = len(raw) - len(df)
        keep = min_alt_depth_mask(df["alt_depth"], params.min_tumor_ad)
        n_low_depth = int((~keep).sum())
        df = df[keep]
        n_before_dedup = len(df)
        df, n_dedup = dedupe_case_variants(df)
        hg19, hg38, n_unknown = split_by_build(df)
        if len(hg38):
            raise ValueError(
                f"mds_iwg_2022 unexpectedly contains {len(hg38)} GRCh38 row(s); "
                "the audited source is entirely GRCh37"
            )
        pack_liftover_bed(hg19).to_csv(output.bed, sep="\t", index=False, header=False)
        Path(output.drop_counts).write_text(json.dumps({
            "variants_total_raw": len(raw),
            "dropped_non_canonical_contig": n_dropped_contig,
            "dropped_low_depth": n_low_depth,
            "variants_before_dedup": n_before_dedup,
            "variants_deduped": n_dedup,
            "hg19_rows_for_liftover": len(hg19),
            "dropped_unknown_ncbi_build": n_unknown,
        }, indent=2) + "\n")


rule mds_iwg_2022_liftover_mutations:
    group: "mds_iwg_2022"
    input:
        bed=f"{OUT}/mds_iwg_2022/mutations_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=temp(f"{OUT}/mds_iwg_2022/mutations_hg38.bed"),
        unmapped=f"{OUT}/mds_iwg_2022/mutations_unmapped.bed",
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


rule mds_iwg_2022_mutations_tsv:
    group: "mds_iwg_2022"
    input:
        f"{OUT}/mds_iwg_2022/mutations_hg38.bed",
    output:
        temp(f"{OUT}/mds_iwg_2022/mutations_unvalidated.tsv"),
    run:
        from cancer_mutation_atlas.cbioportal_prep import unpack_liftover_bed

        bed = pd.read_csv(
            input[0], sep="\t", header=None, names=["contig", "start0", "end", "name"],
        )
        unpack_liftover_bed(bed).to_csv(output[0], sep="\t", index=False)


rule mds_iwg_2022_validate_refs:
    group: "mds_iwg_2022"
    input:
        tsv=f"{OUT}/mds_iwg_2022/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/mds_iwg_2022/mutations.tsv",
        stats=f"{OUT}/mds_iwg_2022/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study mds_iwg_2022"


rule mds_iwg_2022_coverage_panel:
    """Build padded genes-only coverage; no MAF call uses non-gene assay tiles."""
    group: "mds_iwg_2022"
    input:
        liftover=ancient(LIFTOVER_BIN),
        chain=ancient(LIFTOVER_CHAIN),
    output:
        bed_gz=f"{OUT}/resources/panels/mds_iwg_pm.genes_only.hg38.bed.gz",
        manifest=f"{OUT}/mds_iwg_2022/coverage_panel_manifest.json",
    params:
        pad=COVERAGE_PAD_BP,
    shell:
        "uv run {SCRIPTS}/fetch_cbioportal_panel_beds.py {OUT}/resources/panels"
        " --only mds_iwg_pm.genes_only --pad {params.pad}"
        " --liftover {input.liftover} --chain {input.chain}"
        " --manifest {output.manifest}"


rule mds_iwg_2022_coverage:
    input:
        f"{OUT}/resources/panels/mds_iwg_pm.genes_only.hg38.bed.gz",
    output:
        f"{OUT}/mds_iwg_2022/coverage.bed",
    shell:
        "gunzip -c {input} > {output}"


rule mds_iwg_2022_prep_stats:
    input:
        drops=f"{OUT}/mds_iwg_2022/mutations_drop_counts.json",
        unmapped=f"{OUT}/mds_iwg_2022/mutations_unmapped.bed",
        ref_validation=f"{OUT}/mds_iwg_2022/ref_validation_stats.json",
        mutations=f"{OUT}/mds_iwg_2022/mutations.tsv",
        samples=f"{OUT}/mds_iwg_2022/samples.tsv",
        download_manifest=f"{MDS_IWG_2022_DATA_DIR}/download_manifest.json",
    output:
        f"{OUT}/mds_iwg_2022/prep_stats.json",
    run:
        import json
        from cancer_mutation_atlas.io import write_prep_stats
        from cancer_mutation_atlas.model import StudyPrepStats

        drops = json.loads(Path(input.drops).read_text())
        ref_dropped = json.loads(Path(input.ref_validation).read_text()).get("dropped", 0)
        dl = json.loads(Path(input.download_manifest).read_text())
        n_unmapped = sum(1 for line in open(input.unmapped) if line.strip() and not line.startswith("#"))
        reasons = {
            key: value for key, value in {
                "non_canonical_contig": drops["dropped_non_canonical_contig"],
                "low_alt_depth": drops["dropped_low_depth"],
                "duplicate_variant_in_source": drops["variants_deduped"],
                "unknown_ncbi_build": drops["dropped_unknown_ncbi_build"],
                "liftover_unmapped": n_unmapped,
                "ref_allele_mismatch": ref_dropped,
            }.items() if value
        }
        write_prep_stats(output[0], StudyPrepStats(
            study="mds_iwg_2022",
            input_mutation_records=drops["variants_total_raw"],
            output_mutation_records=len(pd.read_csv(input.mutations, sep="\t")),
            dropped_mutation_records=reasons,
            input_samples=dl["n_samples"],
            output_samples=len(pd.read_csv(input.samples, sep="\t")),
            dropped_samples={},
            sample_warnings={},
        ))
