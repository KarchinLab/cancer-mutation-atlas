# cll_broad_2022: cBioPortal, matched tumour-normal WES/WGS, Broad ICE coverage

rule cll_broad_2022_download:
    """Fetch only the 1,075 samples in cBioPortal's mutation-data cohort.

    The study's all-cases list has 1,154 clinical samples, including cases that
    are not in the WES/WGS cohort.  Selecting the mutation-data list keeps those
    extra clinical registrations out of the prevalence denominator.
    """
    group: "cll_broad_2022"
    output:
        mutations=f"{CLL_BROAD_2022_DATA_DIR}/data_mutations.txt",
        clinical=f"{CLL_BROAD_2022_DATA_DIR}/data_clinical_sample.txt",
        manifest=f"{CLL_BROAD_2022_DATA_DIR}/download_manifest.json",
    shell:
        "uv run {SCRIPTS}/cbioportal_download.py cll_broad_2022 {CLL_BROAD_2022_DATA_DIR}"
        " --sample-list-category all_cases_with_mutation_data"
        " --manifest {output.manifest}"


rule cll_broad_2022_samples:
    """Pass through sample-level OncoTree and source patient identifiers."""
    group: "cll_broad_2022"
    input:
        f"{CLL_BROAD_2022_DATA_DIR}/data_clinical_sample.txt",
    output:
        f"{OUT}/cll_broad_2022/samples.tsv",
    run:
        from cancer_mutation_atlas.cbioportal_prep import read_data_clinical_sample

        df = read_data_clinical_sample(Path(input[0]))
        pd.DataFrame({
            "sample": df["sample"],
            "patient": df["patient"],
            "oncotree": df["oncotree"],
            "study": "cll_broad_2022",
        }).to_csv(output[0], sep="\t", index=False)


rule cll_broad_2022_mutations_prep:
    """Filter the audited GRCh37 calls and pack them for liftOver.

    The live ingest audit found 55 NOTCH1 records in 54 samples among 30,238
    total records.  That ordinary cohort prevalence confirms the paper's
    separate 293-sample NOTCH1-3'UTR assay is absent from this REST profile;
    no locus-specific calls therefore need removal or special coverage.
    """
    group: "cll_broad_2022"
    input:
        f"{CLL_BROAD_2022_DATA_DIR}/data_mutations.txt",
    output:
        bed=temp(f"{OUT}/cll_broad_2022/mutations_hg19.bed"),
        drop_counts=f"{OUT}/cll_broad_2022/mutations_drop_counts.json",
    params:
        min_tumor_ad=_MIN_TUMOR_AD,
    run:
        import json

        from cancer_mutation_atlas.artifact_filter import dedupe_case_variants, min_alt_depth_mask
        from cancer_mutation_atlas.cbioportal_prep import pack_liftover_bed, read_data_mutations, split_by_build

        raw = pd.read_csv(input[0], sep="\t", dtype=str)
        df = read_data_mutations(Path(input[0]))
        n_dropped_contig = len(raw) - len(df)
        keep = min_alt_depth_mask(df["alt_depth"], params.min_tumor_ad)
        n_low_depth = int((~keep).sum())
        df = df[keep]
        n_before_dedup = len(df)
        df, n_dedup = dedupe_case_variants(df)
        hg19, hg38, n_unknown = split_by_build(df)
        if len(hg38):
            raise ValueError(
                f"cll_broad_2022 unexpectedly contains {len(hg38)} GRCh38 row(s); "
                "the audited cBioPortal profile is entirely GRCh37"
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


rule cll_broad_2022_liftover_mutations:
    group: "cll_broad_2022"
    input:
        bed=f"{OUT}/cll_broad_2022/mutations_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=temp(f"{OUT}/cll_broad_2022/mutations_hg38.bed"),
        unmapped=f"{OUT}/cll_broad_2022/mutations_unmapped.bed",
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


rule cll_broad_2022_mutations_tsv:
    group: "cll_broad_2022"
    input:
        f"{OUT}/cll_broad_2022/mutations_hg38.bed",
    output:
        temp(f"{OUT}/cll_broad_2022/mutations_unvalidated.tsv"),
    run:
        from cancer_mutation_atlas.cbioportal_prep import unpack_liftover_bed

        bed = pd.read_csv(
            input[0], sep="\t", header=None, names=["contig", "start0", "end", "name"],
        )
        unpack_liftover_bed(bed).to_csv(output[0], sep="\t", index=False)


rule cll_broad_2022_validate_refs:
    group: "cll_broad_2022"
    input:
        tsv=f"{OUT}/cll_broad_2022/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/cll_broad_2022/mutations.tsv",
        stats=f"{OUT}/cll_broad_2022/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study cll_broad_2022"


rule cll_broad_2022_coverage_panel:
    """Fetch native-hg38 Broad ICE and apply the shared target padding."""
    group: "cll_broad_2022"
    output:
        bed_gz=f"{OUT}/resources/panels/broad_ice_exome.hg38.bed.gz",
        manifest=f"{OUT}/cll_broad_2022/coverage_panel_manifest.json",
    params:
        pad=COVERAGE_PAD_BP,
    shell:
        "uv run {SCRIPTS}/fetch_cbioportal_panel_beds.py {OUT}/resources/panels"
        " --only broad_ice_exome --pad {params.pad} --manifest {output.manifest}"


rule cll_broad_2022_coverage:
    input:
        f"{OUT}/resources/panels/broad_ice_exome.hg38.bed.gz",
    output:
        f"{OUT}/cll_broad_2022/coverage.bed",
    shell:
        "gunzip -c {input} > {output}"


rule cll_broad_2022_prep_stats:
    input:
        drops=f"{OUT}/cll_broad_2022/mutations_drop_counts.json",
        unmapped=f"{OUT}/cll_broad_2022/mutations_unmapped.bed",
        ref_validation=f"{OUT}/cll_broad_2022/ref_validation_stats.json",
        mutations=f"{OUT}/cll_broad_2022/mutations.tsv",
        samples=f"{OUT}/cll_broad_2022/samples.tsv",
        download_manifest=f"{CLL_BROAD_2022_DATA_DIR}/download_manifest.json",
    output:
        f"{OUT}/cll_broad_2022/prep_stats.json",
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
                "low_alt_depth": drops["dropped_low_depth"],
                "duplicate_variant_in_source": drops["variants_deduped"],
                "unknown_ncbi_build": drops["dropped_unknown_ncbi_build"],
                "liftover_unmapped": n_unmapped,
                "ref_allele_mismatch": ref_dropped,
            }.items() if value
        }
        warnings = {}
        if n_missing := dl.get("n_samples_without_oncotree_code", 0):
            warnings["missing_oncotree_code"] = n_missing
        write_prep_stats(output[0], StudyPrepStats(
            study="cll_broad_2022",
            input_mutation_records=drops["variants_total_raw"],
            output_mutation_records=len(pd.read_csv(input.mutations, sep="\t")),
            dropped_mutation_records=reasons,
            input_samples=dl["n_samples"],
            output_samples=len(pd.read_csv(input.samples, sep="\t")),
            dropped_samples={},
            sample_warnings=warnings,
        ))
