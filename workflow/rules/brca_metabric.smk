# brca_metabric: cBioPortal METABRIC 173-gene targeted breast cohort

rule brca_metabric_download:
    """Download the 2,433 mutation-profiled cases and verify METABRIC_173.

    cBioPortal registers 2,509 cases, but 76 have no gene-panel assignment.
    Requiring the authoritative assignment explicitly excludes those cases from
    both mutations and clinical samples rather than silently giving them the
    reconstructed panel denominator.
    """
    group: "brca_metabric"
    output:
        mutations=f"{BRCA_METABRIC_DATA_DIR}/data_mutations.txt",
        clinical=f"{BRCA_METABRIC_DATA_DIR}/data_clinical_sample.txt",
        manifest=f"{BRCA_METABRIC_DATA_DIR}/download_manifest.json",
    shell:
        "uv run {SCRIPTS}/cbioportal_download.py brca_metabric {BRCA_METABRIC_DATA_DIR}"
        " --sample-list-category all_cases_with_mutation_data"
        " --require-gene-panel METABRIC_173 --manifest {output.manifest}"


rule brca_metabric_samples:
    """Pass through sample-level OncoTree and source patient identifiers."""
    group: "brca_metabric"
    input:
        f"{BRCA_METABRIC_DATA_DIR}/data_clinical_sample.txt",
    output:
        f"{OUT}/brca_metabric/samples.tsv",
    run:
        from cancer_mutation_atlas.cbioportal_prep import read_data_clinical_sample

        df = read_data_clinical_sample(Path(input[0]))
        pd.DataFrame({
            "sample": df["sample"],
            "patient": df["patient"],
            "oncotree": df["oncotree"],
            "study": "brca_metabric",
        }).to_csv(output[0], sep="\t", index=False)


rule brca_metabric_mutations_prep:
    """Apply shared call filters and split on each row's NCBI_Build."""
    group: "brca_metabric"
    input:
        f"{BRCA_METABRIC_DATA_DIR}/data_mutations.txt",
    output:
        hg19_bed=temp(f"{OUT}/brca_metabric/mutations_hg19.bed"),
        hg38_native=temp(f"{OUT}/brca_metabric/mutations_hg38_native.tsv"),
        drop_counts=f"{OUT}/brca_metabric/mutations_drop_counts.json",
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
        pack_liftover_bed(hg19).to_csv(output.hg19_bed, sep="\t", index=False, header=False)
        hg38.to_csv(output.hg38_native, sep="\t", index=False)
        Path(output.drop_counts).write_text(json.dumps({
            "variants_total_raw": len(raw),
            "dropped_non_canonical_contig": n_dropped_contig,
            "dropped_low_depth": n_low_depth,
            "variants_before_dedup": n_before_dedup,
            "variants_deduped": n_dedup,
            "hg19_rows_for_liftover": len(hg19),
            "hg38_native_rows_passthrough": len(hg38),
            "dropped_unknown_ncbi_build": n_unknown,
        }, indent=2) + "\n")


rule brca_metabric_liftover_mutations:
    group: "brca_metabric"
    input:
        bed=f"{OUT}/brca_metabric/mutations_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=temp(f"{OUT}/brca_metabric/mutations_hg38_lifted.bed"),
        unmapped=f"{OUT}/brca_metabric/mutations_unmapped.bed",
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


rule brca_metabric_mutations_tsv:
    """Combine lifted GRCh37 rows with the native GRCh38 rows."""
    group: "brca_metabric"
    input:
        lifted=f"{OUT}/brca_metabric/mutations_hg38_lifted.bed",
        native=f"{OUT}/brca_metabric/mutations_hg38_native.tsv",
    output:
        temp(f"{OUT}/brca_metabric/mutations_unvalidated.tsv"),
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


rule brca_metabric_validate_refs:
    group: "brca_metabric"
    input:
        tsv=f"{OUT}/brca_metabric/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/brca_metabric/mutations.tsv",
        stats=f"{OUT}/brca_metabric/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study brca_metabric"


rule brca_metabric_coverage_panel:
    """Rebuild METABRIC_173 CDS coverage natively in hg38 at shared padding."""
    group: "brca_metabric"
    output:
        bed_gz=f"{OUT}/resources/panels/METABRIC_173.hg38.bed.gz",
        manifest=f"{OUT}/brca_metabric/coverage_panel_manifest.json",
    params:
        pad=COVERAGE_PAD_BP,
    shell:
        "uv run {SCRIPTS}/panel_to_hg38_bed.py {OUT}/resources/panels"
        " --only METABRIC_173 --pad {params.pad} --manifest {output.manifest}"


rule brca_metabric_coverage:
    input:
        f"{OUT}/resources/panels/METABRIC_173.hg38.bed.gz",
    output:
        f"{OUT}/brca_metabric/coverage.bed",
    shell:
        "gunzip -c {input} > {output}"


rule brca_metabric_prep_stats:
    input:
        drops=f"{OUT}/brca_metabric/mutations_drop_counts.json",
        unmapped=f"{OUT}/brca_metabric/mutations_unmapped.bed",
        ref_validation=f"{OUT}/brca_metabric/ref_validation_stats.json",
        mutations=f"{OUT}/brca_metabric/mutations.tsv",
        samples=f"{OUT}/brca_metabric/samples.tsv",
        download_manifest=f"{BRCA_METABRIC_DATA_DIR}/download_manifest.json",
    output:
        f"{OUT}/brca_metabric/prep_stats.json",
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
        sample_drops = {}
        if n := dl.get("n_samples_dropped_gene_panel", 0):
            sample_drops["not_assigned_METABRIC_173"] = n
        elif n := dl.get("n_samples_excluded_sample_list", 0):
            sample_drops["not_in_mutation_profile"] = n
        warnings = {}
        if n := dl.get("n_samples_without_oncotree_code", 0):
            warnings["missing_oncotree_code"] = n
        write_prep_stats(output[0], StudyPrepStats(
            study="brca_metabric",
            input_mutation_records=drops["variants_total_raw"],
            output_mutation_records=len(pd.read_csv(input.mutations, sep="\t")),
            dropped_mutation_records=reasons,
            input_samples=dl.get("n_samples_before_selection", dl["n_samples"]),
            output_samples=len(pd.read_csv(input.samples, sep="\t")),
            dropped_samples=sample_drops,
            sample_warnings=warnings,
        ))
