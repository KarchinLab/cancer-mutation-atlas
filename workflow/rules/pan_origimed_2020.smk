# pan_origimed_2020: tumour-only OrigiMed CSYS 450-gene pan-cancer panel

rule pan_origimed_2020_download:
    """Fetch all profiled cases and the two reviewed OncoTree input fields."""
    group: "pan_origimed_2020"
    output:
        mutations=f"{PAN_ORIGIMED_2020_DATA_DIR}/data_mutations.txt",
        clinical=f"{PAN_ORIGIMED_2020_DATA_DIR}/data_clinical_sample.txt",
        manifest=f"{PAN_ORIGIMED_2020_DATA_DIR}/download_manifest.json",
    shell:
        "uv run {SCRIPTS}/cbioportal_download.py pan_origimed_2020 {PAN_ORIGIMED_2020_DATA_DIR}"
        " --clinical-attribute CANCER_TYPE"
        " --clinical-attribute CANCER_TYPE_DETAILED"
        " --manifest {output.manifest}"


rule pan_origimed_2020_samples:
    """Apply the human-approved pan-cancer OncoTree crosswalk to every case."""
    group: "pan_origimed_2020"
    input:
        clinical=f"{PAN_ORIGIMED_2020_DATA_DIR}/data_clinical_sample.txt",
        mapping=ancient(f"{workflow.basedir}/oncotree_mapping.pan_origimed_2020.csv"),
    output:
        f"{OUT}/pan_origimed_2020/samples.tsv",
    run:
        from cancer_mutation_atlas.cbioportal_prep import map_oncotree_from_clinical

        clinical = pd.read_csv(input.clinical, sep="\t", comment="#", dtype=str)
        mapping = pd.read_csv(input.mapping, dtype=str).rename(
            columns={"recommended_code": "oncotree_code"},
        )
        codes = map_oncotree_from_clinical(
            clinical, mapping,
            diagnosis_col="CANCER_TYPE_DETAILED", context_col="CANCER_TYPE",
        )
        pd.DataFrame({
            "sample": clinical["SAMPLE_ID"],
            "patient": clinical["PATIENT_ID"],
            "oncotree": codes,
            "study": "pan_origimed_2020",
        }).to_csv(output[0], sep="\t", index=False)


rule pan_origimed_2020_mutations_prep:
    """Filter calls and split each row by NCBI_Build before liftOver."""
    group: "pan_origimed_2020"
    input:
        mutations=f"{PAN_ORIGIMED_2020_DATA_DIR}/data_mutations.txt",
    output:
        hg19_bed=temp(f"{OUT}/pan_origimed_2020/mutations_hg19.bed"),
        hg38_native=temp(f"{OUT}/pan_origimed_2020/mutations_hg38_native.tsv"),
        drop_counts=f"{OUT}/pan_origimed_2020/mutations_drop_counts.json",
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


rule pan_origimed_2020_liftover_mutations:
    group: "pan_origimed_2020"
    input:
        bed=f"{OUT}/pan_origimed_2020/mutations_hg19.bed",
        chain=LIFTOVER_CHAIN,
    output:
        mapped=temp(f"{OUT}/pan_origimed_2020/mutations_hg38_lifted.bed"),
        unmapped=f"{OUT}/pan_origimed_2020/mutations_unmapped.bed",
    shell:
        "{LIFTOVER_BIN} {input.bed} {input.chain} {output.mapped} {output.unmapped}"


rule pan_origimed_2020_mutations_tsv:
    """Combine lifted GRCh37 calls with the three native-GRCh38 calls."""
    group: "pan_origimed_2020"
    input:
        lifted=f"{OUT}/pan_origimed_2020/mutations_hg38_lifted.bed",
        native=f"{OUT}/pan_origimed_2020/mutations_hg38_native.tsv",
    output:
        temp(f"{OUT}/pan_origimed_2020/mutations_unvalidated.tsv"),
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


rule pan_origimed_2020_validate_refs:
    group: "pan_origimed_2020"
    input:
        tsv=f"{OUT}/pan_origimed_2020/mutations_unvalidated.tsv",
        fasta=REFERENCE_FASTA,
    output:
        tsv=f"{OUT}/pan_origimed_2020/mutations.tsv",
        stats=f"{OUT}/pan_origimed_2020/ref_validation_stats.json",
    shell:
        "cma validate-refs --input {input.tsv} --fasta {input.fasta}"
        " --output {output.tsv} --stats {output.stats} --study pan_origimed_2020"


rule pan_origimed_2020_coverage_panel:
    """Reconstruct the padded native-hg38 coding-exon denominator.

    This is not the assay design: it cannot represent selected rearrangement
    introns or promoter targets, and RefSeq Select loses some multi-isoform CDS.
    See notes/2026-08-25-cbioportal-panel-coverage.md, Calibration.
    """
    group: "pan_origimed_2020"
    output:
        bed_gz=f"{OUT}/resources/panels/pan_origimed_2020_panel.hg38.bed.gz",
        manifest=f"{OUT}/pan_origimed_2020/coverage_panel_manifest.json",
    params:
        pad=COVERAGE_PAD_BP,
    shell:
        "uv run {SCRIPTS}/panel_to_hg38_bed.py {OUT}/resources/panels"
        " --only pan_origimed_2020_panel --pad {params.pad}"
        " --manifest {output.manifest}"


rule pan_origimed_2020_coverage:
    input:
        f"{OUT}/resources/panels/pan_origimed_2020_panel.hg38.bed.gz",
    output:
        f"{OUT}/pan_origimed_2020/coverage.bed",
    shell:
        "gunzip -c {input} > {output}"


rule pan_origimed_2020_prep_stats:
    input:
        drops=f"{OUT}/pan_origimed_2020/mutations_drop_counts.json",
        unmapped=f"{OUT}/pan_origimed_2020/mutations_unmapped.bed",
        ref_validation=f"{OUT}/pan_origimed_2020/ref_validation_stats.json",
        mutations=f"{OUT}/pan_origimed_2020/mutations.tsv",
        samples=f"{OUT}/pan_origimed_2020/samples.tsv",
        download_manifest=f"{PAN_ORIGIMED_2020_DATA_DIR}/download_manifest.json",
    output:
        f"{OUT}/pan_origimed_2020/prep_stats.json",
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
        write_prep_stats(output[0], StudyPrepStats(
            study="pan_origimed_2020",
            input_mutation_records=drops["variants_total_raw"],
            output_mutation_records=len(pd.read_csv(input.mutations, sep="\t")),
            dropped_mutation_records=reasons,
            input_samples=dl["n_samples"],
            output_samples=len(pd.read_csv(input.samples, sep="\t")),
            dropped_samples={},
            sample_warnings={},
        ))
