"""Command-line interface for the Cancer Mutation Atlas."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from cancer_mutation_atlas.collate import collate, compute_atlas_stats, load_studies
from cancer_mutation_atlas.io import (
    compute_liftover_stats,
    read_atlas_stats,
    read_dropout_stats,
    read_germline_filter_stats,
    read_liftover_stats,
    read_oncotree_codes,
    read_patient_coverage,
    read_prep_stats,
    read_ref_validation_stats,
    write_atlas_stats,
    write_dropout_stats,
    write_germline_filter_stats,
    write_liftover_stats,
    write_oc_input,
    write_output,
    write_parquet_oncotree,
    write_parquet_per_patient,
    write_parquet_study,
    write_patient_coverage,
    write_uncovered,
)
from cancer_mutation_atlas.vcf import vcfs_to_mutations

logger = logging.getLogger(__name__)


def _cmd_collate(args: argparse.Namespace) -> None:
    valid_codes = None
    if args.oncotree_codes:
        valid_codes = read_oncotree_codes(args.oncotree_codes)
        logger.info("Loaded %d valid OncoTree codes from %s", len(valid_codes), args.oncotree_codes)

    logger.info("Loading studies from %s", args.manifest)
    itc, mutations, excluded_oncotree, excluded_sample_ids, collapse_stats = load_studies(
        args.manifest,
        valid_codes,
        exclude_multi_oncotree_patients=args.exclude_multi_oncotree_patients,
    )

    rows, uncovered, dropout_stats, patient_rows, patient_coverage = collate(
        itc, mutations, excluded_oncotree, excluded_sample_ids, collapse_stats
    )
    logger.info("Collated %d unique variants (%d uncovered)", len(rows), len(uncovered))

    write_output(args.output, rows)
    logger.info("Wrote output to %s", args.output)

    if args.uncovered:
        # A requested output is part of the CLI contract even when it contains
        # only the header. Snakemake declares this path and correctly treats a
        # missing zero-row file as a failed job.
        write_uncovered(args.uncovered, uncovered)
        logger.info("Wrote %d uncovered variants to %s", len(uncovered), args.uncovered)
    elif uncovered:
        logger.warning(
            "%d variants had no carriers within any coverage region (use --uncovered to save them)",
            len(uncovered),
        )

    if args.dropout_stats:
        write_dropout_stats(args.dropout_stats, dropout_stats)
        logger.info("Wrote collation dropout stats to %s", args.dropout_stats)

    if args.patient_coverage:
        write_patient_coverage(args.patient_coverage, patient_coverage)
        logger.info(
            "Wrote patient coverage records (%d patient units) to %s",
            len(patient_coverage),
            args.patient_coverage,
        )

    if args.parquet_oncotree:
        write_parquet_oncotree(args.parquet_oncotree, rows)
        logger.info("Wrote oncotree parquet to %s", args.parquet_oncotree)

    if args.parquet_study:
        write_parquet_study(args.parquet_study, rows)
        logger.info("Wrote study parquet to %s", args.parquet_study)

    if args.parquet_per_patient:
        write_parquet_per_patient(args.parquet_per_patient, patient_rows)
        logger.info(
            "Wrote per-patient parquet to %s (%d rows)", args.parquet_per_patient, len(patient_rows)
        )

    if args.opencravat_coverage:
        from cancer_mutation_atlas.opencravat import write_coverage_database

        n_rows = write_coverage_database(args.opencravat_coverage, itc)
        logger.info(
            "Wrote %d direct aggregate coverage rows to %s",
            n_rows,
            args.opencravat_coverage,
        )


def _cmd_build_opencravat_db(args: argparse.Namespace) -> None:
    from cancer_mutation_atlas.opencravat import build_database

    n_rows = build_database(
        args.output,
        args.parquet_oncotree,
        args.coverage_database,
        args.oc_annotations,
        args.reference_fasta,
    )
    logger.info("Wrote %d direct variant-count rows to %s", n_rows, args.output)


def _cmd_compute_atlas_stats(args: argparse.Namespace) -> None:
    from collections import Counter

    import pyarrow.parquet as pq

    from cancer_mutation_atlas.io import read_output

    rows = read_output(args.atlas)
    logger.info("Loaded %d filtered variants from %s", len(rows), args.atlas)

    patient_coverage = read_patient_coverage(args.patient_coverage)
    logger.info(
        "Loaded coverage for %d patient units from %s",
        len(patient_coverage),
        args.patient_coverage,
    )

    dropout_stats = read_dropout_stats(args.dropout_stats)

    variant_annotations = None
    if args.oc_annotations:
        from cancer_mutation_atlas.germline import load_oc_gene_annotations

        variant_annotations = load_oc_gene_annotations(args.oc_annotations)
        logger.info(
            "Loaded gene/HGVS annotations for %d variants from %s",
            len(variant_annotations),
            args.oc_annotations,
        )

    # Build per-patient variant counts from the filtered per-patient parquet.
    # The unit key is (patient, oncotree): a patient with two cancer types is two
    # units with separate variant counts.
    table = pq.read_table(args.parquet_per_patient, columns=["patient", "oncotree"])
    patient_variant_counts: dict[tuple[str, str], int] = Counter(
        zip(table.column("patient").to_pylist(), table.column("oncotree").to_pylist())
    )
    logger.info(
        "Counted variants for %d patient units from %s",
        len(patient_variant_counts),
        args.parquet_per_patient,
    )

    atlas_stats = compute_atlas_stats(
        rows=rows,
        patient_coverage=patient_coverage,
        patient_variant_counts=patient_variant_counts,
        oncotree_patient_counts=dropout_stats.oncotree_patient_counts,
        patients_below_min_tmb_coverage=dropout_stats.patients_below_min_tmb_coverage,
        variant_annotations=variant_annotations,
    )

    write_atlas_stats(args.output, atlas_stats)
    logger.info("Wrote atlas stats to %s", args.output)


def _cmd_report(args: argparse.Namespace) -> None:
    from cancer_mutation_atlas.report import generate_report

    dropout_stats = read_dropout_stats(args.dropout_stats)
    atlas_stats = read_atlas_stats(args.atlas_stats)
    liftover = [read_liftover_stats(p) for p in (args.liftover_stats or [])]
    ref_val = [read_ref_validation_stats(p) for p in (args.ref_validation_stats or [])]
    gf_stats = (
        read_germline_filter_stats(args.germline_filter_stats)
        if args.germline_filter_stats
        else None
    )
    prep_stats = [read_prep_stats(p) for p in (args.prep_stats or [])]
    hotspot_qc = None
    artifact_rescued = None
    hotspot_inputs = [args.hotspot_audit, args.hotspot_atlas, args.hotspot_unfiltered,
                      args.hotspot_coverage, args.hotspot_oncotree]
    if any(hotspot_inputs):
        if not all(hotspot_inputs):
            raise ValueError("Hotspot QC requires audit, atlas, unfiltered atlas, coverage, and OncoTree")
        from cancer_mutation_atlas.hotspot_qc import evaluate_hotspots

        hotspot_qc = evaluate_hotspots(*hotspot_inputs, outcomes=args.hotspot_outcomes)
        from cancer_mutation_atlas.hotspot_qc import write_hotspot_supplements

        write_hotspot_supplements(hotspot_qc, args.output.parent)
    if args.hotspot_artifact_stats:
        import json

        artifact_rescued = sum(json.loads(p.read_text())["rows_rescued_hotspot"]
                               for p in args.hotspot_artifact_stats)
    generate_report(
        dropout_stats,
        atlas_stats,
        args.output,
        liftover_stats=liftover,
        ref_validation_stats=ref_val,
        germline_filter_stats=gf_stats,
        prep_stats=prep_stats,
        hotspot_qc=hotspot_qc,
        hotspot_artifact_rescued=artifact_rescued,
    )
    logger.info("Wrote QC report to %s", args.output)


def _cmd_validate_refs(args: argparse.Namespace) -> None:
    from cancer_mutation_atlas.ref_validation import validate_refs

    stats = validate_refs(args.input, args.fasta, args.output, args.stats, args.study)
    logger.info(
        "validate-refs %s: kept=%d rc_fixed=%d dropped=%d",
        args.study,
        stats.kept,
        stats.rc_fixed,
        stats.dropped,
    )


def _cmd_germline_filter(args: argparse.Namespace) -> None:
    from cancer_mutation_atlas.germline import (
        VariantKey,
        classify_variants,
        load_cancer_hotspots,
        load_pon_vcf,
        parse_oc_output,
    )
    from cancer_mutation_atlas.io import read_output

    rows = read_output(args.atlas)
    logger.info("Loaded %d variants from %s", len(rows), args.atlas)

    oc_data = parse_oc_output(args.oc_output)

    hotspots = load_cancer_hotspots(args.hotspots) if args.hotspots else frozenset()

    pon_gdc: frozenset = frozenset()
    pon_gatk: frozenset = frozenset()
    for pon_path in args.pon or []:
        if "gdc" in pon_path.name.lower():
            pon_gdc = pon_gdc | load_pon_vcf(pon_path)
        else:
            pon_gatk = pon_gatk | load_pon_vcf(pon_path)

    outcomes: dict[VariantKey, str] = {}
    retained, stats = classify_variants(
        rows,
        oc_data,
        hotspots=hotspots,
        pon_gdc=pon_gdc,
        pon_gatk=pon_gatk,
        af_threshold=args.af_threshold,
        hotspot_outcomes=outcomes,
    )

    if args.hotspot_outcomes:
        import csv

        args.hotspot_outcomes.parent.mkdir(parents=True, exist_ok=True)
        with args.hotspot_outcomes.open("w") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["contig", "start", "ref", "alt", "status"])
            writer.writerows((*key, status) for key, status in sorted(outcomes.items()))

    write_output(args.output, retained)
    logger.info("Wrote %d retained variants to %s", len(retained), args.output)

    if args.parquet_oncotree:
        write_parquet_oncotree(args.parquet_oncotree, retained)
    if args.parquet_study:
        write_parquet_study(args.parquet_study, retained)
    if args.parquet_per_patient and args.parquet_per_patient_in:
        from cancer_mutation_atlas.io import filter_parquet_per_patient

        retained_keys = {(r.contig, r.start, r.ref, r.alt) for r in retained}
        n = filter_parquet_per_patient(
            args.parquet_per_patient_in, args.parquet_per_patient, retained_keys
        )
        logger.info("Wrote %d per-patient rows to %s", n, args.parquet_per_patient)
    if args.stats:
        write_germline_filter_stats(args.stats, stats)
        logger.info("Wrote germline filter stats to %s", args.stats)


def _cmd_atlas_to_oc_input(args: argparse.Namespace) -> None:
    write_oc_input(args.atlas, args.output)
    logger.info("Wrote OpenCravat input to %s", args.output)


def _cmd_compute_liftover_stats(args: argparse.Namespace) -> None:
    stats = compute_liftover_stats(args.study, args.before, args.unmapped)
    write_liftover_stats(args.output, stats)
    logger.info(
        "Wrote liftover stats for %s to %s (%.2f%% bp lost)",
        args.study,
        args.output,
        stats.total_pct_lost,
    )


def _cmd_vcf2mutations(args: argparse.Namespace) -> None:
    vcf_paths = [Path(p) for p in args.vcfs]
    vcfs_to_mutations(vcf_paths, args.output, min_tumor_ad=args.min_tumor_ad)
    logger.info("Wrote mutations to %s", args.output)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Cancer Mutation Atlas tools.",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable debug logging.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    # collate subcommand
    p_collate = subparsers.add_parser(
        "collate",
        help="Aggregate mutation prevalence across studies.",
    )
    p_collate.add_argument(
        "--manifest",
        type=Path,
        required=True,
        help="Path to a manifest.json describing the input studies.",
    )
    p_collate.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Path for the output TSV file.",
    )
    p_collate.add_argument(
        "--uncovered",
        type=Path,
        default=None,
        help="Optional path for a TSV of variants whose carriers fall outside all coverage regions.",
    )
    p_collate.add_argument(
        "--oncotree-codes",
        type=Path,
        default=None,
        dest="oncotree_codes",
        help="Optional path to the MSK OncoTree taxonomy JSON. Samples whose "
        "OncoTree code is blank or not in the taxonomy are excluded from collation.",
    )
    p_collate.add_argument(
        "--dropout-stats",
        type=Path,
        default=None,
        dest="dropout_stats",
        help="Optional path for a JSON file of collation dropout/attrition statistics.",
    )
    p_collate.add_argument(
        "--patient-coverage",
        type=Path,
        default=None,
        dest="patient_coverage",
        help="Optional path for a JSON file of per-patient coverage records (used for post-filter TMB).",
    )
    p_collate.add_argument(
        "--exclude-multi-oncotree-patients",
        action="store_true",
        dest="exclude_multi_oncotree_patients",
        help="Drop patients whose samples carry more than one OncoTree code instead "
        "of emitting one unit per code.  Their frequency is reported either way, in "
        "the patient_collapse section of the dropout stats.",
    )
    p_collate.add_argument(
        "--parquet-oncotree",
        type=Path,
        default=None,
        dest="parquet_oncotree",
        help="Optional path for a parquet file with one row per variant+oncotree_type.",
    )
    p_collate.add_argument(
        "--parquet-study",
        type=Path,
        default=None,
        dest="parquet_study",
        help="Optional path for a parquet file with one row per variant+study.",
    )
    p_collate.add_argument(
        "--parquet-per-patient",
        type=Path,
        default=None,
        dest="parquet_per_patient",
        help="Optional path for a parquet file with one row per variant+patient unit (includes VAF).",
    )
    p_collate.add_argument(
        "--opencravat-coverage",
        type=Path,
        default=None,
        dest="opencravat_coverage",
        help="Optional aggregate coverage SQLite output for the OpenCRAVAT database builder.",
    )
    p_collate.set_defaults(func=_cmd_collate)

    p_ocdb = subparsers.add_parser(
        "build-opencravat-db",
        help="Combine filtered OncoTree variant counts and aggregate coverage into SQLite.",
    )
    p_ocdb.add_argument(
        "--parquet-oncotree",
        type=Path,
        required=True,
        dest="parquet_oncotree",
        help="Filtered aggregate OncoTree parquet containing direct variant counts.",
    )
    p_ocdb.add_argument(
        "--oc-annotations",
        type=Path,
        required=True,
        dest="oc_annotations",
        help="OpenCRAVAT result SQLite containing primary mapper gene/protein annotations.",
    )
    p_ocdb.add_argument(
        "--reference-fasta",
        type=Path,
        required=True,
        dest="reference_fasta",
        help="Indexed hg38 FASTA used to calculate each indel's maximum right shift.",
    )
    p_ocdb.add_argument(
        "--coverage-database",
        type=Path,
        required=True,
        dest="coverage_database",
        help="Coverage-only SQLite produced by cma collate --opencravat-coverage.",
    )
    p_ocdb.add_argument("--output", type=Path, required=True, help="Final SQLite output path.")
    p_ocdb.set_defaults(func=_cmd_build_opencravat_db)

    # compute-atlas-stats subcommand
    p_cas = subparsers.add_parser(
        "compute-atlas-stats",
        help="Compute post-filter atlas statistics (TMB, top variants, variant types).",
    )
    p_cas.add_argument(
        "--atlas",
        type=Path,
        required=True,
        help="Germline-filtered atlas.tsv produced by cma germline-filter.",
    )
    p_cas.add_argument(
        "--parquet-per-patient",
        type=Path,
        required=True,
        dest="parquet_per_patient",
        help="Filtered per-patient parquet produced by cma germline-filter.",
    )
    p_cas.add_argument(
        "--patient-coverage",
        type=Path,
        required=True,
        dest="patient_coverage",
        help="patient_coverage.json produced by cma collate.",
    )
    p_cas.add_argument(
        "--dropout-stats",
        type=Path,
        required=True,
        dest="dropout_stats",
        help="collate_dropout.json produced by cma collate.",
    )
    p_cas.add_argument(
        "--output", type=Path, required=True, help="Output path for atlas_stats.json."
    )
    p_cas.add_argument(
        "--oc-annotations",
        type=Path,
        help="Optional OpenCRAVAT SQLite output supplying gene and HGVS chart labels.",
    )
    p_cas.set_defaults(func=_cmd_compute_atlas_stats)

    # report subcommand
    p_report = subparsers.add_parser(
        "report",
        help="Generate an HTML QC report from collation and atlas statistics.",
    )
    p_report.add_argument(
        "--dropout-stats",
        type=Path,
        required=True,
        metavar="PATH",
        dest="dropout_stats",
        help="Path to the collate_dropout.json produced by cma collate.",
    )
    p_report.add_argument(
        "--atlas-stats",
        type=Path,
        required=True,
        metavar="PATH",
        dest="atlas_stats",
        help="Path to the atlas_stats.json produced by cma compute-atlas-stats.",
    )
    p_report.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Path for the output HTML report.",
    )
    p_report.add_argument(
        "--liftover-stats",
        type=Path,
        action="append",
        default=None,
        metavar="PATH",
        dest="liftover_stats",
        help="Path to a liftover_stats.json (may be repeated for multiple studies).",
    )
    p_report.add_argument(
        "--ref-validation-stats",
        type=Path,
        action="append",
        default=None,
        metavar="PATH",
        dest="ref_validation_stats",
        help="Path to a ref_validation_stats.json (may be repeated for multiple studies).",
    )
    p_report.add_argument(
        "--germline-filter-stats",
        type=Path,
        default=None,
        metavar="PATH",
        dest="germline_filter_stats",
        help="Optional path to a germline_filter_stats.json to include a Germline Filter section.",
    )
    p_report.add_argument(
        "--prep-stats",
        type=Path,
        action="append",
        default=None,
        metavar="PATH",
        dest="prep_stats",
        help="Path to a prep_stats.json for a study prep stage (may be repeated).",
    )
    for flag in ("audit", "atlas", "unfiltered", "coverage", "oncotree"):
        p_report.add_argument(f"--hotspot-{flag}", type=Path, default=None,
                              help=f"Hotspot QC {flag} input (provide all five QC inputs).")
    p_report.add_argument("--hotspot-outcomes", type=Path, default=None)
    p_report.add_argument("--hotspot-artifact-stats", type=Path, action="append", default=None,
                          help="Artifact-filter stats JSON with hotspot-rescued record count.")
    p_report.set_defaults(func=_cmd_report)

    # validate-refs subcommand
    p_val = subparsers.add_parser(
        "validate-refs",
        help="Validate ref alleles against hg38 FASTA; RC-fix or drop mismatches.",
    )
    p_val.add_argument("--input", type=Path, required=True, help="Input mutations TSV.")
    p_val.add_argument("--fasta", type=Path, required=True, help="Indexed hg38 FASTA.")
    p_val.add_argument("--output", type=Path, required=True, help="Output validated mutations TSV.")
    p_val.add_argument(
        "--stats", type=Path, required=True, help="Output ref_validation_stats.json."
    )
    p_val.add_argument("--study", required=True, help="Study name (written into stats JSON).")
    p_val.set_defaults(func=_cmd_validate_refs)

    # germline-filter subcommand
    p_gf = subparsers.add_parser(
        "germline-filter",
        help="Filter germline variants from a collated atlas using OpenCravat annotations.",
    )
    p_gf.add_argument(
        "--atlas", type=Path, required=True, help="atlas.tsv produced by cma collate."
    )
    p_gf.add_argument(
        "--oc-output",
        type=Path,
        required=True,
        dest="oc_output",
        help="OpenCravat variant TSV output file.",
    )
    p_gf.add_argument(
        "--hotspots", type=Path, default=None, help="Cancer Hotspots TSV for allele-level rescue."
    )
    p_gf.add_argument(
        "--pon",
        type=Path,
        action="append",
        default=None,
        metavar="PATH",
        help="Panel of Normals VCF (may be repeated; files with 'gdc' in "
        "the name are counted as GDC PoN, others as GATK PoN).",
    )
    p_gf.add_argument(
        "--af-threshold",
        type=float,
        default=0.0004,
        dest="af_threshold",
        help="Population AF above which a variant is germline (default: 0.0004).",
    )
    p_gf.add_argument(
        "--output", type=Path, required=True, help="Output TSV for germline-filtered variants."
    )
    p_gf.add_argument(
        "--parquet-oncotree",
        type=Path,
        default=None,
        dest="parquet_oncotree",
        help="Optional parquet output (one row per variant+oncotree_type).",
    )
    p_gf.add_argument(
        "--parquet-study",
        type=Path,
        default=None,
        dest="parquet_study",
        help="Optional parquet output (one row per variant+study).",
    )
    p_gf.add_argument(
        "--parquet-per-patient-in",
        type=Path,
        default=None,
        dest="parquet_per_patient_in",
        help="Unfiltered per-patient parquet (produced by cma collate).",
    )
    p_gf.add_argument(
        "--parquet-per-patient",
        type=Path,
        default=None,
        dest="parquet_per_patient",
        help="Output path for germline-filtered per-patient parquet.",
    )
    p_gf.add_argument(
        "--stats", type=Path, default=None, help="Optional JSON file of germline filter statistics."
    )
    p_gf.add_argument("--hotspot-outcomes", type=Path, default=None,
                      help="TSV of actual filter outcomes for hotspot-matching variants.")
    p_gf.set_defaults(func=_cmd_germline_filter)

    # atlas-to-oc-input subcommand
    p_aoi = subparsers.add_parser(
        "atlas-to-oc-input",
        help="Convert an atlas TSV to deduplicated OpenCravat input format.",
    )
    p_aoi.add_argument(
        "--atlas", type=Path, required=True, help="atlas.tsv produced by cma collate."
    )
    p_aoi.add_argument(
        "--output", type=Path, required=True, help="Output path for the OpenCravat input TSV."
    )
    p_aoi.set_defaults(func=_cmd_atlas_to_oc_input)

    # compute-liftover-stats subcommand
    p_cls = subparsers.add_parser(
        "compute-liftover-stats",
        help="Compute per-panel and total liftover statistics from before/unmapped BED files.",
    )
    p_cls.add_argument("--study", required=True, help="Study identifier stored in the output JSON.")
    p_cls.add_argument(
        "--before",
        type=Path,
        required=True,
        help="BED4 of intervals before liftover (e.g. coverage_hg19.bed).",
    )
    p_cls.add_argument(
        "--unmapped",
        type=Path,
        required=True,
        help="BED4 of unmapped intervals produced by liftOver.",
    )
    p_cls.add_argument(
        "--output", type=Path, required=True, help="Output path for liftover_stats.json."
    )
    p_cls.set_defaults(func=_cmd_compute_liftover_stats)

    # vcf2mutations subcommand
    p_vcf = subparsers.add_parser(
        "vcf2mutations",
        help="Convert Mutect2 VCFs to a CMA mutations TSV file.",
    )
    p_vcf.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Path for the output mutations TSV file.",
    )
    p_vcf.add_argument(
        "--min-tumor-ad",
        type=int,
        default=3,
        help="Minimum tumor alt allelic depth to include a variant (default: 3).",
    )
    p_vcf.add_argument(
        "vcfs",
        nargs="+",
        help="Mutect2 VCF files to process (.vcf or .vcf.gz).",
    )
    p_vcf.set_defaults(func=_cmd_vcf2mutations)

    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s: %(message)s",
        datefmt="%H:%M:%S",
    )

    args.func(args)


if __name__ == "__main__":
    sys.exit(main())
