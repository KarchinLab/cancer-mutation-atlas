"""Command-line interface for the Cancer Mutation Atlas."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from cancer_mutation_atlas.collate import collate, load_studies
from cancer_mutation_atlas.io import (
    read_collate_stats,
    read_liftover_stats,
    write_output,
    write_parquet_oncotree,
    write_parquet_per_sample,
    write_parquet_study,
    write_stats,
    write_uncovered,
)
from cancer_mutation_atlas.vcf import vcfs_to_mutations


def _cmd_collate(args: argparse.Namespace) -> None:
    logging.info("Loading studies from %s", args.manifest)
    itc, mutations = load_studies(args.manifest)

    rows, uncovered, stats, sample_rows = collate(itc, mutations)
    logging.info("Collated %d unique variants (%d uncovered)", len(rows), len(uncovered))

    write_output(args.output, rows)
    logging.info("Wrote output to %s", args.output)

    if uncovered:
        if args.uncovered:
            write_uncovered(args.uncovered, uncovered)
            logging.info("Wrote %d uncovered variants to %s", len(uncovered), args.uncovered)
        else:
            logging.warning(
                "%d variants had no carriers within any coverage region (use --uncovered to save them)",
                len(uncovered),
            )

    if args.stats:
        write_stats(args.stats, stats)
        logging.info("Wrote QC stats to %s", args.stats)

    if args.parquet_oncotree:
        write_parquet_oncotree(args.parquet_oncotree, rows)
        logging.info("Wrote oncotree parquet to %s", args.parquet_oncotree)

    if args.parquet_study:
        write_parquet_study(args.parquet_study, rows)
        logging.info("Wrote study parquet to %s", args.parquet_study)

    if args.parquet_per_sample:
        write_parquet_per_sample(args.parquet_per_sample, sample_rows)
        logging.info("Wrote per-sample parquet to %s (%d rows)", args.parquet_per_sample, len(sample_rows))


def _cmd_report(args: argparse.Namespace) -> None:
    from cancer_mutation_atlas.report import generate_report
    stats = read_collate_stats(args.collate_stats)
    liftover = [read_liftover_stats(p) for p in (args.liftover_stats or [])]
    generate_report(stats, args.output, liftover_stats=liftover)
    logging.info("Wrote QC report to %s", args.output)


def _cmd_vcf2mutations(args: argparse.Namespace) -> None:
    vcf_paths = [Path(p) for p in args.vcfs]
    vcfs_to_mutations(vcf_paths, args.output, min_tumor_ad=args.min_tumor_ad)
    logging.info("Wrote mutations to %s", args.output)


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
        "--stats",
        type=Path,
        default=None,
        help="Optional path for a JSON file of QC statistics.",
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
        "--parquet-per-sample",
        type=Path,
        default=None,
        dest="parquet_per_sample",
        help="Optional path for a parquet file with one row per variant+sample (includes VAF).",
    )
    p_collate.set_defaults(func=_cmd_collate)

    # report subcommand
    p_report = subparsers.add_parser(
        "report",
        help="Generate an HTML QC report from collation statistics.",
    )
    p_report.add_argument(
        "--collate-stats",
        type=Path,
        required=True,
        metavar="PATH",
        help="Path to the stats.json produced by cma collate.",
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
    p_report.set_defaults(func=_cmd_report)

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
