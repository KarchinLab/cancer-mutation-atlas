"""Command-line interface for the Cancer Mutation Atlas."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from cancer_mutation_atlas.collate import collate, load_studies
from cancer_mutation_atlas.io import write_output, write_stats, write_uncovered
from cancer_mutation_atlas.vcf import vcfs_to_mutations


def _cmd_collate(args: argparse.Namespace) -> None:
    logging.info("Loading studies from %s", args.manifest)
    itc, mutations = load_studies(args.manifest)

    rows, uncovered, stats = collate(itc, mutations)
    logging.info("Collated %d unique variants (%d uncovered)", len(rows), len(uncovered))

    write_output(args.output, rows)
    logging.info("Wrote output to %s", args.output)

    if uncovered:
        if args.uncovered:
            write_uncovered(args.uncovered, uncovered)
            logging.info("Wrote %d uncovered variants to %s", len(uncovered), args.uncovered)
        else:
            logging.warning("%d variants had no carriers within any coverage region (use --uncovered to save them)", len(uncovered))

    if args.stats:
        write_stats(args.stats, stats)
        logging.info("Wrote QC stats to %s", args.stats)

    if args.report:
        from cancer_mutation_atlas.report import generate_report
        generate_report(stats, args.report)
        logging.info("Wrote QC report to %s", args.report)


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
        "--report",
        type=Path,
        default=None,
        help="Optional path for a self-contained HTML QC report.",
    )
    p_collate.set_defaults(func=_cmd_collate)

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
