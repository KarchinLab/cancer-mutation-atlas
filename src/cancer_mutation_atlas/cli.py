"""Command-line interface for the Cancer Mutation Atlas."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from cancer_mutation_atlas.collate import collate, load_studies
from cancer_mutation_atlas.io import write_output


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Aggregate somatic cancer mutation prevalence across studies.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        required=True,
        help="Path to a manifest.json describing the input studies.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Path for the output TSV file.",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable debug logging.",
    )

    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s: %(message)s",
    )

    logging.info("Loading studies from %s", args.manifest)
    itc, mutations = load_studies(args.manifest)
    logging.info(
        "Loaded %d samples and %d mutation records",
        len(itc.sample_metadata),
        len(mutations),
    )

    rows = collate(itc, mutations)
    logging.info("Collated %d unique variants", len(rows))

    write_output(args.output, rows)
    logging.info("Wrote output to %s", args.output)


if __name__ == "__main__":
    sys.exit(main())
