#!/usr/bin/env python3
"""Cross-check FM-AD's own germline/PoN calls against CMA's germline_filter.

fm_mutations (workflow/rules/FM.smk) deliberately drops the raw MAF's
GDC_FILTER column rather than filtering on it — the design bet is that the
shared germline_filter step (population AF + PoN, applied uniformly across
every study) already catches what FM's own pipeline flags via
`common_in_gnomAD` / `gdc_pon`, so a study-specific filter here would just
duplicate it with a different threshold.

This script tests that bet: it re-reads the raw FM MAFs (which fm_mutations
never persists GDC_FILTER from), finds every unique variant FM itself flagged
as common_in_gnomAD and/or gdc_pon, and checks whether CMA's own pipeline
removed it too.

    survived_to_unfiltered  - passed coverage + collation (in atlas.germline_unfiltered.tsv)
    caught_by_our_filter    - FM flagged it, and germline_filter also removed it (agreement)
    gap                     - FM flagged it, but it's still in atlas.tsv (disagreement -
                              our threshold/PoN missed something FM's own QC caught)

A non-trivial 'gap' bucket isn't necessarily wrong (FM's own PoN may be
stricter, or ours may correctly rescue a hotspot FM's blunter flag caught) —
but it's the set worth eyeballing.  Cross-references germline_filter_stats.json
for context (rescued_hotspot count) if given.

Usage:
    uv run python scripts/fm_germline_filter_audit.py \\
        --metadata <base>/prepared/metadata/metadata.FM.txt \\
        --fm-data-dir <base>/data/FM \\
        --atlas-unfiltered <base>/prepared/atlas.germline_unfiltered.tsv \\
        --atlas <base>/prepared/atlas.tsv \\
        --germline-filter-stats <base>/prepared/germline_filter_stats.json \\
        --out fm_germline_audit.tsv

Caveat: this joins on raw (contig, start, ref, alt) as written in the MAF.
validate_refs can shift indel coordinates (MAF '-'-encoding gets anchored +
left-normalized) and revcomp-fix some SNVs, so a small number of true
matches may not join cleanly here — good enough for a yield estimate, not a
byte-exact audit.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import cast

import pandas as pd

MAF_COLS = [
    "Chromosome", "Start_Position", "Reference_Allele",
    "Tumor_Seq_Allele2", "GDC_FILTER",
]
FLAGS_OF_INTEREST = {"common_in_gnomAD", "gdc_pon"}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--metadata", required=True, type=Path, help="prepared/metadata/metadata.FM.txt")
    p.add_argument("--fm-data-dir", required=True, type=Path, help="<base_dir>/data/FM")
    p.add_argument("--atlas-unfiltered", required=True, type=Path,
                   help="prepared/atlas.germline_unfiltered.tsv")
    p.add_argument("--atlas", required=True, type=Path, help="prepared/atlas.tsv (post germline-filter)")
    p.add_argument("--germline-filter-stats", type=Path, default=None,
                   help="prepared/germline_filter_stats.json (optional, prints context)")
    p.add_argument("--out", required=True, type=Path, help="TSV of the 'gap' variants for manual review")
    return p.parse_args()


def load_fm_flagged_variants(metadata_path: Path, fm_data_dir: Path) -> pd.DataFrame:
    meta = pd.read_csv(metadata_path)
    meta = meta[meta["data_type"] == "Aggregated Somatic Mutation"]

    chunks = []
    n_missing = n_error = 0
    for file_id, file_name in zip(meta["file_id"], meta["file_name"]):
        path = fm_data_dir / file_id / file_name
        if not path.exists():
            n_missing += 1
            continue
        try:
            chunk = pd.read_csv(
                path, sep="\t", comment="#", compression="gzip",
                usecols=MAF_COLS, dtype=str, low_memory=False,
            )
        except Exception as e:  # noqa: BLE001 - one bad MAF shouldn't abort the audit
            print(f"WARNING: error reading {path}: {e}", file=sys.stderr)
            n_error += 1
            continue
        chunks.append(chunk)

    if n_missing or n_error:
        print(f"WARNING: {n_missing} missing files, {n_error} read errors "
              f"(out of {len(meta)} cases)", file=sys.stderr)

    df = pd.concat(chunks, ignore_index=True)
    df = df.rename(columns={
        "Chromosome": "contig", "Start_Position": "start",
        "Reference_Allele": "ref", "Tumor_Seq_Allele2": "alt",
    })
    df["gdc_filter_flags"] = df["GDC_FILTER"].fillna("").apply(
        lambda s: set(s.split(";")) & FLAGS_OF_INTEREST
    )
    flagged = df[df["gdc_filter_flags"].apply(bool)]

    variants = (
        flagged.groupby(["contig", "start", "ref", "alt"])["gdc_filter_flags"]
        .agg(lambda sets: sorted(set().union(*sets)))
        .reset_index()
        .rename(columns={"gdc_filter_flags": "flags"})
    )
    variants["carrier_count"] = (
        flagged.groupby(["contig", "start", "ref", "alt"]).size().values
    )
    return variants


def main() -> None:
    args = parse_args()

    print("Reading raw FM MAFs for GDC_FILTER-flagged variants...", file=sys.stderr)
    flagged = load_fm_flagged_variants(args.metadata, args.fm_data_dir)
    print(f"  {len(flagged)} unique variants flagged common_in_gnomAD/gdc_pon "
          f"by {flagged['carrier_count'].sum()} carrier record(s)", file=sys.stderr)

    key_cols = ["contig", "start", "ref", "alt"]
    flagged["start"] = flagged["start"].astype(str)

    unfiltered = pd.read_csv(args.atlas_unfiltered, sep="\t", dtype={"start": str})
    filtered = pd.read_csv(args.atlas, sep="\t", dtype={"start": str})

    unfiltered_keys = set(unfiltered[key_cols].itertuples(index=False, name=None))
    filtered_keys = set(filtered[key_cols].itertuples(index=False, name=None))

    flagged_keys = list(flagged[key_cols].itertuples(index=False, name=None))
    flagged["survived_to_unfiltered"] = [k in unfiltered_keys for k in flagged_keys]
    flagged["survived_to_final"] = [k in filtered_keys for k in flagged_keys]

    n_total = len(flagged)
    n_unfiltered = int(cast(pd.Series, flagged["survived_to_unfiltered"]).sum())
    n_never_collated = n_total - n_unfiltered
    gap = flagged[flagged["survived_to_unfiltered"] & flagged["survived_to_final"]]
    caught = flagged[flagged["survived_to_unfiltered"] & ~flagged["survived_to_final"]]

    print()
    print("=== FM germline-flag cross-check ===")
    print(f"FM-flagged (common_in_gnomAD / gdc_pon) unique variants : {n_total}")
    print(f"  never covered/collated at all (dropped upstream)     : {n_never_collated}")
    print(f"  reached atlas.germline_unfiltered.tsv                : {n_unfiltered}")
    print(f"    caught by our germline_filter (agreement)          : {len(caught)}")
    print(f"    still in atlas.tsv (gap — FM flagged, we kept)     : {len(gap)}")
    if n_unfiltered:
        print(f"  agreement rate among collated FM-flagged variants     : "
              f"{100 * len(caught) / n_unfiltered:.1f}%")

    if args.germline_filter_stats and args.germline_filter_stats.exists():
        stats = json.loads(args.germline_filter_stats.read_text())
        print()
        print("germline_filter_stats.json context:")
        print(f"  rescued_hotspot (kept despite PoN/AF flag) : {stats.get('rescued_hotspot', 0)}")
        print(f"  total_removed                              : "
              f"{stats.get('total_input', 0) - stats.get('total_retained', 0)}")

    gap.to_csv(args.out, sep="\t", index=False)
    print()
    print(f"Wrote {len(gap)} gap variant(s) to {args.out} for manual review.")


if __name__ == "__main__":
    main()
