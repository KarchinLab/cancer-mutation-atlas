#!/usr/bin/env python3
"""
Populate data/TCGA_capture_kits/ with hg38 BED files for the WXS capture kits
used by TCGA, ready for the tcga_coverage Snakemake rule.

Two public sources cover the vast majority of TCGA WXS samples:

  * Agilent "Custom V2 Exome Bait" (~96% of samples) — already hg38:
        AstraZeneca-NGS/reference_data  Exome-Agilent_V2.bed
    This is the standard SureSelect All Exon V2 design; it is a close proxy
    for the Broad custom bait (SureSelect V2 + boosters) at ~38.8 Mb.

  * NimbleGen VCRome (~3% of samples) — hg19, requires liftover:
        ExpressionAnalysis/CNV_Radar  VCRome_2_1_hg19_primary_targets.bed.gz

The script reads capture_kits.TCGA.csv (from gdc_tcga_capture_kits.py), maps
each distinct kit name to one of the sources by substring, and writes a BED3
file for every kit_safe_name that maps.  kit_safe_names with no mapping are
reported as unhandled; the tcga_samples rule DROPS samples on those kits
(chiefly the v2-era NimbleGen tail), since no public hg38 BED exists for them.
Supply a BED manually at data/TCGA_capture_kits/<kit_safe_name>.bed to keep
those samples instead.

Usage:
    uv run scripts/prepare_tcga_capture_kits.py \\
        <capture_kits.TCGA.csv> <output_dir> \\
        [--liftover PATH] [--chain PATH]

--liftover / --chain are only needed if any hg19 (VCRome) kits are present.
Defaults match workflow/config.yaml: <base_dir>/tools/liftOver and
<base_dir>/tools/hg19ToHg38.over.chain.gz.
"""

from __future__ import annotations

import argparse
import gzip
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

AGILENT_V2_URL = (
    "https://raw.githubusercontent.com/AstraZeneca-NGS/reference_data/"
    "master/hg38/bed/Exome-Agilent_V2.bed"
)
VCROME_HG19_URL = (
    "https://raw.githubusercontent.com/ExpressionAnalysis/CNV_Radar/"
    "master/Vignette/VCRome_2_1_hg19_primary_targets.bed.gz"
)

# Substring rules (lowercased kit_name) → source key.  First match wins.
KIT_RULES = [
    ("custom v2 exome bait", "agilent_v2"),
    ("sureselect", "agilent_v2"),
    ("vcrome", "vcrome"),
]


def classify(kit_name: str) -> str | None:
    name = kit_name.lower()
    for needle, source in KIT_RULES:
        if needle in name:
            return source
    return None


def download(url: str, dest: Path) -> None:
    print(f"  downloading {url}", file=sys.stderr)
    with urllib.request.urlopen(url) as r, open(dest, "wb") as f:
        shutil.copyfileobj(r, f)


def write_bed3(src_lines, dest: Path) -> int:
    """Write 3-column BED from an iterable of raw BED lines. Returns interval count."""
    n = 0
    with open(dest, "w") as f:
        for line in src_lines:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            f.write(f"{fields[0]}\t{fields[1]}\t{fields[2]}\n")
            n += 1
    return n


def prepare_agilent_v2(tmp: Path) -> list[str]:
    bed = tmp / "agilent_v2.hg38.bed"
    download(AGILENT_V2_URL, bed)
    return bed.read_text().splitlines()


def prepare_vcrome(tmp: Path, liftover: Path, chain: Path) -> list[str]:
    gz = tmp / "vcrome.hg19.bed.gz"
    download(VCROME_HG19_URL, gz)

    # Strip annotation column → BED3 hg19 for liftOver input.
    hg19 = tmp / "vcrome.hg19.bed3"
    with gzip.open(gz, "rt") as r:
        write_bed3(r, hg19)

    if not liftover.exists():
        sys.exit(f"ERROR: liftOver binary not found at {liftover} (needed for VCRome)")
    if not chain.exists():
        sys.exit(f"ERROR: liftOver chain not found at {chain} (needed for VCRome)")

    hg38 = tmp / "vcrome.hg38.bed"
    unmapped = tmp / "vcrome.unmapped.bed"
    print(f"  lifting VCRome hg19 → hg38", file=sys.stderr)
    subprocess.run(
        [str(liftover), str(hg19), str(chain), str(hg38), str(unmapped)],
        check=True,
    )
    n_unmapped = sum(
        1 for line in unmapped.read_text().splitlines()
        if line.strip() and not line.startswith("#")
    )
    if n_unmapped:
        print(f"  {n_unmapped} VCRome intervals dropped during liftover", file=sys.stderr)
    return hg38.read_text().splitlines()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("capture_kits_csv")
    ap.add_argument("output_dir")
    ap.add_argument("--liftover", default=None, help="path to UCSC liftOver binary")
    ap.add_argument("--chain", default=None, help="path to hg19ToHg38 chain file")
    args = ap.parse_args()

    import pandas as pd

    df = pd.read_csv(args.capture_kits_csv)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Map each distinct (kit_name, kit_safe_name) to a source.
    pairs = (
        df[["kit_name", "kit_safe_name"]]
        .dropna()
        .drop_duplicates()
        .itertuples(index=False)
    )
    by_source: dict[str, list[str]] = {"agilent_v2": [], "vcrome": []}
    unhandled: list[str] = []
    for kit_name, safe in pairs:
        source = classify(kit_name)
        if source:
            by_source[source].append(safe)
        else:
            unhandled.append(f"{safe}  (kit: {kit_name})")

    liftover = Path(args.liftover) if args.liftover else None
    chain = Path(args.chain) if args.chain else None

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)

        if by_source["agilent_v2"]:
            lines = prepare_agilent_v2(tmp)
            for safe in by_source["agilent_v2"]:
                dest = out_dir / f"{safe}.bed"
                n = write_bed3(lines, dest)
                print(f"  wrote {dest}  ({n} intervals)", file=sys.stderr)

        if by_source["vcrome"]:
            if liftover is None or chain is None:
                sys.exit(
                    "ERROR: VCRome kits present but --liftover/--chain not given.\n"
                    "  Re-run with --liftover <base_dir>/tools/liftOver "
                    "--chain <base_dir>/tools/hg19ToHg38.over.chain.gz"
                )
            lines = prepare_vcrome(tmp, liftover, chain)
            for safe in by_source["vcrome"]:
                dest = out_dir / f"{safe}.bed"
                n = write_bed3(lines, dest)
                print(f"  wrote {dest}  ({n} intervals)", file=sys.stderr)

    n_cases_handled = df[df["kit_safe_name"].isin(
        by_source["agilent_v2"] + by_source["vcrome"]
    )].shape[0]
    print(
        f"\nHandled {n_cases_handled}/{len(df)} cases "
        f"({100*n_cases_handled/len(df):.1f}%).",
        file=sys.stderr,
    )
    if unhandled:
        print(
            f"\nUnhandled kits ({len(unhandled)} — samples on these will be DROPPED "
            f"by tcga_samples unless you supply a BED manually):",
            file=sys.stderr,
        )
        for u in unhandled:
            print(f"  {u}", file=sys.stderr)


if __name__ == "__main__":
    main()
