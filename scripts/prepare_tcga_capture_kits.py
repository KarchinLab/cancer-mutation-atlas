#!/usr/bin/env python3
"""
Populate <output_dir> with hg38 BED files for the WXS capture *designs* used by
TCGA, ready for the tcga_coverage Snakemake rule.  Invoked by the
tcga_capture_kit_beds rule (output_dir = prepared/TCGA/capture_kits); can also be
run by hand with any output directory.

gdc_tcga_capture_kits.py has already collapsed TCGA's ~20 vendor kits onto a
small set of canonical coverage designs (the `kit_safe_name` column).  This
script supplies one hg38 BED per design that actually appears in that CSV:

  * agilent_v2   — Agilent SureSelect All Exon V2 (~38.8 Mb), already hg38:
        AstraZeneca-NGS/reference_data  Exome-Agilent_V2.bed   (auto-downloaded)
    Covers the Broad "Custom V2 Exome Bait" (~96% of TCGA) and SureSelect kits.

  * vcrome       — NimbleGen VCRome 2.1, hg19 -> liftover:
        ExpressionAnalysis/CNV_Radar  VCRome_2_1_hg19_primary_targets.bed.gz
        (auto-downloaded)

  * seqcap_ez_v3 — NimbleGen SeqCap EZ Exome V3 + UTR (Synapse syn63181687,
        auth-gated so NOT auto-downloaded — pass the local file via --seqcap-bed).
        Covers the NimbleGen SeqCap EZ / hg18-nimblegen / Gapfiller kits.  This is
        the capture/BAIT design in hg19; two file layouts are accepted, both
        treated as hg19 and lifted to hg38:
          - plain hg19 BED (hg19 coords in col 1-3)
          - file with non-standard col-1 contigs (T2T-CHM13 CP068* accessions)
            but the original hg19 region in COLUMN 4 ("chr1:14568-14646", 1-based)
        Because it is baits (each exon tiled by short intervals with small gaps),
        the lifted intervals are then padded by --seqcap-bait-pad bp per side and
        merged, to approximate the target regions (Agilent/VCRome are targets).

Output: one BED per design present, named <output_dir>/<design>.bed
(the panel ids the Snakefile coverage/sample rules join on).  Designs with no
BED available are reported; tcga_samples drops the samples on them.

Usage:
    uv run scripts/prepare_tcga_capture_kits.py \\
        <capture_kits.TCGA.csv> <output_dir> \\
        [--liftover PATH] [--chain PATH] [--seqcap-bed PATH] [--seqcap-bait-pad N]

--liftover / --chain are needed for vcrome and seqcap_ez_v3 (both hg19);
defaults match workflow/config.yaml (<base_dir>/tools/liftOver and
<base_dir>/tools/hg19ToHg38.over.chain.gz).  --seqcap-bed is needed only if the
seqcap_ez_v3 design is present.
"""

from __future__ import annotations

import argparse
import gzip
import re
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

# Designs that need hg19 -> hg38 liftover (agilent_v2 is already hg38).  Both the
# VCRome and SeqCap source BEDs are hg19.
NEEDS_LIFTOVER = {"vcrome", "seqcap_ez_v3"}


def download(url: str, dest: Path) -> None:
    print(f"  downloading {url}", file=sys.stderr)
    with urllib.request.urlopen(url) as r, open(dest, "wb") as f:
        shutil.copyfileobj(r, f)


def write_bed3(src_lines, dest: Path) -> int:
    """Write 3-column BED from raw BED lines (drops any extra columns). Returns count."""
    n = 0
    with open(dest, "w") as f:
        for line in src_lines:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            f.write(f"{fields[0]}\t{fields[1]}\t{fields[2]}\n")
            n += 1
    return n


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path, "rt")


def _liftover(hg19_bed3: Path, liftover: Path, chain: Path, tmp: Path, label: str):
    """liftOver a BED3 from hg19 to hg38; return the hg38 lines."""
    if not liftover.exists():
        sys.exit(f"ERROR: liftOver binary not found at {liftover} (needed for {label})")
    if not chain.exists():
        sys.exit(f"ERROR: liftOver chain not found at {chain} (needed for {label})")
    hg38 = tmp / f"{label}.hg38.bed"
    unmapped = tmp / f"{label}.unmapped.bed"
    print(f"  lifting {label} hg19 -> hg38", file=sys.stderr)
    subprocess.run([str(liftover), str(hg19_bed3), str(chain), str(hg38), str(unmapped)],
                   check=True)
    n_unmapped = sum(1 for ln in unmapped.read_text().splitlines()
                     if ln.strip() and not ln.startswith("#"))
    if n_unmapped:
        print(f"  {n_unmapped} {label} intervals dropped during liftover", file=sys.stderr)
    return hg38.read_text().splitlines()


# --- per-design builders: each returns hg38 BED lines (write_bed3 strips extras) ---

def build_agilent_v2(tmp, **kw):
    bed = tmp / "agilent_v2.dl.bed"
    download(AGILENT_V2_URL, bed)              # already hg38
    return bed.read_text().splitlines()


def build_vcrome(tmp, liftover, chain, **kw):
    gz = tmp / "vcrome.hg19.bed.gz"
    download(VCROME_HG19_URL, gz)
    hg19 = tmp / "vcrome.hg19.bed3"
    with gzip.open(gz, "rt") as r:
        write_bed3(r, hg19)
    return _liftover(hg19, liftover, chain, tmp, "vcrome")


# Column-4 region tag in the hg38-lifted SeqCap file, e.g. "chr1:14568-14646"
# (UCSC region syntax: 1-based, fully closed).
_REGION_RE = re.compile(r"^(chr[\w.]+):(\d+)-(\d+)$")


def build_seqcap_ez_v3(tmp, liftover, chain, seqcap_bed, seqcap_bait_pad=50, **kw):
    if not seqcap_bed:
        sys.exit("ERROR: seqcap_ez_v3 design present but --seqcap-bed not given.\n"
                 "  Get SeqCap EZ Exome V3+UTR from Synapse syn63181687 and pass it\n"
                 "  with --seqcap-bed (hg19 BED, or the file whose column 4 holds the\n"
                 "  original hg19 region as chr:start-end).")
    src = Path(seqcap_bed)
    if not src.exists():
        sys.exit(f"ERROR: --seqcap-bed file not found: {src}")
    if liftover is None or chain is None:
        sys.exit("ERROR: seqcap_ez_v3 is hg19 and needs liftover; pass --liftover/--chain.")

    # Extract hg19 coords to a BED3.  Two layouts:
    #  - col 4 holds the hg19 region "chr:start-end" (1-based, fully closed) while
    #    col 1 is a non-standard T2T-CHM13 CP068* contig -> parse col 4.
    #  - plain hg19 BED -> col 1-3.
    first = None
    with _open_text(src) as r:
        for line in r:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                first = line.rstrip("\n").split("\t")
                break

    hg19 = tmp / "seqcap_ez_v3.hg19.bed3"
    if first and len(first) >= 4 and _REGION_RE.match(first[3]):
        print("  seqcap_ez_v3: hg19 coords from column 4 (1-based) -> liftover",
              file=sys.stderr)
        with open(hg19, "w") as out, _open_text(src) as r:
            for line in r:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                fields = line.rstrip("\n").split("\t")
                m = _REGION_RE.match(fields[3]) if len(fields) >= 4 else None
                if not m:
                    continue
                chrom, s1, e1 = m.group(1), int(m.group(2)), int(m.group(3))
                out.write(f"{chrom}\t{s1 - 1}\t{e1}\n")  # 1-based closed -> 0-based half-open
    else:
        print("  seqcap_ez_v3: hg19 BED (col 1-3) -> liftover", file=sys.stderr)
        with _open_text(src) as r:
            write_bed3(r, hg19)                    # strips the annotation column

    lifted = _liftover(hg19, liftover, chain, tmp, "seqcap_ez_v3")

    # The file is BAITS: each exon is tiled by short intervals with small gaps.
    # Pad each lifted bait by `seqcap_bait_pad` bp per side and merge, to close the
    # inter-bait gaps (and add a small flank) so it approximates the target regions
    # the other designs use.  Inter-exon gaps (kb) stay separate.
    if seqcap_bait_pad and seqcap_bait_pad > 0:
        n_before = len(lifted)
        lifted = _pad_and_merge(lifted, seqcap_bait_pad)
        print(f"  seqcap_ez_v3: padded baits +/-{seqcap_bait_pad} bp and merged "
              f"({n_before} -> {len(lifted)} intervals)", file=sys.stderr)
    return lifted


BUILDERS = {
    "agilent_v2": build_agilent_v2,
    "vcrome": build_vcrome,
    "seqcap_ez_v3": build_seqcap_ez_v3,
}

# Panel for cases with no resolvable design (must match FALLBACK_DESIGN in
# gdc_tcga_capture_kits.py).  Its BED is the intersection of the real designs.
FALLBACK_DESIGN = "intersection"


def _merged_by_chrom(bed_lines):
    """Parse BED lines -> {chrom: sorted, merged [(start, end)]} (extra cols ignored)."""
    from collections import defaultdict
    by_chrom = defaultdict(list)
    for ln in bed_lines:
        if not ln.strip() or ln.startswith(("#", "track", "browser")):
            continue
        f = ln.split("\t")
        by_chrom[f[0]].append((int(f[1]), int(f[2])))
    merged = {}
    for c, ivs in by_chrom.items():
        ivs.sort()
        out = []
        for s, e in ivs:
            if out and s <= out[-1][1]:
                out[-1] = (out[-1][0], max(e, out[-1][1]))
            else:
                out.append((s, e))
        merged[c] = out
    return merged


def _pad_and_merge(bed_lines, pad):
    """Extend each interval by `pad` bp per side, then merge overlaps.

    Closes gaps up to 2*pad between neighbouring intervals (and extends the outer
    edges by pad).  Returns sorted BED3 lines."""
    padded = []
    for ln in bed_lines:
        if not ln.strip() or ln.startswith(("#", "track", "browser")):
            continue
        f = ln.split("\t")
        c, s, e = f[0], int(f[1]), int(f[2])
        padded.append(f"{c}\t{max(0, s - pad)}\t{e + pad}")
    merged = _merged_by_chrom(padded)
    return [f"{c}\t{s}\t{e}" for c in sorted(merged) for s, e in merged[c]]


def intersect_designs(design_line_lists):
    """N-way intersection of BED designs: regions covered by ALL of them.

    Each design is merged within itself first, then a sweep keeps the spans where
    the covering-design count equals N (half-open intervals)."""
    parsed = [_merged_by_chrom(lines) for lines in design_line_lists]
    n = len(parsed)
    out = []
    shared = set(parsed[0])
    for p in parsed[1:]:
        shared &= set(p)
    for c in sorted(shared):
        events = []
        for p in parsed:
            for s, e in p[c]:
                events.append((s, 1))
                events.append((e, -1))
        events.sort()  # at equal pos, -1 before +1 (touching intervals don't overlap)
        depth = 0
        prev = None
        for pos, delta in events:
            if prev is not None and depth == n and pos > prev:
                out.append(f"{c}\t{prev}\t{pos}")
            depth += delta
            prev = pos
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("capture_kits_csv")
    ap.add_argument("output_dir")
    ap.add_argument("--liftover", default=None, help="path to UCSC liftOver binary")
    ap.add_argument("--chain", default=None, help="path to hg19ToHg38 chain file")
    ap.add_argument("--seqcap-bed", default=None,
                    help="local hg19 BED for the seqcap_ez_v3 design (Synapse syn63181687)")
    ap.add_argument("--seqcap-bait-pad", type=int, default=50,
                    help="pad seqcap baits by this many bp per side, then merge, to "
                         "approximate target regions (default 50; 0 disables)")
    args = ap.parse_args()

    import pandas as pd

    df = pd.read_csv(args.capture_kits_csv)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # kit_safe_name is already the design id (agilent_v2 / vcrome / seqcap_ez_v3,
    # or 'intersection' for the fallback).
    designs = set(df["kit_safe_name"].dropna().unique())
    known = sorted(designs & set(BUILDERS))
    want_fallback = FALLBACK_DESIGN in designs
    unknown = sorted(designs - set(BUILDERS) - {FALLBACK_DESIGN})

    liftover = Path(args.liftover) if args.liftover else None
    chain = Path(args.chain) if args.chain else None
    if (set(known) & NEEDS_LIFTOVER) and (liftover is None or chain is None):
        sys.exit("ERROR: hg19 design(s) present but --liftover/--chain not given.\n"
                 "  Re-run with --liftover <base_dir>/tools/liftOver "
                 "--chain <base_dir>/tools/hg19ToHg38.over.chain.gz")

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        built = {}
        for design in known:
            lines = BUILDERS[design](tmp, liftover=liftover, chain=chain,
                                     seqcap_bed=args.seqcap_bed,
                                     seqcap_bait_pad=args.seqcap_bait_pad)
            built[design] = lines
            dest = out_dir / f"{design}.bed"
            n = write_bed3(lines, dest)
            n_cases = int((df["kit_safe_name"] == design).sum())
            print(f"  wrote {dest}  ({n} intervals, {n_cases} cases)", file=sys.stderr)

        if want_fallback:
            if not built:
                sys.exit(f"ERROR: '{FALLBACK_DESIGN}' fallback requested but no real "
                         "designs were built to intersect.")
            print(f"  computing {FALLBACK_DESIGN} = intersection of "
                  f"{sorted(built)}", file=sys.stderr)
            inter = intersect_designs(list(built.values()))
            dest = out_dir / f"{FALLBACK_DESIGN}.bed"
            n = write_bed3(inter, dest)
            n_cases = int((df["kit_safe_name"] == FALLBACK_DESIGN).sum())
            print(f"  wrote {dest}  ({n} intervals, {n_cases} cases)", file=sys.stderr)

    n_written = len(known) + (1 if want_fallback else 0)
    print(f"\nDesigns written: {n_written}  ({known}"
          f"{' + ' + FALLBACK_DESIGN if want_fallback else ''})", file=sys.stderr)
    if unknown:
        print(f"\nWARNING: CSV has design id(s) with no builder: {unknown}\n"
              "  (expected only agilent_v2 / vcrome / seqcap_ez_v3 / "
              f"{FALLBACK_DESIGN} — check the CSV)", file=sys.stderr)


if __name__ == "__main__":
    main()
