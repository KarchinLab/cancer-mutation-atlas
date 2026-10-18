#!/usr/bin/env python3
"""
Populate <output_dir> with one hg38 BED per TCGA coverage *panel*, ready for the
tcga_coverage Snakemake rule.  Invoked by the tcga_capture_kit_beds rule
(output_dir = prepared/TCGA/capture_kits); can also be run by hand.

capture_panels_by_maf.TCGA.csv gives every MAF a panel (cancer_mutation_atlas.
tcga_panels): agilent_1.1 or '<design>_x_agilent_1.1' for MAFs whose tumour sample
is in MC3, the MAF's own capture design otherwise.  This script builds the panels
that appear there:

  * agilent_1.1, agilent_designed_120, agilent_plus_tcga_6k, tcga_6k_genes —
        Broad's target BEDs (GDC kit name "Custom V2 Exome Bait"), hg19 from
        OpenPBTA (release-v23-20230115; the original CGHub URLs are dead),
        md5-checked against OpenPBTA's release manifest.

  * agilent_v2 — Agilent SureSelect All Exon V2.0, GRCh37 without 'chr', from a
        figshare record (doi:10.6084/m9.figshare.19115102.v1, uploaded by
        Panagiotis Moulos; Agilent no longer distributes it), md5-checked.  It
        covers 99.0-99.3% of these cases' open-MAF calls, against 86.6-87.8% for
        AstraZeneca-NGS's Exome-Agilent_V2.bed used before.

  * vcrome — NimbleGen VCRome 2.1 primary targets, hg19, from
        ExpressionAnalysis/CNV_Radar on GitHub, md5-checked.

  * seqcap_ez_v2, seqcap_ez_v3 — Roche SeqCap EZ Exome v2.0 / v3 design files
        (SeqCap_EZ_Exome_v2.bed, SeqCap_EZ_Exome_v3_hg19_UCSCBrowser.bed), hg19,
        obtained privately (Roche's links are dead), so NOT auto-downloaded: pass
        --seqcap-v2-bed / --seqcap-bed.  Only each file's 'target_region' track is
        used (the primary targets), not the 'tiled_region' bait/capture track.

  * nimblegen_2.1m — NimbleGen Sequence Capture 2.1M Human Exome Array (2008),
        NimbleGen's annotation zip from the Internet Archive (nimblegen.com is
        gone), md5-checked; its 2.1M_Human_Exome.bed 'target_region' track is hg18
        and is lifted with UCSC's hg18ToHg38 chain (downloaded, md5-checked).

  * intersection — the fallback for cases with no single resolvable design:
        the regions every exome design above covers (all but tcga_6k_genes).

  * <design>_x_agilent_1.1 — a smaller design intersected with agilent_1.1.

All builds are lifted to hg38 with UCSC liftOver; BEDs are unpadded (tcga_coverage
pads them).

Output: <output_dir>/<panel>.bed for each panel present.

Usage:
    uv run scripts/prepare_tcga_capture_kits.py \\
        <capture_panels_by_maf.TCGA.csv> <output_dir> --liftover PATH --chain PATH \\
        [--seqcap-bed PATH] [--seqcap-v2-bed PATH]

--liftover / --chain (hg19ToHg38) default to workflow/config.yaml's
<base_dir>/tools/liftOver and <base_dir>/tools/hg19ToHg38.over.chain.gz.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile
from pathlib import Path

from cancer_mutation_atlas.tcga_panels import BROAD_DESIGN, FALLBACK_DESIGN, panel_design

# Broad target-interval BEDs (hg19) redistributed by OpenPBTA: design ->
# (file name, md5 from OpenPBTA's release md5sum.txt).
OPENPBTA_URL = (
    "https://s3.amazonaws.com/d3b-openaccess-us-east-1-prd-pbta/data/release-v23-20230115/"
)
OPENPBTA_BEDS = {
    "agilent_1.1": ("whole_exome_agilent_1.1_refseq_plus_3_boosters.targetIntervals.bed",
                    "6315c2c97d45382895aaf2bbe3a31c05"),
    "agilent_designed_120": ("whole_exome_agilent_designed_120.targetIntervals.bed",
                             "be697438f4fe38d85ffc5a9e470ee580"),
    "agilent_plus_tcga_6k": ("whole_exome_agilent_plus_tcga_6k.targetIntervals.bed",
                             "6c2c756769ace5c6032afad1c0c61306"),
    "tcga_6k_genes": ("tcga_6k_genes.targetIntervals.bed",
                      "6f64f40cb49337e2591d73f7c2ad76c5"),
}
# SureSelect All Exon V2.0 (GRCh37, no 'chr'), figshare 19115102.
AGILENT_V2_URL = "https://ndownloader.figshare.com/files/33961505"
AGILENT_V2_MD5 = "8c72b4f8518c1a6f2d7bfbc1def46117"
VCROME_HG19_URL = (
    "https://raw.githubusercontent.com/ExpressionAnalysis/CNV_Radar/"
    "master/Vignette/VCRome_2_1_hg19_primary_targets.bed.gz"
)
VCROME_MD5 = "0b8ee60683b0f413d1b05f49dc3572fd"
# NimbleGen 2.1M Human Exome Array annotation zip (hg18), from the Internet
# Archive's 2013 capture of nimblegen.com, and UCSC's hg18 -> hg38 chain.
NIMBLEGEN_21M_URL = (
    "https://web.archive.org/web/20130620181426id_/http://www.nimblegen.com/"
    "downloads/annotation/seqcap_exome/2.1M_Human_Exome_Annotation.zip"
)
NIMBLEGEN_21M_MD5 = "eecaed97cf8fa59fdf67eabf523f7806"
NIMBLEGEN_21M_BED = "2.1M_Human_Exome_Annotation/2.1M_Human_Exome.bed"
HG18_CHAIN_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz"
HG18_CHAIN_MD5 = "cb4ba08996a10b0ded40fae00987d1c8"

# Gene panels, not exomes: left out of the intersection fallback, which would
# otherwise shrink to the panel's genes.
NOT_IN_INTERSECTION = {"tcga_6k_genes"}


def download(url: str, dest: Path) -> None:
    print(f"  downloading {url}", file=sys.stderr)
    with urllib.request.urlopen(url) as r, open(dest, "wb") as f:
        shutil.copyfileobj(r, f)


def download_checked(url: str, dest: Path, md5: str) -> None:
    download(url, dest)
    got = hashlib.md5(dest.read_bytes()).hexdigest()
    if got != md5:
        sys.exit(f"ERROR: md5 mismatch for {url}: got {got}, expected {md5}")


def write_bed3(src_lines, dest: Path, add_chr: bool = False) -> int:
    """Write 3-column BED from raw BED lines (drops any extra columns, and stray
    lines without integer start/end -- the OpenPBTA files each carry a bare
    'chr' line). Returns count."""
    n = 0
    with open(dest, "w") as f:
        for line in src_lines:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            if len(fields) < 3 or not (fields[1].isdigit() and fields[2].strip().isdigit()):
                continue
            chrom = fields[0] if not add_chr or fields[0].startswith("chr") else f"chr{fields[0]}"
            f.write(f"{chrom}\t{fields[1]}\t{fields[2].strip()}\n")
            n += 1
    return n


def target_track(lines):
    """The lines of a multi-track BED's 'target_region' track (Roche/NimbleGen
    design files also carry the baits as 'tiled_region').  A file with no track
    lines is all targets."""
    keep = True
    for line in lines:
        if line.startswith("track"):
            keep = "name=target_region" in line
            continue
        if keep:
            yield line


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def _liftover(bed3: Path, liftover: Path, chain: Path, tmp: Path, label: str, build: str = "hg19"):
    """liftOver a BED3 from `build` to hg38; return the hg38 lines."""
    if not liftover.exists():
        sys.exit(f"ERROR: liftOver binary not found at {liftover} (needed for {label})")
    if not chain.exists():
        sys.exit(f"ERROR: liftOver chain not found at {chain} (needed for {label})")
    hg38 = tmp / f"{label}.hg38.bed"
    unmapped = tmp / f"{label}.unmapped.bed"
    print(f"  lifting {label} {build} -> hg38", file=sys.stderr)
    subprocess.run([str(liftover), str(bed3), str(chain), str(hg38), str(unmapped)], check=True)
    n_unmapped = sum(1 for ln in unmapped.read_text().splitlines()
                     if ln.strip() and not ln.startswith("#"))
    if n_unmapped:
        print(f"  {n_unmapped} {label} intervals dropped during liftover", file=sys.stderr)
    return hg38.read_text().splitlines()


# --- per-design builders: each returns hg38 BED lines -------------------------

def _openpbta_builder(design):
    def build(tmp, liftover, chain, **kw):
        name, md5 = OPENPBTA_BEDS[design]
        src = tmp / name
        download_checked(OPENPBTA_URL + name, src, md5)
        hg19 = tmp / f"{design}.hg19.bed3"
        with open(src) as r:
            write_bed3(r, hg19)                # drops the stray bare 'chr' line
        return _liftover(hg19, liftover, chain, tmp, design)
    return build


def build_agilent_v2(tmp, liftover, chain, **kw):
    gz = tmp / "SureSelect_All_Exon_V2.bed.gz"
    download_checked(AGILENT_V2_URL, gz, AGILENT_V2_MD5)
    hg19 = tmp / "agilent_v2.hg19.bed3"
    with gzip.open(gz, "rt") as r:
        write_bed3(r, hg19, add_chr=True)      # GRCh37 contig names have no 'chr'
    return _liftover(hg19, liftover, chain, tmp, "agilent_v2")


def build_vcrome(tmp, liftover, chain, **kw):
    gz = tmp / "vcrome.hg19.bed.gz"
    download_checked(VCROME_HG19_URL, gz, VCROME_MD5)
    hg19 = tmp / "vcrome.hg19.bed3"
    with gzip.open(gz, "rt") as r:
        write_bed3(r, hg19)
    return _liftover(hg19, liftover, chain, tmp, "vcrome")


def _seqcap_builder(design, option):
    def build(tmp, liftover, chain, seqcap_files=None, **kw):
        path = (seqcap_files or {}).get(design)
        if not path:
            sys.exit(f"ERROR: {design} is needed but {option} was not given (see workflow/README.md).")
        src = Path(path)
        if not src.exists():
            sys.exit(f"ERROR: {option} file not found: {src}")
        print(f"  {design}: {src} (md5 {hashlib.md5(src.read_bytes()).hexdigest()})", file=sys.stderr)
        hg19 = tmp / f"{design}.hg19.bed3"
        with _open_text(src) as r:
            write_bed3(target_track(r), hg19)
        return _liftover(hg19, liftover, chain, tmp, design)
    return build


def build_nimblegen_21m(tmp, liftover, **kw):
    zpath = tmp / "nimblegen_2.1m.zip"
    download_checked(NIMBLEGEN_21M_URL, zpath, NIMBLEGEN_21M_MD5)
    chain = tmp / "hg18ToHg38.over.chain.gz"
    download_checked(HG18_CHAIN_URL, chain, HG18_CHAIN_MD5)
    hg18 = tmp / "nimblegen_2.1m.hg18.bed3"
    with zipfile.ZipFile(zpath) as z, z.open(NIMBLEGEN_21M_BED) as r:
        write_bed3(target_track(io.TextIOWrapper(r)), hg18)
    return _liftover(hg18, liftover, chain, tmp, "nimblegen_2.1m", build="hg18")


BUILDERS = {
    **{design: _openpbta_builder(design) for design in OPENPBTA_BEDS},
    "agilent_v2": build_agilent_v2,
    "vcrome": build_vcrome,
    "seqcap_ez_v2": _seqcap_builder("seqcap_ez_v2", "--seqcap-v2-bed"),
    "seqcap_ez_v3": _seqcap_builder("seqcap_ez_v3", "--seqcap-bed"),
    "nimblegen_2.1m": build_nimblegen_21m,
}
EXOME_DESIGNS = sorted(set(BUILDERS) - NOT_IN_INTERSECTION)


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


def designs_needed(panels):
    """The source designs needed to build `panels`."""
    need = set()
    for panel in panels:
        design, clipped = panel_design(panel)
        need |= set(EXOME_DESIGNS) if design == FALLBACK_DESIGN else {design}
        if clipped:
            need.add(BROAD_DESIGN)
    return need


def panel_lines(panel, built):
    """A panel's BED lines from the built designs."""
    design, clipped = panel_design(panel)
    lines = (intersect_designs([built[d] for d in EXOME_DESIGNS])
             if design == FALLBACK_DESIGN else built[design])
    return intersect_designs([lines, built[BROAD_DESIGN]]) if clipped else lines


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("panels_csv", help="capture_panels_by_maf.TCGA.csv")
    ap.add_argument("output_dir")
    ap.add_argument("--liftover", required=True, help="path to UCSC liftOver binary")
    ap.add_argument("--chain", required=True, help="path to hg19ToHg38 chain file")
    ap.add_argument("--seqcap-bed", default=None,
                    help="SeqCap_EZ_Exome_v3_hg19_UCSCBrowser.bed, for seqcap_ez_v3")
    ap.add_argument("--seqcap-v2-bed", default=None,
                    help="SeqCap_EZ_Exome_v2.bed, for seqcap_ez_v2")
    args = ap.parse_args()

    import pandas as pd

    df = pd.read_csv(args.panels_csv, dtype={"panel": str}, keep_default_na=False)
    df = df[~df["excluded"].astype(str).str.lower().isin({"true", "1"})]
    panels = sorted(set(df["panel"]) - {""})
    unknown = sorted(d for d in designs_needed(panels) if d not in BUILDERS)
    if unknown:
        sys.exit(f"ERROR: panels need design(s) with no builder: {unknown}")
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    seqcap_files = {"seqcap_ez_v3": args.seqcap_bed, "seqcap_ez_v2": args.seqcap_v2_bed}
    liftover, chain = Path(args.liftover), Path(args.chain)

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        built = {d: BUILDERS[d](tmp, liftover=liftover, chain=chain, seqcap_files=seqcap_files)
                 for d in sorted(designs_needed(panels))}
        for panel in panels:
            dest = out_dir / f"{panel}.bed"
            n = write_bed3(panel_lines(panel, built), dest)
            n_mafs = int((df["panel"] == panel).sum())
            print(f"  wrote {dest}  ({n} intervals, {n_mafs} MAFs)", file=sys.stderr)
    print(f"\nPanels written: {len(panels)}  {panels}", file=sys.stderr)


if __name__ == "__main__":
    main()
