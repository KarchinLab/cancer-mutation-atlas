"""Compare MC3's public MAF with GDC's open masked MAFs: where each keeps calls
relative to Broad's agilent_1.1 BED, per sample and sequencing centre.

Usage (from the repository root; needs bedtools on PATH):

    uv run --extra test python notes/2026-10-17-tcga-capture-beds/mc3.py \
        mc3.v0.2.8.PUBLIC.maf.gz \
        whole_exome_agilent_1.1_refseq_plus_3_boosters.targetIntervals.bed \
        gaf_20111020+broad_wex_1.1_hg19.bed \
        calls150.tsv.gz outside150.tsv [callsN.tsv.gz outsideN.tsv ...]

mc3.v0.2.8.PUBLIC.maf.gz is GDC file 1c8cfe5f-e52d-41ba-94da-f15ea1337efc (hg19).
Each calls/outside pair is a GDC call sample and the table
outside.py wrote for it; a GDC call is
"far" when that script put it in the 'elsewhere' group (> 100 bp from the Broad
BED, measured in hg19).  MC3 calls are measured the same way.
"""

from __future__ import annotations

import gzip
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

FAR = 100


def merged(path: str, tmp: Path, name: str) -> Path:
    rows = []
    for ln in Path(path).read_text().splitlines():
        f = ln.split("\t")
        if len(f) >= 3 and f[1].isdigit() and f[2].strip().isdigit():
            rows.append((f[0].removeprefix("chr"), int(f[1]), int(f[2].strip())))
    rows.sort()
    raw = tmp / f"{name}.raw"
    raw.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in rows))
    out = tmp / f"{name}.bed"
    out.write_text(subprocess.run(["bedtools", "merge", "-i", str(raw)], capture_output=True,
                                  text=True, check=True).stdout)
    return out


def closest(points: Path, bed: Path) -> list[int]:
    out = subprocess.run(["bedtools", "closest", "-a", str(points), "-b", str(bed), "-d",
                          "-t", "first"], capture_output=True, text=True, check=True).stdout
    return [int(r.rsplit("\t", 1)[1]) for r in out.splitlines()]


def main() -> None:
    mc3_maf, broad19, gaf19, *pairs = sys.argv[1:]
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        broad, gaf = merged(broad19, tmp, "broad"), merged(gaf19, tmp, "gaf")
        rows = []
        with gzip.open(mc3_maf, "rt") as f:
            next(f)
            for ln in f:
                x = ln.split("\t", 16)
                rows.append((x[4], int(x[5]) - 1, x[15]))
        rows.sort()
        pts = tmp / "mc3.bed"
        pts.write_text("".join(f"{c}\t{p}\t{p + 1}\t{s}\n" for c, p, s in rows))
        mc3 = pd.DataFrame(rows, columns=["chrom", "pos0", "bc"])
        mc3["dist_broad"] = closest(pts, broad)
        mc3["dist_gaf"] = closest(pts, gaf)
    n = len(mc3)
    print(f"MC3 public calls: {n:,}")
    print(f"  > {FAR} bp from Broad agilent_1.1: {(mc3.dist_broad > FAR).sum():,} "
          f"({100 * (mc3.dist_broad > FAR).mean():.1f}%)")
    print(f"  inside MC3 GAF + Broad BED: {100 * (mc3.dist_gaf == 0).mean():.2f}%; "
          f"> {FAR} bp from it: {100 * (mc3.dist_gaf > FAR).mean():.3f}%\n")
    per = mc3.assign(far=mc3.dist_broad > FAR).groupby("bc").agg(
        mc3_calls=("far", "size"), mc3_far=("far", "sum"))

    samples = []
    for calls, outside in zip(pairs[::2], pairs[1::2]):
        d = pd.read_csv(calls, sep="\t", dtype=str, low_memory=False,
                        usecols=["maf", "Tumor_Sample_Barcode"])
        o = pd.read_csv(outside, sep="\t", dtype=str)
        far = o[o.group == "elsewhere"].groupby("maf").size()
        g = d.groupby("maf").agg(bc=("Tumor_Sample_Barcode", "first"),
                                 gdc_calls=("maf", "size")).reset_index()
        g["gdc_far"] = g.maf.map(far).fillna(0).astype(int)
        samples.append(g)
    g = pd.concat(samples).drop_duplicates("maf").merge(per, on="bc", how="left")
    g["center"] = g.bc.str.split("-").str[6]
    g["in_mc3"] = g.mc3_calls.notna()
    print(g.groupby(["center", "in_mc3"]).agg(
        mafs=("maf", "size"), gdc_calls=("gdc_calls", "sum"), gdc_far=("gdc_far", "sum"),
        mc3_calls=("mc3_calls", "sum"), mc3_far=("mc3_far", "sum")).to_string())
    print("\nMAFs with a far GDC call:")
    print(g[g.gdc_far > 0].sort_values("gdc_far", ascending=False)[
        ["bc", "center", "gdc_calls", "gdc_far", "mc3_calls", "mc3_far"]].to_string(index=False))


if __name__ == "__main__":
    main()
