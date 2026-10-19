"""Share of open-MAF calls covered if MAFs in MC3 use agilent_1.1 and the rest
use their own (unclipped) design BED.

Usage (from the repository root; needs bedtools on PATH):

    uv run --extra test python notes/2026-10-17-tcga-capture-beds/estimate.py \
        maf_master.tsv <hg38 design BED dir> hg38.chrom.sizes calls1.tsv.gz [calls2.tsv.gz ...]

maf_master.tsv is from mafmeta.py; the BED dir holds the archived unpadded hg38
<design>.bed files (tcga_capture_beds/hg38); calls TSVs have maf, Chromosome and
Start_Position columns (as outside.py --fetch writes).  The old 'intersection'
fallback is rebuilt as the overlap of every exome design.  All BEDs are padded
15 bp.  A = each MAF against its scheme's BED; B = inside both agilent_1.1 and the
design BED.  Prints per-group and per-design tables and a cohort estimate that
weights the MC3 and non-MC3 groups by their MAF counts.
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

PAD = 15
DESIGNS = ["agilent_1.1", "agilent_designed_120", "agilent_plus_tcga_6k", "tcga_6k_genes", "agilent_v2",
           "vcrome", "seqcap_ez_v2", "seqcap_ez_v3", "nimblegen_2.1m"]


def sh(cmd: str, inp: str | None = None) -> str:
    return subprocess.run(cmd, shell=True, input=inp, capture_output=True, text=True, check=True).stdout


def main() -> None:
    master, bed_dir, sizes, *call_files = sys.argv[1:]
    m = pd.read_csv(master, sep="\t")
    m = m[~m.excluded.astype(bool) & m.kit_safe_name.notna() & (m.kit_safe_name != "excluded")]
    m = m.set_index("file_id")
    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        for d in DESIGNS:
            sh(f"cut -f1-3 {bed_dir}/{d}.bed | LC_ALL=C sort -k1,1 -k2,2n | bedtools merge > {t}/{d}.raw")
        exomes = [d for d in DESIGNS if d != "tcga_6k_genes"]
        sh(f"cp {t}/{exomes[0]}.raw {t}/intersection.raw")
        for d in exomes[1:]:
            sh(f"bedtools intersect -a {t}/intersection.raw -b {t}/{d}.raw | LC_ALL=C sort -k1,1 -k2,2n"
               f" | bedtools merge > {t}/x && mv {t}/x {t}/intersection.raw")
        for d in [*DESIGNS, "intersection"]:
            sh(f"bedtools slop -i {t}/{d}.raw -g {sizes} -b {PAD} | LC_ALL=C sort -k1,1 -k2,2n"
               f" | bedtools merge > {t}/{d}.bed")
        calls = pd.concat(pd.read_csv(f, sep="\t", dtype=str, low_memory=False,
                                      usecols=["maf", "Chromosome", "Start_Position"]) for f in call_files)
        calls = calls.drop_duplicates()
        calls = calls[calls.maf.isin(m.index)].reset_index(drop=True)
        calls["key"] = calls.index.astype(str)
        calls["design"] = calls.maf.map(m.kit_safe_name)
        calls["in_mc3"] = calls.maf.map(m.in_mc3).astype(bool)
        lines = [f"{c}\t{int(p) - 1}\t{p}\t{k}"
                 for c, p, k in sorted(zip(calls.Chromosome, calls.Start_Position.astype(int), calls.key))]

        def inside(bed: str, keys: set[str] | None = None) -> set[str]:
            text = "".join(ln + "\n" for ln in lines if keys is None or ln.rsplit("\t", 1)[1] in keys)
            return {r.split("\t")[3] for r in sh(f"bedtools intersect -u -a - -b {bed}", text).splitlines()}

        in11 = inside(f"{t}/agilent_1.1.bed")
        indesign: set[str] = set()
        for d, g in calls.groupby("design"):
            indesign |= inside(f"{t}/{d}.bed", set(g.key))
    calls["in_11"] = calls.key.isin(in11)
    calls["in_design"] = calls.key.isin(indesign)
    calls["A"] = calls.in_11.where(calls.in_mc3, calls.in_design)
    calls["B"] = calls.in_11 & calls.in_design
    per = calls.groupby("maf").agg(n=("key", "size"), A=("A", "sum"), B=("B", "sum"),
                                   in_mc3=("in_mc3", "first"), design=("design", "first"))

    def row(df: pd.DataFrame, label: str) -> None:
        print(f"{label:<28} MAFs {len(df):>4}  calls {df.n.sum():>7,}  A {100 * df.A.sum() / df.n.sum():6.2f}%"
              f"  B {100 * df.B.sum() / df.n.sum():6.2f}%")

    mc3, non = per[per.in_mc3], per[~per.in_mc3]
    row(mc3, "in MC3"), row(non, "not in MC3")
    for label, grp in (("not in MC3", non), ("in MC3", mc3)):
        print(f"\n{label}, by design:")
        for d, g in grp.groupby("design"):
            row(g, f"  {d}")
    n_mc3, n_non = int(m.in_mc3.sum()), int((~m.in_mc3).sum())
    w_mc3, w_non = mc3.n.mean() * n_mc3, non.n.mean() * n_non
    for col in ("A", "B"):
        est = (mc3[col].sum() / mc3.n.sum() * w_mc3 + non[col].sum() / non.n.sum() * w_non) / (w_mc3 + w_non)
        print(f"cohort estimate {col}: {100 * est:.2f}% (non-MC3 share of calls {100 * w_non / (w_mc3 + w_non):.1f}%)")


if __name__ == "__main__":
    main()
