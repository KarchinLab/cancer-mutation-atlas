"""How TCGA's capture-design BEDs sit against coding exons, and where the open
masked-MAF calls fall relative to them (CMA-135).

Usage (from the repository root; needs bedtools on PATH):

    uv run --extra test python notes/2026-10-17-tcga-capture-beds/exon_edges.py \
        <capture_kits dir> <ncbiRefSeq.txt.gz> <hg38.chrom.sizes> <calls dir> \
        notes/2026-10-17-tcga-capture-beds

<capture_kits dir> is prepared/TCGA/capture_kits (one hg38 <design>.bed each).
ncbiRefSeq.txt.gz and hg38.chrom.sizes are UCSC's hg38 downloads.  <calls dir>
holds one <design>.tsv per design of open masked-MAF rows (Chromosome,
Start_Position, End_Position, Variant_Type, GDC_FILTER, maf), sampled from MAFs
whose BAMs are all on that design.  Writes edges.png, calls.png and
exon_edges.tsv into the output directory (the last argument); prints the tables in the note to stdout.
"""

from __future__ import annotations

import gzip
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

STD = {f"chr{c}" for c in [*range(1, 23), "X", "Y"]}
EDGE_RANGE = (-60, 150)
CALL_BINS = [(-1, 0, "inside"), (1, 15, "1-15"), (16, 50, "16-50"), (51, 100, "51-100"),
             (101, 200, "101-200"), (201, 1000, "201-1000"), (1001, 10**12, ">1000")]


def bedtools(*args: str, stdin: str | None = None) -> str:
    return subprocess.run(["bedtools", *args], input=stdin, capture_output=True, text=True,
                          check=True).stdout


def write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def merged(path: Path, tmp: Path, name: str) -> Path:
    """Sorted, merged BED3 on standard chromosomes."""
    rows = [ln.split("\t")[:3] for ln in path.read_text().splitlines()
            if ln and not ln.startswith(("#", "track", "browser"))]
    rows = sorted((r for r in rows if r[0] in STD), key=lambda r: (r[0], int(r[1])))
    raw = write(tmp / f"{name}.raw.bed", "".join(f"{c}\t{s}\t{e}\n" for c, s, e in rows))
    return write(tmp / f"{name}.bed", bedtools("merge", "-i", str(raw)))


def coding_exons(refseq: Path, tmp: Path) -> Path:
    """Merged RefSeq coding-exon segments (all transcripts) on standard chromosomes."""
    out = []
    with gzip.open(refseq, "rt") as f:
        for ln in f:
            x = ln.rstrip("\n").split("\t")
            chrom, cds_s, cds_e = x[2], int(x[6]), int(x[7])
            if chrom not in STD or cds_s >= cds_e:
                continue
            for s, e in zip(x[9].split(",")[:-1], x[10].split(",")[:-1]):
                a, b = max(int(s), cds_s), min(int(e), cds_e)
                if a < b:
                    out.append(f"{chrom}\t{a}\t{b}")
    return merged(write(tmp / "cds.unsorted.bed", "\n".join(out) + "\n"), tmp, "cds")


def bp(bed: str) -> int:
    return sum(int(r.split("\t")[2]) - int(r.split("\t")[1]) for r in bed.splitlines() if r)


def edge_overhangs(bed: Path, cds: Path) -> np.ndarray:
    """For each BED interval overlapping coding exons, how far its two edges reach
    past the outermost coding base it overlaps (negative: the edge is inside)."""
    lo: dict[tuple, int] = {}
    hi: dict[tuple, int] = {}
    for r in bedtools("intersect", "-a", str(bed), "-b", str(cds), "-wa", "-wb").splitlines():
        c, s, e, _, cs, ce = r.split("\t")
        k = (c, int(s), int(e))
        lo[k] = min(lo.get(k, 10**12), int(cs))
        hi[k] = max(hi.get(k, -1), int(ce))
    return np.array([lo[k] - k[1] for k in lo] + [k[2] - hi[k] for k in hi])


def distances(points: Path, bed: Path) -> np.ndarray:
    """Distance (bp) from each call to the nearest BED interval; 0 = inside."""
    out = bedtools("closest", "-a", str(points), "-b", str(bed), "-d", "-t", "first")
    return np.array([int(r.split("\t")[-1]) for r in out.splitlines()])


def call_bed(calls: pd.DataFrame, tmp: Path, name: str) -> Path:
    c = calls.copy()
    c["Chromosome"] = c.Chromosome.where(c.Chromosome.str.startswith("chr"), "chr" + c.Chromosome)
    c = c[c.Chromosome.isin(STD)]
    s = c.Start_Position.astype(int) - 1
    e = np.maximum(c.End_Position.astype(int), s + 1)
    rows = sorted(zip(c.Chromosome, s, e), key=lambda r: (r[0], r[1]))
    return write(tmp / f"{name}.calls.bed", "".join(f"{a}\t{b}\t{d}\n" for a, b, d in rows))


def binned(d: np.ndarray) -> list[float]:
    return [100 * float(((d >= lo) & (d <= hi)).mean()) for lo, hi, _ in CALL_BINS]


def main() -> None:
    kit_dir, refseq, sizes, calls_dir, out_dir = map(Path, sys.argv[1:6])
    designs = sorted(p.stem for p in kit_dir.glob("*.bed") if p.stem != "intersection")
    rows = []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        cds = coding_exons(refseq, tmp)
        cds15 = write(tmp / "cds15.bed", bedtools("slop", "-i", str(cds), "-g", str(sizes),
                                                  "-b", "15"))
        print(f"RefSeq coding exons: {bp(cds.read_text()) / 1e6:.1f} Mb\n")
        # MC3's bitgt region was the Broad target BED, i.e. agilent_1.1.
        broad15 = merged(write(tmp / "broad15.raw", bedtools(
            "slop", "-i", str(merged(kit_dir / "agilent_1.1.bed", tmp, "broad")),
            "-g", str(sizes), "-b", "15")), tmp, "broad15")
        coding_not_broad = write(tmp / "cnb.bed", bedtools("subtract", "-a", str(cds15),
                                                           "-b", str(broad15)))
        edges, call_own, call_cds = {}, {}, {}
        for d in designs:
            bed = merged(kit_dir / f"{d}.bed", tmp, d)
            text = bed.read_text()
            total = bp(text)
            in_cds = bp(bedtools("intersect", "-a", str(bed), "-b", str(cds)))
            edges[d] = oh = edge_overhangs(bed, cds)
            row = {"design": d, "Mb": total / 1e6, "pct_in_coding": 100 * in_cds / total,
                   "edges": len(oh), "edge_median": float(np.median(oh)),
                   "edge_mode": Counter(oh.tolist()).most_common(1)[0][0],
                   "edge_pct_le2": 100 * float((oh <= 2).mean()),
                   "edge_pct_gt50": 100 * float((oh > 50).mean())}
            cf = calls_dir / f"{d}.tsv"
            if cf.exists():
                calls = pd.read_csv(cf, sep="\t", dtype=str)
                pts = call_bed(calls, tmp, d)
                call_own[d] = dist = distances(pts, bed)
                call_cds[d] = distances(pts, cds)
                in_cds15 = bedtools("intersect", "-u", "-a", str(pts), "-b", str(cds15))
                in_broad = bedtools("intersect", "-u", "-a", str(pts), "-b", str(broad15))
                own_cnb = write(tmp / f"{d}.cnb.bed", bedtools(
                    "intersect", "-a", str(bed), "-b", str(coding_not_broad)))
                own_cnb = merged(own_cnb, tmp, f"{d}.cnb.m")
                in_cnb = bedtools("intersect", "-u", "-a", str(pts), "-b", str(own_cnb))
                in_own_cds = bedtools("intersect", "-u", "-a", str(pts), "-b", str(cds15))
                own_cds_mb = bp(bedtools("intersect", "-a", str(bed), "-b", str(cds15))) / 1e6
                cnb_mb = bp(own_cnb.read_text()) / 1e6
                flags = Counter(f for v in calls.GDC_FILTER.fillna("") for f in v.split(";") if f)
                row |= {"mafs": calls.maf.nunique(), "calls": len(dist),
                        **{f"calls_{lab}": p for (_, _, lab), p in zip(CALL_BINS, binned(dist))},
                        "calls_pct_in_coding15": 100 * len(in_cds15.splitlines()) / len(dist),
                        "max_dist_outside": int(dist.max()),
                        "calls_pct_in_broad15": 100 * len(in_broad.splitlines()) / len(dist),
                        "own_coding_not_broad_Mb": cnb_mb,
                        "calls_there": len(in_cnb.splitlines()),
                        "calls_expected_there": len(in_own_cds.splitlines()) * cnb_mb / own_cds_mb,
                        "flag_bitgt": flags.get("bitgt", 0),
                        "flag_NonExonic": flags.get("NonExonic", 0)}
            rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv(out_dir / "exon_edges.tsv", sep="\t", index=False, float_format="%.2f")
    print(table.to_string(index=False, float_format=lambda x: f"{x:.1f}"))

    n = len(designs)
    fig, axes = plt.subplots(n, 1, figsize=(8, 1.45 * n), sharex=True)
    bins = np.arange(EDGE_RANGE[0], EDGE_RANGE[1] + 2) - 0.5
    for ax, d in zip(axes, designs):
        oh = np.clip(edges[d], *EDGE_RANGE)
        ax.hist(oh, bins=bins, weights=np.full(len(oh), 100 / len(oh)), color="#3b6ea5")
        ax.axvline(0, color="k", lw=0.6)
        ax.axvline(15, color="#c0392b", lw=0.6, ls="--")
        ax.set_yscale("log")
        ax.set_ylim(0.01, 100)
        ax.text(0.99, 0.85, d, transform=ax.transAxes, ha="right", va="top", fontsize=9)
        ax.set_ylabel("% edges", fontsize=8)
        ax.tick_params(labelsize=8)
    axes[-1].set_xlabel("BED edge past coding-exon edge (bp; negative = inside the exon; "
                        f"clipped to {EDGE_RANGE[0]}..{EDGE_RANGE[1]}; dashed = +15 bp pad)",
                        fontsize=8)
    fig.tight_layout()
    fig.savefig(out_dir / "edges.png", dpi=130)

    called = [d for d in designs if d in call_own]
    fig, ax = plt.subplots(figsize=(8, 3.6))
    width = 0.8 / len(called)
    x = np.arange(len(CALL_BINS))
    for i, d in enumerate(called):
        ax.bar(x + i * width, binned(call_own[d]), width, label=d)
    ax.set_xticks(x + 0.4 - width / 2, [lab for _, _, lab in CALL_BINS])
    ax.set_yscale("log")
    ax.set_ylim(0.01, 100)
    ax.set_xlabel("call distance from its own design's BED (bp)")
    ax.set_ylabel("% of calls")
    ax.legend(fontsize=7, ncol=3)
    fig.tight_layout()
    fig.savefig(out_dir / "calls.png", dpi=130)


if __name__ == "__main__":
    main()
