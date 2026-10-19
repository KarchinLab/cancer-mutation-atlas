"""Summarise GDC protected (controlled-access) TCGA MAFs against capture regions,
writing aggregate counts only -- no positions, alleles or genes -- so the output
can leave the controlled environment.

The protected MAF is GDC's "Aggregated Somatic Mutation" file from the "Aliquot
Ensemble Somatic Variant Merging and Masking" workflow: the same calls as the
open masked MAF before masking, with GDC_FILTER, MC3_Overlap, GDC_Valid_Somatic
and the other masking inputs intact.

Usage (pandas only):

    python protected.py \
        protected_sample.tsv <maf_dir> <bed_dir> > protected_summary.tsv

protected_sample.tsv lists the files (protected_file_id, protected_file_name,
design, stratum, ...).  Each MAF is found as <maf_dir>/<protected_file_id>/<name>
(the gdc-client layout) or <maf_dir>/<name>.  <bed_dir> holds hg38 BEDs:
agilent_1.1.bed, one <design>.bed per design (intersection.bed included) and
mc3_gaf_broad.hg38.bed (MC3's GAF + Broad region, lifted from hg19).

Output: one row per (file, category combination) with a call count `n`.
Categories: distance to agilent_1.1 (inside / 1-15 / 16-100 / 101-1000 / >1000
bp), inside the case's own design ±15 bp, inside MC3's GAF + Broad region ±15
bp, the GDC_FILTER flags that decide masking (bitgt, NonExonic, ndp, gdc_pon,
other), MC3_Overlap, GDC_Valid_Somatic, Mutation_Status, FILTER (PASS /
panel_of_normals / other) and whether GDC's documented masking rules would keep
the call (kept_by_rules).  A second section, after a '#' line, counts every
GDC_FILTER token per file.
"""

from __future__ import annotations

import bisect
import gzip
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

PAD = 15
BINS = [(0, "inside"), (15, "1-15"), (100, "16-100"), (1000, "101-1000")]
REMOVE_A = {"Gapfiller", "ContEst", "multiallelic", "nonselectedaliquot", "BCR_Duplicate", "BadSeq"}
REMOVE_E = {"ndp", "NonExonic", "bitgt", "gdc_pon"}


class Regions:
    """Merged BED intervals per chromosome, for distance-to-nearest lookups."""

    def __init__(self, path: Path):
        by: dict[str, list[tuple[int, int]]] = {}
        for ln in path.read_text().splitlines():
            f = ln.split("\t")
            if len(f) >= 3 and f[1].isdigit():
                by.setdefault(f[0], []).append((int(f[1]), int(f[2])))
        self.starts, self.ends = {}, {}
        for c, ivs in by.items():
            ivs.sort()
            merged: list[list[int]] = []
            for s, e in ivs:
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            self.starts[c] = [s for s, _ in merged]
            self.ends[c] = [e for _, e in merged]

    def distance(self, chrom: str, pos0: int) -> int:
        """0 inside an interval, else bp to the nearest one (huge if none)."""
        starts = self.starts.get(chrom)
        if not starts:
            return 10**9
        ends = self.ends[chrom]
        i = bisect.bisect_right(starts, pos0) - 1
        best = 10**9
        if i >= 0:
            best = 0 if pos0 < ends[i] else pos0 - ends[i] + 1
        if i + 1 < len(starts):
            best = min(best, starts[i + 1] - pos0)
        return best


def dist_class(d: int) -> str:
    for limit, label in BINS:
        if d <= limit:
            return label
    return ">1000"


def truthy(v) -> str:
    s = str(v).strip().lower()
    return "NA" if s in {"", "nan", "none", ".", "na"} else ("True" if s in {"true", "1", "yes"} else "False")


def kept_by_rules(r) -> bool:
    """GDC Data User's Guide, Somatic MAF File Generation, rules a-h."""
    flags = set(str(r.get("GDC_FILTER", "")).split(";")) - {"", "nan"}
    if str(r.get("Mutation_Status", "Somatic")) != "Somatic" or flags & REMOVE_A:
        return False
    if truthy(r.get("GDC_Valid_Somatic")) == "True":
        return True
    if str(r.get("FILTER", "PASS")) not in {"PASS", "panel_of_normals"}:
        return False
    if truthy(r.get("MC3_Overlap")) == "True":
        return True
    if flags & REMOVE_E:
        return False
    if str(r.get("SOMATIC", "")).strip() not in {"", "nan"}:
        return True
    return str(r.get("dbSNP_RS", "")).strip() in {"", "nan", "novel"}


def find_maf(maf_dir: Path, fid: str, name: str) -> Path | None:
    for p in (maf_dir / fid / name, maf_dir / name):
        if p.exists():
            return p
    return None


def main() -> None:
    sample, maf_dir, bed_dir = pd.read_csv(sys.argv[1], sep="\t"), Path(sys.argv[2]), Path(sys.argv[3])
    broad = Regions(bed_dir / "agilent_1.1.bed")
    gaf = Regions(bed_dir / "mc3_gaf_broad.hg38.bed")
    designs: dict[str, Regions] = {}
    rows, tokens, missing_cols = [], [], set()
    for r in sample.itertuples(index=False):
        path = find_maf(maf_dir, r.protected_file_id, r.protected_file_name)
        if path is None:
            print(f"missing {r.protected_file_id}", file=sys.stderr)
            continue
        with gzip.open(path, "rt") if path.suffix == ".gz" else open(path) as f:
            df = pd.read_csv(f, sep="\t", comment="#", dtype=str, low_memory=False)
        for col in ("GDC_FILTER", "MC3_Overlap", "GDC_Valid_Somatic", "Mutation_Status", "FILTER",
                    "SOMATIC", "dbSNP_RS"):
            if col not in df.columns:
                missing_cols.add(col)
        if r.design not in designs and (bed_dir / f"{r.design}.bed").exists():
            designs[r.design] = Regions(bed_dir / f"{r.design}.bed")
        own = designs.get(r.design)
        chrom = df["Chromosome"].map(lambda c: c if str(c).startswith("chr") else f"chr{c}")
        pos0 = df["Start_Position"].astype(int) - 1
        flags = df.get("GDC_FILTER", pd.Series([""] * len(df))).fillna("").str.split(";")
        out = pd.DataFrame({
            "dist_agilent_1.1": [dist_class(broad.distance(c, p)) for c, p in zip(chrom, pos0)],
            "in_own_design": ["NA" if own is None else str(own.distance(c, p) <= PAD)
                              for c, p in zip(chrom, pos0)],
            "in_mc3_gaf_broad": [str(gaf.distance(c, p) <= PAD) for c, p in zip(chrom, pos0)],
            "bitgt": flags.map(lambda x: "bitgt" in x),
            "NonExonic": flags.map(lambda x: "NonExonic" in x),
            "ndp": flags.map(lambda x: "ndp" in x),
            "gdc_pon": flags.map(lambda x: "gdc_pon" in x),
            "other_flag": flags.map(lambda x: bool(set(x) - REMOVE_E - {""})),
            "MC3_Overlap": df.get("MC3_Overlap", pd.Series(["NA"] * len(df))).map(truthy),
            "GDC_Valid_Somatic": df.get("GDC_Valid_Somatic", pd.Series(["NA"] * len(df))).map(truthy),
            "Mutation_Status": df.get("Mutation_Status", pd.Series(["NA"] * len(df))).fillna("NA"),
            "FILTER": df.get("FILTER", pd.Series(["NA"] * len(df))).fillna("NA").map(
                lambda v: v if v in {"PASS", "panel_of_normals", "NA"} else "other"),
            "kept_by_rules": [kept_by_rules(x) for x in df.to_dict("records")],
        })
        g = out.value_counts().rename("n").reset_index()
        g.insert(0, "stratum", r.stratum)
        g.insert(0, "design", r.design)
        g.insert(0, "protected_file_id", r.protected_file_id)
        rows.append(g)
        for tok, n in Counter(t for x in flags for t in x if t).items():
            tokens.append((r.protected_file_id, tok, n))
    if missing_cols:
        print(f"columns absent from some files: {sorted(missing_cols)}", file=sys.stderr)
    pd.concat(rows).to_csv(sys.stdout, sep="\t", index=False)
    print("# GDC_FILTER token counts per file")
    pd.DataFrame(tokens, columns=["protected_file_id", "GDC_FILTER_token", "n"]).to_csv(
        sys.stdout, sep="\t", index=False)


if __name__ == "__main__":
    main()
