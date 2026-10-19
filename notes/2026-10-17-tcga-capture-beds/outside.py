"""Which open TCGA masked-MAF calls fall outside Broad's agilent_1.1 target BED?

Usage (from the repository root; needs bedtools and UCSC liftOver on PATH):

    uv run --extra test python notes/2026-10-17-tcga-capture-beds/outside.py \
        calls.tsv.gz agilent_1.1.hg38.bed \
        whole_exome_agilent_1.1_refseq_plus_3_boosters.targetIntervals.bed \
        hg38ToHg19.over.chain.gz gaf_20111020+broad_wex_1.1_hg19.bed > outside.tsv

calls.tsv.gz: open masked-MAF rows (as written by --fetch N SEED, below).  The
agilent_1.1 BEDs are the hg38 build (prepared/TCGA/capture_kits/agilent_1.1.bed)
and OpenPBTA's hg19 original.  The last BED is MC3's GAF + Broad file from GDC
(file b1e303a5-a542-4389-8ddb-1d151218be75).

Each call is measured against the hg38 BED, then lifted back to hg19 and measured
against the original, so liftover losses show up as "inside in hg19".  Prints a
summary to stderr and one row per call outside the hg38 BED (±15 bp) to stdout.

    ... outside.py --fetch 150 3 calls.tsv.gz

downloads a random sample of 150 open TCGA masked MAFs (seed 3) instead, and

    ... outside.py --fetch 60 1 vcrome60.tsv.gz capture_kits_by_maf.TCGA.csv vcrome

samples only MAFs whose linked BAMs are all on one design (from sorted file ids);

    ... outside.py --fetch-ids ids.txt calls.tsv.gz

fetches exactly the open MAFs listed (one file id per line).
"""

from __future__ import annotations

import io
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pandas as pd
import requests

PAD = 15


def fetch(n: int, seed: int, out: str, by_maf: str | None = None,
          design: str | None = None, ids: list[str] | None = None) -> None:
    filters = {"op": "and", "content": [
        {"op": "=", "content": {"field": "cases.project.program.name", "value": "TCGA"}},
        {"op": "=", "content": {"field": "data_type", "value": "Masked Somatic Mutation"}},
        {"op": "=", "content": {"field": "access", "value": "open"}}]}
    hits = requests.post("https://api.gdc.cancer.gov/files", timeout=300, json={
        "filters": filters, "fields": "file_id,cases.project.project_id", "size": 20000,
    }).json()["data"]["hits"]
    random.seed(seed)
    if ids is not None:
        by_id = {h["file_id"]: h for h in hits}
        chosen = [by_id[f] for f in ids]
    elif design:
        m = pd.read_csv(by_maf)
        pool = sorted(m[~m.excluded & (m.designs == f"{design}|{design}")].file_id)
        by_id = {h["file_id"]: h for h in hits}
        chosen = [by_id[f] for f in random.sample(pool, n)]
    else:
        chosen = random.sample(hits, n)
    frames = []
    for h in chosen:
        for _ in range(6):
            try:
                r = requests.get(f"https://api.gdc.cancer.gov/data/{h['file_id']}", timeout=120)
                r.raise_for_status()
                break
            except requests.RequestException:
                time.sleep(3)
        else:
            continue
        df = pd.read_csv(io.BytesIO(r.content), sep="\t", comment="#", compression="gzip",
                         dtype=str, low_memory=False)
        df["maf"] = h["file_id"]
        df["project"] = h["cases"][0]["project"]["project_id"]
        frames.append(df)
    pd.concat(frames).to_csv(out, sep="\t", index=False)
    print(f"{len(frames)} of {len(hits)} MAFs sampled", file=sys.stderr)


def sorted_bed(path: Path, tmp: Path, name: str, strip_chr: bool = False) -> Path:
    rows = []
    for ln in path.read_text().splitlines():
        f = ln.split("\t")
        if len(f) >= 3 and f[1].isdigit() and f[2].strip().isdigit():
            c = f[0].removeprefix("chr") if strip_chr else f[0]
            rows.append((c, int(f[1]), int(f[2].strip())))
    rows.sort()
    out = tmp / f"{name}.bed"
    out.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in rows))
    merged = subprocess.run(["bedtools", "merge", "-i", str(out)], capture_output=True,
                            text=True, check=True).stdout
    out.write_text(merged)
    return out


def distances(points: list[tuple[str, int, str]], bed: Path) -> dict[str, int]:
    points = sorted(points)
    text = "".join(f"{c}\t{p}\t{p + 1}\t{k}\n" for c, p, k in points)
    out = subprocess.run(["bedtools", "closest", "-a", "-", "-b", str(bed), "-d", "-t", "first"],
                         input=text, capture_output=True, text=True, check=True).stdout
    return {r.split("\t")[3]: int(r.split("\t")[-1]) for r in out.splitlines()}


def main() -> None:
    if sys.argv[1] == "--fetch-ids":
        ids = [ln.strip() for ln in Path(sys.argv[2]).read_text().splitlines() if ln.strip()]
        fetch(len(ids), 0, sys.argv[3], ids=ids)
        return
    if sys.argv[1] == "--fetch":
        fetch(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], *sys.argv[5:7])
        return
    calls_path, broad38, broad19, chain, gaf19 = sys.argv[1:6]
    d = pd.read_csv(calls_path, sep="\t", dtype=str, low_memory=False)
    d["key"] = [str(i) for i in range(len(d))]
    d["pos0"] = d.Start_Position.astype(int) - 1
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        b38 = sorted_bed(Path(broad38), tmp, "b38")
        b19 = sorted_bed(Path(broad19), tmp, "b19", strip_chr=True)
        g19 = sorted_bed(Path(gaf19), tmp, "g19", strip_chr=True)
        d["dist_hg38"] = d.key.map(distances(list(zip(d.Chromosome, d.pos0, d.key)), b38))
        out = d[d.dist_hg38 > PAD].copy()
        src = tmp / "o38.bed"
        src.write_text("".join(f"{c}\t{p}\t{p + 1}\t{k}\n"
                               for c, p, k in zip(out.Chromosome, out.pos0, out.key)))
        lifted, unmapped = tmp / "o19.bed", tmp / "o19.unmapped"
        subprocess.run(["liftOver", str(src), chain, str(lifted), str(unmapped)],
                       capture_output=True, check=True)
        pts = [(r.split("\t")[0].removeprefix("chr"), int(r.split("\t")[1]), r.split("\t")[3])
               for r in lifted.read_text().splitlines()]
        out["dist_hg19"] = out.key.map(distances(pts, b19))
        out["dist_mc3_gaf"] = out.key.map(distances(pts, g19))
    out["group"] = [
        "unmapped to hg19" if pd.isna(h) else
        "inside in hg19 (liftover loss)" if h <= PAD else
        "within 100 bp of a target" if h <= 100 else "elsewhere"
        for h in out.dist_hg19]
    log = lambda *a: print(*a, file=sys.stderr)
    log(f"{len(d)} calls in {d.maf.nunique()} MAFs; outside hg38 agilent_1.1 ±{PAD} bp: "
        f"{len(out)} ({100 * len(out) / len(d):.2f}%)")
    log(out.group.value_counts().to_string())
    log("GDC_FILTER on them:", out.GDC_FILTER.fillna("(none)").value_counts().to_dict())
    cols = ["Chromosome", "Start_Position", "Hugo_Symbol", "Variant_Classification", "group",
            "dist_hg38", "dist_hg19", "dist_mc3_gaf", "callers", "GDC_FILTER", "project", "maf"]
    out[cols].to_csv(sys.stdout, sep="\t", index=False)


if __name__ == "__main__":
    main()
