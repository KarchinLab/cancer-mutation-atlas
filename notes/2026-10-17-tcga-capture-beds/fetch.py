"""Sample open masked MAFs per TCGA capture design for
exon_edges.py.

Usage (from the repository root):

    uv run --extra test python notes/2026-10-17-tcga-capture-beds/fetch.py \
        prepared/metadata/capture_kits_by_maf.TCGA.csv calls/

Takes up to 25 non-excluded MAFs per design whose linked BAMs are all on that
design (seed 1), downloads each from the GDC API, and writes <out>/<design>.tsv
with the variant positions, Variant_Type, Variant_Classification and GDC_FILTER.
"""

import io
import random
import sys
import time
from pathlib import Path

import pandas as pd
import requests

N = 25
by_maf, out = sys.argv[1], Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
m = pd.read_csv(by_maf)
m = m[~m.excluded]
m["design"] = m.designs.fillna("").map(
    lambda s: s.split("|")[0] if s and len(set(s.split("|"))) == 1 else None)
for design, grp in m.dropna(subset=["design"]).groupby("design"):
    if design == "fallback":
        continue
    random.seed(1)
    ids = random.sample(list(grp.file_id), min(N, len(grp)))
    frames = []
    for fid in ids:
        for _ in range(6):
            try:
                r = requests.get(f"https://api.gdc.cancer.gov/data/{fid}", timeout=120)
                r.raise_for_status()
                break
            except requests.RequestException:
                time.sleep(3)
        else:
            print(f"  giving up on {fid}", file=sys.stderr)
            continue
        df = pd.read_csv(io.BytesIO(r.content), sep="\t", comment="#", compression="gzip",
                         dtype=str, usecols=["Chromosome", "Start_Position", "End_Position",
                                             "Variant_Type", "Variant_Classification",
                                             "GDC_FILTER"])
        df["maf"] = fid
        frames.append(df)
    calls = pd.concat(frames)
    calls.to_csv(out / f"{design}.tsv", sep="\t", index=False)
    print(f"{design}: {len(grp)} MAFs, {len(ids)} sampled, {len(calls)} calls", file=sys.stderr)
