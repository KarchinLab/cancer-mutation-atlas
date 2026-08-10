#!/usr/bin/env python3
"""
Flag likely technical artifacts in a GDC MAF (hg38).

Combines the checks discussed for the REBC/PTC low-TMB setting:
  - low-mappability / high-signal regions  (ENCODE blacklist v2)
  - segmental duplications                 (optional UCSC genomicSuperDups BED)
  - simple repeats / low complexity         (optional UCSC simpleRepeat BED)
  - pericentromeric position                (hardcoded hg38 acen intervals)
  - clustered calls (paralog mismapping tell)
  - indel low-complexity context
  - VAF distribution + FFPE C>T/G>A deamination tell

Usage:
    python3 flag_artifacts.py tumor.maf \
        --blacklist hg38-blacklist.v2.bed.gz \
        [--segdup grch38_segdup.bed] [--simplerepeat grch38_simpleRepeat.bed] \
        --out flagged.tsv

To build the optional tracks locally (not fetchable in restricted envs):
    # segmental duplications
    wget -O sd.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz
    zcat sd.txt.gz | cut -f2,3,4 | sort -k1,1 -k2,2n > grch38_segdup.bed
    # simple repeats
    wget -O sr.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/simpleRepeat.txt.gz
    zcat sr.txt.gz | cut -f2,3,4 | sort -k1,1 -k2,2n > grch38_simpleRepeat.bed
"""
import argparse
import gzip
import sys
from collections import defaultdict

ACEN = {  # hg38 cytoBand 'acen' (centromere) merged intervals
    "chr1": (121700000, 125184587), "chr2": (91800000, 96002073),
    "chr3": (90400000, 94076514),   "chr4": (49060117, 51760117),
    "chr5": (45669011, 50059807),   "chr6": (58400000, 61880000),
    "chr7": (58100000, 62100000),   "chr8": (43200000, 47200000),
    "chr9": (42200000, 45500000),   "chr10": (38000000, 41600000),
    "chr11": (51000000, 55800000),  "chr12": (33200000, 37800000),
    "chr13": (16500000, 18900000),  "chr14": (16100000, 18200000),
    "chr15": (17500000, 20500000),  "chr16": (35335801, 38335801),
    "chr17": (22813680, 26885980),  "chr18": (15460900, 20861206),
    "chr19": (24498981, 27190874),  "chr20": (26436233, 30038348),
    "chr21": (10864561, 12915808),  "chr22": (12954789, 15054318),
    "chrX": (58605580, 62412542),   "chrY": (10316945, 10544039),
}

def load_bed(path):
    op = gzip.open if path.endswith(".gz") else open
    d = defaultdict(list)
    with op(path, "rt") as f:
        for line in f:
            if line.startswith(("#", "track", "browser")): continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 3: continue
            d[p[0]].append((int(p[1]), int(p[2]), p[3] if len(p) > 3 else ""))
    for c in d: d[c].sort()
    return d

def hit(bed, c, pos):
    for s, e, tag in bed.get(c, []):
        if s <= pos <= e: return tag or "yes"
        if s > pos: break
    return None

def cen_dist(c, pos):
    if c not in ACEN: return None
    s, e = ACEN[c]
    return 0 if s <= pos <= e else min(abs(pos - s), abs(pos - e))

def allele_ctx(ref, alt):
    if len(ref) == 1 and len(alt) == 1: return "SNV"
    seq = ref if len(ref) > len(alt) else alt
    if len(set(seq)) == 1: return "indel:homopolymer"
    for k in (2, 3, 4):
        if len(seq) >= 2*k and all(seq[i:i+k] == seq[:k] for i in range(0, len(seq)-k+1, k)):
            return f"indel:{k}bp-repeat"
    if sum(b in "AT" for b in seq)/len(seq) >= 0.75: return "indel:AT-rich"
    return "indel"

def ffpe_flag(ref, alt):
    return (ref, alt) in {("C", "T"), ("G", "A")}  # cytosine-deamination orientation

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("maf")
    ap.add_argument("--blacklist", required=True)
    ap.add_argument("--segdup"); ap.add_argument("--simplerepeat")
    ap.add_argument("--cluster-window", type=int, default=10)
    ap.add_argument("--out", default="flagged.tsv")
    a = ap.parse_args()

    bl = load_bed(a.blacklist)
    sd = load_bed(a.segdup) if a.segdup else None
    sr = load_bed(a.simplerepeat) if a.simplerepeat else None

    # read MAF (skip # comments, use header row)
    op = gzip.open if a.maf.endswith(".gz") else open
    with op(a.maf, "rt") as f:
        hdr = None; idx = {}; recs = []
        for line in f:
            if line.startswith("#"): continue
            cols = line.rstrip("\n").split("\t")
            if hdr is None: hdr = cols; idx = {h: i for i, h in enumerate(hdr)}; continue
            recs.append(cols)
    # An all-comment or empty MAF never reaches the header branch; say so rather
    # than failing later on an unbound index.
    if hdr is None:
        sys.exit(f"error: no header row found in {a.maf} (file is empty or all comments)")

    def g(cols, name, default=""):
        i = idx.get(name); return cols[i] if i is not None and i < len(cols) else default

    # positions per chrom for clustering
    bychrom = defaultdict(list)
    for cols in recs:
        bychrom[g(cols, "Chromosome")].append(int(g(cols, "Start_Position", "0") or 0))

    with open(a.out, "w") as out:
        out.write("\t".join(["Chromosome","Start_Position","Ref","Alt","blacklist",
                             "segdup","simplerepeat","cen_dist_Mb","allele_ctx",
                             "clustered","VAF","ffpe_orientation","FLAG"]) + "\n")
        for cols in recs:
            c = g(cols, "Chromosome"); pos = int(g(cols, "Start_Position", "0") or 0)
            ref = g(cols, "Reference_Allele")
            alt = g(cols, "Tumor_Seq_Allele2") or g(cols, "Tumor_Seq_Allele1")
            blk = hit(bl, c, pos); sdh = hit(sd, c, pos) if sd else None
            srh = hit(sr, c, pos) if sr else None
            cd = cen_dist(c, pos); cdm = "" if cd is None else f"{cd/1e6:.2f}"
            ctx = allele_ctx(ref, alt)
            clu = any(q != pos and abs(q - pos) < a.cluster_window for q in bychrom[c])
            try:
                ta = float(g(cols, "t_alt_count", "")); td = float(g(cols, "t_depth", ""))
                vaf = f"{ta/td:.3f}" if td else ""
            except ValueError:
                vaf = ""
            ff = ffpe_flag(ref, alt)
            reasons = []
            if blk: reasons.append(f"blacklist:{blk}")
            if sdh: reasons.append("segdup")
            if srh: reasons.append("simplerepeat")
            if cd == 0: reasons.append("in_centromere")
            elif cd is not None and cd < 1_000_000: reasons.append("pericentromeric")
            if clu: reasons.append("clustered")
            if ctx.startswith("indel:"): reasons.append(ctx)
            out.write("\t".join([c, str(pos), ref, alt, blk or "", sdh or "", srh or "",
                                 cdm, ctx, "Y" if clu else "", vaf, "Y" if ff else "",
                                 ";".join(reasons) or "PASS"]) + "\n")
    sys.stderr.write(f"wrote {a.out}\n")

if __name__ == "__main__":
    main()
