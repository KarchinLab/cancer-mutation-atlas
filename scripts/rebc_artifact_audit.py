#!/usr/bin/env python3
"""Audit suspiciously-recurrent REBC variants and test candidate artifact reasons.

A diagnostic tool, not a production filter.  It reads the per-sample Mutect2
VCFs (GDC REBC layout), pools evidence across samples, and assigns each recurrent
site a candidate artifact reason, so we can judge whether the reasons hold up on
this radiation-thyroid cohort.

REBC is DSB-driven, so a low Ti/Tv is largely the true biology — Ti/Tv is printed
but is NOT a target.  The frequency-independent discriminators carry the weight:

  high_freq     carrier frequency > --freq-threshold of the cases (flat
                denominator; a site filtered in one case is filtered in all).
  repeat        RepeatMasker overlap.  Conservative classes (Simple_repeat,
                Low_complexity, Satellite) flag standalone; transposable-element
                classes (LTR/LINE/SINE) only flag when also high_freq.
  orientation   pooled F1R2/F2R1 imbalance in the OxoG (C>A/G>T) or FFPE
                (C>T/G>A) substitution classes.
  strand_bias   pooled SB (Fisher strand) imbalance for the alt allele.

VAF columns test the strongest tell: a real recurrent event is clonal in at least
one patient (high VAF), whereas a systematic low-level artifact sits at the
detection floor in every carrier.  See mean_vaf / het_frac / max_vaf / n_vaf_gt*.

Usage:
    uv run python scripts/rebc_artifact_audit.py \
        --metadata-csv  <base>/prepared/metadata/mutect2.rawsnv.REBC.csv \
        --rebc-data-dir <base>/data/REBC \
        --rmsk hg38.rmsk.txt.gz --out rebc_audit.tsv

RepeatMasker track (one-time, ~200 MB):
    wget -O hg38.rmsk.txt.gz \
        https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz
    # used as-is; UCSC rmsk.txt cols 6/7/8 = genoName/Start/End, 11 = repName,
    # 12 = repClass.  A plain BED (chrom,start,end[,name[,class]]) also works.
"""
from __future__ import annotations

import argparse
import bisect
import glob
import gzip
import math
import os
import sys
from collections import defaultdict

# --- substitution classes -------------------------------------------------

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
OXOG = {("C", "A"), ("G", "T")}      # 8-oxoguanine signature
FFPE = {("C", "T"), ("G", "A")}      # cytosine-deamination signature

CONSERVATIVE_REPEAT = {"Simple_repeat", "Low_complexity", "Satellite"}
TE_REPEAT = {"LTR", "LINE", "SINE"}


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


# --- RepeatMasker --------------------------------------------------------

def load_rmsk(path):
    """Load UCSC rmsk.txt(.gz) or a BED into {chrom: (starts, ivals)}.

    UCSC rmsk.txt is detected by column count (>=12, cols 5/6/7/10/11); otherwise
    the file is read as BED (cols 0/1/2[/3[/4]]).  Intervals are 0-based half-open.
    """
    raw = defaultdict(list)
    with _open(path) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 12 and p[5].startswith("chr"):      # UCSC rmsk.txt
                chrom, start, end, name, cls = p[5], p[6], p[7], p[10], p[11]
            elif len(p) >= 3:                                # BED
                chrom, start, end = p[0], p[1], p[2]
                name = p[3] if len(p) > 3 else ""
                cls = p[4] if len(p) > 4 else name
            else:
                continue
            try:
                raw[chrom].append((int(start), int(end), cls, name))
            except ValueError:
                continue
    out = {}
    for chrom, ivals in raw.items():
        ivals.sort()
        starts = [s for s, _, _, _ in ivals]
        out[chrom] = (starts, ivals)
    return out


def rmsk_hit(rmsk, chrom, pos0):
    """Return (class, name) of the RepeatMasker interval covering 0-based pos0."""
    entry = rmsk.get(chrom)
    if entry is None:
        return None, None
    starts, ivals = entry
    # Rightmost interval starting at/before pos0, then scan back over a bounded
    # window so a long interval (satellite/LINE) that started earlier but still
    # covers pos0 is found even when shorter intervals sort in front of it.
    i = bisect.bisect_right(starts, pos0) - 1
    j = i
    while j >= 0 and j > i - 64:
        s, e, cls, name = ivals[j]
        if s <= pos0 < e:
            return cls, name
        j -= 1
    return None, None


# --- VCF parsing ---------------------------------------------------------

class SiteAgg:
    __slots__ = (
        "alt_f1r2",
        "alt_f2r1",
        "alt_fwd",
        "alt_reads",
        "alt_rev",
        "filt",
        "n_called",
        "n_carriers",
        "vaf_clonal_n",
        "vaf_het",
        "vaf_max",
        "vaf_n",
        "vaf_sum",
    )

    def __init__(self):
        self.n_called = 0          # samples where the site appeared at all
        self.n_carriers = 0        # samples where it passed our inclusion rules
        self.alt_f1r2 = 0
        self.alt_f2r1 = 0
        self.alt_fwd = 0
        self.alt_rev = 0
        self.alt_reads = 0
        self.filt = defaultdict(int)   # FILTER token -> sample count
        self.vaf_sum = 0.0         # sum of per-carrier VAF (alt/(ref+alt))
        self.vaf_n = 0             # carriers with usable depth
        self.vaf_het = 0           # carriers with VAF in the germline-het band
        self.vaf_max = 0.0         # highest per-carrier VAF seen at this site
        self.vaf_clonal_n = 0      # carriers with VAF above --vaf-clonal


def _ints(s):
    try:
        return [int(x) if x != "." else 0 for x in s.split(",")]
    except ValueError:
        return None


def parse_vcf(path, sites, min_tumor_ad, seen=None, vaf_clonal=0.20):
    """Accumulate one sample's records into the shared ``sites`` dict.

    Inclusion (matches the production REBC parser): FILTER PASS/., normal 0/0,
    tumor non-ref, alt AD >= min_tumor_ad.  Records failing FILTER are still
    counted (n_called + filt tally) so we can see the caller's verdict.

    ``seen`` is an optional per-case set of site keys: when a case has multiple
    VCFs (aliquots), it dedups carrier accumulation so one case counts once per
    site.  The n_called/filt diagnostic tally is left per-VCF.
    Returns the tumor sample name.
    """
    tumor = normal = None
    tcol = ncol = None
    with _open(path) as f:
        for line in f:
            line = line.rstrip("\n\r")
            if line.startswith("##"):
                if line.startswith("##tumor_sample="):
                    tumor = line.split("=", 1)[1]
                elif line.startswith("##normal_sample="):
                    normal = line.split("=", 1)[1]
                continue
            if line.startswith("#CHROM"):
                cols = line.split("\t")
                for i, c in enumerate(cols):
                    if c == tumor:
                        tcol = i
                    elif c == normal:
                        ncol = i
                if tcol is None or ncol is None:        # positional fallback
                    tcol, ncol = len(cols) - 1, len(cols) - 2
                continue
            # Both are set together by the #CHROM branch above (the fallback
            # assigns each), so this only fires on a VCF with no #CHROM line.
            if tcol is None or ncol is None:
                continue
            fields = line.split("\t")
            try:
                chrom = fields[0] if fields[0].startswith("chr") else "chr" + fields[0]
                pos = int(fields[1])
                ref, alt_str, filt, fmt = fields[3], fields[4], fields[6], fields[8]
            except (IndexError, ValueError):
                continue

            fk = fmt.split(":")
            try:
                gt_i = fk.index("GT")
            except ValueError:
                continue
            ad_i = fk.index("AD") if "AD" in fk else None
            f1_i = fk.index("F1R2") if "F1R2" in fk else None
            f2_i = fk.index("F2R1") if "F2R1" in fk else None
            sb_i = fk.index("SB") if "SB" in fk else None

            td = fields[tcol].split(":")
            nd = fields[ncol].split(":")
            tgt = td[gt_i].replace("|", "/").split("/")
            ngt = nd[gt_i].replace("|", "/").split("/")

            alts = alt_str.split(",")
            alt_idxs = {int(a) for a in tgt if a not in ("0", ".")}
            tad = _ints(td[ad_i]) if ad_i is not None and ad_i < len(td) else None
            tf1 = _ints(td[f1_i]) if f1_i is not None and f1_i < len(td) else None
            tf2 = _ints(td[f2_i]) if f2_i is not None and f2_i < len(td) else None
            tsb = _ints(td[sb_i]) if sb_i is not None and sb_i < len(td) else None

            for a0, alt in enumerate(alts):
                a1 = a0 + 1
                if a1 not in alt_idxs:
                    continue
                key = (chrom, pos, ref, alt)
                site = sites[key]
                site.n_called += 1
                for tok in filt.split(";"):
                    site.filt[tok] += 1

                # caller's own inclusion gate
                if filt not in ("PASS", "."):
                    continue
                if not all(x == "0" for x in ngt):
                    continue
                if all(x == "0" for x in tgt) or all(x == "." for x in tgt):
                    continue
                if tad is not None and a1 < len(tad) and tad[a1] < min_tumor_ad:
                    continue

                if seen is not None:          # one carrier per case per site
                    if key in seen:
                        continue
                    seen.add(key)
                site.n_carriers += 1
                if tad is not None and a1 < len(tad):
                    site.alt_reads += tad[a1]
                    tot = sum(tad)
                    if tot > 0:
                        vaf = tad[a1] / tot
                        site.vaf_sum += vaf
                        site.vaf_n += 1
                        if 0.40 <= vaf <= 0.60:
                            site.vaf_het += 1
                        site.vaf_max = max(site.vaf_max, vaf)
                        if vaf > vaf_clonal:
                            site.vaf_clonal_n += 1
                if tf1 is not None and a1 < len(tf1):
                    site.alt_f1r2 += tf1[a1]
                if tf2 is not None and a1 < len(tf2):
                    site.alt_f2r1 += tf2[a1]
                if tsb is not None and len(tsb) == 4 and len(alts) == 1:
                    site.alt_fwd += tsb[2]
                    site.alt_rev += tsb[3]
    return tumor


# --- stats ---------------------------------------------------------------

def wilson_lower(k, n, z=1.96):
    if n == 0:
        return 0.0
    k = min(k, n)              # guard against residual over-count (k>n)
    p = k / n
    return (p + z * z / (2 * n)
            - z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / (1 + z * z / n)


def imbalance(a, b):
    """max/total of two non-negative counts; 0.0 if both zero."""
    t = a + b
    return max(a, b) / t if t else 0.0


def indel_kind(ref, alt, repeat_class):
    """Classify an indel as slippage-like (artifact-prone) or a DSB candidate.

    Radiation DSB repair leaves deletions in non-repeat / microhomology context;
    replication slippage and the matching alignment artifacts leave indels in
    homopolymer or short-tandem-repeat context.  We approximate from the indel
    allele itself (homopolymer or pure k-mer repeat) plus RepeatMasker class —
    true microhomology detection would need the reference flanks (TODO: use the
    configured hg38.fa).  Returns "slippage" or "dsb_candidate".
    """
    seq = ref if len(ref) > len(alt) else alt
    seq = seq[1:] if len(seq) > 1 else seq          # drop the anchor base
    if repeat_class in ("Simple_repeat", "Low_complexity", "Satellite"):
        return "slippage"
    if seq and len(set(seq)) == 1:                  # homopolymer
        return "slippage"
    for k in (2, 3, 4):                             # pure k-mer repeat
        if len(seq) >= 2 * k and all(seq[i:i + k] == seq[:k]
                                     for i in range(0, len(seq) - k + 1, k)):
            return "slippage"
    return "dsb_candidate"


def titv(sites):
    """(transitions, transversions) over SNV keys (chrom, pos, ref, alt)."""
    ti = tv = 0
    for (c, p, ref, alt) in sites:
        if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
            if (ref, alt) in TRANSITIONS:
                ti += 1
            else:
                tv += 1
    return ti, tv


def fmt_ratio(ti, tv):
    return f"{ti/tv:.3f}" if tv else "inf"


# --- main ----------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf-dir",
                    help="root dir of per-sample Mutect2 VCFs (globs **/*.vcf[.gz]); "
                         "use --vcf-list instead to restrict to a known set")
    ap.add_argument("--vcf-list",
                    help="file of VCF paths, one per line (#/blank lines ignored). "
                         "Use this to audit ONLY the Mutect2 VCFs and avoid mixing "
                         "in other callers' files. Paths may be absolute or relative "
                         "to the list file's directory.")
    ap.add_argument("--metadata-csv",
                    help="prepared/metadata/mutect2.rawsnv.REBC.csv from the Snakemake "
                         "rule rebc_mutect2_list. Builds VCF paths as "
                         "<rebc-data-dir>/<file_id>/<file_name> and sets the carrier "
                         "denominator to the number of unique submitter_id (cases), "
                         "matching the production pipeline.")
    ap.add_argument("--rebc-data-dir",
                    help="REBC data root (the data/REBC dir); required with --metadata-csv")
    ap.add_argument("--rmsk", help="UCSC rmsk.txt(.gz) or BED; omit to skip repeat reason")
    ap.add_argument("--min-tumor-ad", type=int, default=5)
    ap.add_argument("--freq-threshold", type=float, default=0.05)
    ap.add_argument("--orient-frac", type=float, default=0.85,
                    help="pooled F1R2/F2R1 imbalance above which a site is orientation-biased")
    ap.add_argument("--orient-min-reads", type=int, default=20,
                    help="min pooled alt reads before the orientation test applies")
    ap.add_argument("--strand-frac", type=float, default=0.90)
    ap.add_argument("--vaf-clonal", type=float, default=0.20,
                    help="a site needs >=1 carrier with VAF above this to look like a "
                         "real (clonal-in-someone) event; default 0.20")
    ap.add_argument("--out", default="rebc_audit.tsv")
    ap.add_argument("--top", type=int, default=40)
    a = ap.parse_args()

    denom_override = None      # unique-case count for the frequency denominator
    path2case: dict = {}       # vcf path -> submitter_id (case), for per-case dedup
    if a.metadata_csv:
        if not a.rebc_data_dir:
            sys.exit("--metadata-csv requires --rebc-data-dir")
        import csv as _csv
        vcfs, submitters = [], set()
        with open(a.metadata_csv, newline="") as fh:
            for row in _csv.DictReader(fh):
                fid, fname = row.get("file_id"), row.get("file_name")
                if not fid or not fname:
                    continue
                p = os.path.join(a.rebc_data_dir, fid, fname)
                vcfs.append(p)
                sub = row.get("submitter_id")
                if sub:
                    submitters.add(sub)
                    path2case[p] = sub
        missing = [p for p in vcfs if not os.path.exists(p)]
        if missing:
            sys.stderr.write(f"WARN {len(missing)} VCF paths from metadata not found "
                             f"(first: {missing[0]})\n")
        vcfs = [p for p in vcfs if os.path.exists(p)]
        denom_override = len(submitters) or None
        sys.stderr.write(f"metadata: {len(vcfs)} Mutect2 VCFs, "
                         f"{len(submitters)} unique submitter_id (cases)\n")
        if len(vcfs) != len(submitters):
            sys.stderr.write("NOTE #VCFs != #cases — some cases have multiple VCFs; "
                             "denominator uses cases, numerator counts per VCF.\n")
    elif a.vcf_list:
        base = os.path.dirname(os.path.abspath(a.vcf_list))
        vcfs = []
        with open(a.vcf_list) as fh:
            for line in fh:
                p = line.strip()
                if not p or p.startswith("#"):
                    continue
                vcfs.append(p if os.path.isabs(p) else os.path.join(base, p))
        missing = [p for p in vcfs if not os.path.exists(p)]
        if missing:
            sys.stderr.write(f"WARN {len(missing)} listed paths not found "
                             f"(first: {missing[0]})\n")
        vcfs = [p for p in vcfs if os.path.exists(p)]
    elif a.vcf_dir:
        vcfs = sorted(glob.glob(os.path.join(a.vcf_dir, "**", "*.vcf.gz"), recursive=True)
                      + glob.glob(os.path.join(a.vcf_dir, "**", "*.vcf"), recursive=True))
    else:
        sys.exit("provide --metadata-csv (+ --rebc-data-dir), --vcf-list, or --vcf-dir")
    if not vcfs:
        sys.exit("no VCFs to process")

    rmsk = None
    if a.rmsk:
        rmsk = load_rmsk(a.rmsk)
        sys.stderr.write(f"loaded RepeatMasker: {sum(len(v[1]) for v in rmsk.values())} intervals\n")

    sites: dict = defaultdict(SiteAgg)
    samples = set()
    # Group VCFs by case so a per-case dedup set bounds memory to one case at a
    # time; only active when metadata gave us a path->case map.
    if path2case:
        vcfs = sorted(vcfs, key=lambda p: path2case.get(p, p))
    cur_case = object()
    seen = None
    for i, v in enumerate(vcfs, 1):
        if path2case:
            case = path2case.get(v, v)
            if case != cur_case:
                cur_case, seen = case, set()
        try:
            name = parse_vcf(v, sites, a.min_tumor_ad, seen=seen, vaf_clonal=a.vaf_clonal)
        except Exception as exc:                      # noqa: BLE001 - audit, keep going
            sys.stderr.write(f"WARN skip {v}: {exc}\n")
            continue
        samples.add(name or v)
        if i % 50 == 0:
            sys.stderr.write(f"  parsed {i}/{len(vcfs)} VCFs\n")
    n_samples = denom_override or len(samples)
    sys.stderr.write(f"parsed {len(vcfs)} VCFs, denominator={n_samples} "
                     f"{'cases' if denom_override else 'samples'}, "
                     f"{len(sites)} distinct variant sites\n")

    rows = []
    for (chrom, pos, ref, alt), s in sites.items():
        if s.n_carriers == 0:
            continue
        freq = min(1.0, s.n_carriers / n_samples) if n_samples else 0.0
        sub = f"{ref}>{alt}" if len(ref) == 1 and len(alt) == 1 else "indel"
        ob = imbalance(s.alt_f1r2, s.alt_f2r1)
        sbf = imbalance(s.alt_fwd, s.alt_rev)
        rcls = rname = None
        if rmsk is not None:
            rcls, rname = rmsk_hit(rmsk, chrom, pos - 1)

        reasons = []
        if freq > a.freq_threshold:
            reasons.append(f"high_freq={freq:.1%}")
        if rcls in CONSERVATIVE_REPEAT:
            reasons.append(f"repeat:{rcls}")
        elif rcls in TE_REPEAT and freq > a.freq_threshold:
            reasons.append(f"repeat_te:{rcls}")
        if (len(ref) == 1 and len(alt) == 1
                and s.alt_reads >= a.orient_min_reads and ob >= a.orient_frac):
            if (ref, alt) in OXOG:
                reasons.append("orientation:OxoG")
            elif (ref, alt) in FFPE:
                reasons.append("orientation:FFPE")
        if (s.alt_fwd + s.alt_rev) >= a.orient_min_reads and sbf >= a.strand_frac:
            reasons.append("strand_bias")

        # Mutect2's verdict in the samples where it did NOT pass
        nonpass = sorted(((tok, n) for tok, n in s.filt.items() if tok not in ("PASS", ".")),
                         key=lambda x: -x[1])
        m2 = ",".join(f"{tok}({n})" for tok, n in nonpass[:4])

        # VAF: germline leakage clusters at ~0.5 (het); somatic sits lower/spread.
        # max_vaf / n_vaf_gt{clonal} test "is this clonal in at least one patient?" —
        # a systematic low-level artifact stays at the detection floor in everyone.
        mean_vaf = s.vaf_sum / s.vaf_n if s.vaf_n else ""
        het_frac = s.vaf_het / s.vaf_n if s.vaf_n else ""
        max_vaf = s.vaf_max if s.vaf_n else ""

        rows.append((chrom, pos, ref, alt, sub, s.n_called, s.n_carriers, freq,
                     wilson_lower(s.n_carriers, n_samples), ob, sbf,
                     rcls or "", rname or "", m2, ";".join(reasons) or "PASS",
                     mean_vaf, het_frac, max_vaf, s.vaf_clonal_n))

    rows.sort(key=lambda r: -r[8])    # by Wilson lower bound

    cols = ["contig", "pos", "ref", "alt", "sub", "n_called", "n_carriers",
            "freq", "wilson_lb", "orient_frac", "strand_frac",
            "repeat_class", "repeat_name", "mutect2_nonpass", "reasons",
            "mean_vaf", "het_frac", "max_vaf", f"n_vaf_gt{a.vaf_clonal:g}"]
    with open(a.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        out.writelines("\t".join(
                f"{x:.4f}" if isinstance(x, float) else str(x) for x in r) + "\n" for r in rows)

    # --- Ti/Tv impact (informative only; NOT a target for this DSB cohort) ---
    all_keys = [(r[0], r[1], r[2], r[3]) for r in rows]
    ti0, tv0 = titv(all_keys)

    def keys_without(pred):
        return [(r[0], r[1], r[2], r[3]) for r in rows if not pred(r)]

    print(f"\nsamples={n_samples}  carrier_sites={len(rows)}  "
          f"SNV Ti/Tv (all) = {fmt_ratio(ti0, tv0)}  (Ti={ti0} Tv={tv0})\n")
    print(f"{'filter removed':<28}{'sites_removed':>14}{'Ti/Tv kept':>14}")
    print("-" * 56)
    single = [
        ("high_freq", lambda r: "high_freq" in r[14]),
        ("repeat (cons.)", lambda r: "repeat:" in r[14]),
        ("repeat_te", lambda r: "repeat_te" in r[14]),
        ("orientation", lambda r: "orientation:" in r[14]),
        ("strand_bias", lambda r: "strand_bias" in r[14]),
    ]
    for label, pred in single:
        kept = keys_without(pred)
        ti, tv = titv(kept)
        print(f"{label:<28}{len(rows)-len(kept):>14}{fmt_ratio(ti, tv):>14}")
    kept_all = keys_without(lambda r: r[14] != "PASS")
    ti, tv = titv(kept_all)
    print("-" * 56)
    print(f"{'ALL reasons combined':<28}{len(rows)-len(kept_all):>14}{fmt_ratio(ti, tv):>14}")

    # --- indel spectrum: DSB biology vs slippage artifact ---
    def indel_stats(rowset):
        dele = ins = slip = dsb = 0
        for r in rowset:
            ref, alt = r[2], r[3]
            if len(ref) == len(alt):
                continue
            if len(ref) > len(alt):
                dele += 1
            else:
                ins += 1
            if indel_kind(ref, alt, r[11]) == "slippage":
                slip += 1
            else:
                dsb += 1
        return dele, ins, slip, dsb

    removed_rows = [r for r in rows if r[14] != "PASS"]
    kept_rows = [r for r in rows if r[14] == "PASS"]
    print("\nIndel spectrum (DSB-aware; Ti/Tv intentionally not a target here):")
    print(f"{'set':<22}{'indels':>10}{'del:ins':>10}{'slippage':>11}{'dsb_cand':>10}")
    print("-" * 63)
    for label, rs in (("all carrier", rows), ("removed by reasons", removed_rows),
                      ("kept (PASS)", kept_rows)):
        d, i, sl, db = indel_stats(rs)
        di = f"{d/i:.2f}" if i else "inf"
        print(f"{label:<22}{d + i:>10}{di:>10}{sl:>11}{db:>10}")
    print("(want: removal concentrated on slippage; kept indels deletion-leaning "
          "DSB candidates)")

    # --- the proposed VAF-clonality rule: keep a site only if it is clonal
    #     (VAF > X) in at least one patient; artifacts stay at the floor in all ---
    X = a.vaf_clonal
    def maxv(r):
        return r[17] if isinstance(r[17], float) else 0.0
    hf = [r for r in rows if "high_freq" in r[14]]
    hf_fail = [r for r in hf if maxv(r) <= X]
    hf_pass = [r for r in hf if maxv(r) > X]
    braf = next((r for r in rows if r[0] == "chr7" and r[1] == 140753336), None)
    allfail = [r for r in rows if r[18] == 0]            # no carrier above X
    rec_fail = sum(1 for r in allfail if int(r[6]) >= 3)
    print(f"\nVAF-clonality rule — keep a site only if >=1 carrier VAF > {X:.0%}:")
    print(f"  high-freq (>5%) sites: {len(hf)}  -> REMOVED {len(hf_fail)}, "
          f"SURVIVE {len(hf_pass)}")
    if braf:
        print(f"  BRAF V600E control: max_vaf={maxv(braf):.2f} "
              f"-> {'KEPT' if maxv(braf) > X else 'REMOVED (bad!)'}")
    if hf_pass:
        print("  high-freq sites that SURVIVE (inspect — real or fluke?):")
        for r in hf_pass[:20]:
            print(f"    {r[0]}:{r[1]} {r[2]}>{r[3]}  freq={r[7]:.1%} "
                  f"max_vaf={maxv(r):.2f} n>{X:.0%}={r[18]}  {r[14]}")
    print(f"  collateral: {len(allfail)} of {len(rows)} total sites have NO carrier "
          f"> {X:.0%} ({rec_fail} recurrent n>=3, {len(allfail)-rec_fail} singletons)")

    print(f"\nTop {a.top} sites by Wilson lower bound "
          f"(vaf~0.5 + high het% = germline leakage):\n")
    hdr = (f"{'variant':<28}{'freq':>7}{'n':>5}{'sub':>6}{'vaf':>6}{'maxvaf':>7}"
           f"{'het%':>6}{'rep':>16}  reasons")
    print(hdr)
    for r in rows[:a.top]:
        v = f"{r[0]}:{r[1]} {r[2]}>{r[3]}"
        vaf = f"{r[15]:.2f}" if isinstance(r[15], float) else "-"
        mx = f"{r[17]:.2f}" if isinstance(r[17], float) else "-"
        het = f"{r[16]:.0%}" if isinstance(r[16], float) else "-"
        print(f"{v:<28}{r[7]:>6.1%}{r[6]:>5}{r[4]:>6}{vaf:>6}{mx:>7}{het:>6}"
              f"{r[11]:>16}  {r[14]}")

    sys.stderr.write(f"\nwrote {a.out}\n")


if __name__ == "__main__":
    main()
