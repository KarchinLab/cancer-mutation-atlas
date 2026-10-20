#!/usr/bin/env python3
"""CMA-66 duplicate-patient audit: FM-AD against AACR-GENIE, by shared rare variants.

NOTE (CMA-44, 2026-08-18).  This audit reads per-*sample* atlas tables, which the
pipeline no longer produces: collation now collapses samples onto patients and
writes atlas.per_patient.parquet with a `patient` column.  The script is left as
the record of what was run for CMA-66 rather than mechanically renamed -- its
within-GENIE arm compares GENIE SAMPLE_IDs, which patient-level tables cannot
distinguish.  Re-running it needs the analysis reworked against per-patient
tables (or against prepared/<STUDY>/mutations.tsv, which is still per sample).

Measures whether patient-level duplication between FM-AD and GENIE is material
enough to justify building a dedup stage.  An audit, not a correction — same
measure-then-decide shape as CMA-40 and CMA-43.  Design, rationale and the
Step-0 feasibility results are in
notes/2026-08-07-duplicate-patient-detection-plan.md; run
scripts/duplicate_audit_feasibility.py first.

Method.  Germline genotype concordance (the normal tool) is unavailable: FMI
strips germline before GDC ingest and GDC hosts no reads for FM-AD, so ~1% of a
germline-inclusive call set survives.  What remains is rare somatic passengers,
which are informative because nearly every one is private (FM mean multiplicity
1.45).  A shared private variant is worth -ln(p_v) ~= 11-12 nats against an
atlas-wide covering-sample denominator, so two shared clear the ~18.6-nat
multiple-testing threshold for FM x Tier-1 pairs.

  1. Cohorts, tiered by how a duplicate could have arisen (cancer_mutation_atlas.panels):
     Tier 1 same-assay FoundationOne, Tier 2 F1-family/F1-site, Tier 3 the rest.
  2. Per-panel footprints F_p = FM_coverage n panel_p.  NOT one global
     intersection: a GENIE sample only carries variants from its own panel's
     BED, so a union footprint makes "absent from the partner" ambiguous
     between not-present and not-covered.  Panels sharing too little of FM are
     skipped outright (three WAKE panels share 0.3-13% and cannot be scored).
  3. Rarity weights from the study parquet's per-variant carrier and
     covering-sample counts, add-one smoothed.
  4. Candidate pairs from an inverted index over variants with <= --max-carriers
     carriers, so the scan is linear rather than all-pairs.
  5. Scoring against the PAIR's own footprint: shared-variant weight minus a
     discordance penalty for clonal (high-VAF) variants present in one sample
     and absent in the other WHERE THE OTHER'S PANEL COVERS THAT LOCUS.
  6. Calibration.  The null is the bulk of the test distribution itself, which
     carries the cross-study batch effect; same-PATIENT_ID GENIE pairs give
     sensitivity.  Thresholds are per comparison class, since classes differ in
     footprint and filter regime.
  7. Impact, reported both raw and corrected by measured sensitivity — without
     that correction "immaterial" is indistinguishable from "undetected".

Inputs use two roots: <out> is the workflow's prepared/ tree (relative to the
directory the pipeline ran from, normally workflow/), <base> is config.yaml's
base_dir holding data/.

Usage:
    uv run python scripts/duplicate_patient_audit.py \\
        --per-sample     <out>/atlas.per_sample.parquet \\
        --study-parquet  <out>/atlas.study.parquet \\
        --genie-samples  <out>/AACR_genie/samples.tsv \\
        --fm-samples     <out>/FM/samples.tsv \\
        --genie-coverage <out>/AACR_genie/coverage.bed \\
        --fm-coverage    <out>/FM/coverage.bed \\
        --genie-clinical <base>/data/AACR_genie/v20/data_clinical_sample.txt \\
        --out-summary    duplicate_audit_summary.json \\
        --out-pairs      duplicate_audit_pairs.tsv

--out-summary is aggregate-only and safe to carry out of a restricted
environment; the script asserts that before writing.  --out-pairs names
individual samples and MUST NOT leave the environment -- it is optional and
omitted by default.
"""

from __future__ import annotations

import argparse
import bisect
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from cancer_mutation_atlas.intervals import merge_intervals
from cancer_mutation_atlas.panels import (
    TIER_1,
    TIER_2,
    TIER_3,
    TIER_EXCLUDED,
    panel_tier,
)

FM_STUDY = "FM"
GENIE_STUDY = "AACR_genie"

#: Comparison classes.  Each gets its own threshold: they differ in footprint,
#: in which filters ran on each side, and in reference-build handling.
CLASS_FM_GENIE = "fm_x_genie"
CLASS_GENIE_POS = "genie_same_patient"
CLASS_FM_FM = "fm_x_fm"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--per-sample", required=True, type=Path,
                   help="prepared/atlas.per_sample.parquet (POST germline-filter)")
    p.add_argument("--study-parquet", required=True, type=Path,
                   help="prepared/atlas.study.parquet (per-variant carrier/covering counts)")
    p.add_argument("--genie-samples", required=True, type=Path)
    p.add_argument("--fm-samples", required=True, type=Path)
    p.add_argument("--genie-coverage", required=True, type=Path)
    p.add_argument("--fm-coverage", required=True, type=Path)
    p.add_argument("--genie-clinical", type=Path, default=None,
                   help="data_clinical_sample.txt; without it the positive set "
                        "and hence the sensitivity estimate are unavailable")
    p.add_argument("--tiers", default=f"{TIER_1},{TIER_2}",
                   help=f"comma-separated tiers to scan (default {TIER_1},{TIER_2}; "
                        f"add {TIER_3} for the full cross-assay sweep)")
    p.add_argument("--max-carriers", type=int, default=20,
                   help="variants with more carriers than this are too common to "
                        "block on and are skipped in candidate generation (default 20)")
    p.add_argument("--min-footprint-frac", type=float, default=0.5,
                   help="skip panels sharing less than this fraction of FM's "
                        "footprint -- they cannot be scored (default 0.5)")
    p.add_argument("--clonal-vaf", type=float, default=0.25,
                   help="VAF at or above which an unmatched variant is treated as "
                        "clonal and incurs the discordance penalty (default 0.25)")
    p.add_argument("--dropout-prob", type=float, default=None,
                   help="Enable the discordance penalty at ln(p) nats per discordant "
                        "clonal variant, where p = P(a clonal variant is not re-called "
                        "in the other sample | same patient).  OFF by default: the term "
                        "double-counts the sharing signal and otherwise just subtracts a "
                        "TMB-dependent constant (see score_pair).  0.3 is a sane value "
                        "if the positive set shows it is needed.")
    p.add_argument("--fdr", type=float, default=0.01,
                   help="target FDR for the empirical-null threshold (default 0.01)")
    p.add_argument("--out-summary", required=True, type=Path,
                   help="aggregate-only JSON, safe to share")
    p.add_argument("--out-pairs", type=Path, default=None,
                   help="scored pairs TSV -- NAMES SAMPLES, keep in the environment")
    return p.parse_args()


# --- coverage -------------------------------------------------------------

def read_bed(path: Path, panel_col: int | None = None) -> dict[str | None, list]:
    """Read a BED into plain (chrom, start, end) tuples, grouped by panel.

    Not io.read_coverage: that returns model.Interval dataclasses, which the
    intervals.py helpers can't unpack (they take bare 3-tuples).
    """
    grouped: dict[str | None, list[tuple[str, int, int]]] = defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            panel = parts[panel_col] if panel_col is not None and len(parts) > panel_col else None
            grouped[panel].append((parts[0], int(parts[1]), int(parts[2])))
    return grouped


class Footprint:
    """Merged intervals with O(log n) membership, keyed by contig.

    Positions are queried as 1-based VCF coordinates (what the parquet holds)
    against 0-based half-open BED intervals.
    """

    def __init__(self, intervals: list[tuple[str, int, int]]):
        self.starts: dict[str, list[int]] = defaultdict(list)
        self.ends: dict[str, list[int]] = defaultdict(list)
        self.bp = 0
        for chrom, start, end in merge_intervals(intervals):
            self.starts[chrom].append(start)
            self.ends[chrom].append(end)
            self.bp += end - start

    def contains(self, contig: str, pos1: int) -> bool:
        starts = self.starts.get(contig)
        if not starts:
            return False
        i = bisect.bisect_right(starts, pos1 - 1) - 1
        return i >= 0 and pos1 - 1 < self.ends[contig][i]

    def intervals(self) -> list[tuple[str, int, int]]:
        return [(c, s, e) for c in self.starts
                for s, e in zip(self.starts[c], self.ends[c])]

    def intersect(self, other: list[tuple[str, int, int]] | Footprint) -> Footprint:
        """Intersect with an interval list or another Footprint.

        Two-pointer per contig, O(n+m) -- intervals.intersect_intervals is a
        nested loop, fine for the few designs the workflow builds but not for
        an intersection per candidate pair.
        """
        ivals = other.intervals() if isinstance(other, Footprint) else other
        by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for chrom, start, end in merge_intervals(ivals):
            by_chrom[chrom].append((start, end))

        out: list[tuple[str, int, int]] = []
        for chrom, starts in self.starts.items():
            spans_b = by_chrom.get(chrom)
            if not spans_b:
                continue
            ends = self.ends[chrom]
            i = j = 0
            while i < len(starts) and j < len(spans_b):
                lo = max(starts[i], spans_b[j][0])
                hi = min(ends[i], spans_b[j][1])
                if lo < hi:
                    out.append((chrom, lo, hi))
                if ends[i] <= spans_b[j][1]:
                    i += 1
                else:
                    j += 1
        return Footprint(out)


# --- rarity ---------------------------------------------------------------

def load_rarity(study_parquet: Path) -> dict[tuple, float]:
    """Per-variant weight w_v = -ln(p_v) from atlas-wide carrier/covering counts.

    cma collate already computes, per variant per study, the carrier count
    (variant_count) and the number of samples covering that locus
    (sample_count), so p_v needs no CoverageIndex rebuild here.  Summing across
    studies gives the atlas-wide frequency, which is the right denominator: a
    variant's rarity is a property of the population, not of one study.

    Add-one smoothed so a singleton is finite and a variant seen in every
    covering sample still carries a small positive weight.
    """
    t = pq.read_table(
        study_parquet, columns=["contig", "start", "ref", "alt",
                                "variant_count", "sample_count"]
    ).to_pandas()
    agg = t.groupby(["contig", "start", "ref", "alt"], sort=False)[
        ["variant_count", "sample_count"]
    ].sum()
    p = (agg["variant_count"] + 1.0) / (agg["sample_count"] + 2.0)
    return {k: -math.log(v) for k, v in zip(agg.index, p) if v > 0}


# --- scoring --------------------------------------------------------------

def score_pair(
    vars_a: dict[tuple, float | None],
    vars_b: dict[tuple, float | None],
    footprint: Footprint,
    weights: dict[tuple, float],
    clonal_vaf: float,
    dropout_prob: float | None,
) -> tuple[float, int, int, float]:
    """Score one pair against the footprint they actually share.

    Returns (score, n_shared, n_discordant, shared_weight).

    Only variants inside `footprint` count, for both the reward and the
    penalty: outside it, one side's silence carries no information because its
    panel never targeted the locus.  This is why footprints are per-panel.

    The score is a log-odds sum: each shared variant contributes -ln(p_v).

    `dropout_prob=None` disables the discordance penalty, which is the default,
    and the reasoning is worth recording because the plan specified otherwise.
    A discordant clonal variant would contribute ln(dropout) -- probability of
    that miss under the duplicate hypothesis over its probability under the
    null.  But under the null the two samples share almost nothing, so
    n_discordant ~= n_a + n_b, while under the duplicate hypothesis it is
    n_a + n_b - 2*n_shared.  The term therefore differs between hypotheses
    almost entirely through n_shared, which the reward already counts: it
    double-counts the signal and otherwise subtracts a TMB-dependent constant.
    Testing showed exactly that -- a planted different-specimen duplicate with
    3 shared variants scored -3.6 because 14 discordant calls, mostly ordinary
    tumour heterogeneity rather than assay dropout, outweighed them.

    The plan's stated motivation (stop hypermutated samples floating to the top
    on collisions alone) is already served by the rarity weighting -- a
    collision on a common variant earns ~0 nats -- and by the empirical null.
    Enable it with --dropout-prob only if the real-data positive set shows the
    scores need it.
    """
    in_a = {k for k in vars_a if footprint.contains(k[0], k[1])}
    in_b = {k for k in vars_b if footprint.contains(k[0], k[1])}

    shared = in_a & in_b
    shared_weight = sum(weights.get(k, 0.0) for k in shared)

    # Discordance: a clonal variant in one sample, absent from the other, both
    # inside the shared footprint.  Subclonal absences are uninformative --
    # low-VAF calls drop out between assays for ordinary sampling reasons.
    n_discordant = 0
    for keys, src in ((in_a - in_b, vars_a), (in_b - in_a, vars_b)):
        for k in keys:
            vaf = src.get(k)
            if vaf is not None and vaf >= clonal_vaf:
                n_discordant += 1

    penalty = 0.0 if dropout_prob is None else math.log(dropout_prob) * n_discordant
    score = shared_weight + penalty
    return score, len(shared), n_discordant, shared_weight


def quantiles(values: list[float], qs=(0.5, 0.9, 0.99, 0.999, 1.0)) -> dict:
    if not values:
        return {"n": 0}
    s = sorted(values)
    return {"n": len(s), "mean": round(sum(s) / len(s), 3),
            **{f"q{q}": round(s[min(len(s) - 1, int(q * len(s)))], 3) for q in qs}}


def fit_null_threshold(
    scores: list[float],
    n_pairs_total: int,
    fdr: float,
    bulk_quantile: float = 0.95,
) -> tuple[float, dict]:
    """Threshold from a null *fitted to the bulk* of the test distribution.

    The overwhelming majority of FM x GENIE pairs are non-duplicates even under
    materially bad overlap, so the test distribution is its own null and carries
    the cross-study batch effect for free.  A within-GENIE null cannot serve:
    it shares neither the filter regime nor the footprint nor the build handling
    with the test set.

    But a raw upper quantile of that distribution is the wrong statistic, for
    two reasons this script hit in testing:

      * the true positives sit in the tail being used as the cutoff, so they
        inflate the very threshold meant to catch them; and
      * it degenerates at small n -- with 59 candidates and fdr 0.01 the index
        lands on the maximum, so it reports exactly one hit whatever the data
        says.

    So: fit location/scale to the lower `bulk_quantile` of scores only, using
    median and MAD (robust to the tail we are deliberately excluding), then take
    a normal deviate at the Bonferroni-corrected level over the FULL pair space
    -- n_pairs_total, not the candidate count, since blocking only skips pairs
    that could never have scored.

    Floored at ln(n_pairs_total): a log-odds score must at minimum exceed the
    log of the number of comparisons made, which is the plan's ~18.6-nat bound
    for Tier 1.  The floor is what keeps the answer sane when the fitted scale
    collapses (e.g. a near-degenerate score distribution).
    """
    if not scores:
        return float("inf"), {"reason": "no scores"}

    s = sorted(scores)
    n_bulk = max(1, int(bulk_quantile * len(s)))
    bulk = s[:n_bulk]

    m = statistics.median(bulk)
    mad = statistics.median([abs(x - m) for x in bulk])
    sd = 1.4826 * mad  # MAD -> sigma for a normal
    if sd <= 0:
        sd = statistics.pstdev(bulk) if len(bulk) > 1 else 0.0

    floor = math.log(n_pairs_total) if n_pairs_total > 1 else 0.0
    if sd > 0:
        z = statistics.NormalDist().inv_cdf(1.0 - fdr / max(1, n_pairs_total))
        fitted = m + z * sd
    else:
        z = float("nan")
        fitted = float("-inf")

    return max(fitted, floor), {
        "null_median": round(m, 3),
        "null_sd_from_mad": round(sd, 3),
        "n_bulk": n_bulk,
        "bulk_quantile": bulk_quantile,
        "z": None if sd <= 0 else round(z, 3),
        "fitted_threshold": None if sd <= 0 else round(fitted, 3),
        "floor_ln_n_pairs": round(floor, 3),
        "binding": "floor" if floor >= fitted else "fitted_null",
    }


# --- main -----------------------------------------------------------------

def main() -> None:
    args = parse_args()
    if args.dropout_prob is not None and not 0.0 < args.dropout_prob < 1.0:
        raise SystemExit("--dropout-prob is a probability in (0,1); values >=1 would "
                         "make discordance raise the score")
    tiers = [t.strip() for t in args.tiers.split(",") if t.strip()]
    if TIER_EXCLUDED in tiers:
        raise SystemExit(f"{TIER_EXCLUDED} is a blood-cancer assay set; FM-AD has "
                         "no leukemia/lymphoma cases and cannot duplicate it")

    # --- cohorts ---
    genie = pd.read_csv(args.genie_samples, sep="\t", dtype=str)
    fm = pd.read_csv(args.fm_samples, sep="\t", dtype=str)
    genie["tier"] = genie["panel"].fillna("").map(panel_tier)
    genie_in = genie[genie["tier"].isin(tiers)]
    sample_panel = dict(zip(genie_in["sample"], genie_in["panel"]))
    fm_ids = set(fm["sample"])

    # --- per-panel footprints ---
    fm_fp = Footprint(read_bed(args.fm_coverage)[None])
    genie_bed = read_bed(args.genie_coverage, panel_col=3)
    footprints: dict[str, Footprint] = {}
    skipped: dict[str, float] = {}
    for panel in sorted(set(sample_panel.values())):
        ivals = genie_bed.get(panel)
        if not ivals:
            skipped[panel] = 0.0
            continue
        fp = fm_fp.intersect(ivals)
        frac = fp.bp / fm_fp.bp if fm_fp.bp else 0.0
        if frac < args.min_footprint_frac:
            skipped[panel] = round(frac, 4)
        else:
            footprints[panel] = fp

    usable = {s: p for s, p in sample_panel.items() if p in footprints}
    print(f"cohort: FM {len(fm_ids):,} x GENIE {len(usable):,} "
          f"on {len(footprints)} panels ({len(skipped)} skipped)", file=sys.stderr)

    # --- per-sample variants ---
    keep = fm_ids | set(usable)
    t = pq.read_table(
        args.per_sample, columns=["contig", "start", "ref", "alt", "sample", "study", "vaf"]
    ).to_pandas()
    t = t[t["sample"].isin(keep)]
    by_sample: dict[str, dict[tuple, float | None]] = defaultdict(dict)
    carriers: dict[tuple, list[str]] = defaultdict(list)
    for contig, start, ref, alt, sample, _study, vaf in t.itertuples(index=False):
        key = (contig, int(start), ref, alt)
        by_sample[sample][key] = None if pd.isna(vaf) else float(vaf)
        carriers[key].append(sample)

    weights = load_rarity(args.study_parquet)

    # --- candidate generation ---
    # Blocking on rare variants only: a variant carried by many samples yields
    # O(n^2) uninformative pairs and contributes almost no weight anyway.
    candidates: set[tuple[str, str]] = set()
    for key, carrier_list in carriers.items():
        if len(carrier_list) > args.max_carriers:
            continue
        fm_side = [s for s in carrier_list if s in fm_ids]
        genie_side = [s for s in carrier_list if s in usable]
        for a in fm_side:
            for b in genie_side:
                candidates.add((a, b))
    print(f"candidates: {len(candidates):,} FM x GENIE pairs", file=sys.stderr)

    # --- score the test class ---
    rows = []
    for a, b in candidates:
        fp = footprints[usable[b]]
        score, n_shared, n_disc, sw = score_pair(
            by_sample[a], by_sample[b], fp, weights, args.clonal_vaf, args.dropout_prob
        )
        rows.append({"class": CLASS_FM_GENIE, "sample_a": a, "sample_b": b,
                     "panel": usable[b], "footprint_bp": fp.bp, "n_shared": n_shared,
                     "n_discordant": n_disc, "shared_weight": round(sw, 3),
                     "score": round(score, 3)})

    test_scores = [r["score"] for r in rows]
    # Full pair space, not len(candidates): blocking only skips pairs that
    # share no rare variant and so could never have cleared threshold anyway.
    n_pairs_total = len(fm_ids) * len(usable)
    threshold, null_fit = fit_null_threshold(test_scores, n_pairs_total, args.fdr)

    # --- positive set: same-PATIENT_ID GENIE pairs ---
    positives: list[dict] = []
    sensitivity = None
    if args.genie_clinical is not None and args.genie_clinical.exists():
        clin = pd.read_csv(args.genie_clinical, sep="\t", comment="#", dtype=str)
        clin = clin[clin["SAMPLE_ID"].isin(usable)]
        pair_fp_cache: dict[tuple[str, str], Footprint] = {}
        for _pid, grp in clin.groupby("PATIENT_ID")["SAMPLE_ID"]:
            ids = sorted(set(grp))
            for i in range(len(ids)):
                for j in range(i + 1, len(ids)):
                    a, b = ids[i], ids[j]
                    # Scored on (FM n panel_a) n (FM n panel_b) rather than
                    # panel_a n panel_b: keeping FM's footprint in makes the
                    # positive set commensurate with the FM x GENIE class it
                    # calibrates, instead of measuring sensitivity on a larger
                    # footprint than the test pairs ever get.
                    pk = (usable[a], usable[b])
                    if pk not in pair_fp_cache:
                        pair_fp_cache[pk] = footprints[pk[0]].intersect(footprints[pk[1]])
                    fp = pair_fp_cache[pk]
                    score, n_shared, n_disc, sw = score_pair(
                        by_sample.get(a, {}), by_sample.get(b, {}), fp, weights,
                        args.clonal_vaf, args.dropout_prob
                    )
                    positives.append({"class": CLASS_GENIE_POS, "sample_a": a,
                                      "sample_b": b, "panel": f"{usable[a]}|{usable[b]}",
                                      "footprint_bp": fp.bp, "n_shared": n_shared,
                                      "n_discordant": n_disc,
                                      "shared_weight": round(sw, 3),
                                      "score": round(score, 3)})
        if positives:
            detected = sum(1 for p in positives if p["score"] >= threshold)
            sensitivity = detected / len(positives)

    hits = [r for r in rows if r["score"] >= threshold]
    hit_fm = {r["sample_a"] for r in hits}
    hit_genie = {r["sample_b"] for r in hits}

    summary = {
        "params": {
            "tiers": tiers, "max_carriers": args.max_carriers,
            "min_footprint_frac": args.min_footprint_frac,
            "clonal_vaf": args.clonal_vaf, "dropout_prob": args.dropout_prob,
            "penalty_nats": None if args.dropout_prob is None else round(-math.log(args.dropout_prob), 3),
            "fdr": args.fdr,
        },
        "cohorts": {
            "fm_samples": len(fm_ids),
            "genie_samples_in_tiers": len(sample_panel),
            "genie_samples_scoreable": len(usable),
            "panels_used": sorted(footprints),
            "panels_skipped_low_footprint": skipped,
            "fm_footprint_bp": fm_fp.bp,
            "panel_footprint_bp": {p: f.bp for p, f in sorted(footprints.items())},
        },
        "candidates": {"n_pairs": len(candidates)},
        "scores": {
            CLASS_FM_GENIE: quantiles(test_scores),
            CLASS_GENIE_POS: quantiles([p["score"] for p in positives]),
        },
        "threshold_nats": round(threshold, 3),
        "null_fit": null_fit,
        "n_pairs_total": n_pairs_total,
        "positives": {
            "n_pairs": len(positives),
            "n_detected": sum(1 for p in positives if p["score"] >= threshold)
            if positives else 0,
            "sensitivity": round(sensitivity, 4) if sensitivity is not None else None,
            "note": "positives are different specimens from one patient (the harder "
                    "case); a cross-study duplicate may be the same specimen reported "
                    "twice, so this is a LOWER BOUND on same-specimen sensitivity",
        },
        "hits": {
            "n_pairs": len(hits),
            "n_fm_samples": len(hit_fm),
            "n_genie_samples": len(hit_genie),
            "by_panel": dict(Counter(r["panel"] for r in hits)),
            "n_shared_histogram": {str(k): v for k, v in
                                   sorted(Counter(r["n_shared"] for r in hits).items())},
        },
        "impact": {
            "fm_samples_duplicated_raw": len(hit_fm),
            "frac_of_fm_raw": round(len(hit_fm) / len(fm_ids), 5) if fm_ids else None,
            "fm_samples_duplicated_sensitivity_corrected":
                round(len(hit_fm) / sensitivity) if sensitivity else None,
            "frac_of_fm_corrected":
                round(len(hit_fm) / sensitivity / len(fm_ids), 5)
                if sensitivity and fm_ids else None,
            "note": "detected pairs are a lower bound; without the sensitivity "
                    "correction 'immaterial' cannot be distinguished from 'undetected'",
        },
    }

    # Redaction: the summary must carry no sample identifiers.
    blob = json.dumps(summary)
    leaked = [s for s in list(fm_ids)[:5000] + list(usable)[:5000] if f'"{s}"' in blob]
    if leaked:
        raise SystemExit(f"REDACTION FAILURE: {len(leaked)} sample id(s) in summary")

    args.out_summary.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"wrote {args.out_summary}", file=sys.stderr)

    if args.out_pairs is not None:
        pd.DataFrame(rows + positives).sort_values("score", ascending=False).to_csv(
            args.out_pairs, sep="\t", index=False
        )
        print(f"wrote {args.out_pairs} -- NAMES SAMPLES, keep in environment",
              file=sys.stderr)

    print(f"threshold {threshold:.1f} nats | {len(hits):,} pairs | "
          f"{len(hit_fm):,} FM samples | sensitivity "
          f"{'n/a' if sensitivity is None else f'{sensitivity:.1%}'}", file=sys.stderr)


if __name__ == "__main__":
    main()
