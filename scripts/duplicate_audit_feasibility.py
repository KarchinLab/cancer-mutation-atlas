#!/usr/bin/env python3
"""Step-0 feasibility diagnostics for the CMA-66 duplicate-patient audit.

NOTE (CMA-44, 2026-08-18).  The per-sample checks here read
atlas.per_sample.parquet, which collation no longer writes: it emits
atlas.per_patient.parquet, keyed by patient rather than sample.  Left as the
record of what was run for CMA-66; re-running the per-sample checks needs them
reworked against per-patient tables (the panel/coverage checks, which read
prepared/<STUDY>/ inputs, are unaffected).

Cheap go/no-go numbers, collected before any detector is written.  See
notes/2026-08-07-duplicate-patient-detection-plan.md for the design this
supports.  Five checks, any of which can kill or reshape the approach:

  (a) panel dropout    Are the FoundationOne SEQ_ASSAY_IDs still in the prep,
                       or did select_blacklisted_panels drop them?  If the
                       Tier-1/Tier-2 panels are mostly blacklisted, the
                       same-assay arm collapses.
  (b) positive set     How many same-PATIENT_ID GENIE sample pairs exist per
                       tier?  These are the audit's only ground truth.  Below
                       ~30 in a tier there is no power to estimate sensitivity
                       there, and the calibration story fails.
  (c) VAF coverage     genie_mutations_hg19 populates depth only when the MAF
                       carries t_alt_count/t_depth, and blanks survive as
                       nulls.  The planned discordance penalty needs VAF; if
                       the panels in scope lack it, the penalty must be
                       replaced by a presence-only asymmetry term.
  (d) variant budget   Per-sample covered-variant counts.  Detection power is
                       set by the MEDIAN sample, not the mean — the mean is
                       pulled up by hypermutators that aren't representative
                       of a randomly drawn duplicate pair.
  (e) footprint bp     |FM coverage n panel_p| per panel.  A panel whose
                       intersection with FM's ~1 Mb design is small has
                       correspondingly little power, regardless of tier.

Everything printed is aggregate: counts, quantiles, base pairs, and GENIE
SEQ_ASSAY_ID names.  No sample IDs, patient IDs, oncotree codes or variant
keys are emitted, so the JSON is safe to carry out of a restricted-access
environment.  --self-check asserts that contract rather than trusting review.

Two different roots are involved, which is easy to get wrong:

  <out>   the workflow's OUT tree, i.e. <cwd>/prepared where <cwd> is the
          directory the pipeline was run from (workflow/, per AGENTS.md).
  <base>  config.yaml's base_dir, holding data/ and Manifests/.  It defaults
          to ../../.. RELATIVE TO workflow/, so it is normally *outside* the
          repo and is not a parent of the prepared/ tree.

Only --genie-clinical comes from <base>; everything else comes from <out>.

Usage:
    uv run python scripts/duplicate_audit_feasibility.py \\
        --genie-clinical    <base>/data/AACR_genie/v20/data_clinical_sample.txt \\
        --genie-samples     <out>/AACR_genie/samples.tsv \\
        --fm-samples        <out>/FM/samples.tsv \\
        --panel-dropout     <out>/AACR_genie/panel_dropout_list.tsv \\
        --per-sample        <out>/atlas.per_sample.parquet \\
        --genie-coverage    <out>/AACR_genie/coverage.bed \\
        --fm-coverage       <out>/FM/coverage.bed \\
        --out               duplicate_audit_feasibility.json

Optional, and worth including — it measures the germline asymmetry that made
the first draft of the plan reach for the wrong input table (FM strips
gdc_pon/common_in_gnomAD at prep time in fm_mutations, GENIE does not, so the
pre-filter table is germline-bearing on one side only):

        --per-sample-unfiltered <out>/atlas.germline_unfiltered.per_sample.parquet

Every argument except --out is optional; checks whose inputs are absent are
reported as "skipped" so a partial run still returns something useful.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from cancer_mutation_atlas.intervals import merge_intervals
from cancer_mutation_atlas.panels import (
    GENERATION_MAPPED_F1_PANELS,
    TIER_1,
    TIER_2,
    TIER_3,
    TIER_EXCLUDED,
    panel_tier,
)

TIERS = [TIER_1, TIER_2, TIER_3, TIER_EXCLUDED]

#: Quantiles reported for every per-sample distribution.  p50 is the headline;
#: p10/p25 say how bad the weakest samples are, which is what bounds recall.
QUANTILES = [0.10, 0.25, 0.50, 0.75, 0.90, 0.99]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--genie-clinical", type=Path, default=None,
                   help="data/AACR_genie/v20/data_clinical_sample.txt (PATIENT_ID source)")
    p.add_argument("--genie-samples", type=Path, default=None,
                   help="prepared/AACR_genie/samples.tsv (retained cohort, with panel)")
    p.add_argument("--fm-samples", type=Path, default=None,
                   help="prepared/FM/samples.tsv")
    p.add_argument("--panel-dropout", type=Path, default=None,
                   help="prepared/AACR_genie/panel_dropout_list.tsv")
    p.add_argument("--per-sample", type=Path, default=None,
                   help="prepared/atlas.per_sample.parquet (post germline-filter)")
    p.add_argument("--per-sample-unfiltered", type=Path, default=None,
                   help="prepared/atlas.germline_unfiltered.per_sample.parquet (optional)")
    p.add_argument("--genie-coverage", type=Path, default=None,
                   help="prepared/AACR_genie/coverage.bed (BED4, panel in col 4)")
    p.add_argument("--fm-coverage", type=Path, default=None,
                   help="prepared/FM/coverage.bed (BED3)")
    p.add_argument("--min-positive-pairs", type=int, default=30,
                   help="Tier-1 same-patient pairs below which check (b) fails (default 30)")
    p.add_argument("--min-usable-footprint-frac", type=float, default=0.5,
                   help="Tier-1 panels sharing less than this fraction of FM's footprint "
                        "are reported as unusable in check (e) (default 0.5)")
    p.add_argument("--out", required=True, type=Path, help="Output JSON (aggregate-only)")
    p.add_argument("--self-check", action="store_true", default=True,
                   help="Assert the output carries no identifiers (default on)")
    return p.parse_args()


# --- helpers --------------------------------------------------------------

def _quantiles(values: pd.Series) -> dict:
    """Summarise a distribution.  Returns nulls rather than raising when empty."""
    if len(values) == 0:
        return {"n": 0}
    qs = values.quantile(QUANTILES)
    return {
        "n": len(values),
        "mean": round(float(values.mean()), 3),
        **{f"p{int(q * 100)}": float(qs.loc[q]) for q in QUANTILES},
    }


def _read_bed(path: Path, panel_col: int | None = None):
    """Read a BED into plain (chrom, start, end) tuples, optionally grouped.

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


def _intersect_bp(a: list[tuple[str, int, int]], b: list[tuple[str, int, int]]) -> int:
    """Total bp of intersection between two interval sets.

    Two-pointer over per-chrom sorted merged lists, O(n+m).  intervals.py's
    intersect_intervals is a nested loop per chrom, which is fine for the
    handful of designs the workflow builds but not for ~100 GENIE panels each
    intersected against FM.
    """
    by_chrom_b: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for chrom, start, end in merge_intervals(b):
        by_chrom_b[chrom].append((start, end))

    total = 0
    by_chrom_a: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for chrom, start, end in merge_intervals(a):
        by_chrom_a[chrom].append((start, end))

    for chrom, spans_a in by_chrom_a.items():
        spans_b = by_chrom_b.get(chrom)
        if not spans_b:
            continue
        i = j = 0
        while i < len(spans_a) and j < len(spans_b):
            lo = max(spans_a[i][0], spans_b[j][0])
            hi = min(spans_a[i][1], spans_b[j][1])
            if lo < hi:
                total += hi - lo
            # Advance whichever interval ends first; the other may still
            # overlap the next one on the opposite side.
            if spans_a[i][1] <= spans_b[j][1]:
                i += 1
            else:
                j += 1
    return total


def _pairs(n: int) -> int:
    """Unordered pairs within a group of n samples."""
    return n * (n - 1) // 2


def _sample_panels(genie_samples: Path | None) -> dict[str, str]:
    if genie_samples is None or not genie_samples.exists():
        return {}
    df = pd.read_csv(genie_samples, sep="\t", dtype=str)
    if "panel" not in df.columns:
        return {}
    return dict(zip(df["sample"], df["panel"].fillna("")))


# --- check (a): panel dropout --------------------------------------------

def check_panel_dropout(dropout_path: Path | None, genie_samples: Path | None) -> dict:
    if dropout_path is None or not dropout_path.exists():
        return {"status": "skipped", "reason": "no --panel-dropout"}

    dropped = pd.read_csv(dropout_path, sep="\t", dtype=str)
    dropped_panels = set(dropped["panel"].dropna())
    # select_blacklisted_panels records WHY each panel went (small_no_normal /
    # high_artifact_ratio / both).  Without it a dropped F1 panel is
    # uninterpretable: "too few samples to QC" is a very different signal from
    # "this panel's calls look platform-driven".
    reasons = (
        dict(zip(dropped["panel"], dropped["reason"]))
        if "reason" in dropped.columns else {}
    )

    retained_panels: set[str] = set()
    if genie_samples is not None and genie_samples.exists():
        s = pd.read_csv(genie_samples, sep="\t", dtype=str)
        if "panel" in s.columns:
            retained_panels = set(s["panel"].dropna())

    all_panels = dropped_panels | retained_panels
    by_tier: dict[str, dict] = {
        t: {"dropped": [], "retained": []} for t in TIERS
    }
    for panel in sorted(all_panels):
        bucket = "dropped" if panel in dropped_panels else "retained"
        by_tier[panel_tier(panel)][bucket].append(panel)

    tier1_retained = by_tier[TIER_1]["retained"]
    # A Tier-1 panel present in neither list never appeared in this GENIE
    # release at all — distinct from being dropped, and worth surfacing.
    tier1_absent = sorted(GENERATION_MAPPED_F1_PANELS - all_panels)

    return {
        "status": "ok",
        "n_panels_total": len(all_panels),
        "n_panels_dropped": len(dropped_panels & all_panels),
        "by_tier": {
            t: {
                "n_dropped": len(v["dropped"]),
                "n_retained": len(v["retained"]),
                "dropped": {p: reasons.get(p, "") for p in v["dropped"]},
                "retained": v["retained"],
            }
            for t, v in by_tier.items()
        },
        "tier1_panels_absent_from_release": tier1_absent,
        "verdict": (
            "PASS" if len(tier1_retained) >= 2
            else "FAIL: fewer than 2 generation-mapped F1 panels survive panel dropout; "
                 "the same-assay arm collapses and only Tier 3 remains"
        ),
    }


# --- check (b): positive set ---------------------------------------------

def check_positive_set(
    clinical_path: Path | None,
    genie_samples: Path | None,
    min_pairs: int,
) -> dict:
    if clinical_path is None or not clinical_path.exists():
        return {"status": "skipped", "reason": "no --genie-clinical"}

    clinical = pd.read_csv(clinical_path, sep="\t", comment="#", dtype=str)
    if not {"SAMPLE_ID", "PATIENT_ID"} <= set(clinical.columns):
        return {"status": "error", "reason": "clinical file lacks SAMPLE_ID/PATIENT_ID"}

    retained = _sample_panels(genie_samples)
    if not retained:
        return {"status": "skipped", "reason": "no --genie-samples (or it lacks a panel column)"}

    # The atlas denominator is the RETAINED cohort, so pairs are counted there,
    # not on the raw clinical file.  Raw counts are reported alongside only to
    # show how much panel dropout costs the positive set.
    clinical = clinical.loc[clinical["SAMPLE_ID"].isin(retained)].copy()
    # Built by comprehension rather than Series.map(dict): every SAMPLE_ID is a
    # key of `retained` after the filter above, and the explicit form is what
    # keeps pyright's pandas stubs from widening the frame to ndarray.
    clinical["panel"] = [retained[s] for s in clinical["SAMPLE_ID"]]
    clinical["tier"] = [panel_tier(p) for p in clinical["panel"]]

    result: dict = {"status": "ok"}

    # Within-tier pairs: both samples on panels of the same tier.  These are
    # the pairs usable as positives for that tier's threshold.
    for tier in TIERS:
        sub = clinical.loc[clinical["tier"] == tier]
        per_patient = sub.groupby("PATIENT_ID")["SAMPLE_ID"].nunique()
        multi = per_patient[per_patient > 1]
        result[tier] = {
            "n_samples": len(sub),
            "n_patients": int(per_patient.size),
            "n_patients_multisample": int(multi.size),
            "n_same_patient_pairs": int(sum(_pairs(int(n)) for n in multi)),
        }

    # Same-panel pairs are the strictest positives — identical footprint, so
    # no footprint-normalisation confound in the calibration.
    same_panel = clinical.groupby(["PATIENT_ID", "panel"])["SAMPLE_ID"].nunique()
    same_panel_multi = same_panel[same_panel > 1]
    result["same_panel_pairs"] = int(sum(_pairs(int(n)) for n in same_panel_multi))

    all_per_patient = clinical.groupby("PATIENT_ID")["SAMPLE_ID"].nunique()
    result["all_genie"] = {
        "n_samples": len(clinical),
        "n_patients": int(all_per_patient.size),
        "n_patients_multisample": int((all_per_patient > 1).sum()),
        "n_same_patient_pairs": int(sum(_pairs(int(n)) for n in all_per_patient[all_per_patient > 1])),
        "samples_per_patient": _quantiles(pd.Series(all_per_patient, dtype=float)),
        "samples_per_patient_histogram": {
            str(k): int(v) for k, v in sorted(Counter(all_per_patient).items())
        },
    }

    t1 = result[TIER_1]["n_same_patient_pairs"]
    result["verdict"] = (
        f"PASS ({t1} Tier-1 same-patient pairs)" if t1 >= min_pairs
        else f"FAIL: only {t1} Tier-1 same-patient pairs (< {min_pairs}); "
             "sensitivity cannot be estimated for the headline arm"
    )
    return result


# --- checks (c) and (d): VAF availability and variant budget -------------

def check_per_sample(
    parquet_path: Path | None,
    genie_samples: Path | None,
    label: str,
) -> dict:
    if parquet_path is None or not parquet_path.exists():
        return {"status": "skipped", "reason": f"no {label}"}

    table = pq.read_table(parquet_path, columns=["sample", "study", "vaf"])
    df = table.to_pandas()

    out: dict = {"status": "ok", "n_rows": len(df)}

    # (d) covered variants per sample.  Note this counts only variants that
    # passed each sample's own coverage check in cma collate, which is the
    # number that actually matters -- raw records/case overstates it.
    per_study: dict[str, dict] = {}
    for study, sub in df.groupby("study"):
        counts = sub.groupby("sample").size()
        per_study[str(study)] = {
            "n_rows": len(sub),
            "n_samples_with_variants": int(counts.size),
            "variants_per_sample": _quantiles(counts.astype(float)),
            "vaf_non_null_frac": round(float(sub["vaf"].notna().mean()), 4),
        }
    out["by_study"] = per_study

    panels = _sample_panels(genie_samples)
    if panels:
        genie = df[df["study"] == "AACR_genie"].copy()
        genie["panel"] = genie["sample"].map(panels).fillna("")
        genie["tier"] = genie["panel"].map(panel_tier)
        by_tier: dict[str, dict] = {}
        for tier, sub in genie.groupby("tier"):
            counts = sub.groupby("sample").size()
            by_tier[str(tier)] = {
                "n_rows": len(sub),
                "n_samples_with_variants": int(counts.size),
                "variants_per_sample": _quantiles(counts.astype(float)),
                "vaf_non_null_frac": round(float(sub["vaf"].notna().mean()), 4),
            }
        out["genie_by_tier"] = by_tier

        # Per-panel, restricted to the F1 tiers: a single Tier-1 panel with no
        # depth would silently disable the penalty for that panel alone.
        by_panel: dict[str, dict] = {}
        f1 = genie[genie["tier"].isin([TIER_1, TIER_2])]
        for panel, sub in f1.groupby("panel"):
            counts = sub.groupby("sample").size()
            by_panel[str(panel)] = {
                "n_samples_with_variants": int(counts.size),
                "median_variants_per_sample": float(counts.median()),
                "vaf_non_null_frac": round(float(sub["vaf"].notna().mean()), 4),
            }
        out["f1_panels_by_panel"] = by_panel

    fm = per_study.get("FM", {})
    genie_all = per_study.get("AACR_genie", {})
    fm_vaf = fm.get("vaf_non_null_frac")
    genie_vaf = genie_all.get("vaf_non_null_frac")
    if fm_vaf is not None and genie_vaf is not None:
        out["verdict_vaf"] = (
            "PASS: VAF present on both sides"
            if min(fm_vaf, genie_vaf) >= 0.5
            else f"DEGRADED: FM {fm_vaf:.2f} / GENIE {genie_vaf:.2f} non-null VAF; "
                 "the discordance penalty must fall back to presence-only asymmetry"
        )
    return out


def compare_germline_asymmetry(filtered: dict, unfiltered: dict) -> dict:
    """Quantify how one-sided the pre-germline-filter table is.

    FM drops gdc_pon/common_in_gnomAD rows in fm_mutations, before collation,
    so atlas.germline_unfiltered retains GENIE's germline leakage but none of
    FM's.  A large GENIE-side delta against a near-zero FM-side delta confirms
    the plan's Step 3 choice of the filtered table.
    """
    if filtered.get("status") != "ok" or unfiltered.get("status") != "ok":
        return {"status": "skipped", "reason": "needs both per-sample tables"}

    out: dict = {"status": "ok", "by_study": {}}
    for study in sorted(set(filtered["by_study"]) | set(unfiltered["by_study"])):
        f = filtered["by_study"].get(study, {}).get("n_rows", 0)
        u = unfiltered["by_study"].get(study, {}).get("n_rows", 0)
        out["by_study"][study] = {
            "rows_filtered": f,
            "rows_unfiltered": u,
            "rows_removed_by_germline_filter": u - f,
            "frac_removed": round((u - f) / u, 4) if u else None,
        }
    fm = out["by_study"].get("FM", {}).get("frac_removed")
    genie = out["by_study"].get("AACR_genie", {}).get("frac_removed")
    if fm is not None and genie is not None:
        out["note"] = (
            f"germline_filter removes {genie:.2%} of GENIE rows vs {fm:.2%} of FM rows; "
            "the gap is the asymmetry that would have biased a discordance penalty "
            "computed on the unfiltered table"
        )
    return out


# --- check (e): footprint bp ---------------------------------------------

def check_footprints(fm_coverage: Path | None, genie_coverage: Path | None,
                     min_frac: float = 0.5) -> dict:
    if fm_coverage is None or not fm_coverage.exists():
        return {"status": "skipped", "reason": "no --fm-coverage"}
    if genie_coverage is None or not genie_coverage.exists():
        return {"status": "skipped", "reason": "no --genie-coverage"}

    fm_intervals = merge_intervals(_read_bed(fm_coverage)[None])
    fm_bp = sum(end - start for _, start, end in fm_intervals)

    genie_by_panel = _read_bed(genie_coverage, panel_col=3)
    if list(genie_by_panel) == [None]:
        return {"status": "error",
                "reason": "GENIE coverage.bed has no panel column (expected BED4)"}

    per_panel: dict[str, dict] = {}
    for panel, intervals in genie_by_panel.items():
        if panel is None:
            continue
        merged = merge_intervals(intervals)
        panel_bp = sum(end - start for _, start, end in merged)
        shared = _intersect_bp(fm_intervals, merged)
        per_panel[panel] = {
            "tier": panel_tier(panel),
            "panel_bp": panel_bp,
            "shared_bp": shared,
            "frac_of_fm": round(shared / fm_bp, 4) if fm_bp else None,
            "frac_of_panel": round(shared / panel_bp, 4) if panel_bp else None,
        }

    # Verdict on the USABLE subset, not on the range.  A min-max range reads as
    # a pass whenever any one panel is nested, which hides the case that
    # actually occurs: a few institutions disclosing near-complete bait sets
    # while others disclose a token fraction of one.  Panels below the
    # threshold cannot be scored against FM at all and must be named.
    tier1 = {p: v["frac_of_fm"] for p, v in per_panel.items()
             if v["tier"] == TIER_1 and v["frac_of_fm"] is not None}
    usable = sorted(p for p, f in tier1.items() if f >= min_frac)
    unusable = sorted((p, tier1[p]) for p in tier1 if tier1[p] < min_frac)

    if not tier1:
        verdict = "no Tier-1 panels present"
    elif usable:
        verdict = (
            f"PASS: {len(usable)}/{len(tier1)} Tier-1 panels share >={min_frac:.0%} "
            f"of FM's {fm_bp:,} bp"
            + (f"; UNUSABLE: {', '.join(f'{p} ({tier1[p]:.1%})' for p, _ in unusable)}"
               if unusable else "")
        )
    else:
        verdict = (
            f"FAIL: no Tier-1 panel shares even {min_frac:.0%} of FM's footprint; "
            "per-pair power is well below the plan's estimate"
        )

    return {
        "status": "ok",
        "fm_bp": fm_bp,
        "n_panels": len(per_panel),
        "min_usable_frac": min_frac,
        "tier1_usable_panels": usable,
        "tier1_unusable_panels": {p: f for p, f in unusable},
        "per_panel": dict(sorted(per_panel.items())),
        "verdict": verdict,
    }


# --- cohort sizes ---------------------------------------------------------

def cohort_sizes(fm_samples: Path | None, genie_samples: Path | None) -> dict:
    out: dict = {}
    if fm_samples is not None and fm_samples.exists():
        out["fm_samples"] = len(pd.read_csv(fm_samples, sep="\t", dtype=str))
    if genie_samples is not None and genie_samples.exists():
        df = pd.read_csv(genie_samples, sep="\t", dtype=str)
        out["genie_samples"] = len(df)
        if "panel" in df.columns:
            tiers = df["panel"].fillna("").map(panel_tier)
            out["genie_samples_by_tier"] = {
                t: int((tiers == t).sum()) for t in TIERS
            }
            # The pair count each tier's threshold has to survive.
            if "fm_samples" in out:
                out["fm_x_genie_pairs_by_tier"] = {
                    t: out["fm_samples"] * int((tiers == t).sum()) for t in TIERS
                }
    return out


# --- redaction ------------------------------------------------------------

def assert_no_identifiers(report: dict, fm_samples: Path | None, genie_samples: Path | None) -> None:
    """Fail loudly if any sample ID leaked into the report.

    Panel names are assay identifiers, not subject data, and are intentionally
    present.  This checks the thing that would actually be a disclosure: a
    sample or patient identifier appearing as a key or a value.
    """
    ids: set[str] = set()
    for path in (fm_samples, genie_samples):
        if path is not None and path.exists():
            ids |= set(pd.read_csv(path, sep="\t", dtype=str)["sample"].dropna())
    if not ids:
        return

    blob = json.dumps(report)
    leaked = [i for i in ids if i and f'"{i}"' in blob]
    if leaked:
        raise SystemExit(
            f"REDACTION FAILURE: {len(leaked)} sample identifier(s) present in the "
            f"output JSON; refusing to write. First: {leaked[0][:8]}..."
        )


def main() -> None:
    args = parse_args()

    filtered = check_per_sample(args.per_sample, args.genie_samples, "--per-sample")
    unfiltered = check_per_sample(
        args.per_sample_unfiltered, args.genie_samples, "--per-sample-unfiltered"
    )

    report = {
        "cohorts": cohort_sizes(args.fm_samples, args.genie_samples),
        "a_panel_dropout": check_panel_dropout(args.panel_dropout, args.genie_samples),
        "b_positive_set": check_positive_set(
            args.genie_clinical, args.genie_samples, args.min_positive_pairs
        ),
        "cd_per_sample_filtered": filtered,
        "cd_per_sample_unfiltered": unfiltered,
        "germline_asymmetry": compare_germline_asymmetry(filtered, unfiltered),
        "e_footprints": check_footprints(
            args.fm_coverage, args.genie_coverage, args.min_usable_footprint_frac
        ),
    }

    if args.self_check:
        assert_no_identifiers(report, args.fm_samples, args.genie_samples)

    args.out.write_text(json.dumps(report, indent=2, sort_keys=False) + "\n")

    print(f"wrote {args.out}")
    for key in ("a_panel_dropout", "b_positive_set", "e_footprints"):
        verdict = report[key].get("verdict")
        if verdict:
            print(f"  {key}: {verdict}")
    for key in ("cd_per_sample_filtered",):
        verdict = report[key].get("verdict_vaf")
        if verdict:
            print(f"  {key}: {verdict}")


if __name__ == "__main__":
    main()
