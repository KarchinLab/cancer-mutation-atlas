"""Platform-artifact filtering algorithms and statistics for somatic mutation data.

These filters identify variants that are likely sequencing or platform artifacts
rather than true somatic mutations.  They are designed to be format-agnostic:
callers supply a pandas DataFrame with a small set of normalised column names
(see function docstrings) and get back a boolean mask of rows to *keep*.

Intended usage in a Snakemake rule (or CLI sub-command) added per dataset:

    from cancer_mutation_atlas.artifact_filter import (
        panel_frequency_filter,
        high_vaf_filter,
        ArtifactFilterStats,
    )
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import cast

import pandas as pd


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

def _wilson_lower(k: float, n: float, z: float = 1.96) -> float:
    """Wilson score interval lower bound for a proportion k/n at z-sigma."""
    if n == 0:
        return 0.0
    p = k / n
    return (
        p + z * z / (2 * n)
        - z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    ) / (1 + z * z / n)


# ---------------------------------------------------------------------------
# Result type
# ---------------------------------------------------------------------------

@dataclass
class ArtifactFilterStats:
    """Summary statistics produced by the artifact filters."""

    total_rows: int = 0
    rows_removed_panel_freq: int = 0
    rows_removed_high_vaf: int = 0
    rows_kept: int = 0
    unique_sites_blacklisted_panel_freq: int = 0
    unique_sites_blacklisted_high_vaf: int = 0
    thresholds: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            "total_rows": self.total_rows,
            "rows_removed_panel_freq": self.rows_removed_panel_freq,
            "rows_removed_high_vaf": self.rows_removed_high_vaf,
            "rows_kept": self.rows_kept,
            "unique_sites_blacklisted_panel_freq": self.unique_sites_blacklisted_panel_freq,
            "unique_sites_blacklisted_high_vaf": self.unique_sites_blacklisted_high_vaf,
            "thresholds": self.thresholds,
        }


# ---------------------------------------------------------------------------
# Filter 1: Panel-frequency blacklist
# ---------------------------------------------------------------------------

def panel_frequency_filter(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    sample_col: str,
    panel_col: str,
    panel_total_samples: dict[str, int],
    threshold: float = 0.25,
) -> pd.Series:
    """Return a boolean keep-mask: False for variants too common within a panel.

    A variant seen in more than *threshold* of a panel's samples is almost
    certainly a platform artifact or an un-filtered common germline variant
    (especially when matched normals are unavailable, as in AACR-GENIE).

    Parameters
    ----------
    df:
        One row per (variant, sample) observation.
    contig_col, pos_col, ref_col, alt_col:
        Column names identifying the variant locus.
    sample_col:
        Column of unique sample identifiers.
    panel_col:
        Column whose values identify the sequencing panel / assay for each row.
        Must be joinable against *panel_total_samples*.
    panel_total_samples:
        Mapping of panel name → total number of samples sequenced on that panel
        in the cohort (denominator for frequency calculation).
    threshold:
        Maximum allowed fraction of panel samples that may carry the variant.
        Default 0.25 (25%).

    Returns
    -------
    pd.Series of bool, same index as *df*.  True = keep.
    """
    key_cols = [contig_col, pos_col, ref_col, alt_col]

    counts = cast(
        pd.Series,
        df.dropna(subset=[panel_col])
        .groupby(key_cols + [panel_col])[sample_col]
        .nunique(),
    )
    carrier_counts = counts.reset_index(name="_n_carriers")
    carrier_counts["_panel_total"] = carrier_counts[panel_col].map(
        lambda p: panel_total_samples.get(p)
    )
    carrier_counts["_freq"] = (
        carrier_counts["_n_carriers"] / carrier_counts["_panel_total"]
    )

    blacklisted = (
        carrier_counts.loc[carrier_counts["_freq"] > threshold, key_cols]
        .drop_duplicates()
        .assign(_flag=True)
    )

    merged = df[key_cols].merge(blacklisted, on=key_cols, how="left")
    return cast(pd.Series, merged["_flag"].isna())  # True = not blacklisted = keep


# ---------------------------------------------------------------------------
# Filter 2: High-VAF artifact blacklist
# ---------------------------------------------------------------------------

def high_vaf_filter(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    ref_depth_col: str,
    alt_depth_col: str,
    threshold: float = 0.90,
    min_observations: int = 10,
) -> pd.Series:
    """Return a boolean keep-mask: False for variants with systematically near-100% VAF.

    Homopolymer indels and other platform artifacts often appear with very high
    variant allele frequency (VAF) because the sequencer almost never reads the
    reference allele correctly at those positions.  This is distinct from a real
    somatic mutation, where bulk-tumour VAFs are typically 5–50%.

    The test: for a candidate blacklist variant, compute the Wilson 95% lower
    confidence bound on the VAF for each depth-bearing observation.  If ALL of
    those lower bounds exceed *threshold* AND there are at least *min_observations*
    depth-bearing rows, the site is flagged as an artifact.

    Parameters
    ----------
    df:
        One row per (variant, sample) observation.
    contig_col, pos_col, ref_col, alt_col:
        Column names identifying the variant locus.
    ref_depth_col, alt_depth_col:
        Columns with reference and alt allele read depths.  Rows where either is
        non-numeric or missing are excluded from the VAF calculation (those rows
        are still *kept* — absence of depth data is not evidence of artifact).
    threshold:
        Wilson lower-bound cutoff above which a variant is considered
        systematically high-VAF.  Default 0.90 (90%).
    min_observations:
        Minimum number of depth-bearing observations required before a site can
        be blacklisted.  Prevents flagging rare real mutations seen in only a
        few samples.  Default 10.

    Returns
    -------
    pd.Series of bool, same index as *df*.  True = keep.
    """
    key_cols = [contig_col, pos_col, ref_col, alt_col]

    dm = df.copy()
    dm["_ref"] = pd.to_numeric(dm[ref_depth_col], errors="coerce")
    dm["_alt"] = pd.to_numeric(dm[alt_depth_col], errors="coerce")
    dm["_total"] = dm["_ref"] + dm["_alt"]
    has_depth = dm["_total"].notna() & (dm["_total"] > 0)

    dm.loc[has_depth, "_wl"] = dm.loc[has_depth].apply(
        lambda r: _wilson_lower(r["_alt"], r["_total"]), axis=1
    )

    high_vaf_keys: set[tuple] = set()
    for key, grp in dm[has_depth].groupby(key_cols):
        if len(grp) >= min_observations and (grp["_wl"] > threshold).all():
            high_vaf_keys.add(cast(tuple, key))

    if not high_vaf_keys:
        return pd.Series(True, index=df.index)

    blacklisted = pd.DataFrame(list(high_vaf_keys), columns=key_cols).assign(_flag=True)
    merged = df[key_cols].merge(blacklisted, on=key_cols, how="left")
    return cast(pd.Series, merged["_flag"].isna())


# ---------------------------------------------------------------------------
# Combined convenience wrapper
# ---------------------------------------------------------------------------

def apply_artifact_filters(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    sample_col: str,
    panel_col: str | None = None,
    panel_total_samples: dict[str, int] | None = None,
    ref_depth_col: str | None = None,
    alt_depth_col: str | None = None,
    panel_freq_threshold: float = 0.25,
    high_vaf_threshold: float = 0.90,
    high_vaf_min_obs: int = 10,
) -> tuple[pd.DataFrame, ArtifactFilterStats]:
    """Apply both artifact filters and return (filtered_df, stats).

    Either filter is skipped when its required columns are not supplied.
    """
    keep = pd.Series(True, index=df.index)
    stats = ArtifactFilterStats(
        total_rows=len(df),
        thresholds={
            "panel_freq_threshold": panel_freq_threshold,
            "high_vaf_threshold": high_vaf_threshold,
            "high_vaf_min_obs": high_vaf_min_obs,
        },
    )

    key_cols = [contig_col, pos_col, ref_col, alt_col]

    if panel_col is not None and panel_total_samples is not None:
        freq_keep = panel_frequency_filter(
            df,
            contig_col=contig_col,
            pos_col=pos_col,
            ref_col=ref_col,
            alt_col=alt_col,
            sample_col=sample_col,
            panel_col=panel_col,
            panel_total_samples=panel_total_samples,
            threshold=panel_freq_threshold,
        )
        removed_freq = keep & ~freq_keep
        stats.rows_removed_panel_freq = int(removed_freq.sum())
        stats.unique_sites_blacklisted_panel_freq = (
            df.loc[removed_freq, key_cols].drop_duplicates().shape[0]
        )
        keep &= freq_keep

    if ref_depth_col is not None and alt_depth_col is not None:
        vaf_keep = high_vaf_filter(
            df,
            contig_col=contig_col,
            pos_col=pos_col,
            ref_col=ref_col,
            alt_col=alt_col,
            ref_depth_col=ref_depth_col,
            alt_depth_col=alt_depth_col,
            threshold=high_vaf_threshold,
            min_observations=high_vaf_min_obs,
        )
        removed_vaf = keep & ~vaf_keep
        stats.rows_removed_high_vaf = int(removed_vaf.sum())
        stats.unique_sites_blacklisted_high_vaf = (
            df.loc[removed_vaf, key_cols].drop_duplicates().shape[0]
        )
        keep &= vaf_keep

    stats.rows_kept = int(keep.sum())
    return df.loc[keep].copy(), stats


# ---------------------------------------------------------------------------
# Panel-frequency statistics (for blacklist curation)
# ---------------------------------------------------------------------------

def compute_panel_freq_stats(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    sample_col: str,
    panel_col: str,
    panel_total_samples: dict[str, int],
    normal_alt_col: str | None = None,
    min_freq: float = 0.01,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute per-panel variant frequency statistics for blacklist curation.

    Parameters
    ----------
    df:
        One row per (variant, sample) observation.
    contig_col, pos_col, ref_col, alt_col:
        Column names identifying the variant locus.
    sample_col:
        Column of unique sample identifiers.
    panel_col:
        Column whose values identify the sequencing panel/assay.
    panel_total_samples:
        Mapping of panel name → total number of samples sequenced on that panel.
    normal_alt_col:
        Optional column name for normal alt read counts (e.g. ``n_alt_count``).
        When supplied, ``n_samples_with_normal`` counts unique samples per panel
        that have at least one non-null value in this column.
    min_freq:
        Minimum carrier frequency to include in the per-variant detail output.
        Default 0.01 (1%).

    Returns
    -------
    (per_panel_summary, per_variant_detail)

    per_panel_summary: one row per panel with columns:
        panel, n_samples, n_samples_with_normal, n_unique_variants,
        n_var_gt5pct, n_var_gt10pct, n_var_gt25pct, n_var_gt50pct, n_var_gt75pct
    Sorted by n_var_gt25pct descending.

    per_variant_detail: one row per (panel, variant) where freq >= min_freq with columns:
        panel, contig, pos, ref, alt, n_carriers, panel_total, freq, is_indel
    Sorted by freq descending.
    """
    key_cols = [contig_col, pos_col, ref_col, alt_col]

    sub = df.dropna(subset=[panel_col])

    # Per-(panel, variant) carrier counts
    carrier_series = cast(
        pd.Series,
        sub.groupby([panel_col] + key_cols)[sample_col].nunique(),
    )
    carrier_counts = carrier_series.reset_index(name="n_carriers")
    carrier_counts["panel_total"] = carrier_counts[panel_col].map(
        lambda p: panel_total_samples.get(p)
    )
    carrier_counts["freq"] = carrier_counts["n_carriers"] / carrier_counts["panel_total"]
    carrier_counts["is_indel"] = (
        carrier_counts[ref_col].str.len() != carrier_counts[alt_col].str.len()
    )

    # Per-panel summary
    thresholds = [0.05, 0.10, 0.25, 0.50, 0.75]
    records = []
    for panel, grp in carrier_counts.groupby(panel_col):
        panel_name = cast(str, panel)
        row: dict = {
            "panel": panel_name,
            "n_samples": panel_total_samples.get(panel_name, 0),
            "n_samples_with_normal": 0,
            "n_unique_variants": len(grp),
        }
        for t in thresholds:
            col = f"n_var_gt{int(t * 100)}pct"
            row[col] = int((grp["freq"] > t).sum())
        records.append(row)

    summary = pd.DataFrame(records)

    if normal_alt_col is not None and normal_alt_col in df.columns:
        # Count unique samples per panel that have any non-null normal depth.
        normal_series = cast(
            pd.Series,
            sub[sub[normal_alt_col].notna()]
            .groupby(panel_col)[sample_col]
            .nunique(),
        )
        normal_counts = normal_series.reset_index(name="_normal_count")
        normal_counts = normal_counts.rename(columns={panel_col: "panel"})
        summary = summary.drop(columns=["n_samples_with_normal"]).merge(
            normal_counts, on="panel", how="left"
        )
        summary = summary.rename(columns={"_normal_count": "n_samples_with_normal"})
        summary["n_samples_with_normal"] = (
            summary["n_samples_with_normal"].fillna(0).astype(int)
        )

    summary = summary.sort_values("n_var_gt25pct", ascending=False).reset_index(drop=True)

    # Per-variant detail (filtered to min_freq)
    detail_cols = [panel_col] + key_cols + ["n_carriers", "panel_total", "freq", "is_indel"]
    detail = (
        carrier_counts.loc[carrier_counts["freq"] >= min_freq, detail_cols]
        .rename(columns={panel_col: "panel", pos_col: "pos", contig_col: "contig",
                         ref_col: "ref", alt_col: "alt"})
        .sort_values("freq", ascending=False)
        .reset_index(drop=True)
    )

    return summary, detail


# ---------------------------------------------------------------------------
# Data-driven site-level blacklist
# ---------------------------------------------------------------------------

def select_site_blacklist(
    variants: pd.DataFrame,
    summary: pd.DataFrame,
    *,
    freq_threshold: float = 0.05,
) -> pd.DataFrame:
    """Build a data-driven site-level blacklist from per-panel variant frequencies.

    Premise: a real somatic mutation occurs in only a small fraction of any one
    cancer panel's samples.  If a variant shows up at carrier frequency
    > ``freq_threshold`` in **any** panel, it is almost certainly a
    platform/analysis artifact.  Panels with matched-normal sequencing will
    have filtered it out at calling time; we propagate that filter to panels
    *without* matched normals — which cannot QC their own calls.

    Output rows are (panel, chrom, pos, ref, alt) pairs covering every
    artifact variant × every panel with ``n_samples_with_normal == 0`` in
    *summary*.  Panels with normal sequencing are excluded from the target
    set — they keep their own calls.

    Parameters
    ----------
    variants:
        Per-panel variant-detail DataFrame from ``compute_panel_freq_stats``.
        Must contain ``panel``, ``contig``, ``pos``, ``ref``, ``alt``, ``freq``.
    summary:
        Per-panel summary DataFrame from ``compute_panel_freq_stats``.
        Must contain ``panel``, ``n_samples_with_normal``.
    freq_threshold:
        Carrier-frequency threshold above which a variant is flagged as artifact.
        Default 0.05.

    Returns
    -------
    DataFrame with columns ``panel, chrom, pos, ref, alt, reason`` — matching
    the curated site-blacklist TSV schema.  Empty if no variants exceed the
    threshold or no panels lack normal sequencing.
    """
    site_cols = ["contig", "pos", "ref", "alt"]
    artifact_sites = (
        variants.loc[variants["freq"] > freq_threshold, site_cols]
        .drop_duplicates()
        .reset_index(drop=True)
        .rename(columns={"contig": "chrom"})
    )
    no_normal_panels = summary.loc[summary["n_samples_with_normal"] == 0, "panel"]

    if artifact_sites.empty or no_normal_panels.empty:
        return pd.DataFrame(columns=["panel", "chrom", "pos", "ref", "alt", "reason"])

    panels_df = pd.DataFrame({"panel": no_normal_panels.tolist()})
    out = artifact_sites.merge(panels_df, how="cross")
    out["reason"] = f"freq_gt_{freq_threshold:g}_in_any_panel"
    return out[["panel", "chrom", "pos", "ref", "alt", "reason"]].reset_index(drop=True)


# ---------------------------------------------------------------------------
# Whole-panel dropout: data-driven selection and application
# ---------------------------------------------------------------------------

def select_blacklisted_panels(
    summary: pd.DataFrame,
    *,
    min_samples: int = 50,
    max_artifact_ratio: float = 0.01,
) -> pd.DataFrame:
    """Decide which panels to drop based on per-panel frequency stats.

    Two rules, OR-combined:

    1. **Small panel without normal sequencing**:
       ``n_samples < min_samples`` AND ``n_samples_with_normal == 0``.
       Small panels with matched-normal calling are kept because the per-call
       confidence is higher; small panels without it cannot be QC'd from the
       cohort itself.

    2. **High artifact ratio**:
       ``n_var_gt5pct / n_unique_variants > max_artifact_ratio``.
       Captures panels with an unusually large share of variants that recur
       in >5% of their samples — characteristic of platform-driven calls
       rather than real somatic events.

    Parameters
    ----------
    summary:
        Per-panel summary DataFrame produced by ``compute_panel_freq_stats``.
        Must contain the columns ``panel``, ``n_samples``,
        ``n_samples_with_normal``, ``n_unique_variants``, ``n_var_gt5pct``.
    min_samples:
        Threshold for rule 1.
    max_artifact_ratio:
        Threshold for rule 2.

    Returns
    -------
    DataFrame with one row per blacklisted panel and columns:
    ``panel``, ``n_samples``, ``n_samples_with_normal``, ``n_unique_variants``,
    ``n_var_gt5pct``, ``artifact_ratio``, ``reason``.
    The ``reason`` column joins the triggering rule names with ``+`` when
    a panel fails both rules.
    """
    df = summary.copy()
    df["artifact_ratio"] = df["n_var_gt5pct"] / df["n_unique_variants"].replace(0, pd.NA)

    is_small = (df["n_samples"] < min_samples) & (df["n_samples_with_normal"] == 0)
    is_artifact_heavy = df["artifact_ratio"].fillna(0) > max_artifact_ratio

    reasons = []
    for small, heavy in zip(is_small, is_artifact_heavy):
        parts = []
        if small:
            parts.append("small_no_normal")
        if heavy:
            parts.append("high_artifact_ratio")
        reasons.append("+".join(parts))
    df["reason"] = reasons

    out_cols = ["panel", "n_samples", "n_samples_with_normal",
                "n_unique_variants", "n_var_gt5pct", "artifact_ratio", "reason"]
    return df.loc[is_small | is_artifact_heavy, out_cols].reset_index(drop=True)


def panel_dropout_mask(
    panel_series: pd.Series,
    blacklist_panels: Iterable[str],
) -> pd.Series:
    """Return a boolean keep-mask: False for rows whose panel is blacklisted.

    Used to drop entire panels — both their samples (from samples.tsv) and their
    mutations (from the MAF) — when per-panel QC indicates the data cannot be
    trusted.  This is distinct from the site-level blacklist applied by
    ``panel_blacklist_filter``: a panel listed here contributes nothing to the
    atlas, while a panel that only has site-level entries still contributes its
    other variants and its samples remain in the denominator.

    Parameters
    ----------
    panel_series:
        Series of panel/assay identifiers, one per row of the target DataFrame.
    blacklist_panels:
        Iterable of panel identifiers to drop entirely.

    Returns
    -------
    pd.Series of bool, same index as *panel_series*.  True = keep.
    """
    bl = set(blacklist_panels)
    if not bl:
        return pd.Series(True, index=panel_series.index)
    return ~panel_series.isin(bl)


# ---------------------------------------------------------------------------
# Filter 3: Explicit panel blacklist
# ---------------------------------------------------------------------------

def panel_blacklist_filter(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    panel_col: str,
    blacklist_df: pd.DataFrame,
) -> pd.Series:
    """Return a boolean keep-mask: False for variants present in the panel blacklist.

    Parameters
    ----------
    df:
        One row per (variant, sample) observation.
    contig_col, pos_col, ref_col, alt_col:
        Column names identifying the variant locus.
    panel_col:
        Column whose values identify the sequencing panel/assay.
    blacklist_df:
        DataFrame with columns ``panel``, ``chrom``, ``pos``, ``ref``, ``alt``.
        A row with ``panel == "*"`` blacklists the site across **all** panels;
        any other value restricts the blacklist entry to that panel only.

    Returns
    -------
    pd.Series of bool, same index as *df*.  True = keep.
    """
    if blacklist_df.empty:
        return pd.Series(True, index=df.index)

    site_cols = ["chrom", "pos", "ref", "alt"]

    # Global entries (panel == "*") — match by site only
    global_bl = blacklist_df.loc[blacklist_df["panel"] == "*", site_cols].drop_duplicates()
    global_key = df.loc[:, [contig_col, pos_col, ref_col, alt_col]].rename(
        columns={contig_col: "chrom", pos_col: "pos", ref_col: "ref", alt_col: "alt"}
    )
    global_merged = global_key.merge(global_bl.assign(_gflag=True), on=site_cols, how="left")
    global_flagged = cast(pd.Series, global_merged["_gflag"].notna())

    # Panel-specific entries
    panel_bl = (
        blacklist_df.loc[blacklist_df["panel"] != "*"]
        .drop_duplicates(subset=["panel"] + site_cols)
        .assign(_pflag=True)
    )
    panel_key = df.loc[:, [panel_col, contig_col, pos_col, ref_col, alt_col]].rename(
        columns={panel_col: "panel", contig_col: "chrom",
                 pos_col: "pos", ref_col: "ref", alt_col: "alt"}
    )
    panel_merged = panel_key.merge(
        panel_bl[["panel"] + site_cols + ["_pflag"]], on=["panel"] + site_cols, how="left"
    )
    panel_flagged = cast(pd.Series, panel_merged["_pflag"].notna())

    return ~(global_flagged | panel_flagged)
