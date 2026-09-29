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

GDC WGS artifact filter
-----------------------
A GDC-WGS MuTect2 artifact is a *false call driven by sequence context*: it
recurs across samples because the *context* recurs (repeat/low-mappability or
polymerase slippage), or it recurs at the detection floor without ever being
clonal in a single sample.  Real mutations don't do this.  That thesis yields
three filters plus one rescue override, composed by
``apply_gdc_wgs_artifact_filters``:

    1. mismapping_filter            — call sits in repeat / low-mappability
                                      sequence where reads misalign.
    2. slippage_indel_filter        — indel sits in a slippage-prone context
                                      (homopolymer / tandem-repeat / AT-rich).
    3. unsupported_recurrence_filter — the site recurs across many samples yet
                                      is clonal in none of them (one property of
                                      the carrier distribution, not two filters).

    keep = hotspot OR NOT(mismapping OR slippage OR unsupported_recurrence)

Hotspot rescue is an *override, not a fourth filter*: it is applied last, so no
threshold can ever remove a known driver (e.g. BRAF V600E).
"""

from __future__ import annotations

import bisect
import gzip
import math
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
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


def min_alt_depth_mask(alt_depth: pd.Series, min_tumor_ad: int) -> pd.Series:
    """Boolean keep-mask for rows whose tumor alt depth meets ``min_tumor_ad``.

    The atlas-wide low-confidence-call floor (``germline_filter.min_tumor_ad``),
    shared by every study that reads per-variant alt depth: REBC applies it while
    parsing MuTect2 VCFs (``vcf.parse_mutect2_vcf``), and the MAF-based studies
    apply it here, per aliquot/file *before* any cross-aliquot merge, so a
    low-depth call in one aliquot can't be rescued by deduplicating against a
    passing call in another.

    A row with a missing/unparseable ``alt_depth`` is KEPT, matching the VCF
    path's behaviour when a record carries no AD field: the threshold only
    removes calls it can positively judge as shallow, never calls whose depth is
    simply unknown.
    """
    depth = cast(pd.Series, pd.to_numeric(alt_depth, errors="coerce"))
    # Nullable integer inputs (the dtype returned by cbioportal_prep) preserve
    # pd.NA through comparisons (and through boolean inversion), whereas float
    # NaN compares False.  Spell out the intended policy explicitly so both
    # pandas dtypes keep unknown-depth calls.
    return depth.isna() | depth.ge(min_tumor_ad)


def gdc_sample_ids(df: pd.DataFrame) -> tuple[pd.Series, int]:
    """The CMA ``sample`` column for one GDC study's metadata rows.

    GDC's case ``submitter_id`` is the *patient*; the tumour sample a file came
    from is ``tumor_sample_barcode`` (``cases.samples.submitter_id``, fetched by
    ``scripts/gdc-uuid-oncotree.py``).  Every GDC study used to write the case id
    into both the sample and patient columns, so a case with two tumour samples
    -- a primary and a metastasis, say -- presented as a single sample and the
    patient collapse had nothing to collapse.  Sharing this helper keeps the five
    of them from drifting apart on it again.

    A row with no barcode falls back to the case id.  That is the old behaviour,
    and it stays correct for a case with one tumour sample; it only understates
    the rare case whose barcode GDC did not return.

    Returns:
        ``(sample_ids, n_fallback)`` -- the ids, and how many fell back.
    """
    case_id = cast(pd.Series, df["submitter_id"])
    if "tumor_sample_barcode" not in df.columns:
        return case_id, len(df)
    barcode = cast(pd.Series, df["tumor_sample_barcode"])
    missing = cast(pd.Series, barcode.isna() | (barcode.astype(str).str.strip() == ""))
    return cast(pd.Series, barcode.where(~missing, case_id)), int(missing.sum())


#: The identity of one mutation record: a variant as seen in one case.
CASE_VARIANT_KEY = ["contig", "start", "ref", "alt", "sample"]


def dedupe_case_variants(df: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """Collapse a case's repeated calls of one variant to its best-supported row.

    Every MAF-based study can list the same variant for one case more than once --
    twice inside a single file, or once per aliquot file after a ``merge_all``
    union.  All of them resolve it the same way, and with the same rule collation
    later uses when a patient's several *samples* report a variant
    (``collate._depth_rank``): prefer a row that has an alt depth at all, then the
    largest ``alt_depth``, then the largest ``total_depth``.  Keeping one rule
    across both stages means the depth and VAF that reach
    ``atlas.per_patient.parquet`` are the deepest call for that patient no matter
    which stage did the collapsing.

    The sort is stable and the surviving rows are returned in their original
    order, so the result depends only on the input rows, not on how they were
    ordered by depth.

    Returns:
        ``(deduped, n_dropped)``.
    """
    # cast for the same reason min_alt_depth_mask does: to_numeric is typed as
    # returning a scalar for scalar input, and only the Series branch has fillna.
    alt = cast(pd.Series, pd.to_numeric(df["alt_depth"], errors="coerce")).fillna(-1)
    total = cast(pd.Series, pd.to_numeric(df["total_depth"], errors="coerce")).fillna(-1)
    ranked = (
        df.assign(_alt_rank=alt, _total_rank=total)
        .sort_values(["_alt_rank", "_total_rank"], ascending=False, kind="mergesort")
        .drop_duplicates(subset=CASE_VARIANT_KEY)
        .sort_index()
        .drop(columns=["_alt_rank", "_total_rank"])
    )
    return ranked, len(df) - len(ranked)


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
# Per-panel bad-data statistics (bad read counts, ref mismatches)
# ---------------------------------------------------------------------------

# Bad-read-count checks, in the order ``bad_read_count_flags`` returns them.
BAD_READ_COUNT_CHECKS = ("negative_count", "alt_gt_depth", "depth_sum_mismatch")


def bad_read_count_flags(
    alt_depth: pd.Series,
    ref_depth: pd.Series,
    total_depth: pd.Series,
    *,
    max_depth_discrepancy: float,
) -> pd.DataFrame:
    """Flag rows whose read counts cannot be real, one boolean column per check.

    * ``negative_count``: alt, ref or total count is negative.
    * ``alt_gt_depth``: ``alt_depth > total_depth``.
    * ``depth_sum_mismatch``: ``|alt + ref - total| / total`` exceeds
      ``max_depth_discrepancy``.  Some gap is normal -- sequencing errors put
      reads on a third allele, and callers drop low-quality reads from the
      allele counts but not the depth -- so small differences are allowed.  A
      zero depth with any allele reads counts as a mismatch; a negative depth
      is left to ``negative_count``.

    A check only fires on counts that are present: missing or non-numeric
    counts are never bad on their own (many GENIE centres don't report depth).
    ``negative_count`` fires even when the other counts are missing, which is
    slightly broader than the collation-time check in ``collate`` (that one
    needs both alt and total to compute a VAF).

    Returns a DataFrame on the input index with the ``BAD_READ_COUNT_CHECKS``
    columns plus ``bad_depth``, true when any check fires.
    """
    alt = cast(pd.Series, pd.to_numeric(alt_depth, errors="coerce"))
    ref = cast(pd.Series, pd.to_numeric(ref_depth, errors="coerce"))
    total = cast(pd.Series, pd.to_numeric(total_depth, errors="coerce"))
    # float NaN compares False; the fillna covers nullable dtypes, whose pd.NA
    # propagates through comparisons.  Division by a zero total gives inf (a
    # mismatch) or, with no allele reads either, NaN (not one).
    discrepancy = (alt + ref - total).abs() / total
    flags = pd.DataFrame({
        "negative_count": alt.lt(0) | ref.lt(0) | total.lt(0),
        "alt_gt_depth": alt.gt(total),
        "depth_sum_mismatch": discrepancy.gt(max_depth_discrepancy),
    }).fillna(False).astype(bool)
    flags["bad_depth"] = flags.any(axis=1)
    return flags


# Contigs we never check: UCSC hg19 chrM is NC_001807, not the rCRS that
# GRCh37 "MT" calls are made against, so every MT row would look mismatched.
_UNCHECKED_CONTIGS = frozenset({"MT", "M", "chrM", "chrMT"})


def _resolve_contig(contig: str, fasta_contigs: set[str]) -> str | None:
    """Map a MAF ``Chromosome`` value ("1", "X", "chr1") onto a FASTA contig."""
    if contig in _UNCHECKED_CONTIGS:
        return None
    if contig in fasta_contigs:
        return contig
    if f"chr{contig}" in fasta_contigs:
        return f"chr{contig}"
    return None


def ref_allele_status(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    ref_col: str,
    fasta_path: Path | str,
) -> pd.DataFrame:
    """Compare each row's MAF ref allele with the reference genome.

    ``pos_col`` is the 1-based MAF ``Start_Position``; the ref allele (SNV, MNP
    or deleted bases) is compared with the same-length reference slice starting
    there.  Must be run against the build the MAF was called on — for GENIE
    that is hg19, *before* liftover, so an hg19→hg38 base change isn't mistaken
    for bad submitter data.

    Returns a DataFrame on ``df``'s index with columns:

    * ``genome_ref`` — the reference bases (empty when unchecked)
    * ``ref_status`` — one of

      - ``match``: ref equals the reference
      - ``revcomp``: only the reverse complement matches (a strand flip)
      - ``mismatch``: neither matches
      - ``unchecked``: insertion (``ref == "-"``), empty/non-ACGTN ref,
        unknown or skipped contig (MT), or position off the contig end
    """
    import pyfaidx

    from cancer_mutation_atlas.ref_validation import _revcomp

    ref = df[ref_col].fillna("").astype(str).str.upper()
    pos = cast(pd.Series, pd.to_numeric(df[pos_col], errors="coerce"))
    contig = df[contig_col].astype(str)

    genome_ref = pd.Series("", index=df.index, dtype=object)
    status = pd.Series("unchecked", index=df.index, dtype=object)
    checkable = ref.str.fullmatch(r"[ACGTN]+") & pos.notna() & pos.ge(1)

    fasta = pyfaidx.Fasta(str(fasta_path))
    fasta_contigs = set(fasta.keys())
    for raw_contig, idx in df.index[checkable].groupby(contig[checkable]).items():
        name = _resolve_contig(str(raw_contig), fasta_contigs)
        if name is None:
            continue
        # One read per contig; per-row pyfaidx slicing is far slower on a
        # million-row MAF.
        seq = str(fasta[name][:]).upper()
        for i in idx:
            start = int(pos.at[i]) - 1
            r = ref.at[i]
            g = seq[start : start + len(r)]
            if len(g) != len(r):
                continue  # runs off the contig end
            genome_ref.at[i] = g
            if r == g:
                status.at[i] = "match"
            elif _revcomp(r) == g:
                status.at[i] = "revcomp"
            else:
                status.at[i] = "mismatch"

    return pd.DataFrame({"genome_ref": genome_ref, "ref_status": status})


def compute_panel_bad_data_stats(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    sample_col: str,
    panel_col: str,
    alt_depth_col: str,
    ref_depth_col: str,
    total_depth_col: str,
    fasta_path: Path | str,
    max_depth_discrepancy: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Count bad read counts and ref-allele mismatches per panel.

    Feeds manual panel exclusion: a panel whose submitter data is broken
    (impossible depths, ref alleles that don't match the genome) is a candidate
    for ``genie_artifact_filter.panel_dropout.curated``.

    Rows without a panel are skipped, as in ``compute_panel_freq_stats``.
    See ``bad_read_count_flags`` and ``ref_allele_status`` for the per-row
    checks.

    Returns
    -------
    (per_panel_summary, flagged_rows)

    per_panel_summary: one row per panel, sorted by panel, with columns
        panel, n_rows, n_bad_depth, n_negative_count, n_alt_gt_depth,
        n_depth_sum_mismatch, n_ref_checked, n_ref_mismatch, n_ref_revcomp,
        bad_depth_ratio, ref_mismatch_ratio, ref_revcomp_ratio.
        ``n_bad_depth`` counts rows failing any read-count check (a row can
        fail several); ``bad_depth_ratio`` is over ``n_rows``.  The two ref
        ratios are over ``n_ref_checked`` (null when nothing was checkable).
        Aggregate only.

    flagged_rows: one row per MAF row with bad depth or a ``mismatch`` /
        ``revcomp`` ref, for spot-checking.  Row-level, so it carries sample
        ids — keep it inside the protected environment.  Columns: panel,
        sample, contig, pos, ref, alt, alt_depth, ref_depth, total_depth,
        genome_ref, bad_depth_reason (failed checks joined with ``+``, empty
        when none), ref_status.
    """
    sub = df.dropna(subset=[panel_col])
    depth_flags = bad_read_count_flags(
        cast(pd.Series, sub[alt_depth_col]),
        cast(pd.Series, sub[ref_depth_col]),
        cast(pd.Series, sub[total_depth_col]),
        max_depth_discrepancy=max_depth_discrepancy,
    )
    bad_depth = depth_flags["bad_depth"]
    ref_check = ref_allele_status(
        sub, contig_col=contig_col, pos_col=pos_col, ref_col=ref_col,
        fasta_path=fasta_path,
    )
    status = ref_check["ref_status"]

    per_row = pd.DataFrame({
        "panel": sub[panel_col],
        **{check: depth_flags[check] for check in BAD_READ_COUNT_CHECKS},
        "bad_depth": bad_depth,
        "checked": status != "unchecked",
        "mismatch": status == "mismatch",
        "revcomp": status == "revcomp",
    })
    summary = (
        per_row.groupby("panel")
        .agg(
            n_rows=("bad_depth", "size"),
            n_bad_depth=("bad_depth", "sum"),
            **{f"n_{check}": (check, "sum") for check in BAD_READ_COUNT_CHECKS},
            n_ref_checked=("checked", "sum"),
            n_ref_mismatch=("mismatch", "sum"),
            n_ref_revcomp=("revcomp", "sum"),
        )
        .astype(int)
        .reset_index()
    )
    checked = summary["n_ref_checked"].replace(0, pd.NA)
    summary["bad_depth_ratio"] = summary["n_bad_depth"] / summary["n_rows"]
    summary["ref_mismatch_ratio"] = summary["n_ref_mismatch"] / checked
    summary["ref_revcomp_ratio"] = summary["n_ref_revcomp"] / checked

    flagged = bad_depth | status.isin(["mismatch", "revcomp"])
    reason = pd.Series("", index=depth_flags.index, dtype=object)
    for check in BAD_READ_COUNT_CHECKS:
        reason = reason.mask(depth_flags[check], reason + "+" + check)
    reason = reason.str.lstrip("+")
    detail = pd.DataFrame({
        "panel": sub[panel_col],
        "sample": sub[sample_col],
        "contig": sub[contig_col],
        "pos": sub[pos_col],
        "ref": sub[ref_col],
        "alt": sub[alt_col],
        "alt_depth": sub[alt_depth_col],
        "ref_depth": sub[ref_depth_col],
        "total_depth": sub[total_depth_col],
        "genome_ref": ref_check["genome_ref"],
        "bad_depth_reason": reason,
        "ref_status": status,
    }).loc[flagged].reset_index(drop=True)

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


def add_curated_panel_dropouts(
    dropout: pd.DataFrame,
    summary: pd.DataFrame,
    curated: Mapping[str, str],
) -> tuple[pd.DataFrame, list[str]]:
    """Union hand-curated whole-panel exclusions into the data-driven list.

    ``select_blacklisted_panels`` only drops panels that fail *cohort-internal*
    QC — too small to assess, or artifact-heavy.  Some exclusions can't be
    reached that way because the panel's own data looks fine: CMA-66 found that
    `DUKE-F1-T5A` and `VICC-01-T5A` are ~62-74% duplicates of FM-AD cases, which
    is a fact about a *different study*, invisible to any per-panel statistic.

    A curated panel keeps its QC stats in the output so the file stays
    informative; only ``reason`` changes.  A panel already dropped by a
    data-driven rule has the curated reason appended with ``+`` rather than
    replacing it, matching how the two data-driven rules combine.

    Args:
        dropout: output of ``select_blacklisted_panels``.
        summary: the per-panel summary, for stats on curated-only panels.
        curated: panel name → reason.

    Returns:
        ``(dropout, unknown)`` — the extended frame, and any curated panel names
        absent from ``summary``.  Callers should surface ``unknown``: a typo in
        a hand-edited exclusion would otherwise silently no-op, leaving
        duplicated samples in the atlas.
    """
    if not curated:
        return dropout, []

    unknown = [p for p in curated if p not in set(summary["panel"])]
    already = set(dropout["panel"])

    dropout = dropout.copy()
    for panel, reason in curated.items():
        tag = f"curated:{reason}"
        if panel in already:
            mask = dropout["panel"] == panel
            dropout.loc[mask, "reason"] = dropout.loc[mask, "reason"] + "+" + tag
            continue
        rows = summary.loc[summary["panel"] == panel]
        if rows.empty:
            continue  # reported via `unknown`; nothing to drop
        row = rows.iloc[0].to_dict()
        row["artifact_ratio"] = (
            row["n_var_gt5pct"] / row["n_unique_variants"]
            if row.get("n_unique_variants") else pd.NA
        )
        row["reason"] = tag
        dropout = pd.concat(
            [dropout, pd.DataFrame([row], columns=list(dropout.columns))],
            ignore_index=True,
        )
    return dropout, unknown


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


# ===========================================================================
# GDC WGS artifact filter
#
# Three filters + a hotspot-rescue override for GDC-WGS MuTect2 call sets
# (REBC today; other GDC studies such as ALCHEMIST can reuse the same code and
# config block).  See the module docstring for the thesis and combine rule.
# ===========================================================================

# (chrom, pos_1based, ref, alt)
_HotspotKey = tuple[str, int, str, str]

# RepeatMasker classes that flag a call *standalone* (most reliable — these are
# tandem / low-complexity sequence where short-read calls are rarely real).
# All other repeat classes (LINE/SINE/LTR/DNA/...) only flag when the site is
# also recurrent, per the CMA-40 audit.
CONSERVATIVE_REPEAT_CLASSES = frozenset({"Simple_repeat", "Low_complexity", "Satellite"})

# Column names of the CMA mutations.tsv schema shared by every GDC-WGS study
# (see cancer_mutation_atlas.vcf.vcfs_to_mutations).  Splat into
# ``apply_gdc_wgs_artifact_filters`` so each study's workflow rule need not
# repeat the locus/sample/depth column wiring.
GDC_WGS_MUTATION_COLUMNS: dict[str, str] = {
    "contig_col": "contig",
    "pos_col": "start",
    "ref_col": "ref",
    "alt_col": "alt",
    "sample_col": "sample",
    "alt_depth_col": "alt_depth",
    "total_depth_col": "total_depth",
}


def load_repeat_intervals(
    path: str | Path,
) -> dict[str, list[tuple[int, int, bool]]]:
    """Load a reduced RepeatMasker BED into the mismapping filter's interval map.

    The BED has four tab-separated columns — contig, start, end, class — with
    0-based half-open coordinates, as produced by the ``gdc_wgs_repeat_track``
    workflow rule.  Returns ``{contig: [(start, end, is_conservative), ...]}``,
    where ``is_conservative`` marks the classes in ``CONSERVATIVE_REPEAT_CLASSES``.
    Plain and gzipped (``.gz``) files are both accepted.  Shared by every
    GDC-WGS study's artifact-filter rule so the parsing lives in one place.
    """
    opener = gzip.open if str(path).endswith(".gz") else open
    intervals: dict[str, list[tuple[int, int, bool]]] = defaultdict(list)
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip():
                continue
            contig, start, end, cls = line.rstrip("\n").split("\t")
            intervals[contig].append(
                (int(start), int(end), cls in CONSERVATIVE_REPEAT_CLASSES)
            )
    return dict(intervals)


@dataclass
class GdcWgsArtifactFilterStats:
    """Summary statistics produced by ``apply_gdc_wgs_artifact_filters``.

    Removed-row counts are *exclusive* and charged in filter order
    (mismapping → slippage → unsupported recurrence), so the three
    ``rows_removed_*`` fields sum to the total number of dropped rows.
    """

    total_rows: int = 0
    rows_removed_mismapping: int = 0
    rows_removed_slippage: int = 0
    rows_removed_unsupported_recurrence: int = 0
    rows_rescued_hotspot: int = 0
    rows_kept: int = 0
    thresholds: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            "total_rows": self.total_rows,
            "rows_removed_mismapping": self.rows_removed_mismapping,
            "rows_removed_slippage": self.rows_removed_slippage,
            "rows_removed_unsupported_recurrence": self.rows_removed_unsupported_recurrence,
            "rows_rescued_hotspot": self.rows_rescued_hotspot,
            "rows_kept": self.rows_kept,
            "thresholds": self.thresholds,
        }


# ---------------------------------------------------------------------------
# Filter 1: Mismapping (repeat / low-mappability overlap)
# ---------------------------------------------------------------------------

def _covered(starts: list[int], ends: list[int], coord: int) -> bool:
    """True if a 0-based *coord* falls in any half-open ``[start, end)`` interval.

    ``starts`` and ``ends`` are the interval bounds sorted independently.  A
    coordinate is covered iff more intervals have started at/before it than have
    ended at/before it (the classic sweep-count trick; correct for overlapping
    and nested intervals).
    """
    n_started = bisect.bisect_right(starts, coord)
    if n_started == 0:
        return False
    n_ended = bisect.bisect_right(ends, coord)
    return n_started > n_ended


def mismapping_filter(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    repeat_intervals: Mapping[str, Sequence[tuple[int, int, bool]]],
    recurrent_sites: Iterable[tuple[str, int]] | None = None,
) -> pd.Series:
    """Return a keep-mask: False for calls in repeat / low-mappability sequence.

    Reads misalign in repetitive sequence, producing recurrent false calls whose
    position tracks the *sequence context*, not a real mutation.

    Parameters
    ----------
    df:
        One row per (variant, sample) observation.
    contig_col, pos_col:
        Column names identifying the variant locus (position is 1-based).
    repeat_intervals:
        Mapping of contig -> sequence of ``(start, end, is_conservative)`` tuples
        with **0-based half-open** coordinates (RepeatMasker / BED convention).
        ``is_conservative`` marks the reliable tandem/low-complexity classes
        (see ``CONSERVATIVE_REPEAT_CLASSES``) that flag standalone; all other
        classes only flag when the site is also recurrent.
    recurrent_sites:
        Optional iterable of ``(contig, pos)`` sites deemed recurrent.  Required
        for the non-conservative (transposable-element) classes to flag; when
        None, only conservative overlaps flag.

    Returns
    -------
    pd.Series of bool, same index as *df*.  True = keep.
    """
    if df.empty:
        return pd.Series(True, index=df.index)

    # Build sorted start/end arrays per contig, split by class reliability.
    cons: dict[str, tuple[list[int], list[int]]] = {}
    other: dict[str, tuple[list[int], list[int]]] = {}
    for contig, ivals in repeat_intervals.items():
        c_s, c_e, o_s, o_e = [], [], [], []
        for start, end, is_cons in ivals:
            if is_cons:
                c_s.append(start)
                c_e.append(end)
            else:
                o_s.append(start)
                o_e.append(end)
        cons[contig] = (sorted(c_s), sorted(c_e))
        other[contig] = (sorted(o_s), sorted(o_e))

    recurrent = set(recurrent_sites) if recurrent_sites is not None else set()

    def _flagged(contig: str, pos: int) -> bool:
        coord = pos - 1  # 1-based variant position -> 0-based coordinate
        c_s, c_e = cons.get(contig, ([], []))
        if _covered(c_s, c_e, coord):
            return True
        if (contig, pos) in recurrent:
            o_s, o_e = other.get(contig, ([], []))
            if _covered(o_s, o_e, coord):
                return True
        return False

    flagged = [
        _flagged(str(c), int(p))
        for c, p in zip(df[contig_col], df[pos_col])
    ]
    return pd.Series([not f for f in flagged], index=df.index)


# ---------------------------------------------------------------------------
# Filter 2: Slippage indels
# ---------------------------------------------------------------------------

def _is_slippage_context(
    ref: str, alt: str, *, at_rich_frac: float, max_repeat_unit: int
) -> bool:
    """True if an indel's changed sequence is slippage-prone.

    Slippage-prone = homopolymer, k-bp tandem repeat (k up to
    *max_repeat_unit*), or AT-rich (>= *at_rich_frac* A/T).  SNVs/MNVs and clean
    (non-repetitive) indels — including the deletions of the radiation DSB
    signature — return False.  Ported from ``scripts/flag_artifacts.py``.
    """
    r = "" if ref in ("-", "") else ref
    a = "" if alt in ("-", "") else alt
    if len(r) == len(a):
        return False  # SNV or MNV — length-preserving, not a slippage indel
    seq = r if len(r) > len(a) else a
    if len(seq) < 2:
        return False  # a lone base has no slippage context to judge
    if len(set(seq)) == 1:
        return True  # homopolymer
    for k in range(2, max_repeat_unit + 1):
        if len(seq) >= 2 * k and all(
            seq[i:i + k] == seq[:k] for i in range(0, len(seq) - k + 1, k)
        ):
            return True  # k-bp tandem repeat
    # AT-rich low-complexity
    return sum(b in "AT" for b in seq.upper()) / len(seq) >= at_rich_frac


def slippage_indel_filter(
    df: pd.DataFrame,
    *,
    ref_col: str,
    alt_col: str,
    at_rich_frac: float = 0.75,
    max_repeat_unit: int = 4,
) -> pd.Series:
    """Return a keep-mask: False for indels in a slippage-prone context.

    Polymerase stutter in homopolymer / short-tandem-repeat / AT-rich sequence
    fabricates length changes that recur wherever the context recurs.  SNVs and
    clean deletions are always kept (the DSB deletion signature is spared).

    Parameters
    ----------
    df:
        One row per (variant, sample) observation.
    ref_col, alt_col:
        Column names for the reference and alternate alleles.  Both VCF-style
        (anchor base retained) and MAF-style (``-`` for the empty side) indel
        encodings are handled.
    at_rich_frac:
        Minimum fraction of A/T bases for the AT-rich rule.  Default 0.75.
    max_repeat_unit:
        Largest tandem-repeat unit length checked.  Default 4.

    Returns
    -------
    pd.Series of bool, same index as *df*.  True = keep.
    """
    if df.empty:
        return pd.Series(True, index=df.index)
    flagged = [
        _is_slippage_context(
            str(ref), str(alt), at_rich_frac=at_rich_frac, max_repeat_unit=max_repeat_unit
        )
        for ref, alt in zip(df[ref_col], df[alt_col])
    ]
    return pd.Series([not f for f in flagged], index=df.index)


# ---------------------------------------------------------------------------
# Filter 3: Unsupported recurrence (recurs across samples, clonal in none)
# ---------------------------------------------------------------------------

def unsupported_recurrence_filter(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    sample_col: str,
    alt_depth_col: str,
    total_depth_col: str,
    min_recurrence_frac: float = 0.05,
    clonal_vaf: float = 0.20,
    max_clonal_frac: float = 0.25,
    min_carriers: int = 10,
    total_samples: int | None = None,
) -> pd.Series:
    """Return a keep-mask: False for sites whose recurrence is *unsupported*.

    A site's recurrence is unsupported when it recurs across many samples yet is
    clonal in none of them — the tell of a context-driven false call that recurs
    because the sequence context recurs, not because a mutation does.  A real
    recurrent driver (e.g. BRAF V600E) is clonal in a substantial fraction of its
    carriers, so its recurrence is *supported* and it is kept.

    This is one property of a site's carrier distribution, evaluated only on
    already-recurrent sites — it is never a cohort-wide clonality floor.

    A site is flagged when ALL of:
      * carrier fraction > *min_recurrence_frac* (recurrent), and
      * it has at least *min_carriers* depth-bearing carriers (judgeable), and
      * fewer than *max_clonal_frac* of those carriers are clonal
        (VAF = alt_depth / total_depth >= *clonal_vaf*).

    Parameters
    ----------
    df:
        One row per (variant, sample) observation.
    contig_col, pos_col, ref_col, alt_col:
        Column names identifying the variant locus.
    sample_col:
        Column of unique sample identifiers.
    alt_depth_col, total_depth_col:
        Alt and total read-depth columns.  Rows with missing/non-numeric depth
        are excluded from the clonality judgement (never counted as clonal).
    min_recurrence_frac:
        Carrier-frequency threshold above which a site is a candidate.  Default
        0.05.  Denominator is *total_samples* (or the number of distinct samples
        in *df* when not given).
    clonal_vaf:
        VAF at or above which a carrier counts as clonal.  Default 0.20.
    max_clonal_frac:
        A recurrent site is flagged when its clonal-carrier fraction is below
        this.  Default 0.25.
    min_carriers:
        Minimum depth-bearing carriers required before a site can be judged.
        Sites with fewer are non-informative and always kept.  Default 10.
    total_samples:
        Cohort size (denominator for recurrence).  Defaults to the number of
        distinct samples observed in *df*; pass the full sequenced-case count
        when samples with zero mutations should count toward the denominator.

    Returns
    -------
    pd.Series of bool, same index as *df*.  True = keep.
    """
    if df.empty:
        return pd.Series(True, index=df.index)

    key_cols = [contig_col, pos_col, ref_col, alt_col]
    if total_samples is not None:
        n_total = int(total_samples)
    else:
        n_total = int(cast(pd.Series, df[sample_col]).nunique())
    if not n_total:
        return pd.Series(True, index=df.index)

    dm = df[key_cols + [sample_col]].copy()
    alt = cast(pd.Series, pd.to_numeric(df[alt_depth_col], errors="coerce"))
    total = cast(pd.Series, pd.to_numeric(df[total_depth_col], errors="coerce"))
    has_depth = cast(pd.Series, total.notna() & (total > 0))
    vaf = cast(pd.Series, alt / total)
    is_clonal = cast(pd.Series, has_depth & (vaf >= clonal_vaf))

    carriers = cast(pd.Series, dm.groupby(key_cols)[sample_col].nunique())
    depth_carriers = cast(
        pd.Series, dm.loc[has_depth].groupby(key_cols)[sample_col].nunique()
    )
    clonal_carriers = cast(
        pd.Series, dm.loc[is_clonal].groupby(key_cols)[sample_col].nunique()
    )

    site = pd.DataFrame({"n_carriers": carriers})
    site["n_depth"] = depth_carriers
    site["n_clonal"] = clonal_carriers
    site[["n_depth", "n_clonal"]] = site[["n_depth", "n_clonal"]].fillna(0)

    recurrent = site["n_carriers"] / n_total > min_recurrence_frac
    judgeable = site["n_depth"] >= min_carriers
    clonal_frac = site["n_clonal"] / site["n_depth"].where(site["n_depth"] > 0)
    unsupported = recurrent & judgeable & (clonal_frac < max_clonal_frac)

    flagged = site.loc[unsupported].reset_index()[key_cols]
    if flagged.empty:
        return pd.Series(True, index=df.index)
    flagged["_flag"] = True
    merged = df[key_cols].merge(flagged, on=key_cols, how="left")
    return pd.Series(merged["_flag"].isna().to_numpy(), index=df.index)


# ---------------------------------------------------------------------------
# Combined wrapper: three filters + hotspot rescue
# ---------------------------------------------------------------------------

def apply_gdc_wgs_artifact_filters(
    df: pd.DataFrame,
    *,
    contig_col: str,
    pos_col: str,
    ref_col: str,
    alt_col: str,
    sample_col: str,
    alt_depth_col: str,
    total_depth_col: str,
    hotspots: frozenset[_HotspotKey],
    repeat_intervals: Mapping[str, Sequence[tuple[int, int, bool]]] | None = None,
    total_samples: int | None = None,
    min_recurrence_frac: float = 0.05,
    clonal_vaf: float = 0.20,
    max_clonal_frac: float = 0.25,
    min_carriers: int = 10,
    at_rich_frac: float = 0.75,
    max_repeat_unit: int = 4,
) -> tuple[pd.DataFrame, GdcWgsArtifactFilterStats]:
    """Apply the GDC WGS artifact filter and return ``(filtered_df, stats)``.

    Implements the combine rule::

        keep = hotspot OR NOT(mismapping OR slippage OR unsupported_recurrence)

    Hotspot rescue is applied last as an unconditional override: any row whose
    exact ``(contig, pos, ref, alt)`` is in *hotspots* is kept regardless of the
    filters.  The mismapping filter is skipped when *repeat_intervals* is None.

    Removed-row counts in the returned stats are exclusive and charged in filter
    order, so they sum to the number of dropped rows.
    """
    stats = GdcWgsArtifactFilterStats(
        total_rows=len(df),
        thresholds={
            "min_recurrence_frac": min_recurrence_frac,
            "clonal_vaf": clonal_vaf,
            "max_clonal_frac": max_clonal_frac,
            "min_carriers": min_carriers,
            "at_rich_frac": at_rich_frac,
            "max_repeat_unit": max_repeat_unit,
            "mismapping_enabled": repeat_intervals is not None,
        },
    )
    if df.empty:
        stats.rows_kept = 0
        return df.copy(), stats

    if total_samples is not None:
        n_total = int(total_samples)
    else:
        n_total = int(cast(pd.Series, df[sample_col]).nunique())

    # Recurrent (contig, pos) sites — used to gate the mismapping filter's
    # transposable-element classes.
    recurrent_sites: set[tuple[str, int]] = set()
    if repeat_intervals is not None and n_total:
        counts = cast(
            pd.Series, df.groupby([contig_col, pos_col])[sample_col].nunique()
        )
        cc = counts.reset_index(name="_n")
        rec = cc.loc[cc["_n"] / n_total > min_recurrence_frac]
        recurrent_sites = {
            (str(c), int(p))
            for c, p in zip(rec[contig_col].tolist(), rec[pos_col].tolist())
        }

    if repeat_intervals is not None:
        mism_keep = mismapping_filter(
            df,
            contig_col=contig_col,
            pos_col=pos_col,
            repeat_intervals=repeat_intervals,
            recurrent_sites=recurrent_sites,
        )
    else:
        mism_keep = pd.Series(True, index=df.index)

    slip_keep = slippage_indel_filter(
        df,
        ref_col=ref_col,
        alt_col=alt_col,
        at_rich_frac=at_rich_frac,
        max_repeat_unit=max_repeat_unit,
    )

    unsupp_keep = unsupported_recurrence_filter(
        df,
        contig_col=contig_col,
        pos_col=pos_col,
        ref_col=ref_col,
        alt_col=alt_col,
        sample_col=sample_col,
        alt_depth_col=alt_depth_col,
        total_depth_col=total_depth_col,
        min_recurrence_frac=min_recurrence_frac,
        clonal_vaf=clonal_vaf,
        max_clonal_frac=max_clonal_frac,
        min_carriers=min_carriers,
        total_samples=total_samples,
    )

    # Hotspot rescue: exact-allele membership.
    pos_num = cast(pd.Series, pd.to_numeric(df[pos_col], errors="coerce"))
    is_hotspot = pd.Series(
        [
            (str(c), int(p), str(r), str(a)) in hotspots if pd.notna(p) else False
            for c, p, r, a in zip(
                df[contig_col].tolist(), pos_num.tolist(),
                df[ref_col].tolist(), df[alt_col].tolist(),
            )
        ],
        index=df.index,
    )

    would_drop = ~mism_keep | ~slip_keep | ~unsupp_keep
    dropped = would_drop & ~is_hotspot

    # Exclusive attribution in filter order.
    rem_mis = ~mism_keep & dropped
    rem_slip = ~slip_keep & dropped & ~rem_mis
    rem_unsupp = ~unsupp_keep & dropped & ~rem_mis & ~rem_slip

    stats.rows_removed_mismapping = int(rem_mis.sum())
    stats.rows_removed_slippage = int(rem_slip.sum())
    stats.rows_removed_unsupported_recurrence = int(rem_unsupp.sum())
    stats.rows_rescued_hotspot = int((would_drop & is_hotspot).sum())

    keep = ~dropped
    stats.rows_kept = int(keep.sum())
    return df.loc[keep].copy(), stats
