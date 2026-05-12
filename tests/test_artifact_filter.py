"""Tests for artifact_filter: compute_panel_freq_stats and panel_blacklist_filter."""

from __future__ import annotations

import pandas as pd

from cancer_mutation_atlas.artifact_filter import (
    compute_panel_freq_stats,
    panel_blacklist_filter,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _maf(rows: list[dict]) -> pd.DataFrame:
    """Build a minimal MAF-like DataFrame from a list of dicts."""
    return pd.DataFrame(rows)


COLS = dict(
    contig_col="chrom",
    pos_col="pos",
    ref_col="ref",
    alt_col="alt",
    sample_col="sample",
    panel_col="panel",
)

# panel_blacklist_filter does not use sample_col
BL_COLS = {k: v for k, v in COLS.items() if k != "sample_col"}


# ---------------------------------------------------------------------------
# compute_panel_freq_stats
# ---------------------------------------------------------------------------

class TestComputePanelFreqStats:
    def _base_df(self) -> pd.DataFrame:
        """3 panels; panel A has 10 samples, B has 5, C has 2."""
        rows = []
        # Panel A: variant V1 in all 10 samples (100%), V2 in 1 sample (10%)
        for i in range(10):
            rows.append({"chrom": "chr1", "pos": "100", "ref": "A", "alt": "T",
                         "sample": f"A-{i}", "panel": "PANEL_A"})
        rows.append({"chrom": "chr1", "pos": "200", "ref": "G", "alt": "C",
                     "sample": "A-0", "panel": "PANEL_A"})
        # Panel B: variant V3 in 3 / 5 samples (60%), V4 (indel) in 1/5 (20%)
        for i in range(3):
            rows.append({"chrom": "chr2", "pos": "300", "ref": "T", "alt": "A",
                         "sample": f"B-{i}", "panel": "PANEL_B"})
        rows.append({"chrom": "chr2", "pos": "400", "ref": "AT", "alt": "A",
                     "sample": "B-0", "panel": "PANEL_B"})
        # Panel C: variant V5 in 1/2 samples (50%)
        rows.append({"chrom": "chr3", "pos": "500", "ref": "C", "alt": "G",
                     "sample": "C-0", "panel": "PANEL_C"})
        return pd.DataFrame(rows)

    def _totals(self) -> dict:
        return {"PANEL_A": 10, "PANEL_B": 5, "PANEL_C": 2}

    def test_per_panel_row_count(self):
        df = self._base_df()
        summary, detail = compute_panel_freq_stats(df, **COLS, panel_total_samples=self._totals())
        assert len(summary) == 3

    def test_n_samples(self):
        df = self._base_df()
        summary, _ = compute_panel_freq_stats(df, **COLS, panel_total_samples=self._totals())
        row_a = summary.loc[summary["panel"] == "PANEL_A"].iloc[0]
        assert row_a["n_samples"] == 10

    def test_frequency_tier_counts(self):
        df = self._base_df()
        summary, _ = compute_panel_freq_stats(df, **COLS, panel_total_samples=self._totals())
        row_a = summary.loc[summary["panel"] == "PANEL_A"].iloc[0]
        # V1 is 100% > 25%, V2 is 10% — not > 25%
        assert row_a["n_var_gt25pct"] == 1
        assert row_a["n_var_gt5pct"] == 2   # both V1 (100%) and V2 (10%) > 5%
        assert row_a["n_var_gt75pct"] == 1

    def test_is_indel_flag(self):
        df = self._base_df()
        _, detail = compute_panel_freq_stats(df, **COLS, panel_total_samples=self._totals())
        indel_rows = detail[(detail["panel"] == "PANEL_B") & (detail["pos"] == "400")]
        assert len(indel_rows) == 1
        assert bool(indel_rows.iloc[0]["is_indel"]) is True

        snp_rows = detail[(detail["panel"] == "PANEL_B") & (detail["pos"] == "300")]
        assert bool(snp_rows.iloc[0]["is_indel"]) is False

    def test_min_freq_filter(self):
        df = self._base_df()
        # V2 freq = 0.10, V4 freq = 0.20 — both above default 0.01
        _, detail = compute_panel_freq_stats(df, **COLS, panel_total_samples=self._totals())
        assert len(detail) > 0
        assert (detail["freq"] >= 0.01).all()

    def test_detail_sorted_by_freq(self):
        df = self._base_df()
        _, detail = compute_panel_freq_stats(df, **COLS, panel_total_samples=self._totals())
        assert list(detail["freq"]) == sorted(detail["freq"], reverse=True)

    def test_n_samples_with_normal_absent(self):
        df = self._base_df()
        summary, _ = compute_panel_freq_stats(df, **COLS, panel_total_samples=self._totals(),
                                              normal_alt_col=None)
        assert (summary["n_samples_with_normal"] == 0).all()

    def test_n_samples_with_normal_present(self):
        df = self._base_df()
        # Give panel A samples 0-4 normal data; panel B none
        df["n_alt_count"] = None
        mask_a = (df["panel"] == "PANEL_A") & df["sample"].isin([f"A-{i}" for i in range(5)])
        df.loc[mask_a, "n_alt_count"] = "3"

        summary, _ = compute_panel_freq_stats(
            df, **COLS, panel_total_samples=self._totals(), normal_alt_col="n_alt_count"
        )
        row_a = summary.loc[summary["panel"] == "PANEL_A"].iloc[0]
        row_b = summary.loc[summary["panel"] == "PANEL_B"].iloc[0]
        assert row_a["n_samples_with_normal"] == 5
        assert row_b["n_samples_with_normal"] == 0

    def test_summary_sorted_by_n_var_gt25pct(self):
        df = self._base_df()
        summary, _ = compute_panel_freq_stats(df, **COLS, panel_total_samples=self._totals())
        assert list(summary["n_var_gt25pct"]) == sorted(summary["n_var_gt25pct"], reverse=True)


# ---------------------------------------------------------------------------
# panel_blacklist_filter
# ---------------------------------------------------------------------------

class TestPanelBlacklistFilter:
    def _df(self) -> pd.DataFrame:
        return pd.DataFrame([
            {"chrom": "chr1", "pos": "100", "ref": "A", "alt": "T",
             "sample": "S1", "panel": "PANEL_X"},
            {"chrom": "chr1", "pos": "100", "ref": "A", "alt": "T",
             "sample": "S2", "panel": "PANEL_Y"},
            {"chrom": "chr2", "pos": "200", "ref": "G", "alt": "C",
             "sample": "S3", "panel": "PANEL_X"},
            {"chrom": "chr3", "pos": "300", "ref": "T", "alt": "A",
             "sample": "S4", "panel": "PANEL_X"},
        ])

    def test_empty_blacklist_keeps_all(self):
        df = self._df()
        bl = pd.DataFrame(columns=["panel", "chrom", "pos", "ref", "alt"])
        keep = panel_blacklist_filter(df, **BL_COLS, blacklist_df=bl)
        assert keep.all()

    def test_global_entry_removes_from_all_panels(self):
        df = self._df()
        bl = pd.DataFrame([{"panel": "*", "chrom": "chr1", "pos": "100",
                             "ref": "A", "alt": "T", "reason": "test"}])
        keep = panel_blacklist_filter(df, **BL_COLS, blacklist_df=bl)
        # rows 0 and 1 (chr1:100 A>T in PANEL_X and PANEL_Y) should be removed
        assert not keep.iloc[0]
        assert not keep.iloc[1]
        # rows 2 and 3 unaffected
        assert keep.iloc[2]
        assert keep.iloc[3]

    def test_panel_specific_entry_removes_only_named_panel(self):
        df = self._df()
        bl = pd.DataFrame([{"panel": "PANEL_X", "chrom": "chr1", "pos": "100",
                             "ref": "A", "alt": "T", "reason": "test"}])
        keep = panel_blacklist_filter(df, **BL_COLS, blacklist_df=bl)
        # row 0: PANEL_X chr1:100 — removed
        assert not keep.iloc[0]
        # row 1: PANEL_Y chr1:100 — kept (different panel)
        assert keep.iloc[1]
        # rows 2 and 3 unaffected
        assert keep.iloc[2]
        assert keep.iloc[3]

    def test_mixed_global_and_panel_specific(self):
        df = self._df()
        bl = pd.DataFrame([
            {"panel": "*",       "chrom": "chr2", "pos": "200", "ref": "G", "alt": "C"},
            {"panel": "PANEL_X", "chrom": "chr3", "pos": "300", "ref": "T", "alt": "A"},
        ])
        keep = panel_blacklist_filter(df, **BL_COLS, blacklist_df=bl)
        assert keep.iloc[0]   # chr1:100 PANEL_X — not in blacklist
        assert keep.iloc[1]   # chr1:100 PANEL_Y — not in blacklist
        assert not keep.iloc[2]  # chr2:200 PANEL_X — global entry
        assert not keep.iloc[3]  # chr3:300 PANEL_X — panel-specific entry

    def test_returns_series_same_index(self):
        df = self._df().set_index(pd.Index([10, 20, 30, 40]))
        bl = pd.DataFrame(columns=["panel", "chrom", "pos", "ref", "alt"])
        keep = panel_blacklist_filter(df, **BL_COLS, blacklist_df=bl)
        assert list(keep.index) == [10, 20, 30, 40]
