"""Tests for artifact_filter: compute_panel_freq_stats and panel_blacklist_filter."""

from __future__ import annotations

import pandas as pd

from cancer_mutation_atlas.artifact_filter import (
    compute_panel_freq_stats,
    panel_blacklist_filter,
    panel_dropout_mask,
    select_blacklisted_panels,
    select_site_blacklist,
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


# ---------------------------------------------------------------------------
# panel_dropout_mask
# ---------------------------------------------------------------------------

class TestPanelDropoutMask:
    def test_empty_blacklist_keeps_all(self):
        panels = pd.Series(["A", "B", "C", "A"])
        keep = panel_dropout_mask(panels, [])
        assert keep.all()

    def test_drops_named_panel(self):
        panels = pd.Series(["A", "B", "C", "A"])
        keep = panel_dropout_mask(panels, ["A"])
        assert list(keep) == [False, True, True, False]

    def test_drops_multiple_panels(self):
        panels = pd.Series(["A", "B", "C", "D"])
        keep = panel_dropout_mask(panels, ["A", "C"])
        assert list(keep) == [False, True, False, True]

    def test_unknown_panel_in_blacklist_is_noop(self):
        panels = pd.Series(["A", "B"])
        keep = panel_dropout_mask(panels, ["DOES_NOT_EXIST"])
        assert keep.all()

    def test_preserves_index(self):
        panels = pd.Series(["A", "B", "C"], index=pd.Index([10, 20, 30]))
        keep = panel_dropout_mask(panels, ["B"])
        assert list(keep.index) == [10, 20, 30]
        assert list(keep) == [True, False, True]


# ---------------------------------------------------------------------------
# select_blacklisted_panels
# ---------------------------------------------------------------------------

class TestSelectBlacklistedPanels:
    def _summary(self) -> pd.DataFrame:
        """Five-panel summary covering all four (small, normal, ratio) combinations."""
        return pd.DataFrame([
            # Large + clean: kept.
            {"panel": "BIG_CLEAN",   "n_samples": 500, "n_samples_with_normal": 0,
             "n_unique_variants": 10000, "n_var_gt5pct": 50},
            # Large + artifact-heavy: dropped (high ratio).
            {"panel": "BIG_DIRTY",   "n_samples": 500, "n_samples_with_normal": 0,
             "n_unique_variants": 1000,  "n_var_gt5pct": 200},
            # Small + no normal: dropped (small_no_normal).
            {"panel": "SMALL",       "n_samples": 10,  "n_samples_with_normal": 0,
             "n_unique_variants": 100,   "n_var_gt5pct": 0},
            # Small + has normal + clean ratio: kept (rescued by normal).
            {"panel": "SMALL_NORMAL", "n_samples": 10, "n_samples_with_normal": 10,
             "n_unique_variants": 100,   "n_var_gt5pct": 0},
            # Small + no normal + artifact-heavy: dropped, both reasons.
            {"panel": "SMALL_DIRTY", "n_samples": 10,  "n_samples_with_normal": 0,
             "n_unique_variants": 100,   "n_var_gt5pct": 50},
        ])

    def test_keeps_clean_large_panel(self):
        out = select_blacklisted_panels(self._summary(), min_samples=50,
                                        max_artifact_ratio=0.01)
        assert "BIG_CLEAN" not in out["panel"].values

    def test_drops_high_ratio_large_panel(self):
        out = select_blacklisted_panels(self._summary(), min_samples=50,
                                        max_artifact_ratio=0.01)
        row = out.loc[out["panel"] == "BIG_DIRTY"]
        assert len(row) == 1
        assert row.iloc[0]["reason"] == "high_artifact_ratio"

    def test_drops_small_no_normal(self):
        out = select_blacklisted_panels(self._summary(), min_samples=50,
                                        max_artifact_ratio=0.01)
        row = out.loc[out["panel"] == "SMALL"]
        assert len(row) == 1
        assert row.iloc[0]["reason"] == "small_no_normal"

    def test_rescues_small_panel_with_normal(self):
        out = select_blacklisted_panels(self._summary(), min_samples=50,
                                        max_artifact_ratio=0.01)
        assert "SMALL_NORMAL" not in out["panel"].values

    def test_combined_reasons(self):
        out = select_blacklisted_panels(self._summary(), min_samples=50,
                                        max_artifact_ratio=0.01)
        row = out.loc[out["panel"] == "SMALL_DIRTY"]
        assert len(row) == 1
        assert row.iloc[0]["reason"] == "small_no_normal+high_artifact_ratio"

    def test_thresholds_are_configurable(self):
        # Lenient thresholds: only the artifact-heavy panels remain dropped.
        out = select_blacklisted_panels(self._summary(), min_samples=5,
                                        max_artifact_ratio=0.5)
        assert set(out["panel"]) == set()  # no panel fails either rule

    def test_zero_unique_variants_does_not_crash(self):
        # Defensive: a panel with 0 unique variants shouldn't divide-by-zero.
        df = pd.DataFrame([{
            "panel": "EMPTY", "n_samples": 500, "n_samples_with_normal": 0,
            "n_unique_variants": 0, "n_var_gt5pct": 0,
        }])
        out = select_blacklisted_panels(df, min_samples=50, max_artifact_ratio=0.01)
        assert len(out) == 0  # passes both rules


# ---------------------------------------------------------------------------
# select_site_blacklist
# ---------------------------------------------------------------------------

class TestSelectSiteBlacklist:
    def _variants(self) -> pd.DataFrame:
        return pd.DataFrame([
            # Variant in PANEL_A at 80% — artifact candidate
            {"panel": "PANEL_A", "contig": "chr1", "pos": 100,
             "ref": "A", "alt": "T", "freq": 0.80},
            # Same variant also present in PANEL_B at 3% — sub-threshold there
            {"panel": "PANEL_B", "contig": "chr1", "pos": 100,
             "ref": "A", "alt": "T", "freq": 0.03},
            # Different variant only in PANEL_C at 10% — artifact candidate
            {"panel": "PANEL_C", "contig": "chr2", "pos": 200,
             "ref": "G", "alt": "C", "freq": 0.10},
            # Real-looking variant — below threshold everywhere
            {"panel": "PANEL_A", "contig": "chr3", "pos": 300,
             "ref": "T", "alt": "A", "freq": 0.02},
        ])

    def _summary(self, normals: dict) -> pd.DataFrame:
        """normals: {panel: n_samples_with_normal}."""
        return pd.DataFrame([
            {"panel": p, "n_samples_with_normal": normals.get(p, 0)}
            for p in ["PANEL_A", "PANEL_B", "PANEL_C", "PANEL_D"]
        ])

    def test_emits_artifact_variants_for_no_normal_panels(self):
        # All panels lack normal data → every (artifact_variant, panel) pair.
        out = select_site_blacklist(
            self._variants(), self._summary({}), freq_threshold=0.05,
        )
        # 2 unique artifact sites × 4 no-normal panels = 8 rows
        assert len(out) == 8
        assert set(out["panel"]) == {"PANEL_A", "PANEL_B", "PANEL_C", "PANEL_D"}

    def test_excludes_panels_with_normal_data(self):
        # PANEL_B has matched normals — should not appear in output.
        out = select_site_blacklist(
            self._variants(), self._summary({"PANEL_B": 50}), freq_threshold=0.05,
        )
        assert "PANEL_B" not in out["panel"].values
        # 2 artifact sites × 3 no-normal panels = 6 rows
        assert len(out) == 6

    def test_threshold_excludes_low_freq_variants(self):
        # chr3:300 is at 2% in PANEL_A — below 5% threshold, should not be flagged.
        out = select_site_blacklist(
            self._variants(), self._summary({}), freq_threshold=0.05,
        )
        sites = set(zip(out["chrom"], out["pos"]))
        assert ("chr3", 300) not in sites

    def test_threshold_is_strict_inequality(self):
        # A variant exactly at freq=0.05 with default threshold=0.05 is NOT included.
        v = pd.DataFrame([{"panel": "P", "contig": "chr1", "pos": 1,
                           "ref": "A", "alt": "T", "freq": 0.05}])
        s = pd.DataFrame([{"panel": "P", "n_samples_with_normal": 0}])
        out = select_site_blacklist(v, s, freq_threshold=0.05)
        assert out.empty

    def test_empty_variants_returns_empty(self):
        v = pd.DataFrame(columns=["panel", "contig", "pos", "ref", "alt", "freq"])
        s = self._summary({})
        out = select_site_blacklist(v, s)
        assert out.empty
        assert list(out.columns) == ["panel", "chrom", "pos", "ref", "alt", "reason"]

    def test_all_panels_have_normal_returns_empty(self):
        # Every panel has matched normals → nothing to blacklist.
        s = self._summary({"PANEL_A": 1, "PANEL_B": 1, "PANEL_C": 1, "PANEL_D": 1})
        out = select_site_blacklist(self._variants(), s, freq_threshold=0.05)
        assert out.empty

    def test_output_schema_matches_curated_blacklist(self):
        out = select_site_blacklist(
            self._variants(), self._summary({}), freq_threshold=0.05,
        )
        assert list(out.columns) == ["panel", "chrom", "pos", "ref", "alt", "reason"]

    def test_reason_encodes_threshold(self):
        out = select_site_blacklist(
            self._variants(), self._summary({}), freq_threshold=0.05,
        )
        assert (out["reason"] == "freq_gt_0.05_in_any_panel").all()

    def test_deduplicates_variants_seen_in_multiple_panels(self):
        # chr1:100 appears at high freq in PANEL_A but we should not double-emit
        # it just because it also (sub-threshold) appears in PANEL_B.
        out = select_site_blacklist(
            self._variants(), self._summary({}), freq_threshold=0.05,
        )
        # For PANEL_A specifically: exactly one row per unique artifact site.
        panel_a = out.loc[out["panel"] == "PANEL_A"]
        assert len(panel_a) == 2  # chr1:100 and chr2:200
