"""Tests for artifact_filter: compute_panel_freq_stats and panel_blacklist_filter."""

from __future__ import annotations

from typing import ClassVar, TypedDict

import pandas as pd

from cancer_mutation_atlas.artifact_filter import (
    GDC_WGS_MUTATION_COLUMNS,
    add_curated_panel_dropouts,
    apply_gdc_wgs_artifact_filters,
    compute_panel_freq_stats,
    dedupe_case_variants,
    load_repeat_intervals,
    min_alt_depth_mask,
    mismapping_filter,
    panel_blacklist_filter,
    panel_dropout_mask,
    select_blacklisted_panels,
    select_site_blacklist,
    slippage_indel_filter,
    unsupported_recurrence_filter,
)


class _VariantCols(TypedDict):
    contig_col: str
    pos_col: str
    ref_col: str
    alt_col: str
    sample_col: str
    panel_col: str


class _BlacklistCols(TypedDict):
    contig_col: str
    pos_col: str
    ref_col: str
    alt_col: str
    panel_col: str


class _GdcCols(TypedDict):
    contig_col: str
    pos_col: str
    ref_col: str
    alt_col: str
    sample_col: str
    alt_depth_col: str
    total_depth_col: str


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _maf(rows: list[dict]) -> pd.DataFrame:
    """Build a minimal MAF-like DataFrame from a list of dicts."""
    return pd.DataFrame(rows)


COLS: _VariantCols = {
    "contig_col": "chrom",
    "pos_col": "pos",
    "ref_col": "ref",
    "alt_col": "alt",
    "sample_col": "sample",
    "panel_col": "panel",
}

# panel_blacklist_filter does not use sample_col
BL_COLS: _BlacklistCols = {
    "contig_col": "chrom",
    "pos_col": "pos",
    "ref_col": "ref",
    "alt_col": "alt",
    "panel_col": "panel",
}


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
        summary, _detail = compute_panel_freq_stats(df, **COLS, panel_total_samples=self._totals())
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


# ---------------------------------------------------------------------------
# Integration: curated + computed blacklists union, fed through
# panel_blacklist_filter the same way genie_filter_maf does it
# ---------------------------------------------------------------------------

class TestBlacklistConcatIntegration:
    """Exercise the full union path: select_site_blacklist output concatenated
    with a hand-curated TSV (including a panel='*' wildcard) and applied via
    panel_blacklist_filter to mutation-like rows."""

    def _maf(self) -> pd.DataFrame:
        # 6 mutation-like rows across 3 panels and 4 sites.
        return pd.DataFrame([
            # chr1:100 A>T — at >5% in PANEL_X (will be in computed blacklist),
            # so it should drop from PANEL_X and PANEL_Z (no-normal) but stay
            # in PANEL_Y (has normal).
            {"chrom": "chr1", "pos": "100", "ref": "A", "alt": "T",
             "panel": "PANEL_X"},  # 0: drop (computed)
            {"chrom": "chr1", "pos": "100", "ref": "A", "alt": "T",
             "panel": "PANEL_Y"},  # 1: keep (PANEL_Y has normal)
            {"chrom": "chr1", "pos": "100", "ref": "A", "alt": "T",
             "panel": "PANEL_Z"},  # 2: drop (computed)
            # chr2:200 G>C — hand-curated wildcard blacklist ('*'), drops everywhere.
            {"chrom": "chr2", "pos": "200", "ref": "G", "alt": "C",
             "panel": "PANEL_X"},  # 3: drop (curated *)
            {"chrom": "chr2", "pos": "200", "ref": "G", "alt": "C",
             "panel": "PANEL_Y"},  # 4: drop (curated *)
            # chr3:300 — hand-curated PANEL_Y-only entry, drops only in PANEL_Y.
            {"chrom": "chr3", "pos": "300", "ref": "T", "alt": "A",
             "panel": "PANEL_X"},  # 5: keep (curated entry is PANEL_Y-specific)
            {"chrom": "chr3", "pos": "300", "ref": "T", "alt": "A",
             "panel": "PANEL_Y"},  # 6: drop (curated PANEL_Y)
            # chr4:400 — never blacklisted, kept everywhere.
            {"chrom": "chr4", "pos": "400", "ref": "C", "alt": "G",
             "panel": "PANEL_Z"},  # 7: keep
        ])

    def _curated(self) -> pd.DataFrame:
        # Hand-curated entries: a cross-panel wildcard and a panel-specific one.
        return pd.DataFrame([
            {"panel": "*",       "chrom": "chr2", "pos": "200", "ref": "G",
             "alt": "C", "reason": "global_artifact"},
            {"panel": "PANEL_Y", "chrom": "chr3", "pos": "300", "ref": "T",
             "alt": "A", "reason": "panel_y_specific"},
        ])

    def _computed(self) -> pd.DataFrame:
        # What select_site_blacklist would emit: one row per no-normal panel
        # for the chr1:100 variant.  PANEL_Y is omitted (has normal data).
        return pd.DataFrame([
            {"panel": "PANEL_X", "chrom": "chr1", "pos": "100", "ref": "A",
             "alt": "T", "reason": "freq_gt_0.05_in_any_panel"},
            {"panel": "PANEL_Z", "chrom": "chr1", "pos": "100", "ref": "A",
             "alt": "T", "reason": "freq_gt_0.05_in_any_panel"},
        ])

    def test_concat_then_filter_drops_expected_rows(self):
        union = pd.concat([self._curated(), self._computed()], ignore_index=True)
        keep = panel_blacklist_filter(self._maf(), **BL_COLS, blacklist_df=union)
        # Expected keep-mask, indexed positionally by the _maf docstring above.
        assert list(keep) == [
            False,  # 0: dropped by computed (PANEL_X)
            True,   # 1: PANEL_Y has normal, not in computed; chr1 not curated
            False,  # 2: dropped by computed (PANEL_Z)
            False,  # 3: dropped by curated '*'
            False,  # 4: dropped by curated '*'
            True,   # 5: chr3 curated is PANEL_Y-only, PANEL_X kept
            False,  # 6: dropped by curated PANEL_Y
            True,   # 7: never blacklisted
        ]

    def test_concat_with_empty_curated(self):
        # Mirrors the production state where the curated TSV starts empty.
        empty_curated = pd.DataFrame(columns=["panel", "chrom", "pos",
                                              "ref", "alt", "reason"])
        union = pd.concat([empty_curated, self._computed()], ignore_index=True)
        keep = panel_blacklist_filter(self._maf(), **BL_COLS, blacklist_df=union)
        # Only the computed entries fire: rows 0 and 2 drop, all others stay
        # (note: rows 3, 4, 6 would have been dropped by curated but it's empty).
        assert list(keep) == [
            False, True, False, True, True, True, True, True
        ]

    def test_concat_with_empty_computed(self):
        # The opposite: the computed TSV is empty (no variants above threshold).
        empty_computed = pd.DataFrame(columns=["panel", "chrom", "pos",
                                               "ref", "alt", "reason"])
        union = pd.concat([self._curated(), empty_computed], ignore_index=True)
        keep = panel_blacklist_filter(self._maf(), **BL_COLS, blacklist_df=union)
        assert list(keep) == [
            True, True, True, False, False, True, False, True
        ]

    def test_concat_with_both_empty(self):
        empty = pd.DataFrame(columns=["panel", "chrom", "pos",
                                      "ref", "alt", "reason"])
        union = pd.concat([empty, empty], ignore_index=True)
        keep = panel_blacklist_filter(self._maf(), **BL_COLS, blacklist_df=union)
        assert keep.all()


# ===========================================================================
# GDC WGS artifact filter
# ===========================================================================

# BRAF V600E — the CMA-40 real-driver control that must never be filtered.
BRAF_V600E = ("chr7", 140753336, "A", "T")


class TestSlippageIndelFilter:
    def test_snv_and_clean_indel_kept(self):
        df = _maf([
            {"ref": "A", "alt": "T"},       # SNV
            {"ref": "AC", "alt": "GT"},     # MNV (length-preserving)
            {"ref": "A", "alt": "ACGTG"},   # clean non-repetitive insertion
            {"ref": "ACGTACGA", "alt": "A"},  # clean deletion (DSB signature spared)
        ])
        keep = slippage_indel_filter(df, ref_col="ref", alt_col="alt")
        assert keep.tolist() == [True, True, True, True]

    def test_slippage_contexts_removed(self):
        df = _maf([
            {"ref": "A", "alt": "AAAAA"},    # homopolymer insertion
            {"ref": "ACAC", "alt": "A"},     # 2-bp tandem-repeat deletion
            {"ref": "A", "alt": "ATATAT"},   # AT-rich insertion
        ])
        keep = slippage_indel_filter(df, ref_col="ref", alt_col="alt")
        assert keep.tolist() == [False, False, False]

    def test_maf_dash_encoding_handled(self):
        df = _maf([
            {"ref": "-", "alt": "TTTT"},     # homopolymer insertion, MAF style
            {"ref": "-", "alt": "G"},        # single clean base insertion
        ])
        keep = slippage_indel_filter(df, ref_col="ref", alt_col="alt")
        assert keep.tolist() == [False, True]

    def test_empty(self):
        df = pd.DataFrame(columns=["ref", "alt"])
        assert slippage_indel_filter(df, ref_col="ref", alt_col="alt").empty


class TestMismappingFilter:
    # chr1: conservative repeat [100, 200); transposable-element repeat [300, 400)
    REPEATS: ClassVar[dict[str, list[tuple[int, int, bool]]]] = {
        "chr1": [(100, 200, True), (300, 400, False)]
    }

    def _df(self):
        return _maf([
            {"chrom": "chr1", "pos": 150},   # inside conservative
            {"chrom": "chr1", "pos": 350},   # inside TE
            {"chrom": "chr1", "pos": 500},   # outside any repeat
            {"chrom": "chr2", "pos": 150},   # different contig, no track
        ])

    def test_conservative_flags_standalone_te_needs_recurrence(self):
        keep = mismapping_filter(
            self._df(), contig_col="chrom", pos_col="pos",
            repeat_intervals=self.REPEATS,
        )
        # conservative dropped; TE kept (not recurrent); outside kept
        assert keep.tolist() == [False, True, True, True]

    def test_te_flagged_when_recurrent(self):
        keep = mismapping_filter(
            self._df(), contig_col="chrom", pos_col="pos",
            repeat_intervals=self.REPEATS, recurrent_sites={("chr1", 350)},
        )
        assert keep.tolist() == [False, False, True, True]

    def test_interval_boundaries_half_open(self):
        # BED [100,200) 0-based == 1-based positions 101..200 inclusive.
        df = _maf([
            {"chrom": "chr1", "pos": 100},   # 0-based 99 -> outside
            {"chrom": "chr1", "pos": 101},   # 0-based 100 -> inside
            {"chrom": "chr1", "pos": 200},   # 0-based 199 -> inside
            {"chrom": "chr1", "pos": 201},   # 0-based 200 -> outside
        ])
        keep = mismapping_filter(
            df, contig_col="chrom", pos_col="pos", repeat_intervals=self.REPEATS,
        )
        assert keep.tolist() == [True, False, False, True]

    def test_nested_overlapping_intervals(self):
        repeats = {"chr1": [(100, 500, True), (150, 200, True)]}
        df = _maf([{"chrom": "chr1", "pos": 450}])  # only covered by the outer one
        keep = mismapping_filter(
            df, contig_col="chrom", pos_col="pos", repeat_intervals=repeats,
        )
        assert keep.tolist() == [False]


class TestUnsupportedRecurrenceFilter:
    UR_COLS: ClassVar[_GdcCols] = {
        "contig_col": "chrom", "pos_col": "pos", "ref_col": "ref",
        "alt_col": "alt", "sample_col": "sample",
        "alt_depth_col": "ad", "total_depth_col": "dp",
    }

    def _cohort(self, site_rows):
        """site_rows + 60 singleton padding samples -> 100-sample cohort."""
        rows = list(site_rows)
        for i in range(60):
            rows.append({"chrom": "chr9", "pos": i, "ref": "A", "alt": "C",
                         "sample": f"pad{i}", "ad": 10, "dp": 40})
        return _maf(rows)

    def test_recurrent_nonclonal_removed(self):
        # 20/100 carriers, VAF 0.05 (non-clonal) -> unsupported
        rows = [{"chrom": "chr2", "pos": 10, "ref": "C", "alt": "G",
                 "sample": f"s{i}", "ad": 3, "dp": 60} for i in range(20)]
        keep = unsupported_recurrence_filter(
            self._cohort(rows), **self.UR_COLS, total_samples=100, min_carriers=10,
        )
        df = self._cohort(rows)
        assert not keep[df["chrom"] == "chr2"].any()

    def test_recurrent_clonal_kept(self):
        # 20/100 carriers, VAF 0.5 (clonal) -> supported, kept (BRAF-like)
        rows = [{"chrom": "chr7", "pos": 140753336, "ref": "A", "alt": "T",
                 "sample": f"s{i}", "ad": 30, "dp": 60} for i in range(20)]
        df = self._cohort(rows)
        keep = unsupported_recurrence_filter(
            df, **self.UR_COLS, total_samples=100, min_carriers=10,
        )
        assert keep[df["chrom"] == "chr7"].all()

    def test_rare_site_never_flagged(self):
        # 3/100 carriers, non-clonal -> below recurrence threshold, kept
        rows = [{"chrom": "chr3", "pos": 20, "ref": "C", "alt": "G",
                 "sample": f"s{i}", "ad": 2, "dp": 60} for i in range(3)]
        df = self._cohort(rows)
        keep = unsupported_recurrence_filter(
            df, **self.UR_COLS, total_samples=100, min_carriers=10,
        )
        assert keep[df["chrom"] == "chr3"].all()

    def test_too_few_depthbearing_carriers_kept(self):
        # 20 carriers but only 4 have depth -> not judgeable, kept
        rows = []
        for i in range(20):
            depth = {"ad": 3, "dp": 60} if i < 4 else {"ad": "", "dp": ""}
            rows.append({"chrom": "chr4", "pos": 30, "ref": "C", "alt": "G",
                         "sample": f"s{i}", **depth})
        df = self._cohort(rows)
        keep = unsupported_recurrence_filter(
            df, **self.UR_COLS, total_samples=100, min_carriers=10,
        )
        assert keep[df["chrom"] == "chr4"].all()


class TestApplyGdcWgsArtifactFilters:
    COLS: ClassVar[_GdcCols] = {
        "contig_col": "chrom", "pos_col": "pos", "ref_col": "ref",
        "alt_col": "alt", "sample_col": "sample",
        "alt_depth_col": "ad", "total_depth_col": "dp",
    }

    def _cohort(self):
        """A 100-sample cohort with one artifact per mechanism + BRAF driver."""
        rows = []
        # BRAF V600E: recurrent AND clonal -> real, must be kept.
        for i in range(20):
            rows.append({"chrom": "chr7", "pos": 140753336, "ref": "A", "alt": "T",
                         "sample": f"s{i}", "ad": 30, "dp": 60})
        # Slippage homopolymer indel, a handful of carriers.
        for i in range(6):
            rows.append({"chrom": "chr5", "pos": 55, "ref": "A", "alt": "AAAAA",
                         "sample": f"s{i}", "ad": 4, "dp": 60})
        # Unsupported recurrence: recurrent SNV, never clonal.
        for i in range(20):
            rows.append({"chrom": "chr2", "pos": 10, "ref": "C", "alt": "G",
                         "sample": f"s{i}", "ad": 3, "dp": 60})
        # Padding singletons to reach a 100-sample cohort.
        for i in range(60):
            rows.append({"chrom": "chr9", "pos": i, "ref": "A", "alt": "C",
                         "sample": f"pad{i}", "ad": 10, "dp": 40})
        return _maf(rows)

    def test_braf_retained_and_artifacts_removed(self):
        df = self._cohort()
        hotspots = frozenset({BRAF_V600E})
        out, stats = apply_gdc_wgs_artifact_filters(
            df, **self.COLS, hotspots=hotspots, total_samples=100, min_carriers=10,
        )
        assert (out["chrom"] == "chr7").any()          # BRAF kept
        assert not (out["chrom"] == "chr2").any()       # unsupported recurrence gone
        assert not (out["chrom"] == "chr5").any()       # slippage gone
        assert stats.rows_removed_slippage == 6
        assert stats.rows_removed_unsupported_recurrence == 20
        # Counts are exclusive and sum to the drop.
        total_removed = (stats.rows_removed_mismapping
                         + stats.rows_removed_slippage
                         + stats.rows_removed_unsupported_recurrence)
        assert stats.rows_kept + total_removed == stats.total_rows

    def test_hotspot_rescue_beats_every_filter(self):
        # A hotspot allele that is simultaneously slippage, mismapping, and an
        # unsupported-recurrence site must still be retained.
        rows = [{"chrom": "chr1", "pos": 150, "ref": "A", "alt": "AAAAA",
                 "sample": f"s{i}", "ad": 3, "dp": 60} for i in range(20)]
        for i in range(80):
            rows.append({"chrom": "chr9", "pos": i, "ref": "A", "alt": "C",
                         "sample": f"pad{i}", "ad": 10, "dp": 40})
        df = _maf(rows)
        hotspots = frozenset({("chr1", 150, "A", "AAAAA")})
        repeats = {"chr1": [(100, 200, True)]}
        out, stats = apply_gdc_wgs_artifact_filters(
            df, **self.COLS, hotspots=hotspots, repeat_intervals=repeats,
            total_samples=100, min_carriers=10,
        )
        assert (out["chrom"] == "chr1").all() is not False
        assert (out["chrom"] == "chr1").sum() == 20   # all carriers rescued
        assert stats.rows_rescued_hotspot == 20
        assert stats.rows_removed_slippage == 0        # rescued, not charged

    def test_braf_rescued_even_if_flagged(self):
        # Force BRAF into an unsupported-recurrence pattern (non-clonal) and
        # confirm the hotspot override still keeps it.
        rows = [{"chrom": "chr7", "pos": 140753336, "ref": "A", "alt": "T",
                 "sample": f"s{i}", "ad": 3, "dp": 60} for i in range(20)]
        for i in range(80):
            rows.append({"chrom": "chr9", "pos": i, "ref": "A", "alt": "C",
                         "sample": f"pad{i}", "ad": 10, "dp": 40})
        df = _maf(rows)
        out, stats = apply_gdc_wgs_artifact_filters(
            df, **self.COLS, hotspots=frozenset({BRAF_V600E}),
            total_samples=100, min_carriers=10,
        )
        assert (out["chrom"] == "chr7").sum() == 20
        assert stats.rows_rescued_hotspot == 20

    def test_empty_input(self):
        df = pd.DataFrame(
            columns=["chrom", "pos", "ref", "alt", "sample", "ad", "dp"]
        )
        out, stats = apply_gdc_wgs_artifact_filters(
            df, **self.COLS, hotspots=frozenset(),
        )
        assert out.empty
        assert stats.total_rows == 0
        assert stats.rows_kept == 0


class TestLoadRepeatIntervals:
    def test_parses_classes_and_conservativeness(self, tmp_path):
        bed = tmp_path / "rmsk.reduced.bed"
        bed.write_text(
            "chr1\t100\t200\tSimple_repeat\n"      # conservative
            "chr1\t300\t400\tLINE\n"                # transposable element
            "chr2\t50\t60\tLow_complexity\n"        # conservative
        )
        intervals = load_repeat_intervals(bed)
        assert intervals["chr1"] == [(100, 200, True), (300, 400, False)]
        assert intervals["chr2"] == [(50, 60, True)]

    def test_gzip_and_blank_lines(self, tmp_path):
        import gzip

        bed = tmp_path / "rmsk.reduced.bed.gz"
        with gzip.open(bed, "wt") as fh:
            fh.write("chr1\t10\t20\tSatellite\n\n")   # trailing blank line ignored
        intervals = load_repeat_intervals(bed)
        assert intervals == {"chr1": [(10, 20, True)]}

    def test_output_feeds_mismapping_filter(self, tmp_path):
        # The loader's output is exactly the mismapping_filter interval format.
        bed = tmp_path / "r.bed"
        bed.write_text("chr1\t100\t200\tSimple_repeat\n")
        df = _maf([{"chrom": "chr1", "pos": 150}, {"chrom": "chr1", "pos": 500}])
        keep = mismapping_filter(
            df, contig_col="chrom", pos_col="pos",
            repeat_intervals=load_repeat_intervals(bed),
        )
        assert keep.tolist() == [False, True]


class TestMinAltDepthMask:
    """The atlas-wide min_tumor_ad floor shared by every MAF-based study."""

    def test_drops_below_threshold_keeps_at_threshold(self):
        keep = min_alt_depth_mask(pd.Series([0, 4, 5, 6, 100]), 5)
        assert keep.tolist() == [False, False, True, True, True]

    def test_missing_depth_is_kept(self):
        # Matches the VCF path: a record with no AD field is kept, because the
        # threshold only removes calls it can positively judge as shallow.
        keep = min_alt_depth_mask(pd.Series([None, float("nan"), 2]), 5)
        assert keep.tolist() == [True, True, False]

    def test_nullable_integer_missing_depth_is_kept(self):
        # cBioPortal parsing uses pandas' nullable Int64 dtype.  Comparisons on
        # it yield pd.NA rather than False unless missingness is explicit.
        keep = min_alt_depth_mask(pd.Series([pd.NA, 4, 5], dtype="Int64"), 5)
        assert keep.tolist() == [True, False, True]

    def test_string_depths_from_dtype_str_maf_read(self):
        # The MAF rules read with dtype=str, so the column arrives as strings.
        keep = min_alt_depth_mask(pd.Series(["3", "5", "", "."]), 5)
        assert keep.tolist() == [False, True, True, True]

    def test_zero_threshold_keeps_everything(self):
        keep = min_alt_depth_mask(pd.Series([0, 1, 2]), 0)
        assert keep.all()

    def test_preserves_index_for_boolean_indexing(self):
        # The rules use `chunk[keep]`, so the mask must align with the frame.
        s = pd.Series([1, 9], index=[7, 42])
        keep = min_alt_depth_mask(s, 5)
        assert keep.index.tolist() == [7, 42]


def test_gdc_wgs_mutation_columns_match_apply_signature():
    # The shared column constant must be splattable into the apply wrapper.
    import inspect

    params = inspect.signature(apply_gdc_wgs_artifact_filters).parameters
    for key in GDC_WGS_MUTATION_COLUMNS:
        assert key in params


# --- curated whole-panel exclusions (CMA-66) ------------------------------

def _summary(panels):
    return pd.DataFrame([
        {"panel": p, "n_samples": n, "n_samples_with_normal": nn,
         "n_unique_variants": uv, "n_var_gt5pct": g5}
        for p, n, nn, uv, g5 in panels
    ])


def test_curated_dropout_adds_a_panel_that_passes_qc():
    """The CMA-66 case: the panel's own stats are clean, so no data-driven rule
    can reach it — the reason is a fact about a different study."""
    summary = _summary([("GOOD-1", 500, 500, 1000, 1), ("DUKE-F1-T5A", 500, 500, 1000, 1)])
    dropout = select_blacklisted_panels(summary)
    assert dropout.empty

    out, unknown = add_curated_panel_dropouts(
        dropout, summary, {"DUKE-F1-T5A": "duplicate of FM-AD"})
    assert unknown == []
    assert list(out["panel"]) == ["DUKE-F1-T5A"]
    assert out.iloc[0]["reason"] == "curated:duplicate of FM-AD"
    assert out.iloc[0]["n_samples"] == 500          # QC stats preserved
    assert list(out.columns) == list(dropout.columns)


def test_curated_dropout_appends_to_an_existing_data_driven_reason():
    summary = _summary([("TINY", 10, 0, 100, 0)])
    dropout = select_blacklisted_panels(summary)
    assert dropout.iloc[0]["reason"] == "small_no_normal"

    out, _ = add_curated_panel_dropouts(dropout, summary, {"TINY": "also a dup"})
    assert len(out) == 1, "must not double-list the panel"
    assert out.iloc[0]["reason"] == "small_no_normal+curated:also a dup"


def test_curated_dropout_reports_unknown_panel_names():
    """A typo'd exclusion silently no-ops, leaving in the atlas exactly the
    samples it was meant to remove — so it must be surfaced."""
    summary = _summary([("REAL", 500, 500, 1000, 1)])
    out, unknown = add_curated_panel_dropouts(
        select_blacklisted_panels(summary), summary, {"TYPOD-PANEL": "x"})
    assert unknown == ["TYPOD-PANEL"]
    assert out.empty


def test_curated_dropout_empty_is_a_no_op():
    summary = _summary([("TINY", 10, 0, 100, 0)])
    dropout = select_blacklisted_panels(summary)
    out, unknown = add_curated_panel_dropouts(dropout, summary, {})
    assert unknown == []
    assert out.equals(dropout)


def test_curated_panels_actually_drop_samples_end_to_end():
    """The output feeds panel_dropout_mask; confirm the round trip removes the
    samples rather than merely listing the panel."""
    summary = _summary([("KEEP", 500, 500, 1000, 1), ("VICC-01-T5A", 500, 500, 1000, 1)])
    out, _ = add_curated_panel_dropouts(
        select_blacklisted_panels(summary), summary, {"VICC-01-T5A": "dup"})
    panels = pd.Series(["KEEP", "VICC-01-T5A", "KEEP"])
    assert list(panel_dropout_mask(panels, out["panel"].tolist())) == [True, False, True]


# ---------------------------------------------------------------------------
# Case-level variant dedup (shared by TCGA / ALCHEMIST / CPTAC_open)
# ---------------------------------------------------------------------------

def _case_rows(depths):
    return pd.DataFrame({
        "contig": ["chr1"] * len(depths),
        "start": [100] * len(depths),
        "ref": ["A"] * len(depths),
        "alt": ["T"] * len(depths),
        "sample": ["CASE1"] * len(depths),
        "alt_depth": [a for a, _t in depths],
        "total_depth": [t for _a, t in depths],
    })


def test_dedupe_case_variants_keeps_the_deepest_alt_depth() -> None:
    """Same rule as collate._depth_rank: alt depth first, total depth only to break ties.

    The row with total_depth=900 is NOT the winner -- a deeper pile of reads at a
    site says nothing about how well the alt allele is supported.
    """
    out, dropped = dedupe_case_variants(_case_rows([("5", "500"), ("40", "80"), ("12", "900")]))
    assert dropped == 2
    assert out["alt_depth"].tolist() == ["40"]


def test_dedupe_case_variants_prefers_a_call_with_depth_over_one_without() -> None:
    out, dropped = dedupe_case_variants(_case_rows([(None, "999"), ("7", "20")]))
    assert dropped == 1
    assert out["alt_depth"].tolist() == ["7"]


def test_dedupe_case_variants_does_not_depend_on_row_order() -> None:
    """The tie-break reads the depths, so aliquot read order cannot change it."""
    rows = _case_rows([("5", "500"), ("40", "80"), ("12", "900")])
    forward, _ = dedupe_case_variants(rows)
    reverse, _ = dedupe_case_variants(rows.iloc[::-1].reset_index(drop=True))
    assert forward.values.tolist() == reverse.values.tolist()


def test_dedupe_case_variants_keeps_distinct_variants_and_cases() -> None:
    df = pd.DataFrame({
        "contig": ["chr1", "chr1", "chr2"],
        "start": [100, 100, 100],
        "ref": ["A", "A", "A"],
        "alt": ["T", "G", "T"],
        "sample": ["CASE1", "CASE1", "CASE1"],
        "alt_depth": ["5", "5", "5"],
        "total_depth": ["50", "50", "50"],
    })
    out, dropped = dedupe_case_variants(df)
    assert dropped == 0
    assert list(out.columns) == list(df.columns)
