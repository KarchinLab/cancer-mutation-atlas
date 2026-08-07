"""Tests for the FoundationOne panel identifiers and CMA-66 cohort tiering."""

from __future__ import annotations

import pytest

from cancer_mutation_atlas.panels import (
    FM_PANEL_SEQ_ASSAY_IDS,
    GENERATION_MAPPED_F1_PANELS,
    HEME_SEQ_ASSAY_IDS,
    TIER_1,
    TIER_2,
    TIER_3,
    TIER_EXCLUDED,
    panel_tier,
)


def test_generation_mapping_shape():
    """Three generations, three institutions each — the shape fm_coverage_hg19
    depends on (it intersects across generations, unioning within one)."""
    assert set(FM_PANEL_SEQ_ASSAY_IDS) == {"T5A", "T7", "DX1"}
    for ids in FM_PANEL_SEQ_ASSAY_IDS.values():
        assert len(ids) == 3
        assert len(set(ids)) == 3
    assert len(GENERATION_MAPPED_F1_PANELS) == 9


@pytest.mark.parametrize("panel", sorted(GENERATION_MAPPED_F1_PANELS))
def test_generation_mapped_panels_are_tier1(panel):
    assert panel_tier(panel) == TIER_1


@pytest.mark.parametrize("panel", ["VICC-01-T4B", "WAKE-CLINICAL-R2D2", "DUKE-F1-SOMETHING"])
def test_f1_institution_other_panels_are_tier2(panel):
    """The panels FM.smk excludes from coverage reconstruction are still F1-site
    patients, so they carry the Tier-1 duplication prior and must not fall to
    Tier 3 — the specific mistake that reusing FM_PANEL_SEQ_ASSAY_IDS as a
    cohort definition would make."""
    assert panel_tier(panel) == TIER_2


@pytest.mark.parametrize("panel", ["MSK-IMPACT468", "DFCI-ONCOPANEL-3", "UHN-48-V1"])
def test_other_institutions_are_tier3(panel):
    assert panel_tier(panel) == TIER_3


@pytest.mark.parametrize("panel", sorted(HEME_SEQ_ASSAY_IDS))
def test_heme_panels_excluded_despite_f1_institution_prefix(panel):
    """HemeComplete/HemeOnc are VICC- prefixed, so the exclusion must be checked
    before the institution-prefix rule or they'd be mistiered as Tier 2."""
    assert panel.startswith("VICC-")
    assert panel_tier(panel) == TIER_EXCLUDED


def test_missing_panel_falls_to_tier3():
    """A sample with no recorded panel can't be claimed for an F1 tier."""
    assert panel_tier(None) == TIER_3
    assert panel_tier("") == TIER_3


def test_tiers_are_distinct():
    assert len({TIER_1, TIER_2, TIER_3, TIER_EXCLUDED}) == 4
