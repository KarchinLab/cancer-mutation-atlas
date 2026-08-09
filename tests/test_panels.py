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


@pytest.mark.parametrize("panel", [
    "DFCI-F1-AB1", "DFCI-F1-CF2", "DFCI-F1-CF3",       # F1 at DFCI
    "UMIAMI-FD-F1CDX", "UMIAMI-FD-F1H", "UMIAMI-FD-F1L",  # F1 CDx/Heme/Liquid
    "PROV-FOUNDATIONONELIQUIDCDX",                      # spelled-out branding
])
def test_foundationone_panels_outside_the_three_institutions_are_tier2(panel):
    """FoundationOne is not confined to DUKE/VICC/WAKE.  These are real names
    from the 2026-08-07 GENIE release that the institution-prefix rule alone
    demoted to Tier 3, losing their same-assay duplication prior."""
    assert panel_tier(panel) == TIER_2


@pytest.mark.parametrize("panel", [
    "MSK-IMPACT468", "DFCI-ONCOPANEL-3", "UHN-48-V1", "YALE-OCP-V3",
    "GRCC-CHP2", "NKI-CHPV2-NGS", "UCSF-IDTV5-TN", "PROV-TSO500HT-V2",
    "JHU-500STP", "COLU-TSACP-V1", "VHIO-300", "CRUK-TS", "MDA-409-V1",
])
def test_other_institutions_are_tier3(panel):
    """Real retained Tier-3 names — guards the F1 name heuristic against
    over-matching, which would dilute Tier 2 with unrelated panels."""
    assert panel_tier(panel) == TIER_3


@pytest.mark.parametrize("panel", ["F100-V1", "PROV-MPNT", "CHOP-COMPT"])
def test_f1_heuristic_does_not_overmatch(panel):
    assert panel_tier(panel) == TIER_3


@pytest.mark.parametrize("panel", sorted(HEME_SEQ_ASSAY_IDS))
def test_heme_panels_excluded_despite_f1_institution_prefix(panel):
    """HemeComplete/HemeOnc/Myeloid are VICC- prefixed, so the exclusion must be
    checked before the institution-prefix rule or they'd be mistiered as Tier 2.
    FM-AD's oncotree mapping has no leukemia/lymphoma cases, so no GENIE sample
    on a blood-cancer assay can be an FM-AD duplicate."""
    assert panel.startswith("VICC-")
    assert panel_tier(panel) == TIER_EXCLUDED


def test_myeloid_panel_is_excluded_not_tier2():
    """Regression: the 2026-08-07 run tiered VICC-01-MYELOID's 1,238 samples as
    Tier 2 on the VICC- prefix alone."""
    assert panel_tier("VICC-01-MYELOID") == TIER_EXCLUDED


def test_missing_panel_falls_to_tier3():
    """A sample with no recorded panel can't be claimed for an F1 tier."""
    assert panel_tier(None) == TIER_3
    assert panel_tier("") == TIER_3


def test_tiers_are_distinct():
    assert len({TIER_1, TIER_2, TIER_3, TIER_EXCLUDED}) == 4
