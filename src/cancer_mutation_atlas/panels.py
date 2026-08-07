"""FoundationOne-related AACR-GENIE panel identifiers, shared by the workflow
and by standalone audit scripts.

`workflow/rules/FM.smk` reconstructs FM-AD's coverage design from the partial
FoundationOne bait definitions that DUKE, VICC and WAKE disclosed to AACR
GENIE.  Duplicate-patient detection (CMA-66) needs the same identifiers, but
for a different purpose, and the two purposes must not be conflated:

  coverage reconstruction  needs panels that map onto a known FoundationOne
                           *generation* (T5a/T7/DX1), because the design is
                           built as an intersection across generations.
  cohort tiering           needs patients who were plausibly *tested by FMI*,
                           which is a question about the ordering site, not
                           about whether a bait set could be reconstructed.

`FM_PANEL_SEQ_ASSAY_IDS` answers the first.  It is deliberately narrower than
the second: `VICC-01-T4B` and the WAKE-CLINICAL institution-specific panels are
excluded from it because their naming doesn't map onto a generation, not
because those patients weren't FoundationOne-tested.  Using it to define a
duplicate-search cohort would silently drop exactly the samples that carry the
same duplication prior as the mapped ones.  `panel_tier` answers the second.

See the module docstring in `workflow/rules/FM.smk` and the FM row of the
coverage table in `workflow/README.md` for the reconstruction rationale; it is
not restated here so the two can't drift.
"""

from __future__ import annotations

# --- Coverage reconstruction (workflow/rules/FM.smk) ----------------------

#: FoundationOne panel generations -> the SEQ_ASSAY_IDs disclosing each.
#: Used to build FM-AD's coverage design; also Tier 1 of the CMA-66 cohort.
FM_PANEL_SEQ_ASSAY_IDS: dict[str, list[str]] = {
    "T5A": ["DUKE-F1-T5A", "VICC-01-T5A", "WAKE-CLINICAL-T5A"],
    "T7":  ["DUKE-F1-T7", "VICC-01-T7", "WAKE-CLINICAL-T7"],
    "DX1": ["DUKE-F1-DX1", "VICC-01-DX1", "WAKE-CLINICAL-DX1"],
}

#: Flattened Tier 1 set.
GENERATION_MAPPED_F1_PANELS: frozenset[str] = frozenset(
    panel for ids in FM_PANEL_SEQ_ASSAY_IDS.values() for panel in ids
)


# --- Cohort tiering (CMA-66 duplicate-patient audit) ----------------------

#: SEQ_ASSAY_ID prefixes of the institutions that run FoundationOne clinically
#: and submit the results to GENIE.  A patient on *any* panel from one of these
#: sites plausibly also reached FMI's own dataset, hence FM-AD.
F1_INSTITUTION_PREFIXES: tuple[str, ...] = ("DUKE-", "VICC-", "WAKE-")

#: HemeComplete / HemeOncPanel — a genuinely different assay (blood cancers).
#: FM-AD's oncotree mapping contains no leukemia/lymphoma cases, so these
#: carry no duplication prior and are excluded from tiering entirely.
HEME_SEQ_ASSAY_IDS: frozenset[str] = frozenset({"VICC-01-D2", "VICC-01-T6B"})

TIER_1 = "tier1_f1_generation_mapped"
TIER_2 = "tier2_f1_institution_other"
TIER_3 = "tier3_other_genie"
TIER_EXCLUDED = "excluded_heme"


def panel_tier(panel: str | None) -> str:
    """Classify a GENIE SEQ_ASSAY_ID into a duplicate-search cohort tier.

    Tier 1 is same-assay (FoundationOne, generation-mapped): the strongest
    prior and the best footprint overlap with FM-AD's reconstructed design.
    Tier 2 is a different panel at an institution that also runs FoundationOne
    — same patient population, so the same prior, but a footprint that has to
    be intersected honestly rather than assumed.  Tier 3 is the rest of GENIE,
    where duplication arises from a site independently referring specimens to
    FMI; expect low, panel-dependent sensitivity there.

    Tier 2 is defined by institution prefix rather than by an enumerated list
    because the exact set of institution-specific panel names is a property of
    the GENIE release, not of this codebase — enumerating it here would rot
    silently against a data drop that adds one.
    """
    if not panel:
        return TIER_3
    if panel in HEME_SEQ_ASSAY_IDS:
        return TIER_EXCLUDED
    if panel in GENERATION_MAPPED_F1_PANELS:
        return TIER_1
    if panel.startswith(F1_INSTITUTION_PREFIXES):
        return TIER_2
    return TIER_3
