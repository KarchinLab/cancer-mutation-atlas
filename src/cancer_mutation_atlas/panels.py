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

#: SEQ_ASSAY_ID prefixes of the institutions FM.smk names as running
#: FoundationOne clinically.  A patient on *any* panel from one of these sites
#: plausibly also reached FMI's own dataset, hence FM-AD.
F1_INSTITUTION_PREFIXES: tuple[str, ...] = ("DUKE-", "VICC-", "WAKE-")

#: FoundationOne assays are NOT confined to those three sites.  The 2026-08-07
#: Step-0 run found DFCI-F1-AB1 / DFCI-F1-CF3 retained in the cohort and
#: PROV-FOUNDATIONONELIQUIDCDX alongside them, plus DFCI-F1-CF2 and the
#: UMIAMI-FD-F1{CDX,H,L} family among the blacklisted panels — all
#: FoundationOne, none matched by the institution prefixes above.  Tiering on
#: the prefixes alone silently demoted them to Tier 3.
#:
#: Matched on hyphen-delimited segments so a bare "F1" or an "F1CDX"/"F1H"/
#: "F1L" product suffix hits while an unrelated "...F100..." does not.  This
#: is a naming heuristic over vendor branding, not an authoritative list;
#: Step 0(a) prints the per-tier panel names so its verdict stays reviewable.
F1_NAME_SEGMENTS: frozenset[str] = frozenset({"F1"})
F1_SEGMENT_PREFIXES: tuple[str, ...] = ("F1CDX", "F1H", "F1L")
F1_NAME_SUBSTRINGS: tuple[str, ...] = ("FOUNDATIONONE",)

#: Blood-cancer assays.  FM-AD's oncotree mapping contains no leukemia/lymphoma
#: cases, so a GENIE sample on one of these cannot be an FM-AD duplicate
#: regardless of site.  VICC-01-MYELOID was tiered as Tier 2 by the prefix rule
#: in the 2026-08-07 run despite carrying 1,238 samples that can't match.
HEME_SEQ_ASSAY_IDS: frozenset[str] = frozenset(
    {"VICC-01-D2", "VICC-01-T6B", "VICC-01-MYELOID"}
)


def _is_f1_by_name(panel: str) -> bool:
    """True when the panel name itself brands it as a FoundationOne assay."""
    upper = panel.upper()
    if any(s in upper for s in F1_NAME_SUBSTRINGS):
        return True
    segments = upper.split("-")
    return any(
        seg in F1_NAME_SEGMENTS or seg.startswith(F1_SEGMENT_PREFIXES)
        for seg in segments
    )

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

    Tier 2 is matched by rule rather than by an enumerated list because the
    exact set of panel names is a property of the GENIE release, not of this
    codebase — an enumeration would rot silently against a data drop that adds
    one.  Two rules feed it: FoundationOne branding in the name (any site), and
    any panel at a site FM.smk names as running FoundationOne.

    The heme check runs first because those panels are VICC- prefixed and would
    otherwise be claimed by the institution rule.
    """
    if not panel:
        return TIER_3
    if panel in HEME_SEQ_ASSAY_IDS:
        return TIER_EXCLUDED
    if panel in GENERATION_MAPPED_F1_PANELS:
        return TIER_1
    if _is_f1_by_name(panel) or panel.startswith(F1_INSTITUTION_PREFIXES):
        return TIER_2
    return TIER_3
