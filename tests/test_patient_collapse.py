"""Tests for the sample -> patient collapse (CMA-44).

Prevalence is a per-patient quantity: a patient's samples are unioned, each
variant counts once for them, and they enter each denominator once.  These
tests pin the three cases that make that non-trivial -- repeat sampling, a
patient with two OncoTree codes, and a patient whose samples sit on different
panels -- plus the depth chosen when several samples report one variant.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping

import pytest

from cancer_mutation_atlas.collate import (
    collapse_to_patients,
    collate,
    compute_atlas_stats,
    partition_by_oncotree,
)
from cancer_mutation_atlas.io import read_samples
from cancer_mutation_atlas.model import (
    CoverageIndex,
    Interval,
    Mutation,
    Sample,
    make_unit_id,
)


def _index(
    units,
    coverage_by_panel: Mapping[str | None, list[Interval]],
    study: str = "Study1",
) -> CoverageIndex:
    itc = CoverageIndex()
    for panel, intervals in coverage_by_panel.items():
        itc.add_coverage(study, intervals, panel=panel)
    itc.add_patients(units)
    return itc


# ---------------------------------------------------------------------------
# Repeat sampling
# ---------------------------------------------------------------------------

def test_two_samples_of_one_patient_count_once() -> None:
    """A patient sampled twice is one carrier and one denominator, not two."""
    samples = [
        Sample("S1a", "LUAD", "Study1", patient="P1"),
        Sample("S1b", "LUAD", "Study1", patient="P1"),
        Sample("S2", "LUAD", "Study1", patient="P2"),
    ]
    mutations = [
        Mutation("chr1", 150, "A", "T", "S1a"),
        Mutation("chr1", 150, "A", "T", "S1b"),   # same variant, same patient
    ]
    collapsed = collapse_to_patients(samples, mutations, "Study1")
    assert collapsed.stats.patients == 2
    assert collapsed.stats.patient_units == 2
    assert collapsed.stats.multi_sample_patients == 1
    assert collapsed.stats.collapsed_mutation_records == 1
    assert len(collapsed.mutations) == 1

    itc = _index(collapsed.units, {None: [Interval("chr1", 100, 200)]})
    rows, _, dropout, _, _ = collate(itc, collapsed.mutations)

    assert len(rows) == 1
    assert rows[0].oncotree_variant_counts == [1]   # one patient carries it
    assert rows[0].oncotree_patient_counts == [2]   # two patients are covered
    assert dropout.per_study["Study1"].total_patients == 2


def test_variants_are_unioned_across_a_patients_samples() -> None:
    """Different variants from different samples both land on the patient."""
    samples = [
        Sample("S1a", "LUAD", "Study1", patient="P1"),
        Sample("S1b", "LUAD", "Study1", patient="P1"),
    ]
    mutations = [
        Mutation("chr1", 150, "A", "T", "S1a"),
        Mutation("chr1", 160, "G", "C", "S1b"),
    ]
    collapsed = collapse_to_patients(samples, mutations, "Study1")
    itc = _index(collapsed.units, {None: [Interval("chr1", 100, 200)]})
    rows, _, _, patient_rows, _ = collate(itc, collapsed.mutations)

    assert len(rows) == 2
    assert {r.patient for r in patient_rows} == {"P1"}
    assert len(patient_rows) == 2


def test_collapse_keeps_the_best_supported_observation() -> None:
    """Depth/VAF come from one real call -- the deepest -- not a blend."""
    samples = [
        Sample("S1a", "LUAD", "Study1", patient="P1"),
        Sample("S1b", "LUAD", "Study1", patient="P1"),
    ]
    mutations = [
        Mutation("chr1", 150, "A", "T", "S1a", alt_depth=4, total_depth=40),
        Mutation("chr1", 150, "A", "T", "S1b", alt_depth=12, total_depth=60),
    ]
    collapsed = collapse_to_patients(samples, mutations, "Study1")
    assert len(collapsed.mutations) == 1
    kept = collapsed.mutations[0]
    assert (kept.alt_depth, kept.total_depth) == (12, 60)


def test_collapse_prefers_a_call_with_depth_over_one_without() -> None:
    samples = [
        Sample("S1a", "LUAD", "Study1", patient="P1"),
        Sample("S1b", "LUAD", "Study1", patient="P1"),
    ]
    mutations = [
        Mutation("chr1", 150, "A", "T", "S1a"),
        Mutation("chr1", 150, "A", "T", "S1b", alt_depth=3, total_depth=30),
    ]
    collapsed = collapse_to_patients(samples, mutations, "Study1")
    assert collapsed.mutations[0].alt_depth == 3


def test_unknown_samples_pass_through_untouched() -> None:
    """Mutations from samples no study registered stay countable as unknown."""
    samples = [Sample("S1", "LUAD", "Study1", patient="P1")]
    mutations = [
        Mutation("chr1", 150, "A", "T", "S1"),
        Mutation("chr1", 150, "A", "T", "GHOST"),
    ]
    collapsed = collapse_to_patients(samples, mutations, "Study1")
    assert "GHOST" in {m.sample for m in collapsed.mutations}

    itc = _index(collapsed.units, {None: [Interval("chr1", 100, 200)]})
    _, _, dropout, _, _ = collate(itc, collapsed.mutations)
    assert dropout.unknown_samples_in_mutations == 1
    assert dropout.unknown_mutation_records == 1


# ---------------------------------------------------------------------------
# Patients with more than one OncoTree code
# ---------------------------------------------------------------------------

def test_multi_oncotree_patient_becomes_one_unit_per_code() -> None:
    """Two diagnoses, two units -- each cancer type keeps its own denominator."""
    samples = [
        Sample("S1a", "LUAD", "Study1", patient="P1"),
        Sample("S1b", "SKCM", "Study1", patient="P1"),
    ]
    mutations = [
        Mutation("chr1", 150, "A", "T", "S1a"),
        Mutation("chr1", 160, "G", "C", "S1b"),
    ]
    collapsed = collapse_to_patients(samples, mutations, "Study1")
    assert collapsed.stats.patients == 1
    assert collapsed.stats.patient_units == 2
    assert collapsed.stats.multi_oncotree_patients == 1
    assert collapsed.stats.units_from_multi_oncotree_patients == 2
    assert {u.oncotree for u in collapsed.units} == {"LUAD", "SKCM"}

    itc = _index(collapsed.units, {None: [Interval("chr1", 100, 200)]})
    rows, _, _, _, _ = collate(itc, collapsed.mutations)

    by_pos = {r.start: r for r in rows}
    # Each variant is filed under the cancer type of the sample that carried it,
    # and both units sit in both denominators.
    assert by_pos[150].oncotree_types == ["LUAD"]
    assert by_pos[150].oncotree_patient_counts == [1]
    assert by_pos[160].oncotree_types == ["SKCM"]
    assert by_pos[160].oncotree_patient_counts == [1]


def test_multi_oncotree_patient_can_be_excluded_entirely() -> None:
    """--exclude-multi-oncotree-patients drops them, and says how many."""
    samples = [
        Sample("S1a", "LUAD", "Study1", patient="P1"),
        Sample("S1b", "SKCM", "Study1", patient="P1"),
        Sample("S2", "LUAD", "Study1", patient="P2"),
    ]
    mutations = [Mutation("chr1", 150, "A", "T", "S1a")]
    collapsed = collapse_to_patients(
        samples, mutations, "Study1", exclude_multi_oncotree=True
    )
    assert [u.patient for u in collapsed.units] == ["P2"]
    assert collapsed.stats.multi_oncotree_patients == 1
    assert collapsed.stats.excluded_multi_oncotree_patients == 1
    assert collapsed.stats.excluded_multi_oncotree_samples == 2
    # Their mutations must not be mistaken for unknown samples.
    assert collapsed.excluded_sample_ids == {"S1a", "S1b"}

    itc = _index(collapsed.units, {None: [Interval("chr1", 100, 200)]})
    _, _, dropout, _, _ = collate(
        itc, collapsed.mutations, excluded_sample_ids=collapsed.excluded_sample_ids
    )
    assert dropout.unknown_mutation_records == 0


# ---------------------------------------------------------------------------
# Patients whose samples span several panels
# ---------------------------------------------------------------------------

def _two_panel_patient() -> tuple[list[Sample], dict[str | None, list[Interval]]]:
    """P1 sits on both panels; P2 on the narrow one only."""
    samples = [
        Sample("S1a", "LUAD", "Study1", panel="narrow", patient="P1"),
        Sample("S1b", "LUAD", "Study1", panel="wide", patient="P1"),
        Sample("S2", "LUAD", "Study1", panel="narrow", patient="P2"),
    ]
    coverage: dict[str | None, list[Interval]] = {
        "narrow": [Interval("chr1", 100, 200)],
        "wide": [Interval("chr1", 100, 1_000_100)],
    }
    return samples, coverage


def test_multi_panel_patient_is_covered_by_the_union() -> None:
    samples, coverage = _two_panel_patient()
    mutations = [
        Mutation("chr1", 150, "A", "T", "S1a"),       # inside both panels
        Mutation("chr1", 500_000, "G", "C", "S1b"),   # only inside the wide one
    ]
    collapsed = collapse_to_patients(samples, mutations, "Study1")
    assert collapsed.stats.multi_panel_units == 1
    assert collapsed.units[0].panels == frozenset({"narrow", "wide"})

    itc = _index(collapsed.units, coverage)
    rows, uncovered, _, _, _ = collate(itc, collapsed.mutations)

    by_pos = {r.start: r for r in rows}
    assert not uncovered
    # Inside the shared region both patients are covered, and P1 -- on two
    # panels -- is still counted once.
    assert by_pos[150].oncotree_patient_counts == [2]
    assert by_pos[150].oncotree_variant_counts == [1]
    # Beyond the narrow panel only P1 is covered, and their wide-panel variant
    # survives rather than being discarded as outside "their" panel.
    assert by_pos[500_000].oncotree_patient_counts == [1]
    assert by_pos[500_000].oncotree_variant_counts == [1]


def test_multi_panel_patient_coverage_bp_is_the_union() -> None:
    samples, coverage = _two_panel_patient()
    collapsed = collapse_to_patients(samples, [], "Study1")
    itc = _index(collapsed.units, coverage)

    bp = itc.coverage_bp_per_patient()
    assert bp[make_unit_id("P1", "LUAD")] == 1_000_000   # union of the two panels
    assert bp[make_unit_id("P2", "LUAD")] == 100         # narrow panel only


def test_multi_panel_patient_is_attributed_to_its_largest_panel() -> None:
    """Per-panel counts must still partition the study's patients."""
    samples, coverage = _two_panel_patient()
    collapsed = collapse_to_patients(samples, [], "Study1")
    itc = _index(collapsed.units, coverage)

    assert itc.patient_panel_label(make_unit_id("P1", "LUAD")) == "wide"
    assert itc.patient_panel_label(make_unit_id("P2", "LUAD")) == "narrow"
    per_panel = {label: n for _study, label, n, _bp in itc.panel_group_info()}
    assert per_panel == {"wide": 1, "narrow": 1}
    assert sum(per_panel.values()) == len(itc.patient_metadata)


def test_multi_panel_patient_tmb_uses_the_union_denominator() -> None:
    """TMB divides by what was assayed for the patient, not by one panel."""
    samples, coverage = _two_panel_patient()
    mutations = [Mutation("chr1", 500_000, "G", "C", "S1b")]
    collapsed = collapse_to_patients(samples, mutations, "Study1")
    itc = _index(collapsed.units, coverage)

    rows, _, dropout, patient_rows, patient_coverage = collate(itc, collapsed.mutations)
    counts = Counter((r.patient, r.oncotree) for r in patient_rows)
    stats = compute_atlas_stats(
        rows=rows,
        patient_coverage=patient_coverage,
        patient_variant_counts=counts,
        oncotree_patient_counts=dropout.oncotree_patient_counts,
        patients_below_min_tmb_coverage=dropout.patients_below_min_tmb_coverage,
    )
    tmb = stats.per_study["Study1"].tmb_per_mb
    assert tmb is not None
    # Only P1 clears the 100 kb TMB floor; 1 variant over the 1 Mb union.
    assert tmb.n_patients == 1
    assert tmb.max == pytest.approx(1.0)
    # The panel keeps its own footprint even though P1's is larger.
    panels = stats.per_study["Study1"].panels
    assert panels["wide"].coverage_bp == 1_000_000
    assert panels["narrow"].coverage_bp == 100


# ---------------------------------------------------------------------------
# Identifier hygiene
# ---------------------------------------------------------------------------

def test_patient_id_containing_the_separator_is_rejected() -> None:
    with pytest.raises(ValueError, match="separator"):
        make_unit_id("P|1", "LUAD")


def test_same_patient_id_in_two_studies_is_rejected() -> None:
    """Patient ids must be unique atlas-wide, as sample ids were."""
    itc = CoverageIndex()
    for study in ("Study1", "Study2"):
        units = collapse_to_patients(
            [Sample(f"S-{study}", "LUAD", study, patient="P1")], [], study
        ).units
        itc.add_coverage(study, [Interval("chr1", 100, 200)])
        if study == "Study1":
            itc.add_patients(units)
        else:
            with pytest.raises(ValueError, match="Duplicate patient unit"):
                itc.add_patients(units)


def test_duplicate_sample_id_in_one_study_is_rejected(tmp_path) -> None:
    """The check the coverage index used to make, now that its keys are units.

    Two rows claiming one sample for two patients would put both patients in the
    denominator while the sample's mutations reached only one of them.
    """
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "sample\tpatient\toncotree\tstudy\n"
        "S1\tP1\tLUAD\tS\n"
        "S1\tP2\tLUAD\tS\n"
    )
    with pytest.raises(ValueError, match="listed more than once"):
        read_samples(samples)


def test_oncotree_code_is_stripped_before_it_becomes_a_unit() -> None:
    """A padded code must not split one patient across two units.

    ``partition_by_oncotree`` validates the stripped code, so keeping the padded
    one would make " LUAD" a cancer type of its own and give this patient two
    units -- two denominators for one diagnosis.
    """
    kept, excluded = partition_by_oncotree(
        [
            Sample("S1", "LUAD", "S", patient="P1"),
            Sample("S2", " LUAD", "S", patient="P1"),
        ],
        {"LUAD"},
    )
    assert excluded == {}
    assert {s.oncotree for s in kept} == {"LUAD"}
    assert len(collapse_to_patients(kept, [], "S").units) == 1


def test_collapse_records_the_sample_ids_it_merged() -> None:
    """The audit trail from a unit back to the samples.tsv rows behind it."""
    units = collapse_to_patients(
        [
            Sample("S1", "LUAD", "Study1", patient="P1"),
            Sample("S2", "LUAD", "Study1", patient="P1"),
        ],
        [],
        "Study1",
    ).units
    itc = _index(units, {None: [Interval("chr1", 100, 200)]})
    _rows, _unc, _drop, _pr, coverage = collate(itc, [])
    assert [r.sample_ids for r in coverage] == [["S1", "S2"]]
