"""Conformance tests over the study registry.

These are the guards that would have caught the omissions found in review: a
study that never applied the shared depth floor, and two studies whose
exon-tight coverage designs were never padded.  They run over *every* study in
ALL_STUDIES without needing fixtures or a snakemake run, so a study with no
integration coverage is still checked here.

Two levels are exercised separately: :meth:`StudyPolicy.validate` for one
study's internal consistency, and :func:`validate_registry` for whole-registry
structure (completeness, key/name agreement).
"""

from __future__ import annotations

import dataclasses
import sys
from pathlib import Path

import pytest

from cancer_mutation_atlas import studies as studies_pkg
from cancer_mutation_atlas.studies import (
    ALIQUOT_POLICIES,
    ALL_STUDIES,
    ARTIFACT_FILTERS,
    COVERAGE_TYPES,
    SOURCE_QC_FILTERS,
    STUDY_REGISTRY,
    StudyPolicy,
    StudySpec,
    discover_studies,
    validate_registry,
)


def _policy(**overrides) -> StudyPolicy:
    """A valid baseline policy, so each test varies exactly one thing."""
    base = {
        "has_depth_data": True,
        "min_tumor_ad": True,
        "coverage_type": "panel",
        "coverage_padding": True,
        "aliquot_policy": "single",
        "patient_id_source": "the source's case identifier; one case per patient",
        "artifact_filter": "none",
        "source_qc_filter": "none",
        "rationale": "a rationale long enough to clear the substantive-text check applied above",
    }
    return StudyPolicy(**{**base, **overrides})


def _spec(policy: StudyPolicy, name: str = "AACR_genie") -> StudySpec:
    return StudySpec(
        name=name, dir=name, has_liftover=False, manifest_extra={},
        extra_manifest_input_templates=(), policy=policy,
    )


class TestRegistryIsComplete:
    def test_shipped_registry_validates(self):
        validate_registry()

    @pytest.mark.parametrize("study", ALL_STUDIES)
    def test_every_policy_field_is_answered(self, study):
        policy = STUDY_REGISTRY[study].policy
        for f in dataclasses.fields(policy):
            if f.name == "min_tumor_ad_exemption":
                continue          # legitimately None when the floor is applied
            assert getattr(policy, f.name) is not None, (
                f"{study}: policy field {f.name} is unanswered"
            )

    @pytest.mark.parametrize("study", ALL_STUDIES)
    def test_rationale_is_substantive(self, study):
        # A one-word rationale is the same failure as no rationale: the next
        # person can't tell whether a choice was reasoned or copied.
        rationale = STUDY_REGISTRY[study].policy.rationale
        assert len(rationale.split()) >= 10, f"{study}: rationale is too thin to be useful"

    @pytest.mark.parametrize("study", ALL_STUDIES)
    def test_enum_fields_are_in_range(self, study):
        p = STUDY_REGISTRY[study].policy
        assert p.coverage_type in COVERAGE_TYPES
        assert p.aliquot_policy in ALIQUOT_POLICIES
        assert p.artifact_filter in ARTIFACT_FILTERS
        assert p.source_qc_filter in SOURCE_QC_FILTERS

    @pytest.mark.parametrize("study", ALL_STUDIES)
    def test_spec_name_matches_key(self, study):
        assert STUDY_REGISTRY[study].name == study


class TestCoveragePaddingInvariant:
    """Regression guard for the CPTAC_open / ALCHEMIST omission."""

    @pytest.mark.parametrize("study", ALL_STUDIES)
    def test_panel_designs_are_padded(self, study):
        p = STUDY_REGISTRY[study].policy
        if p.coverage_type == "panel":
            assert p.coverage_padding, (
                f"{study}: exon-tight panel design must apply coverage_pad_bp"
            )

    def test_unpadded_panel_is_rejected(self):
        with pytest.raises(ValueError, match="requires coverage_padding"):
            _policy(coverage_type="panel", coverage_padding=False).validate("TEST")

    def test_padded_whole_genome_is_rejected(self):
        with pytest.raises(ValueError, match="cannot use coverage_padding"):
            _policy(coverage_type="whole_genome", coverage_padding=True).validate("TEST")

    def test_whole_genome_unpadded_is_accepted(self):
        _policy(coverage_type="whole_genome", coverage_padding=False).validate("TEST")


class TestDepthFloorInvariant:
    """Regression guard for the TCGA / FM / CPTAC_open omission."""

    @pytest.mark.parametrize("study", ALL_STUDIES)
    def test_skipping_the_floor_requires_an_argued_exemption(self, study):
        p = STUDY_REGISTRY[study].policy
        if p.has_depth_data and not p.min_tumor_ad:
            exemption = p.min_tumor_ad_exemption or ""
            assert exemption.strip(), (
                f"{study} has depth data but skips min_tumor_ad with no exemption"
            )
            assert len(exemption.split()) >= 10, (
                f"{study}: min_tumor_ad_exemption must actually argue the case"
            )

    def test_silently_skipping_the_floor_is_rejected(self):
        with pytest.raises(ValueError, match="requires a non-empty min_tumor_ad_exemption"):
            _policy(has_depth_data=True, min_tumor_ad=False).validate("TEST")

    def test_blank_exemption_is_rejected(self):
        with pytest.raises(ValueError, match="requires a non-empty min_tumor_ad_exemption"):
            _policy(
                has_depth_data=True, min_tumor_ad=False, min_tumor_ad_exemption="   ",
            ).validate("TEST")

    def test_argued_exemption_is_accepted(self):
        _policy(
            has_depth_data=True, min_tumor_ad=False,
            min_tumor_ad_exemption="Depth reporting is uneven and the floor is unvalidated here.",
        ).validate("TEST")

    def test_floor_without_depth_data_is_rejected(self):
        with pytest.raises(ValueError, match="impossible with has_depth_data=False"):
            _policy(has_depth_data=False, min_tumor_ad=True).validate("TEST")

    def test_exemption_alongside_an_applied_floor_is_rejected(self):
        with pytest.raises(ValueError, match="meaningless when min_tumor_ad=True"):
            _policy(min_tumor_ad=True, min_tumor_ad_exemption="stale leftover").validate("TEST")


class TestPolicyStructuralChecks:
    def test_empty_rationale_is_rejected(self):
        with pytest.raises(ValueError, match="rationale is required"):
            _policy(rationale="  ").validate("TEST")

    def test_blank_patient_id_source_is_rejected(self):
        # Without it, a study's samples are each counted as a separate patient.
        with pytest.raises(ValueError, match="patient_id_source is required"):
            _policy(patient_id_source="  ").validate("TEST")

    @pytest.mark.parametrize("field_name,bad_value", [
        ("coverage_type", "exome"),
        ("aliquot_policy", "pick_best"),
        ("artifact_filter", "gdc"),
        ("source_qc_filter", "filter"),
    ])
    def test_out_of_range_enum_is_rejected(self, field_name, bad_value):
        with pytest.raises(ValueError, match="not in"):
            _policy(**{field_name: bad_value}).validate("TEST")


class TestDiscovery:
    """Onboarding a study must be *adding a file*, never editing a shared list.

    A hand-maintained ALL_STUDIES plus a single registry dict made two studies
    developed in parallel worktrees conflict on both, every time.  These tests
    pin the property that removes that conflict.
    """

    def test_all_studies_is_derived_from_discovery(self):
        assert ALL_STUDIES == list(discover_studies())

    def test_all_studies_matches_the_registry_exactly(self):
        assert set(ALL_STUDIES) == set(STUDY_REGISTRY)

    def test_order_is_deterministic_and_needs_no_maintenance(self):
        # Sorted, so two studies added in parallel can't disagree about position.
        assert ALL_STUDIES == sorted(ALL_STUDIES)

    def test_a_new_study_module_is_picked_up_with_no_other_edit(self, tmp_path):
        """Drop a module into the package; it must appear with nothing else touched.

        This is the whole point of the split: a parallel worktree adding a study
        writes one new file and changes no shared line.
        """
        pkg_dir = Path(studies_pkg.__file__).parent
        new_module = pkg_dir / "zz_synthetic_conflict_probe.py"
        new_module.write_text(
            "from cancer_mutation_atlas.studies._spec import StudyPolicy, StudySpec\n"
            "SPEC = StudySpec(\n"
            "    name='ZZ_PROBE', dir='ZZ_PROBE', has_liftover=False,\n"
            "    manifest_extra={}, extra_manifest_input_templates=(),\n"
            "    policy=StudyPolicy(\n"
            "        has_depth_data=False, min_tumor_ad=False,\n"
            "        coverage_type='whole_genome', coverage_padding=False,\n"
            "        aliquot_policy='single', artifact_filter='none',\n"
            "        patient_id_source='synthetic probe case id',\n"
            "        source_qc_filter='none',\n"
            "        rationale='synthetic probe study used only by the discovery test above',\n"
            "    ),\n"
            ")\n"
        )
        try:
            found = discover_studies()
            assert "ZZ_PROBE" in found, "a new study module was not discovered"
            validate_registry(found)          # and it is validated like any other
        finally:
            new_module.unlink()
            sys.modules.pop(
                "cancer_mutation_atlas.studies.zz_synthetic_conflict_probe", None
            )

        assert "ZZ_PROBE" not in discover_studies()

    def test_empty_registry_is_rejected(self):
        with pytest.raises(ValueError, match="no studies discovered"):
            validate_registry({})


class TestRegistryStructuralChecks:
    def test_name_key_mismatch_is_rejected(self):
        bad = dict(STUDY_REGISTRY)
        bad["REBC"] = dataclasses.replace(STUDY_REGISTRY["REBC"], name="TCGA")
        with pytest.raises(ValueError, match="expected 'REBC'"):
            validate_registry(bad)

    def test_an_invalid_policy_fails_whole_registry_validation(self):
        # The registry-level entry point must surface per-study policy errors,
        # since that is what the Snakefile import actually calls.
        bad = dict(STUDY_REGISTRY)
        bad["CPTAC_open"] = dataclasses.replace(
            STUDY_REGISTRY["CPTAC_open"],
            policy=dataclasses.replace(
                STUDY_REGISTRY["CPTAC_open"].policy, coverage_padding=False
            ),
        )
        with pytest.raises(ValueError, match="requires coverage_padding"):
            validate_registry(bad)


class TestExtraManifestInputs:
    def test_templates_render_against_metadata_dir(self):
        got = STUDY_REGISTRY["TCGA"].extra_manifest_inputs("prepared/metadata")
        assert got == ["prepared/metadata/capture_kits.TCGA.csv"]

    @pytest.mark.parametrize("study", ALL_STUDIES)
    def test_templates_render_without_error_for_every_study(self, study):
        for path in STUDY_REGISTRY[study].extra_manifest_inputs("prepared/metadata"):
            assert "{" not in path, f"{study}: unrendered placeholder in {path}"


class TestDeclarationsMatchDocumentedBehaviour:
    """Cross-checks tying the registry to facts asserted elsewhere."""

    def test_only_rebc_is_whole_genome(self):
        wgs = [s for s in ALL_STUDIES if STUDY_REGISTRY[s].policy.coverage_type == "whole_genome"]
        assert wgs == ["REBC"], (
            "the gdc_wgs artifact regime is scoped to whole-genome data; a new "
            "whole-genome study needs that decision revisited explicitly"
        )

    def test_gdc_wgs_artifact_filter_only_on_whole_genome(self):
        for study in ALL_STUDIES:
            p = STUDY_REGISTRY[study].policy
            if p.artifact_filter == "gdc_wgs":
                assert p.coverage_type == "whole_genome", (
                    f"{study}: the gdc_wgs regime targets WGS artifact classes; "
                    "applying it to selected-region data needs separate validation"
                )

    def test_select_one_is_not_a_legal_aliquot_policy(self):
        # Collation counts patients, so keeping one of a case's files can only
        # lose real variants -- CMA-44 removed the policy rather than the usage.
        assert "select_one" not in ALIQUOT_POLICIES
        with pytest.raises(ValueError, match="aliquot_policy='select_one'"):
            _policy(aliquot_policy="select_one").validate("TEST")

    def test_merge_all_studies_apply_the_depth_floor(self):
        # Merging a case's aliquots without a per-aliquot floor lets a shallow
        # call in one aliquot survive by deduplicating against a passing call in
        # another -- the ordering alchemist_mutations documents.
        for study in ALL_STUDIES:
            p = STUDY_REGISTRY[study].policy
            if p.aliquot_policy == "merge_all" and p.has_depth_data:
                assert p.min_tumor_ad, (
                    f"{study}: merge_all without a per-aliquot depth floor lets a "
                    "low-depth call be rescued by a duplicate from another aliquot"
                )
