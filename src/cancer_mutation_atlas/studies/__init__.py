"""The study registry, discovered from one module per study.

Onboarding a study is **adding a file**: drop ``<study>.py`` in this package
exporting a single ``SPEC = StudySpec(...)``, and ``workflow/rules/<STUDY>.smk``
beside the other rule files.  Nothing else is edited.

That is deliberate.  A hand-maintained ``ALL_STUDIES`` list plus a single
registry dict meant every new study appended to the same two places, so two
studies developed in parallel worktrees conflicted on both, every time, in a
region where the merge resolution is pure noise (two unrelated entries that both
belong).  Discovery removes the shared line entirely: parallel study branches
touch disjoint files and merge clean.

``ALL_STUDIES`` is therefore *derived*, sorted by name for determinism rather
than declared in an order someone has to maintain.  The order is cosmetic — it
sets the sequence of entries in manifest.json and of sections in the QC report —
and nothing keys off it.  ``config["studies"]`` selects a subset.

Import runs :func:`validate_registry`, so a study that skipped one of the
required policy decisions, or declared an inconsistent one, fails here rather
than producing a quietly wrong atlas.
"""

from __future__ import annotations

import importlib
import pkgutil

from ._spec import (
    ALIQUOT_POLICIES,
    ARTIFACT_FILTERS,
    COVERAGE_TYPES,
    PANEL_MANIFEST_EXTRA,
    SOURCE_QC_FILTERS,
    StudyPolicy,
    StudySpec,
)

__all__ = [
    "ALIQUOT_POLICIES",
    "ALL_STUDIES",
    "ARTIFACT_FILTERS",
    "COVERAGE_TYPES",
    "PANEL_MANIFEST_EXTRA",
    "SOURCE_QC_FILTERS",
    "STUDY_REGISTRY",
    "StudyPolicy",
    "StudySpec",
    "discover_studies",
    "validate_registry",
]


def discover_studies() -> dict[str, StudySpec]:
    """Import every study module in this package and collect its ``SPEC``.

    Modules whose name starts with ``_`` are infrastructure (``_spec``), not
    studies, and are skipped.  Keyed on ``SPEC.name``, so a module's filename
    only has to be unique — it need not match the study's display name
    (``aacr_genie.py`` supplies ``AACR_genie``).
    """
    specs: dict[str, StudySpec] = {}
    for info in pkgutil.iter_modules(__path__):
        if info.name.startswith("_"):
            continue
        module = importlib.import_module(f"{__name__}.{info.name}")
        spec = getattr(module, "SPEC", None)
        if spec is None:
            raise ValueError(
                f"{__name__}.{info.name} defines no SPEC.  Every study module must "
                "export exactly one SPEC = StudySpec(...); rename the module with a "
                "leading underscore if it is not a study."
            )
        if not isinstance(spec, StudySpec):
            raise TypeError(f"{__name__}.{info.name}: SPEC is {type(spec).__name__}, not StudySpec")
        if spec.name in specs:
            raise ValueError(
                f"duplicate study name {spec.name!r}: defined in both "
                f"{specs[spec.name].__module__} and {__name__}.{info.name}"
            )
        specs[spec.name] = spec
    return dict(sorted(specs.items()))


def validate_registry(studies: dict[str, StudySpec] | None = None) -> None:
    """Check every discovered study is fully and consistently specified.

    Called at import (and again from the Snakefile's import of this package), so
    an unanswered or self-inconsistent decision fails the run immediately.
    """
    registry = STUDY_REGISTRY if studies is None else studies

    if not registry:
        raise ValueError(
            f"no studies discovered in {__name__}.  A study is a module exporting "
            "SPEC = StudySpec(...)."
        )
    for name, spec in registry.items():
        if spec.name != name:
            raise ValueError(f"{name}: StudySpec.name is {spec.name!r}, expected {name!r}")
        spec.policy.validate(name)


STUDY_REGISTRY: dict[str, StudySpec] = discover_studies()

#: Canonical study order: derived from discovery, sorted by name.  Cosmetic —
#: see the module docstring.
ALL_STUDIES: list[str] = list(STUDY_REGISTRY)

validate_registry()
