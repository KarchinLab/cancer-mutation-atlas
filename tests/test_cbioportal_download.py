"""Offline tests for cBioPortal sample-list selection."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "cbioportal_download",
    Path(__file__).resolve().parent.parent / "scripts" / "cbioportal_download.py",
)
assert _SPEC and _SPEC.loader
download = importlib.util.module_from_spec(_SPEC)
sys.modules["cbioportal_download"] = download
_SPEC.loader.exec_module(download)


@pytest.fixture
def sample_lists(monkeypatch):
    rows = [
        {"category": "all_cases_in_study", "sampleListId": "study_all"},
        {
            "category": "all_cases_with_mutation_data",
            "sampleListId": "study_sequenced",
        },
    ]
    monkeypatch.setattr(download, "_get", lambda *_args, **_kwargs: rows)


def test_discover_sample_list_keeps_default_all_cases(sample_lists):
    assert download.discover_sample_list("api", "study") == "study_all"


def test_discover_sample_list_can_select_mutation_cohort(sample_lists):
    assert download.discover_sample_list(
        "api", "study", "all_cases_with_mutation_data",
    ) == "study_sequenced"


def test_discover_sample_list_rejects_absent_category(sample_lists):
    with pytest.raises(SystemExit, match="category.*absent"):
        download.discover_sample_list("api", "study", "not_a_category")


def test_fetch_sample_list_ids_uses_list_endpoint(monkeypatch):
    calls = []

    def fake_get(api_base, path, **_params):
        calls.append((api_base, path))
        return ["S1", "S2"]

    monkeypatch.setattr(download, "_get", fake_get)
    assert download.fetch_sample_list_ids("api", "study_sequenced") == ["S1", "S2"]
    assert calls == [("api", "/sample-lists/study_sequenced/sample-ids")]


def test_fetch_gene_panel_data_chunks_sample_ids(monkeypatch):
    calls = []

    def fake_post(api_base, path, body, **_params):
        calls.append((api_base, path, body))
        return [{"sampleId": sample_id, "genePanelId": "PANEL"}
                for sample_id in body["sampleIds"]]

    monkeypatch.setattr(download, "_post", fake_post)
    rows = download.fetch_gene_panel_data(
        "api", "study_mutations", ["S1", "S2", "S3"], chunk_size=2,
    )
    assert [row["sampleId"] for row in rows] == ["S1", "S2", "S3"]
    assert [call[2] for call in calls] == [
        {"sampleIds": ["S1", "S2"]}, {"sampleIds": ["S3"]},
    ]
