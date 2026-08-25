"""End-to-end integration tests against expected output."""

from pathlib import Path

import pytest

from cancer_mutation_atlas.collate import collate, load_studies
from cancer_mutation_atlas.io import write_output

# Discover all test instances that have a manifest.json
TEST_DATA_DIR = Path(__file__).resolve().parent.parent / "test_data"
MANIFESTS = sorted(TEST_DATA_DIR.glob("*/manifest.json"))


@pytest.mark.parametrize(
    "manifest_path",
    MANIFESTS,
    ids=[p.parent.name for p in MANIFESTS],
)
def test_full_pipeline(manifest_path: Path, tmp_path: Path) -> None:
    itc, mutations, excluded, excluded_ids, collapse = load_studies(manifest_path)
    rows, *_ = collate(itc, mutations, excluded, excluded_ids, collapse)

    output_path = tmp_path / "output.tsv"
    write_output(output_path, rows)

    expected_path = manifest_path.parent / "expected_output.tsv"
    actual_lines = output_path.read_text().splitlines()
    expected_lines = expected_path.read_text().splitlines()

    assert actual_lines == expected_lines, (
        f"Output mismatch for test instance '{manifest_path.parent.name}'.\n"
        f"Expected {len(expected_lines)} lines, got {len(actual_lines)}.\n"
        f"First difference at line "
        f"{next(i for i, (a, e) in enumerate(zip(actual_lines, expected_lines)) if a != e) if len(actual_lines) == len(expected_lines) else 'line count mismatch'}"
    )
