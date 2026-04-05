"""Shared test fixtures."""

from pathlib import Path

import pytest


@pytest.fixture()
def test_data_dir() -> Path:
    return Path(__file__).resolve().parent.parent / "test_data"


@pytest.fixture()
def basic_test_dir(test_data_dir: Path) -> Path:
    return test_data_dir / "basic"
