"""Snakemake workflow integration tests.

These tests run the full Snakemake workflow on synthetic fixture data and
require external tools passed via environment variables:

    LIFTOVER_BIN    – path to the UCSC liftOver binary
    LIFTOVER_CHAIN  – path to hg19ToHg38.over.chain.gz
    REFERENCE_FASTA – path to hg38 reference FASTA (must have a .fai index beside it)

If the fixture directory (test_data/snakemake/) does not exist, generate it
on the remote system first:

    uv run python scripts/generate_snakemake_test_fixtures.py \\
        --base-dir /path/to/bootstrapped/base \\
        --output-dir test_data/snakemake

Run these tests with:

    LIFTOVER_BIN=... LIFTOVER_CHAIN=... REFERENCE_FASTA=... \\
        uv run pytest -m snakemake_integration
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import textwrap
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).parent.parent
FIXTURE_DIR = REPO_ROOT / "test_data" / "snakemake"
SNAKEFILE = REPO_ROOT / "workflow" / "Snakefile"

_ENV_LIFTOVER_BIN = "LIFTOVER_BIN"
_ENV_LIFTOVER_CHAIN = "LIFTOVER_CHAIN"
_ENV_REFERENCE_FASTA = "REFERENCE_FASTA"


def _tool_env() -> dict[str, str]:
    return {k: os.environ[k] for k in (_ENV_LIFTOVER_BIN, _ENV_LIFTOVER_CHAIN, _ENV_REFERENCE_FASTA) if k in os.environ}


def _have_tools() -> bool:
    env = _tool_env()
    return all(k in env for k in (_ENV_LIFTOVER_BIN, _ENV_LIFTOVER_CHAIN, _ENV_REFERENCE_FASTA)) and all(
        Path(v).exists() for v in env.values()
    )


def _skip_unless_ready() -> None:
    if not FIXTURE_DIR.exists():
        pytest.skip(
            f"Fixture dir {FIXTURE_DIR} not found — run "
            "scripts/generate_snakemake_test_fixtures.py to create it"
        )
    if not _have_tools():
        pytest.skip(
            f"Set {_ENV_LIFTOVER_BIN}, {_ENV_LIFTOVER_CHAIN}, {_ENV_REFERENCE_FASTA} "
            "environment variables to run Snakemake integration tests"
        )


@pytest.fixture(scope="module")
def workflow_dir(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Prepare a self-contained Snakemake working directory for a single test module run.

    Layout:
        work/
          base/            ← copy of test_data/snakemake/ + tools/ symlinks
            tools/         ← symlinks to real liftOver, chain, fasta
          prepared/
            metadata/      ← pre-populated from fixture to bypass GDC API call
          config.yaml      ← injected tool paths
    """
    _skip_unless_ready()

    env = _tool_env()
    work = tmp_path_factory.mktemp("snakemake_run")

    # Copy committed fixture data so Snakemake input files are readable
    base = work / "base"
    shutil.copytree(FIXTURE_DIR, base, symlinks=True)

    # Symlink real tools into base/tools/ (Snakefile does f"{BASE}/{config_key}")
    tools = base / "tools"
    tools.mkdir(exist_ok=True)
    (tools / "liftOver").symlink_to(env[_ENV_LIFTOVER_BIN])
    (tools / "hg19ToHg38.over.chain.gz").symlink_to(env[_ENV_LIFTOVER_CHAIN])
    (tools / "hg38.fa").symlink_to(env[_ENV_REFERENCE_FASTA])
    fai = Path(env[_ENV_REFERENCE_FASTA] + ".fai")
    if fai.exists():
        (tools / "hg38.fa.fai").symlink_to(fai)

    # Pre-populate REBC metadata so the GDC API rule is skipped
    fixture_meta = FIXTURE_DIR / "prepared" / "metadata" / "metadata.REBC.txt"
    if fixture_meta.exists():
        meta_dir = work / "prepared" / "metadata"
        meta_dir.mkdir(parents=True)
        shutil.copy(fixture_meta, meta_dir / "metadata.REBC.txt")

    # Write config.yaml with injected tool paths
    config_text = textwrap.dedent(f"""\
        base_dir: "{base}"
        liftover_bin: "tools/liftOver"
        liftover_chain: "tools/hg19ToHg38.over.chain.gz"
        reference_fasta: "tools/hg38.fa"
        oc_bin: "/dev/null"
        germline_filter:
          af_threshold: 0.0004
          min_tumor_ad: 5
          cancer_hotspots_xls: "/dev/null"
          gdc_pon_url: null
          oc_modules: {{}}
    """)
    (work / "config.yaml").write_text(config_text)

    return work


def _run_snakemake(work: Path, *targets: str) -> subprocess.CompletedProcess[str]:
    cmd = [
        "uv", "run", "snakemake",
        "--snakefile", str(SNAKEFILE),
        "--directory", str(work),
        "--configfile", str(work / "config.yaml"),
        "--cores", "4",
        "--nolock",
        "--rerun-incomplete",
        *targets,
    ]
    return subprocess.run(cmd, text=True, cwd=work)


# ---------------------------------------------------------------------------
# GENIE
# ---------------------------------------------------------------------------


@pytest.mark.snakemake_integration
def test_genie_mutations(workflow_dir: Path) -> None:
    """GENIE MAF → liftover → ref-validation → mutations.tsv."""
    result = _run_snakemake(workflow_dir, "prepared/AACR_genie/mutations.tsv")
    assert result.returncode == 0, "Snakemake failed for GENIE mutations"

    tsv = workflow_dir / "prepared" / "AACR_genie" / "mutations.tsv"
    assert tsv.exists()

    df = pd.read_csv(tsv, sep="\t")
    assert not df.empty, "GENIE mutations.tsv should not be empty with fixture data"
    assert {"contig", "start", "ref", "alt", "sample"}.issubset(df.columns)
    assert df["contig"].str.startswith("chr").all(), "contigs should be chr-prefixed after liftover"
    assert (df["start"] > 0).all(), "positions should be 1-based"


@pytest.mark.snakemake_integration
def test_genie_samples(workflow_dir: Path) -> None:
    """GENIE clinical file → samples.tsv with study=AACR_genie."""
    result = _run_snakemake(workflow_dir, "prepared/AACR_genie/samples.tsv")
    assert result.returncode == 0

    samples = pd.read_csv(workflow_dir / "prepared" / "AACR_genie" / "samples.tsv", sep="\t")
    assert not samples.empty
    assert {"sample", "oncotree", "study", "panel"}.issubset(samples.columns)
    assert (samples["study"] == "AACR_genie").all()
    assert samples["sample"].str.startswith("SYN_GENIE_").all(), "fixture IDs should be anonymized"


@pytest.mark.snakemake_integration
def test_genie_liftover_stats(workflow_dir: Path) -> None:
    """GENIE coverage liftover stats JSON has expected structure."""
    result = _run_snakemake(workflow_dir, "prepared/AACR_genie/liftover_stats.json")
    assert result.returncode == 0

    with open(workflow_dir / "prepared" / "AACR_genie" / "liftover_stats.json") as f:
        stats = json.load(f)
    assert isinstance(stats, dict)
    assert len(stats) > 0, "at least one panel should appear in liftover stats"
    for panel, values in stats.items():
        assert "bp_before" in values
        assert "bp_after" in values
        assert values["bp_before"] >= values["bp_after"] >= 0


@pytest.mark.snakemake_integration
def test_genie_prep_stats(workflow_dir: Path) -> None:
    """GENIE prep_stats.json has required fields."""
    result = _run_snakemake(workflow_dir, "prepared/AACR_genie/prep_stats.json")
    assert result.returncode == 0

    with open(workflow_dir / "prepared" / "AACR_genie" / "prep_stats.json") as f:
        stats = json.load(f)
    assert stats["study"] == "AACR_genie"
    assert stats["input_mutation_records"] >= stats["output_mutation_records"] >= 0
    assert stats["input_samples"] >= stats["output_samples"] >= 0
    assert "liftover_unmapped" in stats.get("dropped_mutation_records", {})


# ---------------------------------------------------------------------------
# REBC
# ---------------------------------------------------------------------------


@pytest.mark.snakemake_integration
def test_rebc_mutations(workflow_dir: Path) -> None:
    """REBC MuTect2 VCFs → mutations.tsv (VCF parsing + ref validation)."""
    result = _run_snakemake(workflow_dir, "prepared/REBC/mutations.tsv")
    assert result.returncode == 0

    tsv = workflow_dir / "prepared" / "REBC" / "mutations.tsv"
    assert tsv.exists()
    df = pd.read_csv(tsv, sep="\t")
    # Fixtures may have few mutations after min_tumor_ad filter; just check schema
    assert {"contig", "start", "ref", "alt", "sample"}.issubset(df.columns)
    if not df.empty:
        assert df["contig"].str.startswith("chr").all()
        assert (df["start"] > 0).all()


@pytest.mark.snakemake_integration
def test_rebc_samples(workflow_dir: Path) -> None:
    """REBC metadata → samples.tsv with synthetic IDs."""
    result = _run_snakemake(workflow_dir, "prepared/REBC/samples.tsv")
    assert result.returncode == 0

    samples = pd.read_csv(workflow_dir / "prepared" / "REBC" / "samples.tsv", sep="\t")
    assert not samples.empty
    assert {"sample", "oncotree", "study"}.issubset(samples.columns)
    assert (samples["study"] == "REBC").all()
    assert samples["sample"].str.startswith("SYN-REBC-").all(), "fixture IDs should be anonymized"


@pytest.mark.snakemake_integration
def test_rebc_prep_stats(workflow_dir: Path) -> None:
    """REBC prep_stats.json has required fields."""
    result = _run_snakemake(workflow_dir, "prepared/REBC/prep_stats.json")
    assert result.returncode == 0

    with open(workflow_dir / "prepared" / "REBC" / "prep_stats.json") as f:
        stats = json.load(f)
    assert stats["study"] == "REBC"
    assert stats["input_mutation_records"] >= stats["output_mutation_records"] >= 0
    assert stats["input_samples"] >= stats["output_samples"] >= 0


# ---------------------------------------------------------------------------
# Full collation
# ---------------------------------------------------------------------------


@pytest.mark.snakemake_integration
def test_full_atlas_collation(workflow_dir: Path) -> None:
    """Both studies → atlas.germline_unfiltered.tsv + dropout stats."""
    result = _run_snakemake(workflow_dir, "prepared/atlas.germline_unfiltered.tsv")
    assert result.returncode == 0

    atlas = workflow_dir / "prepared" / "atlas.germline_unfiltered.tsv"
    dropout_json = workflow_dir / "prepared" / "collate_dropout.json"

    assert atlas.exists()
    assert dropout_json.exists()

    df = pd.read_csv(atlas, sep="\t")
    assert {"contig", "start", "ref", "alt", "sample", "study", "oncotree"}.issubset(df.columns)
    assert set(df["study"].unique()).issubset({"AACR_genie", "REBC"})

    with open(dropout_json) as f:
        dropout = json.load(f)
    assert "unknown_mutation_records" in dropout
    assert "samples_missing_oncotree" in dropout
    assert "uncovered_unique_variants" in dropout
