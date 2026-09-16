"""Exercise export compatibility and the optional local release target."""

import datetime
import hashlib
import importlib.util
import json
import shutil
import sqlite3
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[1]


def make_database(path):
    with sqlite3.connect(path) as db:
        db.executescript("""
            CREATE TABLE allele (allele_id INTEGER, chromosome TEXT, position INTEGER,
                                 ref TEXT, alt TEXT, hugo TEXT, protein_change TEXT);
            CREATE TABLE variant_count (allele_id INTEGER, oncotree_code TEXT, count INTEGER);
            CREATE TABLE coverage (chromosome TEXT, start INTEGER, end INTEGER, counts_id INTEGER);
            CREATE TABLE coverage_counts (counts_id INTEGER, direct_counts TEXT);
            INSERT INTO allele VALUES (1, 'chr7', 100, 'A', 'T', 'BRAF', 'p.X');
            INSERT INTO variant_count VALUES (1, 'LUAD', 2);
            INSERT INTO coverage VALUES ('chr7', 0, 200, 1);
            INSERT INTO coverage_counts VALUES (1, '{"LUAD":10}');
        """)


def test_export_without_datetime_utc(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("export_web", REPO / "scripts/export_web_loci.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    # Model the datetime API available on Python 3.9/3.10.
    monkeypatch.setattr(
        module,
        "dt",
        SimpleNamespace(
            datetime=datetime.datetime,
            timezone=datetime.timezone,
        ),
    )
    database = tmp_path / "cma.sqlite"
    make_database(database)
    module.export(database, tmp_path / "data", 500, 1000, None)
    meta = json.loads((tmp_path / "data/meta.json").read_text())
    assert datetime.datetime.fromisoformat(meta["built"]).utcoffset() == datetime.timedelta(0)
    assert meta["allele_count"] == 1


@pytest.mark.skipif(not shutil.which("snakemake"), reason="requires workflow extra")
def test_web_release_target(tmp_path):
    prepared = tmp_path / "prepared"
    prepared.mkdir()
    database = prepared / "cma.sqlite"
    make_database(database)
    for name in ("qc_report.html", "atlas.tsv", "atlas.oncotree.parquet", "atlas.study.parquet"):
        (prepared / name).write_text("fixture\n")
    shutil.copyfile(REPO / "workflow/config.yaml", tmp_path / "config.yaml")
    command = [
        "snakemake",
        "--snakefile",
        str(REPO / "workflow/Snakefile"),
        "--directory",
        str(tmp_path),
        "--cores",
        "1",
        "web_release",
        "--allowed-rules",
        "web_release",
        "web_export",
        "web_assemble",
    ]
    missing = subprocess.run(command, capture_output=True, text=True, check=False)
    assert missing.returncode != 0
    assert "web_release requires --config web_version" in missing.stdout + missing.stderr
    for version in ("2026.09.09", "2026.09.09-2"):
        result = subprocess.run(
            command + ["--config", f"web_version={version}"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        release = prepared / "website/version" / version
        assert (release / "locus_browser.html").read_bytes() == (
            REPO / "web/locus_browser.html"
        ).read_bytes()
        assert (release / "qc_report.html").read_text() == "fixture\n"
        assert (release / "data/chunks/chr7/00000.json").is_file()
        assert (release / "data/search/BR.json").is_file()
        provenance = json.loads((release / "provenance.json").read_text())
        assert (
            provenance["source_db"]["sha256"] == hashlib.sha256(database.read_bytes()).hexdigest()
        )
    manifest = json.loads((prepared / "website/versions.json").read_text())
    assert manifest["latest"] == "2026.09.09-2"
    assert len(manifest["versions"]) == 2
    assert (prepared / "website/version/2026.09.09/data/meta.json").is_file()
