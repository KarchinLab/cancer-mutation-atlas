"""Exercise export compatibility and the optional local release target."""

import datetime
import errno
import hashlib
import importlib.util
import json
import shutil
import sqlite3
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("cross_device", [False, True])
def test_publish_without_path_hardlink_to(tmp_path, monkeypatch, cross_device):
    spec = importlib.util.spec_from_file_location(
        "publish_pages", REPO / "web/scripts/publish_pages.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.delattr(Path, "hardlink_to", raising=False)
    if cross_device:

        def fail_link(*args, **kwargs):
            raise OSError(errno.EXDEV, "Cross-device link")

        monkeypatch.setattr(module.os, "link", fail_link)
    source = tmp_path / "source"
    source.mkdir()
    (source / "meta.json").write_text('{"format":2}')
    target = tmp_path / "target"
    for _ in range(2):
        assert module.link_tree(source, target) == 1
        assert (target / "meta.json").read_bytes() == (source / "meta.json").read_bytes()
        assert (target / "meta.json").samefile(source / "meta.json") is not cross_device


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


def test_finalize_failure_preserves_manifest_and_export(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location(
        "publish_pages", REPO / "web/scripts/publish_pages.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    site = tmp_path / "site"
    data = site / "version/2026.09.09/data"
    data.mkdir(parents=True)
    meta = data / "meta.json"
    meta.write_text('{"format":2}')
    original_inode = meta.stat().st_ino
    manifest = site / "versions.json"
    original_manifest = '{"latest":"old","versions":[{"id":"old"}]}'
    manifest.write_text(original_manifest)
    prepared = tmp_path / "prepared"
    prepared.mkdir()
    for name in module.VERSION_EXTRAS:
        (prepared / name).write_text("fixture")
    database = prepared / "cma.sqlite"
    make_database(database)
    command = [
        "--version",
        "2026.09.09",
        "--pages-dir",
        str(site),
        "--prepared-dir",
        str(prepared),
        "--source-db",
        str(database),
    ]
    original_link_tree = module.link_tree

    def fail_fonts(*args):
        raise OSError("simulated font copy failure")

    monkeypatch.setattr(module, "link_tree", fail_fonts)
    with pytest.raises(OSError, match="font copy failure"):
        module.main(command)
    assert manifest.read_text() == original_manifest
    monkeypatch.setattr(module, "link_tree", original_link_tree)
    assert module.main(command) == 0
    assert json.loads(manifest.read_text())["latest"] == "2026.09.09"
    assert (site / "studies.html").read_bytes() == (REPO / "web/studies.html").read_bytes()
    assert (site / "images/opencravat-cma-selection.png").read_bytes() == (
        REPO / "web/images/opencravat-cma-selection.png"
    ).read_bytes()
    logo = (REPO / "web/images/cma-logo-v1.png").read_bytes()
    assert (site / "images/cma-logo-v1.png").read_bytes() == logo
    version_logo = site / "version/2026.09.09/images/cma-logo-v1.png"
    assert version_logo.read_bytes() == logo
    assert not version_logo.samefile(REPO / "web/images/cma-logo-v1.png")
    assert (site / "favicon.ico").read_bytes() == (REPO / "web/favicon.ico").read_bytes()
    assert meta.stat().st_ino == original_inode
    assert meta.read_text() == '{"format":2}'

    # a permanent image whose bytes no longer match its pin blocks the release
    monkeypatch.setitem(module.PERMANENT_IMAGES, "images/cma-logo-v1.png", "0" * 64)
    assert module.main(command) == 1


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
    for name in ("qc_report.html", "atlas.tsv", "atlas.oncotree.parquet", "atlas.study.parquet",
                 "hotspot_sites.tsv", "hotspot_variants.tsv"):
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
        assert (prepared / "website/studies.html").read_bytes() == (
            REPO / "web/studies.html"
        ).read_bytes()
        assert (release / "qc_report.html").read_text() == "fixture\n"
        assert (release / "hotspot_sites.tsv").read_text() == "fixture\n"
        assert (release / "hotspot_variants.tsv").read_text() == "fixture\n"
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
    assert not (prepared / "webstage").exists()
    site = prepared / "website"
    root = ET.parse(site / "sitemap.xml").getroot()
    ns = "{http://www.sitemaps.org/schemas/sitemap/0.9}"
    assert root.tag == f"{ns}urlset"
    assert [loc.text for loc in root.findall(f"{ns}url/{ns}loc")] == [
        "https://cancermutationatlas.org/",
        "https://cancermutationatlas.org/version/2026.09.09/locus_browser.html",
        "https://cancermutationatlas.org/version/2026.09.09/qc_report.html",
        "https://cancermutationatlas.org/version/2026.09.09-2/locus_browser.html",
        "https://cancermutationatlas.org/version/2026.09.09-2/qc_report.html",
    ]
    assert (site / "robots.txt").read_text() == (
        "User-agent: *\nAllow: /\n\n"
        "Sitemap: https://cancermutationatlas.org/sitemap.xml\n"
    )


def test_pages_only_refreshes_root_without_new_version(tmp_path, capsys):
    spec = importlib.util.spec_from_file_location(
        "publish_pages", REPO / "web/scripts/publish_pages.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    site = tmp_path / "site"
    site.mkdir()
    assert module.main(["--pages-only", "--pages-dir", str(site)]) == 1
    assert "versions.json missing" in capsys.readouterr().err

    manifest = site / "versions.json"
    manifest_text = '{"latest":"b","versions":[{"id":"a"},{"id":"b"}]}'
    manifest.write_text(manifest_text)
    old_page = site / "version/b/locus_browser.html"
    old_page.parent.mkdir(parents=True)
    old_page.write_text("published")

    assert module.main(["--pages-only", "--pages-dir", str(site)]) == 0
    assert manifest.read_text() == manifest_text
    assert old_page.read_text() == "published"
    assert sorted(p.name for p in (site / "version").iterdir()) == ["b"]
    for page in ("index.html", "studies.html"):
        assert (site / page).read_bytes() == (REPO / "web" / page).read_bytes()
    locs = [e.text for e in ET.parse(site / "sitemap.xml").iter() if e.tag.endswith("loc")]
    assert "https://cancermutationatlas.org/version/a/locus_browser.html" in locs
    assert "Sitemap: https://cancermutationatlas.org/sitemap.xml" in (
        site / "robots.txt"
    ).read_text()

    with pytest.raises(SystemExit):
        module.main(["--pages-only", "--pages-dir", str(site), "--version", "c"])
    with pytest.raises(SystemExit):
        module.main(["--pages-dir", str(site)])
