"""Finalize a web release after exporting directly into version/<id>/data/.

From the repo root:
    uv run python web/scripts/publish_pages.py --version 2026.09.09 \
        --pages-dir workflow/prepared/website --prepared-dir workflow/prepared \
        --source-db workflow/prepared/cma.sqlite

Copies HTML and downloads, writes provenance, and updates versions.json last.
Upload the resulting site directory separately with rclone.

To refresh only the site-root files (landing and studies pages, images, fonts,
sitemap.xml, robots.txt) from an existing versions.json, with no new version:
    uv run python web/scripts/publish_pages.py --pages-only \
        --pages-dir workflow/prepared/website
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

SITE_URL = "https://cancermutationatlas.org"

HEADERS = """/
  Cache-Control: public, max-age=300

/index.html
  Cache-Control: public, max-age=300

/fonts/*
  Cache-Control: public, max-age=86400

/images/*
  Cache-Control: public, max-age=86400

/favicon.ico
  Cache-Control: public, max-age=86400

/versions.json
  Cache-Control: public, max-age=300

/sitemap.xml
  Cache-Control: public, max-age=300

/robots.txt
  Cache-Control: public, max-age=300

/provenance.json
  Cache-Control: public, max-age=300

/version/*
  Cache-Control: public, max-age=31536000, immutable
"""

# Release files the landing page links to, published inside each version dir
# next to the locus browser page.
VERSION_EXTRAS = (
    "qc_report.html",
    "atlas.tsv",
    "atlas.oncotree.parquet",
    "atlas.study.parquet",
)


# Shared images that must never change once published: pages from older
# releases keep pointing at them. A new design gets a new name (-v2, ...)
# and a new entry here; never edit or remove an existing one.
PERMANENT_IMAGES = {
    "images/cma-logo-v1.png": "97257ad00413d497dbb3bbc69d3f77d2036b8c9a3ebba31c9e4cdc73599a6901",
}
# Copied into each version so its page renders the logo it shipped with.
VERSION_LOGO = "images/cma-logo-v1.png"


def link_tree(src: Path, dst: Path) -> int:
    """Hardlink every file under src into dst. Returns file count."""
    count = 0
    for p in src.rglob("*"):
        if p.is_symlink():
            print(f"warning: skipping symlink {p}", file=sys.stderr)
            continue
        if p.is_dir() or p.name == ".DS_Store":
            continue
        target = dst / p.relative_to(src)
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            target.unlink()
        try:
            os.link(p.resolve(), target)
        except OSError:  # cross-device: fall back to copy
            target.write_bytes(p.read_bytes())
        count += 1
    return count


def git_commit(repo: Path) -> str | None:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=repo, capture_output=True,
            text=True, timeout=10, check=True,
        ).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def make_provenance(version_dir: Path, version: str, source_db: Path) -> dict:
    """Build provenance.json from the exporter's meta.json (+ git + --source-db)."""
    meta = json.loads((version_dir / "data" / "meta.json").read_text())
    return {
        "version": version,
        "code": {
            "commit": git_commit(Path(__file__).resolve().parents[1]) or "unknown",
            "chunk_format": meta.get("format", 2),
        },
        "source_db": {
            "path": meta.get("source_db"),
            "sha256": sha256_file(source_db),
            "sha256_prefix": meta.get("source_sha_prefix"),
            "schema_version": meta.get("schema_version"),
            "allele_count": meta.get("allele_count"),
        },
        "built": meta.get("built"),
    }


def check_files(required_files: list[Path], web_dir: Path) -> bool:
    """Report missing inputs or edited permanent images; True when all is well."""
    required_files = required_files + [web_dir / name for name in PERMANENT_IMAGES]
    for required in required_files:
        if not required.is_file():
            print(f"error: {required} missing", file=sys.stderr)
            return False
    for name, expected in PERMANENT_IMAGES.items():
        actual = hashlib.sha256((web_dir / name).read_bytes()).hexdigest()
        if actual != expected:
            print(f"error: {web_dir / name} changed (sha256 {actual}); permanent images "
                  "must not change -- publish a new name instead", file=sys.stderr)
            return False
    return True


def write_site_root(pages_dir: Path, web_dir: Path, manifest: dict) -> None:
    """Write the mutable site-root files: pages, assets, sitemap, robots.txt."""
    (pages_dir / "_headers").write_text(HEADERS)

    # landing page + fonts at the site root (mutable across deploys)
    (pages_dir / "index.html").write_bytes((web_dir / "index.html").read_bytes())
    shutil.copyfile(web_dir / "studies.html", pages_dir / "studies.html")
    shutil.copyfile(web_dir / "favicon.ico", pages_dir / "favicon.ico")
    fonts_src = web_dir / "fonts"
    if fonts_src.is_dir():
        n = link_tree(fonts_src, pages_dir / "fonts")
        print(f"linked {n} font files into {pages_dir / 'fonts'}")
    images_src = web_dir / "images"
    if images_src.is_dir():
        n = link_tree(images_src, pages_dir / "images")
        print(f"linked {n} image files into {pages_dir / 'images'}")

    # List human-facing pages, using the same browser URL as the landing page.
    # Do not invent lastmod dates from the data export's build time.
    urlset = ET.Element("urlset", xmlns="http://www.sitemaps.org/schemas/sitemap/0.9")
    urls = [f"{SITE_URL}/"]
    for version in sorted({v["id"] for v in manifest["versions"]}):
        urls.extend(f"{SITE_URL}/version/{version}/{page}" for page in
                    ("locus_browser.html", "qc_report.html"))
    for url in urls:
        ET.SubElement(ET.SubElement(urlset, "url"), "loc").text = url
    sitemap_path = pages_dir / "sitemap.xml"
    sitemap_tmp = sitemap_path.with_suffix(".xml.tmp")
    ET.ElementTree(urlset).write(sitemap_tmp, encoding="utf-8", xml_declaration=True)
    sitemap_tmp.replace(sitemap_path)
    (pages_dir / "robots.txt").write_text(
        f"User-agent: *\nAllow: /\n\nSitemap: {SITE_URL}/sitemap.xml\n", encoding="utf-8"
    )


ROOT_PAGES = ("index.html", "studies.html", "favicon.ico",
              "images/opencravat-cma-selection.png")


def pages_only(pages_dir: Path, web_dir: Path) -> int:
    """Refresh the site root from the existing manifest; never touches version/."""
    manifest_path = pages_dir / "versions.json"
    if not check_files([manifest_path, *(web_dir / n for n in ROOT_PAGES)], web_dir):
        return 1
    manifest = json.loads(manifest_path.read_text())
    write_site_root(pages_dir, web_dir, manifest)
    print(f"refreshed site root in {pages_dir} (latest={manifest.get('latest')}, "
          f"{len(manifest['versions'])} versions; no new version)")
    print(f"publish: rclone copy {pages_dir} <r2-remote>:<bucket> --transfers 32")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pages-only", action="store_true",
                    help="refresh only the site-root files from the existing "
                         "versions.json; needs just --pages-dir")
    ap.add_argument("--version", help="version id, e.g. 2026.09.09")
    ap.add_argument("--prepared-dir", type=Path,
                    help="workflow outputs: qc_report.html, atlas.tsv, and parquets")
    ap.add_argument("--pages-dir", type=Path, default=Path("dist"))
    ap.add_argument("--source-db", type=Path,
                    help="cma.sqlite to hash into provenance.json's "
                         "source_db.sha256 (one streaming pass)")
    args = ap.parse_args(argv)

    web_dir = Path(__file__).resolve().parents[1]
    release_args = ("version", "prepared_dir", "source_db")
    if args.pages_only:
        if any(getattr(args, a) is not None for a in release_args):
            ap.error("--pages-only takes only --pages-dir")
        return pages_only(args.pages_dir, web_dir)
    missing = [f"--{a.replace('_', '-')}" for a in release_args if getattr(args, a) is None]
    if missing:
        ap.error(f"required for a release: {', '.join(missing)}")

    version_dir = args.pages_dir / "version" / args.version
    required_files = [version_dir / "data/meta.json", args.source_db,
                      web_dir / "locus_browser.html",
                      *(web_dir / n for n in ROOT_PAGES)]
    required_files.extend(args.prepared_dir / name for name in VERSION_EXTRAS)
    if not check_files(required_files, web_dir):
        return 1

    shutil.copyfile(web_dir / "locus_browser.html", version_dir / "locus_browser.html")
    (version_dir / VERSION_LOGO).parent.mkdir(exist_ok=True)
    shutil.copyfile(web_dir / VERSION_LOGO, version_dir / VERSION_LOGO)
    for name in VERSION_EXTRAS:
        shutil.copyfile(args.prepared_dir / name, version_dir / name)
    # Older reports have no hotspot supplements. Copy them when available.
    for name in ("hotspot_sites.tsv", "hotspot_variants.tsv"):
        if (args.prepared_dir / name).is_file():
            shutil.copyfile(args.prepared_dir / name, version_dir / name)
    prov = make_provenance(version_dir, args.version, args.source_db)
    (version_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")

    # manifest: merge with any existing dist manifest
    manifest_path = args.pages_dir / "versions.json"
    manifest = {"latest": args.version, "versions": []}
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text())
    meta = json.loads((version_dir / "data" / "meta.json").read_text())
    entry = {
        "id": args.version,
        "url": f"/version/{args.version}/",
        "built": meta.get("built"),
        "code_commit": meta.get("exporter_commit", "unknown"),
        "source_sha": meta.get("source_sha_prefix"),
        "allele_count": meta.get("allele_count"),
    }
    manifest["versions"] = [v for v in manifest.get("versions", []) if v.get("id") != args.version]
    manifest["versions"].append(entry)
    manifest["latest"] = args.version

    write_site_root(args.pages_dir, web_dir, manifest)

    # Advertise the release only after all files are ready.
    manifest_tmp = manifest_path.with_suffix(".json.tmp")
    manifest_tmp.write_text(json.dumps(manifest, indent=2) + "\n")
    manifest_tmp.replace(manifest_path)

    print(f"assembled {args.pages_dir} (latest={args.version}, {len(manifest['versions'])} versions)")
    print(f"publish: rclone copy {args.pages_dir} <r2-remote>:<bucket> --transfers 32")
    print(f"preview: python3 -m http.server 8642 --directory {args.pages_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
