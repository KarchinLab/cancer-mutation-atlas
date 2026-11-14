"""Finalize a web release after exporting directly into version/<id>/data/.

From the repo root:
    uv run python web/scripts/publish_pages.py --version 2026.09.09 \
        --pages-dir workflow/prepared/website --prepared-dir workflow/prepared \
        --source-db workflow/prepared/cma.sqlite

Copies HTML and downloads, writes provenance, and updates versions.json last.
Upload the resulting site directory separately with rclone.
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


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--version", required=True, help="version id, e.g. 2026.09.09")
    ap.add_argument("--prepared-dir", required=True, type=Path,
                    help="workflow outputs: qc_report.html, atlas.tsv, and parquets")
    ap.add_argument("--pages-dir", type=Path, default=Path("dist"))
    ap.add_argument("--source-db", type=Path, required=True,
                    help="cma.sqlite to hash into provenance.json's "
                         "source_db.sha256 (one streaming pass)")
    args = ap.parse_args(argv)

    version_dir = args.pages_dir / "version" / args.version
    web_dir = Path(__file__).resolve().parents[1]
    required_files = [version_dir / "data/meta.json", args.source_db,
                      web_dir / "locus_browser.html", web_dir / "index.html",
                      web_dir / "studies.html",
                      web_dir / "images/opencravat-cma-selection.png",
                      web_dir / "favicon.ico"]
    required_files.extend(web_dir / name for name in PERMANENT_IMAGES)
    required_files.extend(args.prepared_dir / name for name in VERSION_EXTRAS)
    for required in required_files:
        if not required.is_file():
            print(f"error: {required} missing", file=sys.stderr)
            return 1
    for name, expected in PERMANENT_IMAGES.items():
        actual = hashlib.sha256((web_dir / name).read_bytes()).hexdigest()
        if actual != expected:
            print(f"error: {web_dir / name} changed (sha256 {actual}); permanent images "
                  "must not change -- publish a new name instead", file=sys.stderr)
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

    (args.pages_dir / "_headers").write_text(HEADERS)

    # landing page + fonts at the site root (mutable across deploys)
    index_src = web_dir / "index.html"
    if index_src.is_file():
        (args.pages_dir / "index.html").write_bytes(index_src.read_bytes())
        shutil.copyfile(web_dir / "studies.html", args.pages_dir / "studies.html")
        shutil.copyfile(web_dir / "favicon.ico", args.pages_dir / "favicon.ico")
        fonts_src = web_dir / "fonts"
        if fonts_src.is_dir():
            n = link_tree(fonts_src, args.pages_dir / "fonts")
            print(f"linked {n} font files into {args.pages_dir / 'fonts'}")
        images_src = web_dir / "images"
        if images_src.is_dir():
            n = link_tree(images_src, args.pages_dir / "images")
            print(f"linked {n} image files into {args.pages_dir / 'images'}")
    else:
        print("warning: web/index.html missing; site root will 404", file=sys.stderr)

    # List human-facing pages, using the same browser URL as the landing page.
    # Do not invent lastmod dates from the data export's build time.
    urlset = ET.Element("urlset", xmlns="http://www.sitemaps.org/schemas/sitemap/0.9")
    urls = [f"{SITE_URL}/"]
    for version in sorted({v["id"] for v in manifest["versions"]}):
        urls.extend(f"{SITE_URL}/version/{version}/{page}" for page in
                    ("locus_browser.html", "qc_report.html"))
    for url in urls:
        ET.SubElement(ET.SubElement(urlset, "url"), "loc").text = url
    sitemap_path = args.pages_dir / "sitemap.xml"
    sitemap_tmp = sitemap_path.with_suffix(".xml.tmp")
    ET.ElementTree(urlset).write(sitemap_tmp, encoding="utf-8", xml_declaration=True)
    sitemap_tmp.replace(sitemap_path)
    (args.pages_dir / "robots.txt").write_text(
        f"User-agent: *\nAllow: /\n\nSitemap: {SITE_URL}/sitemap.xml\n", encoding="utf-8"
    )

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
