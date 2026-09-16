"""Assemble a static deploy directory matching the production site layout.

Production is R2 + routing Worker (web/worker/, see docs/web-deployment.md).
This script assembles the same URL tree as a plain static directory, for local
preview of exactly what production serves (and as an emergency static-host
fallback):

- index.html + fonts/   landing page, copied to the root on every run
- version/<id>/…        immutable version bundles
- versions.json         merged manifest (single source of truth for "latest")
- _headers              cache rules, mirroring the Worker's Cache-Control

Usage (from web/, after building artifacts per docs/web-deployment.md steps 1–3):

    uv run python publish_pages.py \
        --version 2026.09.09 \
        --bundle /export/staging          # dir with locus_browser.html,
                                          # provenance.json, web_data/,
                                          # qc_report.html, atlas.tsv, parquets
        --pages-dir dist                  # assembled deploy root

Then publish (single upload; rclone copies only new/changed files — see
docs/web-deployment.md runbook):

    rclone copy dist <r2-remote>:<bucket> --transfers 32

Or preview locally:

    python3 -m http.server 8642 --directory dist

The script hardlinks artifact files (no data copy), auto-generates
provenance.json from the exporter's meta.json unless the bundle provides one,
links the release files (qc_report.html, atlas.tsv, the parquets) into the
version dir, copies the landing page + web/fonts/ to the root, and merges the
new version into versions.json. Re-running for a new version never touches
previous versions' files, so old URLs stay immutable.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

HEADERS = """/
  Cache-Control: public, max-age=300

/index.html
  Cache-Control: public, max-age=300

/fonts/*
  Cache-Control: public, max-age=86400

/versions.json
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
            target.hardlink_to(p.resolve())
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


def make_provenance(bundle: Path, version: str, source_db: Path | None) -> dict:
    """Build provenance.json from the exporter's meta.json (+ git + --source-db)."""
    meta = json.loads((bundle / "web_data" / "meta.json").read_text())
    return {
        "version": version,
        "code": {
            "commit": git_commit(Path(__file__).resolve().parents[1]) or "unknown",
            "chunk_format": meta.get("format", 2),
        },
        "source_db": {
            "path": meta.get("source_db"),
            "sha256": sha256_file(source_db) if source_db else None,
            "sha256_prefix": meta.get("source_sha_prefix"),
            "schema_version": meta.get("schema_version"),
            "allele_count": meta.get("allele_count"),
        },
        "built": meta.get("built"),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--version", required=True, help="version id, e.g. 2026.09.09")
    ap.add_argument("--bundle", required=True, type=Path,
                    help="staging dir: locus_browser.html, provenance.json, web_data/")
    ap.add_argument("--pages-dir", type=Path, default=Path("dist"))
    ap.add_argument("--source-db", type=Path, default=None,
                    help="cma.sqlite to hash into provenance.json's "
                         "source_db.sha256 (one streaming pass; omitted = null)")
    args = ap.parse_args(argv)

    bundle = args.bundle
    for required in ("locus_browser.html", "web_data/meta.json"):
        if not (bundle / required).is_file():
            print(f"error: {bundle / required} missing — is --bundle the staging dir?", file=sys.stderr)
            return 1

    version_dir = args.pages_dir / "version" / args.version
    version_dir.mkdir(parents=True, exist_ok=True)

    # page + provenance (a bundle-provided provenance.json overrides the
    # auto-generated one)
    (version_dir / "locus_browser.html").write_bytes((bundle / "locus_browser.html").read_bytes())
    prov_src = bundle / "provenance.json"
    if prov_src.is_file():
        (version_dir / "provenance.json").write_bytes(prov_src.read_bytes())
    else:
        prov = make_provenance(bundle, args.version, args.source_db)
        if prov["source_db"]["sha256"] is None:
            print("note: provenance.json auto-generated without full source-DB "
                  "sha256 (pass --source-db <cma.sqlite> to include it)", file=sys.stderr)
        (version_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")

    # release files linked from the landing page (absent in early bundles)
    for name in VERSION_EXTRAS:
        p = bundle / name
        if p.is_file():
            (version_dir / name).write_bytes(p.read_bytes())
        else:
            print(f"note: {name} not in bundle; skipping", file=sys.stderr)

    # artifacts (hardlinked)
    n = link_tree(bundle / "web_data", version_dir / "data")
    print(f"linked {n} artifact files into {version_dir / 'data'}")

    # manifest: merge with any existing dist manifest
    manifest_path = args.pages_dir / "versions.json"
    manifest = {"latest": args.version, "versions": []}
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text())
        except json.JSONDecodeError:
            print("warning: existing versions.json unparseable; recreating", file=sys.stderr)
    meta = json.loads((bundle / "web_data" / "meta.json").read_text())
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
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    (args.pages_dir / "_headers").write_text(HEADERS)

    # landing page + fonts at the site root (mutable across deploys)
    web_dir = Path(__file__).resolve().parents[1]
    index_src = web_dir / "index.html"
    if index_src.is_file():
        (args.pages_dir / "index.html").write_bytes(index_src.read_bytes())
        fonts_src = web_dir / "fonts"
        if fonts_src.is_dir():
            n = link_tree(fonts_src, args.pages_dir / "fonts")
            print(f"linked {n} font files into {args.pages_dir / 'fonts'}")
    else:
        print("warning: web/index.html missing; site root will 404", file=sys.stderr)

    print(f"assembled {args.pages_dir} (latest={args.version}, {len(manifest['versions'])} versions)")
    print(f"publish: rclone copy {args.pages_dir} <r2-remote>:<bucket> --transfers 32")
    print(f"preview: python3 -m http.server 8642 --directory {args.pages_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
