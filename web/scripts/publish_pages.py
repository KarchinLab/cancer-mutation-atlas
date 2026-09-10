"""Assemble a Cloudflare Pages deploy directory for the CMA locus browser.

Pages cannot run the R2 routing Worker, so the deploy directory replicates its
layout with two static config files:

- ``_headers``  cache rules: /version/* immutable, versions.json short TTL
- ``_redirects`` one 200-rewrite: / → the current latest version's page

Usage (from web/, after building artifacts per docs/web-deployment.md steps 1–3):

    uv run python publish_pages.py \
        --version 2026.09.09 \
        --bundle /export/staging          # dir with locus_browser.html,
                                          # provenance.json, web_data/
        --pages-dir dist                  # assembled deploy root

Then deploy:

    npx wrangler pages deploy dist --project-name cma-web

The script hardlinks artifact files (no data copy), updates versions.json
(merging entries from an existing dist/ manifest if present), and rewrites
_redirects to point / at the new latest. Re-running for a new version never
touches previous versions' files, so old URLs stay immutable.
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

HEADERS = """/version/*
  Cache-Control: public, max-age=31536000, immutable

/versions.json
  Cache-Control: public, max-age=300

/provenance.json
  Cache-Control: public, max-age=300
"""

REDIRECT = "/ /version/{latest}/locus_browser.html 200\n"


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


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--version", required=True, help="version id, e.g. 2026.09.09")
    ap.add_argument("--bundle", required=True, type=Path,
                    help="staging dir: locus_browser.html, provenance.json, web_data/")
    ap.add_argument("--pages-dir", type=Path, default=Path("dist"))
    args = ap.parse_args(argv)

    bundle = args.bundle
    for required in ("locus_browser.html", "web_data/meta.json"):
        if not (bundle / required).is_file():
            print(f"error: {bundle / required} missing — is --bundle the staging dir?", file=sys.stderr)
            return 1

    version_dir = args.pages_dir / "version" / args.version
    version_dir.mkdir(parents=True, exist_ok=True)

    # page + provenance
    (version_dir / "locus_browser.html").write_bytes((bundle / "locus_browser.html").read_bytes())
    if (bundle / "provenance.json").is_file():
        (version_dir / "provenance.json").write_bytes((bundle / "provenance.json").read_bytes())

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
    (args.pages_dir / "_redirects").write_text(REDIRECT.format(latest=args.version))

    print(f"assembled {args.pages_dir} (latest={args.version}, {len(manifest['versions'])} versions)")
    print(f"deploy: npx wrangler pages deploy {args.pages_dir} --project-name cma-web")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
