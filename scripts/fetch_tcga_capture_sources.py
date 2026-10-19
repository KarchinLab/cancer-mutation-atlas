#!/usr/bin/env python3
"""
Download every source file the TCGA capture-panel builder needs, for a host
without internet access.

prepare_tcga_capture_kits.py (rule tcga_capture_kit_beds) looks for these in
config tcga_capture_source_dir (default <base_dir>/data/TCGA_capture_kits) before
downloading.  Run this on a networked machine, then copy the directory over.  Each
file is md5-checked; files already present and correct are kept.

The two Roche SeqCap EZ files cannot be downloaded (obtained privately); copy them
into the same directory by hand -- this script checks them if present.  UCSC's
hg18ToHg38 chain goes in tools/ (workflow/bootstrap_tools.sh installs it).

Usage:
    uv run scripts/fetch_tcga_capture_sources.py <dir>
"""

import hashlib
import importlib.util
import sys
from pathlib import Path

_SPEC = importlib.util.spec_from_file_location(
    "prepare_tcga_capture_kits", Path(__file__).with_name("prepare_tcga_capture_kits.py"))
assert _SPEC and _SPEC.loader
prep = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(prep)


def main() -> None:
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for name, (url, md5) in prep.SOURCES.items():
        dest = out / name
        if dest.exists() and hashlib.md5(dest.read_bytes()).hexdigest() == md5:
            print(f"  ok        {dest}", file=sys.stderr)
            continue
        if url is None:
            print(f"  MANUAL    {dest}  (not downloadable; copy it here, md5 {md5})", file=sys.stderr)
            continue
        prep.download(url, dest)
        got = hashlib.md5(dest.read_bytes()).hexdigest()
        if got != md5:
            sys.exit(f"ERROR: md5 mismatch for {dest}: got {got}, expected {md5}")
        print(f"  fetched   {dest}  (md5 {md5})", file=sys.stderr)


if __name__ == "__main__":
    main()
