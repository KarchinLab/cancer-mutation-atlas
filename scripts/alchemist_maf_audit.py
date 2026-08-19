#!/usr/bin/env python3
"""Classify every ALCHEMIST MAF the pipeline opens, and say which of the
problem files are recoverable.

`alchemist_mutations` (workflow/rules/ALCHEMIST.smk) buckets a file it cannot
turn into rows as one of `files_missing` / `files_error` / `files_empty` in
mutations_drop_counts.json.  Those counts say how many files fell out, not
whether the files themselves are fine — which is the question CMA-68 asks:
include them if they are OK.  (Only the first two reach the report, as
`maf_missing_from_disk` / `maf_read_error` sample warnings; an empty MAF is a
real zero, not a problem to flag.)

The three buckets have very different answers:

    empty_no_calls  the MAF is intact and simply has no variant rows.  A real
                    result; there is nothing to include.  Confirmed here by
                    checking the file's md5 against the GDC manifest, so
                    "empty" can be told apart from "truncated to a header".
    missing         never downloaded (or downloaded elsewhere).  Recoverable:
                    re-run the download, the calls come back.
    truncated       on disk but the gzip stream is short/corrupt, or the md5
                    disagrees with the manifest.  Recoverable the same way.
    schema_mismatch decompresses cleanly and has data rows, but is missing one
                    of the columns `alchemist_mutations` asks for by name.  The
                    file is fine; the pipeline's `usecols` is what rejected it.
                    Recoverable only by a code change, so it is called out
                    separately.

Two passes, so a 1,188-file study stays cheap: every file gets a streaming scan
that stops at its first data row, and only the files that fail that scan get the
expensive treatment (full decompress, md5, row count, header dump).

Usage:
    uv run python scripts/alchemist_maf_audit.py \\
        --metadata <base>/prepared/metadata/metadata.ALCHEMIST.txt \\
        --data-dir <base>/data/ALCHEMIST \\
        --manifest <base>/Manifests/gdc_manifest.ALCHEMIST_open.txt

--manifest is optional but recommended: without it, an intact empty MAF and one
truncated down to its header look identical.  Output is a summary plus one row
per problem file (a handful, in practice) and is safe to copy out of the data
environment -- GDC file ids, case submitter ids, byte counts, no variant data.
Add --out-json to also write the same content as JSON.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
import zlib
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import cast

import pandas as pd

#: The columns alchemist_mutations reads by name; a MAF missing any of them
#: raises inside its pd.read_csv and lands in files_error.
MAF_COLS = [
    "Chromosome", "Start_Position", "Reference_Allele",
    "Tumor_Seq_Allele2", "t_alt_count", "t_depth",
]

#: Verdict attached to each state: is there anything to include, and how.
VERDICTS = {
    "ok": "has calls -- already included",
    "empty_no_calls": "intact MAF with no variant rows -- a real result, nothing to include",
    "missing": "not on disk -- recoverable by re-downloading",
    "truncated": "corrupt or incomplete download -- recoverable by re-downloading",
    "schema_mismatch": "file is fine, the pipeline's column list rejected it -- needs a code fix",
    "read_error": "readable bytes but unparseable content -- needs a look",
}

#: States whose files carry calls the atlas is currently not getting.
RECOVERABLE = ("missing", "truncated", "schema_mismatch", "read_error")

#: Everything a short, corrupt, or unexpectedly-shaped MAF can raise on the way
#: through gzip, the utf-8 decoder, and pandas: gzip.BadGzipFile and pandas'
#: ParserError are OSError/ValueError subclasses, UnicodeDecodeError a ValueError.
_READ_FAILURES = (OSError, EOFError, ValueError, zlib.error)


@dataclass
class FileAudit:
    """One row of metadata.ALCHEMIST.txt, after inspection."""

    file_id: str
    file_name: str
    submitter_id: str
    state: str
    size_bytes: int | None = None
    expected_bytes: int | None = None
    md5_matches: bool | None = None
    data_rows: int | None = None
    missing_columns: list[str] = field(default_factory=list)
    detail: str = ""


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--metadata", required=True, type=Path,
                   help="prepared/metadata/metadata.ALCHEMIST.txt")
    p.add_argument("--data-dir", required=True, type=Path,
                   help="<base_dir>/data/ALCHEMIST (holds <file_id>/<file_name>)")
    p.add_argument("--manifest", type=Path, default=None,
                   help="<base_dir>/Manifests/gdc_manifest.ALCHEMIST_open.txt "
                        "(id/filename/md5/size/state; enables the md5 and size checks)")
    p.add_argument("--out-json", type=Path, default=None,
                   help="also write the summary and problem rows as JSON")
    return p.parse_args()


def scan_for_first_data_row(path: Path) -> tuple[bool, list[str], str | None]:
    """Stream the gzip until the first data row.

    Returns (has_data_row, header_columns, error).  Stops as soon as a data row
    is seen, so the common case never decompresses a whole MAF.  `error` is set
    only for a failure in the bytes read so far -- a stream that breaks later is
    caught by audit_problem_file's full read.
    """
    header: list[str] = []
    try:
        with gzip.open(path, "rt", newline="") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                if not header:
                    header = line.rstrip("\n").split("\t")
                    continue
                return True, header, None
    except _READ_FAILURES as e:
        return False, header, f"{type(e).__name__}: {e}"
    return False, header, None


def _md5(path: Path) -> str:
    # md5 because that is what the GDC manifest publishes, not for security.
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def audit_problem_file(audit: FileAudit, path: Path, expected: dict[str, str] | None) -> None:
    """Fill in `audit` for a file that produced no data row on the fast scan.

    Does the expensive work the fast pass skipped: full decompress, exact row
    count, header dump, and (when the manifest is available) md5 -- the only
    check that separates a genuinely empty MAF from one truncated to its header.
    """
    audit.size_bytes = path.stat().st_size
    if expected:
        audit.expected_bytes = int(expected["size"]) if expected.get("size") else None
        if expected.get("md5"):
            audit.md5_matches = _md5(path) == expected["md5"]

    header: list[str] = []
    rows = 0
    try:
        with gzip.open(path, "rt", newline="") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                if not header:
                    header = line.rstrip("\n").split("\t")
                    continue
                rows += 1
    except _READ_FAILURES as e:
        audit.state = "truncated"
        audit.detail = f"{type(e).__name__}: {e}"
        audit.data_rows = rows
        return

    audit.data_rows = rows
    audit.missing_columns = [c for c in MAF_COLS if c not in header]

    if audit.md5_matches is False:
        audit.state = "truncated"
        audit.detail = "md5 disagrees with the GDC manifest"
    elif not header:
        audit.state = "truncated"
        audit.detail = "no header line at all"
    elif audit.expected_bytes is not None and audit.size_bytes != audit.expected_bytes:
        audit.state = "truncated"
        audit.detail = f"{audit.size_bytes} bytes on disk, manifest says {audit.expected_bytes}"
    else:
        audit.state = "empty_no_calls"
        audit.detail = (
            "header present, zero variant rows"
            + (", md5 matches the manifest" if audit.md5_matches else "")
        )


def audit_readable_file(audit: FileAudit, path: Path, header: list[str]) -> None:
    """Classify a file that does have data rows.

    It still lands in files_error if `usecols` cannot find every column
    alchemist_mutations names, which is a pipeline problem rather than a file
    problem -- so reproduce that read exactly rather than trusting the header.
    """
    audit.missing_columns = [c for c in MAF_COLS if c not in header]
    if audit.missing_columns:
        audit.state = "schema_mismatch"
        audit.detail = "present in the MAF: " + ", ".join(c for c in MAF_COLS if c in header)
        return
    try:
        chunk = pd.read_csv(
            path, sep="\t", comment="#", compression="gzip",
            usecols=MAF_COLS, dtype=str, low_memory=False,
        )
    except _READ_FAILURES as e:
        audit.state = "read_error"
        audit.detail = f"{type(e).__name__}: {e}"
        return
    audit.state = "empty_no_calls" if chunk.empty else "ok"
    audit.data_rows = len(chunk)


def audit_one(file_id: str, file_name: str, submitter_id: str, data_dir: Path,
              expected: dict[str, str] | None) -> FileAudit:
    audit = FileAudit(file_id=file_id, file_name=file_name, submitter_id=submitter_id, state="ok")
    path = data_dir / file_id / file_name

    if not path.exists():
        audit.state = "missing"
        audit.detail = f"no file at {path}"
        if expected and expected.get("size"):
            audit.expected_bytes = int(expected["size"])
        return audit

    has_row, header, error = scan_for_first_data_row(path)
    if error is not None:
        audit.state = "truncated"
        audit.detail = error
        audit.size_bytes = path.stat().st_size
        if expected:
            audit.expected_bytes = int(expected["size"]) if expected.get("size") else None
            if expected.get("md5"):
                audit.md5_matches = _md5(path) == expected["md5"]
        return audit

    if has_row:
        audit_readable_file(audit, path, header)
    else:
        audit_problem_file(audit, path, expected)
    return audit


def load_manifest(path: Path) -> dict[str, dict[str, str]]:
    """id -> {md5, size} from a gdc_*_manifest.txt written by gdc_alchemist_maf_manifest.py."""
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    id_col = "id" if "id" in df.columns else "file_id"
    return {
        row[id_col]: {"md5": row.get("md5", ""), "size": row.get("size", "")}
        for row in df.to_dict("records")
    }


def report(audits: list[FileAudit], n_cases: int) -> dict[str, object]:
    by_state: dict[str, list[FileAudit]] = {}
    for a in audits:
        by_state.setdefault(a.state, []).append(a)

    print(f"ALCHEMIST MAF audit: {len(audits)} files, {n_cases} cases\n")
    print(f"{'state':<16}{'files':>7}  {'cases':>6}  verdict")
    for state in ("ok", "empty_no_calls", "missing", "truncated", "schema_mismatch", "read_error"):
        group = by_state.get(state, [])
        if not group:
            continue
        cases = len({a.submitter_id for a in group})
        print(f"{state:<16}{len(group):>7}  {cases:>6}  {VERDICTS[state]}")

    problems = [a for a in audits if a.state != "ok"]
    if problems:
        print("\nPer-file detail (every file that produced no usable rows):")
        for a in problems:
            size = "-" if a.size_bytes is None else f"{a.size_bytes:,}B"
            md5 = {True: "md5 ok", False: "md5 BAD", None: "md5 -"}[a.md5_matches]
            rows = "-" if a.data_rows is None else str(a.data_rows)
            print(f"  {a.file_id}  {a.submitter_id:<12} {a.state:<16} "
                  f"{size:>12} {md5:<8} rows={rows:<6} {a.detail}")
            if a.missing_columns:
                print(f"      missing columns: {', '.join(a.missing_columns)}")

    recoverable = [a for a in audits if a.state in RECOVERABLE]
    print()
    if not recoverable:
        print("Nothing to include: every file that yielded no rows is an intact, "
              "genuinely empty MAF.")
    else:
        cases = sorted({a.submitter_id for a in recoverable})
        print(f"{len(recoverable)} file(s) across {len(cases)} case(s) hold calls the atlas is "
              "not getting:")
        for state in RECOVERABLE:
            group = [a for a in recoverable if a.state == state]
            if not group:
                continue
            fix = ("re-run scripts/gdc_download/ALCHEMIST_open_run.sh (resumable, "
                   "md5-verified)" if state in ("missing", "truncated")
                   else "relax alchemist_mutations' usecols for these columns")
            print(f"  {len(group):>4} {state:<16} -> {fix}")
        print(f"  cases: {', '.join(cases)}")

    return {
        "files": len(audits),
        "cases": n_cases,
        "counts": {s: len(g) for s, g in sorted(by_state.items())},
        "problems": [asdict(a) for a in audits if a.state != "ok"],
    }


def main() -> int:
    args = parse_args()
    meta = pd.read_csv(args.metadata).drop_duplicates(subset="file_id")
    manifest = load_manifest(args.manifest) if args.manifest else {}

    audits = [
        audit_one(str(row["file_id"]), str(row["file_name"]), str(row["submitter_id"]),
                  args.data_dir, manifest.get(str(row["file_id"])))
        for row in meta.to_dict("records")
    ]

    summary = report(audits, cast(int, meta["submitter_id"].nunique()))
    if args.out_json:
        args.out_json.write_text(json.dumps(summary, indent=2) + "\n")
        print(f"\nWrote {args.out_json}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
