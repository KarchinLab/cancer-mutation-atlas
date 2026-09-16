"""Export cma.sqlite loci into static JSON artifacts for the CMA locus browser (format 2).

Reads the aggregate SQLite database produced by ``cma build-opencravat-db`` and
writes, under an output directory (default ``web/data``):

- ``meta.json``               build info + per-chromosome chunk ranges
                              (binary-searchable client side). Chunk index
                              spans are patched to tile each chromosome so
                              every position resolves to exactly one chunk.
- ``top_variants.json``       the most prevalent alleles, dictionary-encoded,
                              one fetch for the dropdown
- ``search/<p1><p2>.json``    gene prefix files: canonical symbol → contig and
                              allele span, for two-character gene search
- ``chunks/<chr>/<n>.json``   count/coverage chunks, dictionary encoded:

    {
      "span": [firstPos, lastPos],          // 1-based, inclusive
      "codes": ["ACC", "AML", ...],         // chunk-local OncoTree dictionary
      "maps":  [ [[codeIdx, tested], ...], ... ],  // distinct tested maps
      "tested": [[bedStart, bedEnd, mapIdx], ...], // half-open coverage runs
      "alleles": [
        {"p": pos, "r": ref, "a": alt, "g": hugo, "pr": proteinChange,
         "v": [[codeIdx, variantCount], ...]}
      ]
    }

  Denominators resolve positionally: ``tested_at(pos)`` = binary search of
  ``tested`` for the run containing ``pos - 1`` (BED convention, matching
  ``opencravat.py::_coverage_at``). The last run of a chunk is clipped to the
  next chunk's first position so runs tile the indexed span.

Only aggregate counts are exported — no per-sample rows, sample IDs, or VAFs.

Usage:
    uv run python scripts/export_web_loci.py /path/to/cma.sqlite \
        --out web/data --top 500 --chunk-size 1000
"""

from __future__ import annotations

import argparse
import contextlib
import datetime as dt
import hashlib
import json
import sqlite3
import sys
from collections.abc import Iterator
from pathlib import Path


def _file_sha_prefix(path: Path, prefix_bytes: int = 1 << 20) -> str:
    h = hashlib.sha256()
    h.update(str(path.stat().st_size).encode())
    with path.open("rb") as f:
        h.update(f.read(prefix_bytes))
    return h.hexdigest()[:16]


def _exporter_commit() -> str:
    """Git commit of the exporter checkout (provenance: artifacts ↔ code version)."""
    import os
    import subprocess

    if env := os.environ.get("CMA_EXPORT_COMMIT"):
        return env
    with contextlib.suppress(Exception):
        return (
            subprocess.run(
                ["git", "rev-parse", "HEAD"],
                capture_output=True,
                text=True,
                timeout=10,
                check=True,
            ).stdout.strip()
        )
    return "unknown"


def _iter_alleles(c: sqlite3.Connection) -> Iterator[tuple]:
    """Stream (chromosome, position, ref, alt, hugo, protein, allele_id) ordered by locus."""
    cur = c.execute(
        "SELECT chromosome, position, ref, alt, hugo, protein_change, allele_id "
        "FROM allele ORDER BY chromosome, position, allele_id"
    )
    while True:
        rows = cur.fetchmany(50_000)
        if not rows:
            return
        yield from rows


def _variant_counts(c: sqlite3.Connection, allele_ids: list[int]) -> dict[int, dict[str, int]]:
    """Numerator per allele: {allele_id: {oncotree_code: carrier_count}}."""
    out: dict[int, dict[str, int]] = {}
    for i in range(0, len(allele_ids), 2000):
        batch = allele_ids[i : i + 2000]
        placeholders = ",".join("?" * len(batch))
        for aid, code, count in c.execute(
            f"SELECT allele_id, oncotree_code, count FROM variant_count "
            f"WHERE allele_id IN ({placeholders})",
            batch,
        ):
            out.setdefault(aid, {})[code] = count
    return out


def _tested_at(c: sqlite3.Connection, chrom: str, position: int) -> dict[str, int]:
    """Random-access tested counts at a 1-based position (indexed SQL lookup)."""
    bed_position = position - 1
    row = c.execute(
        "SELECT coverage.end, coverage_counts.direct_counts FROM coverage "
        "JOIN coverage_counts USING(counts_id) "
        "WHERE coverage.chromosome=? AND coverage.start<=? "
        "ORDER BY coverage.start DESC LIMIT 1",
        (chrom, bed_position),
    ).fetchone()
    if row is None or row[0] <= bed_position:
        return {}
    return json.loads(row[1])


class Exporter:
    def __init__(
        self,
        c: sqlite3.Connection,
        out_dir: Path,
        chunk_size: int,
        known_codes: set[str] | None,
    ) -> None:
        self.c = c
        self.out_dir = out_dir
        self.chunk_size = chunk_size
        self.known_codes = known_codes
        self.index: dict[str, list[list]] = {}
        self.chunk_count = 0
        self.code_warnings = 0

        self.chunk: list[tuple] = []  # (chrom, pos, ref, alt, hugo, protein, allele_id)
        self.chunk_chrom: str | None = None

    # -- chunk accumulation --------------------------------------------------

    def add(self, chrom: str, pos: int, row: tuple) -> None:
        must_flush = self.chunk_chrom is not None and (
            chrom != self.chunk_chrom
            or (len(self.chunk) >= self.chunk_size and self.chunk[-1][1] != pos)
        )
        if must_flush:
            self.flush(next_first=pos if chrom == self.chunk_chrom else None)
        if not self.chunk:
            self.chunk_chrom = chrom
        self.chunk.append(row)

    def flush(self, next_first: int | None) -> None:
        """Write the current chunk to disk.

        ``next_first`` is the first 1-based position of the next chunk on the
        same chromosome (None at chromosome end); the final coverage run is
        clipped to ``next_first - 1`` so chunks tile the indexed span.
        """
        if not self.chunk or self.chunk_chrom is None:
            return
        chrom = self.chunk_chrom  # narrowed: a non-empty chunk always has its chromosome
        first, last = self.chunk[0][1], self.chunk[-1][1]

        counts = _variant_counts(self.c, [r[6] for r in self.chunk])

        codes: set[str] = set()
        for m in counts.values():
            codes.update(m)

        runs: list[list] = []  # [bedStart, bedEnd, {code: tested}]
        run_end_limit = (next_first - 1) if next_first is not None else last
        for start, end, direct in self.c.execute(
            "SELECT coverage.start, coverage.end, coverage_counts.direct_counts "
            "FROM coverage JOIN coverage_counts USING(counts_id) "
            "WHERE coverage.chromosome=? AND coverage.end>? AND coverage.start<? "
            "ORDER BY coverage.start",
            (chrom, first - 1, run_end_limit),
        ):
            tested = json.loads(direct)
            codes.update(tested)
            runs.append([max(start, first - 1), min(end, run_end_limit), tested])
        merged: list[list] = []
        for s, e, tested in runs:
            if merged and merged[-1][2] == tested and merged[-1][1] == s:
                merged[-1][1] = e
            else:
                merged.append([s, e, tested])

        codes_sorted = sorted(codes)
        code_idx = {code: i for i, code in enumerate(codes_sorted)}
        maps: list[list] = []
        map_key_idx: dict[str, int] = {}
        runs_out = []
        for s, e, tested in merged:
            key = json.dumps(sorted(tested.items()), separators=(",", ":"))
            if key not in map_key_idx:
                map_key_idx[key] = len(maps)
                maps.append([[code_idx[k], n] for k, n in sorted(tested.items())])
            runs_out.append([s, e, map_key_idx[key]])

        alleles = []
        for _chrom, pos, ref, alt, hugo, protein, aid in self.chunk:
            vc = counts.get(aid, {})
            if self.known_codes is not None and set(vc) - self.known_codes:
                self.code_warnings += 1
                if self.code_warnings <= 10:
                    unknown = sorted(set(vc) - self.known_codes)
                    print(
                        f"  WARNING: codes not in oncotree.json at {chrom}:{pos}: {unknown}",
                        file=sys.stderr,
                    )
            alleles.append(
                {
                    "p": pos,
                    "r": ref,
                    "a": alt,
                    "g": hugo,
                    "pr": protein,
                    "v": [[code_idx[k], n] for k, n in sorted(vc.items()) if n > 0],
                }
            )

        per_chrom = self.index.setdefault(chrom, [])
        rel = f"chunks/{chrom}/{len(per_chrom):05d}.json"
        per_chrom.append([first, last, rel])
        path = self.out_dir / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(
            json.dumps(
                {
                    "span": [first, last],
                    "codes": codes_sorted,
                    "maps": maps,
                    "tested": runs_out,
                    "alleles": alleles,
                },
                separators=(",", ":"),
            )
        )
        self.chunk_count += 1
        self.chunk = []
        self.chunk_chrom = None


def export(
    db_path: Path,
    out_dir: Path,
    top_n: int,
    chunk_size: int,
    oncotree_path: Path | None,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "chunks").mkdir(exist_ok=True)

    c = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    schema_version = c.execute("PRAGMA user_version").fetchone()[0]
    allele_total = c.execute("SELECT COUNT(*) FROM allele").fetchone()[0]

    known_codes: set[str] | None = None
    if oncotree_path and oncotree_path.is_file():
        tree = json.loads(oncotree_path.read_text())
        if isinstance(tree, dict):
            nodes = tree.get("nodes", tree)
            known_codes = set(nodes) if isinstance(nodes, dict) else {n["code"] for n in nodes}
        else:  # top-level list of node objects
            known_codes = {n["code"] for n in tree}

    # --- top variants (one fetch for the dropdown) -------------------------
    print(f"Selecting top {top_n} alleles by total carriers…", flush=True)
    top_rows = c.execute(
        "SELECT allele_id, SUM(count) AS total FROM variant_count "
        "GROUP BY allele_id ORDER BY total DESC LIMIT ?",
        (top_n,),
    ).fetchall()
    top_ids = [r[0] for r in top_rows]
    totals = {r[0]: r[1] for r in top_rows}
    detail = {
        r[0]: r
        for r in c.execute(
            "SELECT allele_id, chromosome, position, ref, alt, hugo, protein_change "
            f"FROM allele WHERE allele_id IN ({','.join('?' * len(top_ids))})",
            top_ids,
        )
    }
    top_counts = _variant_counts(c, top_ids)
    top_codes: set[str] = set()
    for m in top_counts.values():
        top_codes.update(m)
    tested_maps = {}
    for aid in top_ids:
        chrom, pos = detail[aid][1], detail[aid][2]
        tc = _tested_at(c, chrom, pos)
        tested_maps[aid] = tc
        top_codes.update(tc)
    top_code_idx = {code: i for i, code in enumerate(sorted(top_codes))}
    top_entries = []
    for aid in top_ids:
        _aid, chrom, pos, ref, alt, hugo, protein = detail[aid]
        vc = top_counts.get(aid, {})
        tc = tested_maps[aid]
        top_entries.append(
            {
                "c": chrom,
                "p": pos,
                "r": ref,
                "a": alt,
                "g": hugo,
                "pr": protein,
                "tot": totals[aid],
                "v": [[top_code_idx[k], n] for k, n in sorted(vc.items()) if n > 0],
                "t": [[top_code_idx[k], n] for k, n in sorted(tc.items())],
            }
        )
    top_path = out_dir / "top_variants.json"
    top_path.write_text(
        json.dumps({"codes": sorted(top_codes), "variants": top_entries}, separators=(",", ":"))
    )
    print(f"Wrote {top_path} ({top_path.stat().st_size / 1e6:.1f} MB)", flush=True)

    # --- locus chunks -------------------------------------------------------
    print("Exporting allele chunks…", flush=True)
    exp = Exporter(c, out_dir, chunk_size, known_codes)
    written = 0
    for chrom, pos, ref, alt, hugo, protein, allele_id in _iter_alleles(c):
        exp.add(chrom, pos, (chrom, pos, ref, alt, hugo, protein, allele_id))
        written += 1
        if written % 500_000 == 0:
            print(f"  {written:,}/{allele_total:,} alleles", flush=True)
    exp.flush(None)

    if exp.code_warnings > 10:
        print(f"  … {exp.code_warnings} alleles had codes missing from oncotree.json", file=sys.stderr)

    # patch the chunk index so spans tile each chromosome (positions in a gap
    # between allele spans resolve to the chunk whose runs cover them)
    for chrom_runs in exp.index.values():
        for i in range(len(chrom_runs) - 1):
            chrom_runs[i][1] = chrom_runs[i + 1][0] - 1

    # --- gene search prefix files ------------------------------------------
    print("Writing gene search prefix files…", flush=True)
    genes = c.execute(
        "SELECT hugo, chromosome, MIN(position), MAX(position) FROM allele "
        "WHERE hugo IS NOT NULL GROUP BY hugo, chromosome "
        "ORDER BY hugo, COUNT(*) DESC"
    ).fetchall()
    by_prefix: dict[str, list] = {}
    seen_hugo: set[str] = set()
    for hugo, chrom, mn, mx in genes:
        if hugo in seen_hugo:  # keep the chromosome with the most alleles
            continue
        seen_hugo.add(hugo)
        prefix = "".join(ch for ch in hugo.upper()[:2] if ch.isalnum())
        by_prefix.setdefault(prefix or "__", []).append([hugo, chrom, mn, mx])
    for prefix, entries in by_prefix.items():
        path = out_dir / "search" / f"{prefix}.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({"genes": entries}, separators=(",", ":")))

    meta = {
        "format": 2,
        "built": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "exporter_commit": _exporter_commit(),
        "source_db": str(db_path),
        "source_sha_prefix": _file_sha_prefix(db_path),
        "schema_version": schema_version,
        "allele_count": written,
        "chunk_count": exp.chunk_count,
        "chunk_size": chunk_size,
        "gene_count": len(seen_hugo),
        "top_variants": "top_variants.json",
        "search_dir": "search",
        "chromosomes": exp.index,
    }
    meta_path = out_dir / "meta.json"
    meta_path.write_text(json.dumps(meta, separators=(",", ":")))

    total_bytes = sum(
        (out_dir / rel).stat().st_size for runs in exp.index.values() for _f, _l, rel in runs
    )
    total_bytes += meta_path.stat().st_size + top_path.stat().st_size
    total_bytes += sum(p.stat().st_size for p in (out_dir / "search").glob("*.json"))
    print(
        f"Wrote {exp.chunk_count} chunks, {written:,} alleles, {len(seen_hugo):,} genes, "
        f"{total_bytes / 1e6:.1f} MB total → {out_dir}"
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("database", type=Path, help="Path to cma.sqlite")
    ap.add_argument("--out", type=Path, default=Path("web/data"))
    ap.add_argument("--top", type=int, default=500, help="Top variants for the dropdown")
    ap.add_argument("--chunk-size", type=int, default=1000, help="Alleles per chunk file")
    ap.add_argument(
        "--oncotree",
        type=Path,
        default=Path("workflow/resources/oncotree.json"),
        help="oncotree.json for code validation (pass empty string to skip)",
    )
    args = ap.parse_args(argv)
    if not args.database.is_file():
        print(f"error: database not found: {args.database}", file=sys.stderr)
        return 1
    export(args.database, args.out, args.top, args.chunk_size, args.oncotree)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
