"""Build and query the aggregate SQLite database used by the CMA annotator."""

from __future__ import annotations

import contextlib
import json
import os
import re
import sqlite3
import tempfile
from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pyarrow.parquet as pq

from cancer_mutation_atlas.model import CoverageIndex
from cancer_mutation_atlas.oncotree import OncoTree

_SCHEMA_VERSION = 8


def _opencravat_variant_key(position: int, ref: str, alt: str) -> tuple[int, str, str]:
    ref, alt = ref.upper(), alt.upper()
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, position = ref[1:], alt[1:], position + 1
    return position, ref or "-", alt or "-"


_AA3 = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
    "Ter": "*",
    "Sec": "U",
    "Pyl": "O",
}


def normalize_protein_change(value: str | None) -> str | None:
    if not value or not (value := str(value).strip()):
        return None
    value = re.sub(r"^p\.", "", value, flags=re.IGNORECASE)
    return (
        re.sub(
            "|".join(_AA3), lambda m: _AA3[m.group().title()], value, flags=re.IGNORECASE
        ).upper()
        or None
    )


def _create_schema(c: sqlite3.Connection) -> None:
    c.executescript(f"""PRAGMA user_version={_SCHEMA_VERSION};
CREATE TABLE allele(allele_id INTEGER PRIMARY KEY,chromosome TEXT NOT NULL,position INTEGER NOT NULL,ref TEXT NOT NULL,alt TEXT NOT NULL,max_right_shift INTEGER NOT NULL CHECK(max_right_shift>=0),hugo TEXT,protein_change TEXT);
CREATE INDEX allele_position ON allele(chromosome,position);
CREATE TABLE variant_count(allele_id INTEGER NOT NULL,oncotree_code TEXT NOT NULL,count INTEGER NOT NULL CHECK(count>0),PRIMARY KEY(allele_id,oncotree_code)) WITHOUT ROWID;
CREATE TABLE gene(gene TEXT NOT NULL,oncotree_code TEXT NOT NULL,positive_cases INTEGER NOT NULL CHECK(positive_cases>=0),cases_tested INTEGER NOT NULL CHECK(cases_tested>=0),PRIMARY KEY(gene,oncotree_code)) WITHOUT ROWID;
CREATE TABLE metadata(key TEXT NOT NULL PRIMARY KEY,value INTEGER NOT NULL) WITHOUT ROWID;
CREATE TABLE coverage_counts(counts_id INTEGER NOT NULL PRIMARY KEY,direct_counts TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE coverage(chromosome TEXT NOT NULL,start INTEGER NOT NULL,end INTEGER NOT NULL,counts_id INTEGER NOT NULL,PRIMARY KEY(chromosome,start),CHECK(start>=0 AND end>start)) WITHOUT ROWID;""")


def _atomic_database(path: Path) -> tuple[sqlite3.Connection, Path]:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, raw = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    os.close(fd)
    p = Path(raw)
    return sqlite3.connect(p), p


def write_coverage_database(path: Path, coverage: CoverageIndex) -> int:
    c, tmp = _atomic_database(path)
    try:
        _create_schema(c)
        ids = {}
        cur = c.cursor()

        def rows() -> Iterator[tuple[str, int, int, int]]:
            for chrom, start, end, counts in coverage.coverage_segments():
                if not counts:
                    continue
                encoded = json.dumps(counts, separators=(",", ":"), sort_keys=True)
                cid = ids.get(encoded)
                if cid is None:
                    cid = len(ids) + 1
                    ids[encoded] = cid
                    cur.execute("INSERT INTO coverage_counts VALUES (?,?)", (cid, encoded))
                yield chrom, start, end, cid

        out = c.executemany("INSERT INTO coverage VALUES (?,?,?,?)", rows()).rowcount
        c.commit()
        c.execute("VACUUM")
        c.close()
        os.replace(tmp, path)
        return out
    except BaseException:
        c.close()
        tmp.unlink(missing_ok=True)
        raise


def _load_annotations(path: Path) -> dict[tuple[str, int, str, str], tuple[str | None, str | None]]:
    coords = (
        "original_input__chrom",
        "original_input__pos",
        "original_input__ref_base",
        "original_input__alt_base",
    )
    with contextlib.closing(sqlite3.connect(path)) as c:
        c.row_factory = sqlite3.Row
        existing = {r[1] for r in c.execute("PRAGMA table_info(variant)")}
        if not set(coords) <= existing:
            raise ValueError("OpenCRAVAT annotations lack original input coordinates")
        hugo = next((x for x in ("base__hugo", "base__gene") if x in existing), None)
        protein = next((x for x in ("base__achange", "base__hgvsp") if x in existing), None)
        selected = ",".join(f'"{x}"' for x in coords)
        hs = f'"{hugo}"' if hugo else "NULL"
        ps = f'"{protein}"' if protein else "NULL"
        out = {}
        for r in c.execute(f"SELECT {selected},{hs} AS hugo,{ps} AS protein FROM variant"):
            chrom = str(r[coords[0]] or "")
            chrom = chrom if chrom.startswith("chr") else f"chr{chrom}"
            out[(chrom, int(r[coords[1]]), str(r[coords[2]]), str(r[coords[3]]))] = (
                str(r["hugo"]).strip().upper() if r["hugo"] else None,
                normalize_protein_change(r["protein"]),
            )
        return out


def _max_right_shift(chrom: str, pos: int, ref: str, alt: str, fasta: Any | None) -> int:
    if fasta is None or (ref != "-" and alt != "-"):
        return 0
    seq = fasta[chrom]
    original = alt if ref == "-" else ref
    p, a = pos, original
    offset = -1 if ref == "-" else len(a) - 1
    while str(seq[p + offset : p + offset + 1]).upper() == a[0]:
        p += 1
        a = a[1:] + a[0]
    return p - pos


def _span(position: int, ref: str) -> tuple[int, int]:
    return (position - 1, position) if ref == "-" else (position, position + len(ref) - 1)


def _repeat_shift_match(
    db_pos: int,
    db_ref: str,
    db_alt: str,
    max_right_shift: int,
    query_pos: int,
    query_ref: str,
    query_alt: str,
) -> bool:
    shift = query_pos - db_pos
    if shift < 0 or shift > max_right_shift:
        return False
    if db_ref == query_ref == "-":
        allele, query = db_alt, query_alt
    elif db_alt == query_alt == "-":
        allele, query = db_ref, query_ref
    else:
        return shift == 0 and db_ref == query_ref and db_alt == query_alt
    offset = shift % len(allele)
    return query == allele[offset:] + allele[:offset]


def _coverage_at(c: sqlite3.Connection, chrom: str, position: int) -> dict[str, int]:
    bed_position = position - 1
    row = c.execute(
        "SELECT coverage.end,coverage_counts.direct_counts FROM coverage "
        "JOIN coverage_counts USING(counts_id) "
        "WHERE coverage.chromosome=? AND coverage.start<=? "
        "ORDER BY coverage.start DESC LIMIT 1",
        (chrom, bed_position),
    ).fetchone()
    if row is None or row[0] <= bed_position:
        return {}
    return {str(code): int(count) for code, count in json.loads(row[1]).items()}


def build_database(
    path: Path,
    parquet_oncotree: Path,
    coverage_database: Path,
    oc_annotations: Path | None = None,
    reference_fasta: Path | None = None,
) -> int:
    c, tmp = _atomic_database(path)
    try:
        c.execute("ATTACH DATABASE ? AS source", (str(coverage_database),))
        version = c.execute("PRAGMA source.user_version").fetchone()[0]
        if version not in {_SCHEMA_VERSION, 6, 5}:
            raise ValueError(f"Unsupported coverage database schema {version}; rebuild it")
        _create_schema(c)
        c.execute(
            "INSERT INTO coverage_counts SELECT counts_id,direct_counts FROM source.coverage_counts"
        )
        c.execute("INSERT INTO coverage SELECT chromosome,start,end,counts_id FROM source.coverage")
        c.commit()
        c.execute("DETACH DATABASE source")
        annotations = _load_annotations(oc_annotations) if oc_annotations else {}
        fasta = None
        if reference_fasta:
            from pyfaidx import Fasta

            fasta = Fasta(str(reference_fasta), as_raw=True, sequence_always_upper=True)
        table = pq.read_table(
            parquet_oncotree,
            columns=["contig", "start", "ref", "alt", "oncotree_type", "variant_count"],
        )
        grouped = defaultdict(lambda: defaultdict(int))
        originals = {}
        for chrom, pos, ref, alt, code, count in zip(
            *(table.column(n).to_pylist() for n in table.column_names)
        ):
            if count <= 0:
                continue
            key = (chrom, *_opencravat_variant_key(pos, ref, alt))
            grouped[key][code] += count
            originals.setdefault(key, (chrom, pos, ref, alt))
        gene_counts: dict[tuple[str, str], int] = defaultdict(int)
        gene_coverage: dict[tuple[str, str], int] = defaultdict(int)
        max_search_distance = 3
        for aid, ((chrom, pos, ref, alt), counts) in enumerate(grouped.items(), 1):
            gene, protein = annotations.get(originals[(chrom, pos, ref, alt)], (None, None))
            max_right_shift = _max_right_shift(chrom, pos, ref, alt, fasta)
            max_search_distance = max(
                max_search_distance,
                1 if ref == "-" else len(ref),
                max_right_shift,
            )
            c.execute(
                "INSERT INTO allele VALUES (?,?,?,?,?,?,?,?)",
                (aid, chrom, pos, ref, alt, max_right_shift, gene, protein),
            )
            c.executemany(
                "INSERT INTO variant_count VALUES (?,?,?)", ((aid, k, v) for k, v in counts.items())
            )
            if gene:
                for code, count in counts.items():
                    gene_counts[(gene, code)] += count
                for code, count in _coverage_at(c, chrom, pos).items():
                    gene_coverage[(gene, code)] = max(gene_coverage[(gene, code)], count)
        c.executemany(
            "INSERT INTO gene VALUES (?,?,?,?)",
            (
                (gene, code, gene_counts.get((gene, code), 0), gene_coverage.get((gene, code), 0))
                for gene, code in gene_counts.keys() | gene_coverage.keys()
            ),
        )
        c.execute("INSERT INTO metadata VALUES ('max_search_distance',?)", (max_search_distance,))
        if fasta is not None:
            fasta.close()
        out = c.execute("SELECT count(*) FROM variant_count").fetchone()[0]
        c.execute("ANALYZE")
        c.commit()
        c.execute("VACUUM")
        c.close()
        os.replace(tmp, path)
        return int(out)
    except BaseException:
        c.close()
        tmp.unlink(missing_ok=True)
        raise


@dataclass(frozen=True)
class OncoTreeQuery:
    depth: int | None = 1
    nodes: frozenset[str] = field(default_factory=frozenset)
    direct: frozenset[str] = field(default_factory=frozenset)

    def __post_init__(self) -> None:
        if self.depth is not None and self.depth < -1:
            raise ValueError("depth must be -1, non-negative, or None")


@dataclass(frozen=True)
class AnnotationCount:
    oncotree_code: str
    aggregation: str
    variant_count: int
    coverage_count: int


@dataclass(frozen=True)
class AnnotationResult:
    match: str
    variant_count: int
    counts: tuple[AnnotationCount, ...]

    def __iter__(self):
        return iter(self.counts)

    def __len__(self) -> int:
        return len(self.counts)

    def __getitem__(self, index):
        return self.counts[index]


class AtlasDatabase:
    def __init__(self, path: Path, oncotree: OncoTree | None = None) -> None:
        self._conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        version = self._conn.execute("PRAGMA user_version").fetchone()[0]
        if version != _SCHEMA_VERSION:
            self._conn.close()
            raise ValueError(
                f"CMA database schema {version} is unsupported; rebuild cma.sqlite (expected {_SCHEMA_VERSION})"
            )
        self._oncotree = oncotree
        self._max_search_distance = int(
            self._conn.execute(
                "SELECT value FROM metadata WHERE key='max_search_distance'"
            ).fetchone()[0]
        )

    def close(self) -> None:
        self._conn.close()

    def __enter__(self) -> AtlasDatabase:  # noqa: PYI034 -- Python 3.9 lacks typing.Self
        return self

    def __exit__(self, *_args: object) -> None:
        self.close()

    def _match(
        self, chrom: str, pos: int, ref: str, alt: str, gene: str | None, protein: str | None
    ) -> tuple[str, list[int]] | None:
        query_start, query_end = _span(pos, ref)
        rows = list(
            self._conn.execute(
                "SELECT allele_id,position,ref,alt,max_right_shift,hugo,protein_change "
                "FROM allele WHERE chromosome=? AND position BETWEEN ? AND ?",
                (
                    chrom,
                    pos - self._max_search_distance,
                    query_end + self._max_search_distance,
                ),
            )
        )
        ids = [
            r[0]
            for r in rows
            if _repeat_shift_match(r[1], r[2], r[3], r[4], pos, ref, alt)
        ]
        if ids:
            return "Exact Match", ids
        protein = normalize_protein_change(protein)
        gene = str(gene).strip().upper() if gene else None
        if gene and protein:
            ids = [r[0] for r in rows if r[5] == gene and r[6] == protein]
            if ids:
                return "Protein Change", ids
        ids = []
        for allele_id, allele_pos, allele_ref, *_rest in rows:
            allele_start, allele_end = _span(allele_pos, allele_ref)
            if allele_start <= query_end and allele_end >= query_start:
                ids.append(allele_id)
        return ("Genomic Location", ids) if ids else None

    def _coverage(self, chrom: str, pos: int) -> dict[str, int]:
        bed = pos - 1
        row = self._conn.execute(
            "SELECT c.end,d.direct_counts FROM coverage c JOIN coverage_counts d USING(counts_id) WHERE c.chromosome=? AND c.start<=? ORDER BY c.start DESC LIMIT 1",
            (chrom, bed),
        ).fetchone()
        return (
            {}
            if row is None or row[0] <= bed
            else {str(k): int(v) for k, v in json.loads(row[1]).items()}
        )

    def direct_counts(
        self, chromosome: str, position: int, ref: str, alt: str
    ) -> dict[str, tuple[int, int]]:
        """Return direct (variant_count, coverage_count) per OncoTree code."""
        matched = self._match(chromosome, position, ref, alt, None, None)
        variants: dict[str, int] = {}
        if matched is not None:
            _match_type, ids = matched
            marks = ",".join("?" for _ in ids)
            variants = dict(
                self._conn.execute(
                    f"SELECT oncotree_code,sum(count) FROM variant_count "
                    f"WHERE allele_id IN ({marks}) GROUP BY oncotree_code",
                    ids,
                )
            )
        coverage = self._coverage(chromosome, position)
        codes = sorted(set(variants) | set(coverage))
        return {code: (variants.get(code, 0), coverage.get(code, 0)) for code in codes}

    def annotate(
        self,
        chromosome: str,
        position: int,
        ref: str,
        alt: str,
        query: OncoTreeQuery | None = None,
        gene: str | None = None,
        protein_change: str | None = None,
    ) -> AnnotationResult | None:
        query = query or OncoTreeQuery()
        matched = self._match(chromosome, position, ref, alt, gene, protein_change)
        if matched is None:
            return None
        match, ids = matched
        marks = ",".join("?" for _ in ids)
        variants = dict(
            self._conn.execute(
                f"SELECT oncotree_code,sum(count) FROM variant_count WHERE allele_id IN ({marks}) GROUP BY oncotree_code",
                ids,
            )
        )
        coverage = self._coverage(chromosome, position)
        output = []
        if query.depth is not None:
            if query.depth == -1:
                rv, rc, targets, aggregation = (
                    variants,
                    coverage,
                    sorted(set(variants) | set(coverage)),
                    "direct",
                )
            else:
                if self._oncotree is None:
                    raise ValueError("An OncoTree is required for roll-up queries")
                oncotree = self._oncotree
                rv, rc = defaultdict(int), defaultdict(int)
                for code, n in variants.items():
                    rv[oncotree.ancestor_at_depth(code, query.depth)] += n
                for code, n in coverage.items():
                    rc[oncotree.ancestor_at_depth(code, query.depth)] += n
                targets = sorted(
                    set(oncotree.codes_at_depth(query.depth)) | set(rv) | set(rc)
                )
                aggregation = "rolled"
            output.extend(
                AnnotationCount(x, aggregation, rv.get(x, 0), rc.get(x, 0)) for x in targets
            )
        if query.nodes:
            if self._oncotree is None:
                raise ValueError("An OncoTree is required for roll-up queries")
            oncotree = self._oncotree
            for node in sorted(query.nodes):
                output.append(
                    AnnotationCount(
                        node,
                        "rolled",
                        sum(
                            count
                            for code, count in variants.items()
                            if oncotree.is_descendant(code, node)
                        ),
                        sum(
                            count
                            for code, count in coverage.items()
                            if oncotree.is_descendant(code, node)
                        ),
                    )
                )

        existing = {result.oncotree_code for result in output}
        output.extend(
            AnnotationCount(x, "direct", variants.get(x, 0), coverage.get(x, 0))
            for x in sorted(query.direct - existing)
        )
        output.sort(key=lambda result: (-result.variant_count, result.oncotree_code))
        return AnnotationResult(match, sum(variants.values()), tuple(output))
