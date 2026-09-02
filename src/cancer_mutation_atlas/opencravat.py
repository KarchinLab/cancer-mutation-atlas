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

_SCHEMA_VERSION = 7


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
CREATE TABLE allele(allele_id INTEGER PRIMARY KEY,chromosome TEXT NOT NULL,position INTEGER NOT NULL,ref TEXT NOT NULL,alt TEXT NOT NULL,interval_start INTEGER NOT NULL,interval_end INTEGER NOT NULL,hugo TEXT,protein_change TEXT);
CREATE INDEX allele_interval ON allele(chromosome,interval_start,interval_end);
CREATE INDEX allele_protein ON allele(hugo,protein_change);
CREATE TABLE exact_alias(chromosome TEXT NOT NULL,position INTEGER NOT NULL,ref TEXT NOT NULL,alt TEXT NOT NULL,allele_id INTEGER NOT NULL,PRIMARY KEY(chromosome,position,ref,alt,allele_id)) WITHOUT ROWID;
CREATE INDEX exact_alias_lookup ON exact_alias(chromosome,position,ref,alt);
CREATE TABLE variant_count(allele_id INTEGER NOT NULL,oncotree_code TEXT NOT NULL,count INTEGER NOT NULL CHECK(count>0),PRIMARY KEY(allele_id,oncotree_code)) WITHOUT ROWID;
CREATE TABLE gene(gene TEXT NOT NULL,oncotree_code TEXT NOT NULL,positive_cases INTEGER NOT NULL CHECK(positive_cases>=0),cases_tested INTEGER NOT NULL CHECK(cases_tested>=0),PRIMARY KEY(gene,oncotree_code)) WITHOUT ROWID;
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


def _aliases(
    chrom: str, pos: int, ref: str, alt: str, fasta: Any | None
) -> set[tuple[str, int, str, str]]:
    out = {(chrom, pos, ref, alt)}
    if fasta is None or (ref != "-" and alt != "-"):
        return out
    seq = fasta[chrom]
    original = alt if ref == "-" else ref
    p, a = pos, original
    while p > 1 and str(seq[p - 2 : p - 1]).upper() == a[-1]:
        p -= 1
        a = a[-1] + a[:-1]
        out.add((chrom, p, "-" if ref == "-" else a, a if ref == "-" else "-"))
    p, a = pos, original
    offset = -1 if ref == "-" else len(a) - 1
    while str(seq[p + offset : p + offset + 1]).upper() == a[0]:
        p += 1
        a = a[1:] + a[0]
        out.add((chrom, p, "-" if ref == "-" else a, a if ref == "-" else "-"))
    return out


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
        for aid, ((chrom, pos, ref, alt), counts) in enumerate(grouped.items(), 1):
            gene, protein = annotations.get(originals[(chrom, pos, ref, alt)], (None, None))
            start, end = (pos - 1, pos) if ref == "-" else (pos, pos + len(ref) - 1)
            c.execute(
                "INSERT INTO allele VALUES (?,?,?,?,?,?,?,?,?)",
                (aid, chrom, pos, ref, alt, start, end, gene, protein),
            )
            c.executemany(
                "INSERT INTO exact_alias VALUES (?,?,?,?,?)",
                ((*a, aid) for a in _aliases(chrom, pos, ref, alt, fasta)),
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
    def __init__(self, path: Path, oncotree: OncoTree) -> None:
        self._conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        version = self._conn.execute("PRAGMA user_version").fetchone()[0]
        if version != _SCHEMA_VERSION:
            self._conn.close()
            raise ValueError(
                f"CMA database schema {version} is unsupported; rebuild cma.sqlite (expected {_SCHEMA_VERSION})"
            )
        self._oncotree = oncotree

    def close(self) -> None:
        self._conn.close()

    def __enter__(self) -> AtlasDatabase:  # noqa: PYI034 -- Python 3.9 lacks typing.Self
        return self

    def __exit__(self, *_args: object) -> None:
        self.close()

    def _match(
        self, chrom: str, pos: int, ref: str, alt: str, gene: str | None, protein: str | None
    ) -> tuple[str, list[int]] | None:
        ids = [
            r[0]
            for r in self._conn.execute(
                "SELECT allele_id FROM exact_alias WHERE chromosome=? AND position=? AND ref=? AND alt=?",
                (chrom, pos, ref, alt),
            )
        ]
        if ids:
            return "Exact Match", ids
        protein = normalize_protein_change(protein)
        gene = str(gene).strip().upper() if gene else None
        if gene and protein:
            ids = [
                r[0]
                for r in self._conn.execute(
                    "SELECT allele_id FROM allele WHERE hugo=? AND protein_change=?",
                    (gene, protein),
                )
            ]
            if ids:
                return "Protein Change", ids
        qs, qe = (pos - 1, pos) if ref == "-" else (pos, pos + len(ref) - 1)
        ids = [
            r[0]
            for r in self._conn.execute(
                "SELECT allele_id FROM allele WHERE chromosome=? AND interval_start<=? AND interval_end>=?",
                (chrom, qe, qs),
            )
        ]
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
                rv, rc = defaultdict(int), defaultdict(int)
                for code, n in variants.items():
                    rv[self._oncotree.ancestor_at_depth(code, query.depth)] += n
                for code, n in coverage.items():
                    rc[self._oncotree.ancestor_at_depth(code, query.depth)] += n
                targets = sorted(
                    set(self._oncotree.codes_at_depth(query.depth)) | set(rv) | set(rc)
                )
                aggregation = "rolled"
            output.extend(
                AnnotationCount(x, aggregation, rv.get(x, 0), rc.get(x, 0)) for x in targets
            )
        for node in sorted(query.nodes):
            output.append(
                AnnotationCount(
                    node,
                    "rolled",
                    sum(n for c, n in variants.items() if self._oncotree.is_descendant(c, node)),
                    sum(n for c, n in coverage.items() if self._oncotree.is_descendant(c, node)),
                )
            )
        existing = {x.oncotree_code for x in output}
        output.extend(
            AnnotationCount(x, "direct", variants.get(x, 0), coverage.get(x, 0))
            for x in sorted(query.direct - existing)
        )
        output.sort(key=lambda result: (-result.variant_count, result.oncotree_code))
        return AnnotationResult(match, sum(variants.values()), tuple(output))
