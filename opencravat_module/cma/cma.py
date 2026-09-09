"""OpenCRAVAT adapter for the Cancer Mutation Atlas aggregate database."""

# pyright: reportMissingImports=false
import json
import os
import re
import sys
from collections import defaultdict

from cravat import BaseAnnotator

SCHEMA_VERSION = 6
AA3 = {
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


def _protein(value):
    if not value or not (value := str(value).strip()):
        return None
    value = re.sub(r"^p\.", "", value, flags=re.IGNORECASE)
    return re.sub(
        "|".join(AA3), lambda m: AA3[m.group().title()], value, flags=re.IGNORECASE
    ).upper()


def _codes(value):
    if value is None:
        return set()
    if isinstance(value, str):
        return {x.strip() for x in value.split(",") if x.strip()}
    return set(value)


class CravatAnnotator(BaseAnnotator):
    def setup(self):
        version = self.cursor.execute("PRAGMA user_version").fetchone()[0]
        if version != SCHEMA_VERSION:
            raise ValueError(
                f"CMA database schema {version} is unsupported; rebuild cma.sqlite (expected {SCHEMA_VERSION})"
            )
        with open(os.path.join(self.data_dir, "oncotree.json")) as handle:
            records = json.load(handle)
        self.nodes = {r["code"]: (r.get("parent"), int(r["level"])) for r in records}
        self.nodes.setdefault("TISSUE", (None, 0))
        raw = self.conf.get("depth", 1)
        self.depth = None if raw is None or str(raw).lower() == "none" else int(raw)
        if self.depth is not None and self.depth < -1:
            raise ValueError("cma.depth must be -1, non-negative, or none")
        self.requested_nodes = _codes(self.conf.get("nodes"))
        self.direct_nodes = _codes(self.conf.get("direct"))

    def _ancestor(self, code, depth):
        while self.nodes[code][1] > depth:
            code = self.nodes[code][0]
        return code

    def _descendant(self, code, parent):
        while code is not None:
            if code == parent:
                return True
            code = self.nodes[code][0]
        return False

    def _match(self, data, secondary):
        args = (data["chrom"], data["pos"], data["ref_base"], data["alt_base"])
        ids = [
            r[0]
            for r in self.cursor.execute(
                "SELECT allele_id FROM exact_alias WHERE chromosome=? AND position=? AND ref=? AND alt=?",
                args,
            )
        ]
        if ids:
            return "Exact Match", ids
        mapper = {}
        if isinstance(secondary, dict):
            mapper = secondary.get("base", secondary)
        gene = mapper.get("hugo") or mapper.get("gene") or data.get("hugo")
        gene = str(gene).strip().upper() if gene else None
        change = _protein(mapper.get("achange") or mapper.get("hgvsp") or data.get("achange"))
        if gene and change:
            ids = [
                r[0]
                for r in self.cursor.execute(
                    "SELECT allele_id FROM allele WHERE hugo=? AND protein_change=?", (gene, change)
                )
            ]
            if ids:
                return "Protein Change", ids
        pos = data["pos"]
        ref = data["ref_base"]
        start, end = (pos - 1, pos) if ref == "-" else (pos, pos + len(ref) - 1)
        ids = [
            r[0]
            for r in self.cursor.execute(
                "SELECT allele_id FROM allele WHERE chromosome=? AND interval_start<=? AND interval_end>=?",
                (data["chrom"], end, start),
            )
        ]
        return ("Genomic Location", ids) if ids else None

    def _coverage(self, data):
        bed = data["pos"] - 1
        row = self.cursor.execute(
            "SELECT c.end,d.direct_counts FROM coverage c JOIN coverage_counts d USING(counts_id) WHERE c.chromosome=? AND c.start<=? ORDER BY c.start DESC LIMIT 1",
            (data["chrom"], bed),
        ).fetchone()
        return (
            {}
            if row is None or row[0] <= bed
            else {str(k): int(v) for k, v in json.loads(row[1]).items()}
        )

    def annotate(self, input_data, secondary_data=None):
        matched = self._match(input_data, secondary_data)
        if matched is None:
            return None
        match, ids = matched
        marks = ",".join("?" for _ in ids)
        variants = dict(
            self.cursor.execute(
                f"SELECT oncotree_code,sum(count) FROM variant_count WHERE allele_id IN ({marks}) GROUP BY oncotree_code",
                ids,
            )
        )
        coverage = self._coverage(input_data)
        rows = []
        if self.depth is not None:
            if self.depth == -1:
                rv, rc, targets = variants, coverage, sorted(set(variants) | set(coverage))
            else:
                rv, rc = defaultdict(int), defaultdict(int)
                for code, n in variants.items():
                    rv[self._ancestor(code, self.depth)] += n
                for code, n in coverage.items():
                    rc[self._ancestor(code, self.depth)] += n
                targets = sorted(
                    {c for c, (_p, d) in self.nodes.items() if d == self.depth} | set(rv) | set(rc)
                )
            rows.extend((c, rv.get(c, 0), rc.get(c, 0)) for c in targets)
        for node in sorted(self.requested_nodes):
            rows.append(
                (
                    node,
                    sum(n for c, n in variants.items() if self._descendant(c, node)),
                    sum(n for c, n in coverage.items() if self._descendant(c, node)),
                )
            )
        existing = {r[0] for r in rows}
        rows.extend(
            (c, variants.get(c, 0), coverage.get(c, 0))
            for c in sorted(self.direct_nodes - existing)
        )
        rows = [r for r in rows if r[1] > 0]
        rows.sort(key=lambda r: (-r[1], r[0]))
        return {
            "variant_count": sum(variants.values()),
            "variant_count_tissue": [list(r) for r in rows],
            "match": match,
        }


if __name__ == "__main__":
    CravatAnnotator(sys.argv).run()
