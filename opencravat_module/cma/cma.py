"""OpenCRAVAT adapter for the Cancer Mutation Atlas aggregate database."""

# pyright: reportMissingImports=false

import json
import os
import sys
from collections import defaultdict

from cravat import BaseAnnotator


def _codes(value):
    if value is None:
        return set()
    if isinstance(value, str):
        return {part.strip() for part in value.split(",") if part.strip()}
    return set(value)


def _point_bins(position):
    return (
        0,
        1 + (position >> 26),
        9 + (position >> 23),
        73 + (position >> 20),
        585 + (position >> 17),
        4681 + (position >> 14),
    )


class CravatAnnotator(BaseAnnotator):
    def setup(self):
        with open(os.path.join(self.data_dir, "oncotree.json")) as handle:
            records = json.load(handle)
        self.nodes = {
            record["code"]: (record.get("parent"), int(record["level"])) for record in records
        }
        self.nodes.setdefault("TISSUE", (None, 0))
        raw_depth = self.conf.get("depth", 1)
        self.depth = (
            None if raw_depth is None or str(raw_depth).lower() == "none" else int(raw_depth)
        )
        if self.depth is not None and self.depth < -1:
            raise ValueError("cma.depth must be -1, non-negative, or none")
        self.requested_nodes = _codes(self.conf.get("nodes"))
        self.direct_nodes = _codes(self.conf.get("direct"))
        self.partitioned_coverage = "counts_id" in {
            row[1] for row in self.cursor.execute("PRAGMA table_info(coverage)")
        }

    def _ancestor(self, code, depth):
        while self.nodes[code][1] > depth:
            code = self.nodes[code][0]
        return code

    def _is_descendant(self, code, ancestor):
        while code is not None:
            if code == ancestor:
                return True
            code = self.nodes[code][0]
        return False

    def _variant_counts(self, data):
        return dict(
            self.cursor.execute(
                "SELECT oncotree_code, count FROM variant "
                "WHERE chromosome=? AND position=? AND ref=? AND alt=?",
                (data["chrom"], data["pos"], data["ref_base"], data["alt_base"]),
            )
        )

    def _coverage_counts(self, data):
        bed_pos = data["pos"] - 1
        if self.partitioned_coverage:
            row = self.cursor.execute(
                "SELECT c.end, d.direct_counts FROM coverage AS c "
                "JOIN coverage_counts AS d USING (counts_id) "
                "WHERE c.chromosome=? AND c.start<=? "
                "ORDER BY c.start DESC LIMIT 1",
                (data["chrom"], bed_pos),
            ).fetchone()
            if row is None or row[0] <= bed_pos:
                return {}
            return {str(code): int(count) for code, count in json.loads(row[1]).items()}
        return dict(
            self.cursor.execute(
                "SELECT oncotree_code, count FROM coverage "
                "WHERE chromosome=? AND bin IN (?, ?, ?, ?, ?, ?) AND start<=? AND end>?",
                (data["chrom"], *_point_bins(bed_pos), bed_pos, bed_pos),
            )
        )

    @staticmethod
    def _row(code, aggregation, numerator, denominator):
        frequency = numerator / denominator if denominator else None
        return [code, aggregation, numerator, denominator, frequency]

    def annotate(self, input_data, secondary_data=None):
        variants = self._variant_counts(input_data)
        coverage = self._coverage_counts(input_data)
        codes = set(variants) | set(coverage)
        rows = []

        if self.depth is not None:
            if self.depth == -1:
                rows.extend(
                    self._row(code, "direct", variants.get(code, 0), coverage.get(code, 0))
                    for code in sorted(codes)
                )
            else:
                rv = defaultdict(int)
                rc = defaultdict(int)
                for code, count in variants.items():
                    rv[self._ancestor(code, self.depth)] += count
                for code, count in coverage.items():
                    rc[self._ancestor(code, self.depth)] += count
                targets = sorted(
                    {code for code, (_parent, level) in self.nodes.items() if level == self.depth}
                    | set(rv)
                    | set(rc)
                )
                rows.extend(self._row(code, "rolled", rv[code], rc[code]) for code in targets)

        for node in sorted(self.requested_nodes):
            numerator = sum(
                count for code, count in variants.items() if self._is_descendant(code, node)
            )
            denominator = sum(
                count for code, count in coverage.items() if self._is_descendant(code, node)
            )
            rows.append(self._row(node, "rolled", numerator, denominator))

        existing_direct = {row[0] for row in rows if row[1] == "direct"}
        rows.extend(
            self._row(code, "direct", variants.get(code, 0), coverage.get(code, 0))
            for code in sorted(self.direct_nodes - existing_direct)
        )
        return {"counts": rows}


if __name__ == "__main__":
    CravatAnnotator(sys.argv).run()
