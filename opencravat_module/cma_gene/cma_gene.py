"""Gene-level OpenCRAVAT adapter for the Cancer Mutation Atlas."""

# pyright: reportMissingImports=false

import sys

from cravat import BaseAnnotator


class CravatAnnotator(BaseAnnotator):
    def annotate(self, input_data, secondary_data=None):
        rows = self.cursor.execute(
            "SELECT oncotree_code, positive_cases, cases_tested FROM gene "
            "WHERE gene=? ORDER BY positive_cases DESC, oncotree_code",
            (input_data["hugo"],),
        ).fetchall()
        if not rows:
            return {}
        return {
            "positive_cases": sum(int(count) for _code, count, _tested in rows),
            "cases_tested": sum(int(tested) for _code, _count, tested in rows),
            "gene_count": [
                [code, int(count), int(tested)] for code, count, tested in rows
            ],
        }


if __name__ == "__main__":
    CravatAnnotator(sys.argv).run()
