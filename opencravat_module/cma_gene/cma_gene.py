"""Gene-level OpenCRAVAT adapter for the Cancer Mutation Atlas."""

# pyright: reportMissingImports=false

import sys

from cravat import BaseAnnotator


class CravatAnnotator(BaseAnnotator):
    def annotate(self, input_data, secondary_data=None):
        rows = self.cursor.execute(
            "SELECT oncotree_code, count FROM gene WHERE gene=? ORDER BY count DESC, oncotree_code",
            (input_data["hugo"],),
        ).fetchall()
        if not rows:
            return {}
        return {
            "occurrences": sum(int(count) for _code, count in rows),
            "gene_count": [[code, int(count)] for code, count in rows],
        }


if __name__ == "__main__":
    CravatAnnotator(sys.argv).run()
