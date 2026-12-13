#!/usr/bin/env python3
"""Explain the ``invalid oncotree`` samples collate drops (CMA-91).

``cma collate`` silently excludes any sample whose OncoTree code is blank or
not in the vendored taxonomy (``partition_by_oncotree``), and only the *total*
lands in the log line ``... N samples excluded -- invalid oncotree``.  The
per-study split is in ``prepared/collate_dropout.json``
(``samples_missing_oncotree``) and the HTML report's attrition table; this
script goes one step further and shows the *actual codes* being rejected, so
you can tell a stale/renamed taxonomy apart from free-text or blank values.

It reads CMA ``samples.tsv`` files (columns ``sample``, ``oncotree``, ``study``)
and the taxonomy JSON, and reports per study:

  n_samples      rows read
  n_blank        code empty/whitespace -> "missing OncoTree code entirely"
  n_invalid      non-blank code absent from the taxonomy -> wrong/renamed code
  invalid_codes  {code: count} for the non-blank rejects (codes are taxonomy
                 terms, not subject data)
  valid_codes    sample codes that did pass, for reference

Output is aggregate only: counts and OncoTree codes, never a sample ID.

Usage (from the repository root):

    uv run python scripts/oncotree_exclusion_audit.py \\
        --oncotree workflow/resources/oncotree.json \\
        --samples <out>/AACR_genie/samples.tsv \\
        --samples <out>/brca_metabric/samples.tsv \\
        --out oncotree_exclusion_audit.json

Or point it at every study at once (shell glob is fine):

    uv run python scripts/oncotree_exclusion_audit.py \\
        --oncotree workflow/resources/oncotree.json \\
        --samples <out>/*/samples.tsv --out oncotree_exclusion_audit.json
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path
from typing import cast

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
DEFAULT_ONCOTREE = REPO / "workflow" / "resources" / "oncotree.json"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--oncotree", type=Path, default=DEFAULT_ONCOTREE,
                   help="Vendored OncoTree taxonomy JSON (default: the repo's copy)")
    p.add_argument("--samples", type=Path, action="extend", nargs="+", required=True,
                   help="One or more CMA samples.tsv paths (a shell glob is fine)")
    p.add_argument("--out", type=Path, required=True,
                   help="Output JSON (aggregate-only)")
    return p.parse_args()


def load_valid_codes(path: Path) -> set[str]:
    taxonomy = json.loads(path.read_text())
    return {str(e["code"]).strip() for e in taxonomy if e.get("code")}


def audit_one(path: Path, valid: set[str]) -> dict:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing_cols = {"oncotree", "study"} - set(df.columns)
    if missing_cols:
        raise SystemExit(f"{path}: missing column(s) {sorted(missing_cols)}")

    code = df["oncotree"].fillna("").str.strip()
    blank = code == ""
    invalid_mask = (~blank) & (~code.isin(valid))

    invalid_codes = Counter(code[invalid_mask]).most_common()

    by_study: dict[str, dict] = {}
    for study, grp in df.assign(_blank=blank, _invalid=invalid_mask).groupby("study"):
        gc = grp["oncotree"].fillna("").str.strip()
        gi = cast(pd.Series, grp["_invalid"])
        by_study[str(study)] = {
            "n_samples": len(grp),
            "n_blank": int(cast(pd.Series, grp["_blank"]).sum()),
            "n_invalid": int(gi.sum()),
            "invalid_codes": dict(Counter(gc[gi]).most_common()),
        }

    return {
        "file": path.name,
        "n_samples": len(df),
        "n_blank": int(blank.sum()),
        "n_invalid": int(invalid_mask.sum()),
        "invalid_codes": dict(invalid_codes),
        "by_study": by_study,
    }


def main() -> None:
    args = parse_args()
    if not args.oncotree.exists():
        raise SystemExit(f"taxonomy not found: {args.oncotree}")
    valid = load_valid_codes(args.oncotree)

    per_file = [audit_one(p, valid) for p in args.samples]
    total_blank = sum(f["n_blank"] for f in per_file)
    total_invalid = sum(f["n_invalid"] for f in per_file)

    report = {
        "oncotree": {"path": args.oncotree.name, "n_valid_codes": len(valid)},
        "totals": {
            "n_samples": sum(f["n_samples"] for f in per_file),
            "n_blank": total_blank,
            "n_invalid": total_invalid,
            "n_excluded": total_blank + total_invalid,
        },
        "per_file": per_file,
    }
    args.out.write_text(json.dumps(report, indent=2) + "\n")

    print(f"wrote {args.out}")
    print(f"  valid taxonomy codes: {len(valid)}")
    print(f"  excluded total: {total_blank + total_invalid} "
          f"({total_blank} blank + {total_invalid} invalid)")
    for f in per_file:
        for study, s in sorted(f["by_study"].items()):
            if s["n_blank"] or s["n_invalid"]:
                print(f"  [{study}] blank={s['n_blank']} invalid={s['n_invalid']}")
    print("  top invalid codes overall:")
    overall = Counter()
    for f in per_file:
        overall.update(f["invalid_codes"])
    for code, n in overall.most_common(20):
        print(f"    {code!r}: {n}")


if __name__ == "__main__":
    main()
