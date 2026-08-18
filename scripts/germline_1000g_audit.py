#!/usr/bin/env python3
"""Diagnose why the 1000 Genomes check dominates germline_filter removals (CMA-61).

germline_filter's report shows 1000G removing far more variants than the five
other population-frequency databases combined.  There are three candidate
mechanisms, and they are not mutually exclusive:

  (1) POLICY ASYMMETRY.  Every other database is compared against
      af_threshold (0.0004); 1000G is the only one tested as "any AF > 0"
      (germline._any_1000g).  1000G phase 3 has 2504 samples / 5008
      haplotypes, so its smallest non-zero AF is ~0.0002 -- BELOW the
      threshold every other database must clear.  A 1000G singleton is
      removed; the same AF from gnomAD (200x the samples, far better powered)
      is kept.  1000G is structurally the most aggressive filter in the stack.

  (2) SILENT NULL ANNOTATORS.  parse_oc_output is called with no
      module_config (cli._cmd_germline_filter), so the hardcoded
      _OcModuleConfig defaults decide the column names -- workflow/config.yaml's
      oc_modules *_af_field entries are never passed through, and they
      DISAGREE with the defaults (config alfa=total_af vs code total_freq,
      regeneron af vs ALL_AF, aou af vs gvs_all_af, esp6500 af vs ea_pop_af).
      A column that isn't in the variant table logs one warning and is then
      treated as all-NULL.  Because classify_variants tests 1000G LAST in an
      elif chain, every variant a dead annotator should have claimed but that
      1000G also covers is instead attributed to 1000G -- inflating its share.
      (Variants 1000G does NOT cover are simply retained, so dead annotators
      also mean the atlas is under-filtered overall.)
  (3) NARROW gnomAD COLUMN.  The gnomAD column is af_nfe -- non-Finnish
      European only, despite the docstring saying "non-cancer".  1000G is
      ancestrally diverse by design, so any variant common in AFR/EAS/SAS but
      rare in NFE clears gnomAD and is then caught by 1000G.  That is real
      germline signal, but it is being credited to the wrong database and it
      means gnomAD is doing a fraction of the work it should.

Everything below is measured from the OpenCravat SQLite alone, in aggregate
SQL -- no variant coordinates, sample IDs, or per-row data are printed or
written.  Output is counts and percentages safe to paste into the ticket.

Usage:
    uv run python scripts/germline_1000g_audit.py \\
        --oc-sqlite <base>/prepared/oc_output/oc_input.tsv.sqlite \\
        [--stats <base>/prepared/germline_filter_stats.json] \\
        [--af-threshold 0.0004]
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

# Module slugs `oc run -a` is given (workflow/config.yaml: germline_filter.oc_modules).
MODULE_SLUGS = [
    "gnomad4",
    "alfa",
    "regeneron",
    "allofus250k",
    "esp6500",
    "thousandgenomes",
]

# The columns germline._OcModuleConfig actually reads, in the elif order
# classify_variants tests them.  role -> column.
CODE_COLUMNS = [
    ("gnomad4", "gnomad4__af_nfe"),
    ("alfa", "alfa__total_freq"),
    ("regeneron", "regeneron__ALL_AF"),
    ("aou", "allofus250k__gvs_all_af"),
    ("esp6500", "esp6500__ea_pop_af"),
    ("thousandgenomes", "thousandgenomes__af"),
]

# What workflow/config.yaml says the AF fields are -- never reaches the parser.
CONFIG_COLUMNS = [
    ("gnomad4", "gnomad4__af_nfe"),
    ("alfa", "alfa__total_af"),
    ("regeneron", "regeneron__af"),
    ("aou", "allofus250k__af"),
    ("esp6500", "esp6500__af"),
    ("thousandgenomes", "thousandgenomes__af"),
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--oc-sqlite", required=True, type=Path,
                   help="prepared/oc_output/oc_input.tsv.sqlite produced by rule germline_opencravat")
    p.add_argument("--stats", type=Path, default=None,
                   help="prepared/germline_filter_stats.json, for cross-checking the replay")
    p.add_argument("--af-threshold", type=float, default=0.0004,
                   help="germline_filter.af_threshold (default: 0.0004)")
    return p.parse_args()


def q(col: str) -> str:
    return '"' + col.replace('"', '""') + '"'


def section(title: str) -> None:
    print()
    print("=" * 78)
    print(title)
    print("=" * 78)


def main() -> None:
    args = parse_args()
    thr = args.af_threshold

    conn = sqlite3.connect(f"file:{args.oc_sqlite}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row

    cols = {row[1]: (row[2] or "").upper() for row in conn.execute("PRAGMA table_info(variant)")}
    if not cols:
        sys.exit(f"No 'variant' table in {args.oc_sqlite}")

    total = conn.execute("SELECT COUNT(*) FROM variant").fetchone()[0]
    print(f"OC sqlite:  {args.oc_sqlite}")
    print(f"variants:   {total:,}")
    print(f"threshold:  {thr}")

    # ---------------------------------------------------------------- (2) --
    section("1. Schema audit -- do the columns the CODE reads actually exist?")
    print("A missing column is silently treated as all-NULL (one logged warning),")
    print("so its database contributes zero removals: the ones 1000G also covers")
    print("are re-attributed to 1000G, the rest are retained.\n")
    print(f"  {'role':<16}{'column read by code':<32}{'present':<9}")
    dead_roles = []
    for role, col in CODE_COLUMNS:
        present = col in cols
        if not present:
            dead_roles.append(role)
        print(f"  {role:<16}{col:<32}{'yes' if present else 'NO -- DEAD':<9}")
    if dead_roles:
        print(f"\n  DEAD ANNOTATORS: {', '.join(dead_roles)}")
        print("  -> mechanism (2) confirmed: these contribute zero removals by construction.")
    else:
        print("\n  All six columns present -- mechanism (2) is NOT the cause.")

    print("\n  For comparison, the names in workflow/config.yaml (never passed to the parser):")
    for role, col in CONFIG_COLUMNS:
        marker = "" if col in cols else "   (also absent)"
        same = " == code" if dict(CODE_COLUMNS)[role] == col else ""
        print(f"    {role:<16}{col:<32}{'present' if col in cols else 'absent'}{same}{marker}")

    print("\n  Every AF-like column actually available, per module:")
    for slug in MODULE_SLUGS:
        avail = sorted(
            c for c in cols
            if c.startswith(f"{slug}__") and ("af" in c.lower() or "freq" in c.lower())
        )
        print(f"    {slug}:")
        for c in avail or ["      (none)"]:
            print(f"      {c}" if avail else c)

    # Candidate columns for the "who else could have caught it" cross-tab.
    candidates = sorted(
        c for c in cols
        if c.split("__")[0] in MODULE_SLUGS and ("af" in c.lower() or "freq" in c.lower())
    )

    def expr(col: str) -> str:
        """SQL for 'this column is present and non-null'."""
        return q(col) if col in cols else "NULL"

    # ---------------------------------------------------------------- (B) --
    section("2. Per-column coverage -- how much does each database actually say?")
    print(f"  {'column':<34}{'non-null':>12}{'%':>8}{'> 0':>12}{'> thr':>12}")
    parts = []
    for c in candidates:
        parts += [
            f"SUM(CASE WHEN {q(c)} IS NOT NULL THEN 1 ELSE 0 END)",
            f"SUM(CASE WHEN {q(c)} > 0 THEN 1 ELSE 0 END)",
            f"SUM(CASE WHEN {q(c)} > {thr} THEN 1 ELSE 0 END)",
        ]
    if parts:
        vals = conn.execute(f"SELECT {', '.join(parts)} FROM variant").fetchone()
        for i, c in enumerate(candidates):
            nn, gt0, gtt = vals[3 * i], vals[3 * i + 1], vals[3 * i + 2]
            pct = 100.0 * nn / total if total else 0.0
            star = "  <- read by code" if c in {col for _, col in CODE_COLUMNS} else ""
            print(f"  {c:<34}{nn:>12,}{pct:>7.1f}%{gt0:>12,}{gtt:>12,}{star}")

    # ---------------------------------------------------------------- (C) --
    section("3. Replay of classify_variants' elif chain (OC table only)")
    print("Attribution is FIRST-MATCH in this order, so 1000G is the residual")
    print("bucket: it is credited with everything the earlier checks missed.")
    print("(PoN removals and hotspot rescues are not modelled here, so counts")
    print("run slightly higher than germline_filter_stats.json.)\n")

    tg = expr("thousandgenomes__af")
    reason_sql = []
    seen: list[str] = []
    for (role, col) in CODE_COLUMNS:
        cond = f"{expr(col)} > 0" if role == "thousandgenomes" else f"{expr(col)} > {thr}"
        guard = " AND ".join(f"NOT ({s})" for s in seen) if seen else "1"
        reason_sql.append(
            f"SUM(CASE WHEN ({guard}) AND ({cond}) THEN 1 ELSE 0 END) AS {role}"
        )
        seen.append(f"COALESCE({cond}, 0)")
    row = conn.execute(f"SELECT {', '.join(reason_sql)} FROM variant").fetchone()
    flagged = sum(row[r] for r, _ in CODE_COLUMNS)
    print(f"  {'first-match reason':<24}{'variants':>12}{'% of flagged':>14}")
    for role, _ in CODE_COLUMNS:
        n = row[role]
        pct = 100.0 * n / flagged if flagged else 0.0
        print(f"  {role:<24}{n:>12,}{pct:>13.1f}%")
    print(f"  {'(total flagged)':<24}{flagged:>12,}")
    print(f"  {'(retained)':<24}{total - flagged:>12,}")

    tg_only = row["thousandgenomes"]

    # ---------------------------------------------------------------- (1) --
    section("4. Mechanism (1): the 'any AF > 0' policy vs. the shared threshold")
    print("1000G phase 3 = 2504 samples / 5008 haplotypes -> min non-zero AF ~0.0002,")
    print("below the 0.0004 every other database has to clear.\n")
    buckets = [
        ("= 0 (absent)", f"{tg} = 0"),
        ("0 < af <= 0.0002  (~singleton)", f"{tg} > 0 AND {tg} <= 0.0002"),
        ("0.0002 < af <= 0.0004 (~doubleton)", f"{tg} > 0.0002 AND {tg} <= {thr}"),
        (f"> {thr} (would clear threshold)", f"{tg} > {thr}"),
        ("NULL (not annotated)", f"{tg} IS NULL"),
    ]
    sel = ", ".join(f"SUM(CASE WHEN {c} THEN 1 ELSE 0 END)" for _, c in buckets)
    vals = conn.execute(f"SELECT {sel} FROM variant").fetchone()
    print(f"  {'1000G AF bucket':<38}{'variants':>12}{'% of all':>10}")
    for (label, _), n in zip(buckets, vals):
        print(f"  {label:<38}{n:>12,}{100.0 * n / total if total else 0:>9.1f}%")

    sub_thr = conn.execute(
        f"SELECT COUNT(*) FROM variant WHERE ({tg}) > 0 AND ({tg}) <= {thr}"
    ).fetchone()[0]
    print("\n  Variants removed by 1000G at an AF the shared threshold would have kept:")
    print(f"    {sub_thr:,}  ({100.0 * sub_thr / total if total else 0:.1f}% of all variants)")
    print("  Switching 1000G to the same af_threshold as the others retains these.")

    # ---------------------------------------------------------------- (3) --
    section("5. Mechanism (3): who else could have caught the 1000G-only removals?")
    print("Of the variants attributed to 1000G above, how many would each other")
    print(f"available column have flagged on its own at af > {thr}?  A column that")
    print("catches most of them is a column the chain should have been reading.\n")

    guard = " AND ".join(
        f"NOT (COALESCE({expr(col)} > {thr}, 0))"
        for role, col in CODE_COLUMNS if role != "thousandgenomes"
    )
    where = f"({guard}) AND ({tg}) > 0"
    parts = [f"SUM(CASE WHEN {q(c)} > {thr} THEN 1 ELSE 0 END)" for c in candidates]
    parts.append(f"SUM(CASE WHEN {q('gnomad4__af')} IS NOT NULL THEN 1 ELSE 0 END)"
                 if "gnomad4__af" in cols else "0")
    if candidates:
        vals = conn.execute(f"SELECT {', '.join(parts)} FROM variant WHERE {where}").fetchone()
        print(f"  1000G-only removals: {tg_only:,}\n")
        print(f"  {'column':<34}{'would also catch':>18}{'%':>9}")
        for i, c in enumerate(candidates):
            n = vals[i] or 0
            pct = 100.0 * n / tg_only if tg_only else 0.0
            print(f"  {c:<34}{n:>18,}{pct:>8.1f}%")

    # ------------------------------------------------------------------------
    if args.stats:
        section("6. Cross-check against germline_filter_stats.json")
        s = json.loads(args.stats.read_text())
        for k in sorted(s):
            print(f"  {k:<28}{s[k]:>14,}" if isinstance(s[k], int) else f"  {k:<28}{s[k]:>14}")
        print("\n  The replay in section 3 counts the same first-match reasons but skips")
        print("  PoN removal and hotspot rescue, so its buckets should be slightly larger.")

    conn.close()
    print()


if __name__ == "__main__":
    main()
