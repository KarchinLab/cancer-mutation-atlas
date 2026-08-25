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


def is_af_col(col: str) -> bool:
    """True for a frequency column, false for allele counts / numbers.

    The naive `"af" in name` test also matches the ancestry code `afr`, which
    pulls in ac_afr / an_afr / nhomalt_afr -- integer counts in the thousands
    that trivially clear any AF threshold and read as spurious 99% hits.
    """
    field = col.split("__", 1)[-1].lower()
    if field.startswith(("ac_", "an_", "nhomalt")) or field.endswith(("_ac", "_an")):
        return False
    return "af" in field or "freq" in field


def coalesce_max(conn_cols: set[str], candidates: list[str]) -> str:
    """SQL for MAX over the candidate columns present, NULL-safe.

    SQLite's scalar MAX() returns NULL if ANY argument is NULL, so each column
    is floored at -1 first.  Returns NULL when no candidate exists.
    """
    present = [c for c in candidates if c in conn_cols]
    if not present:
        return "NULL"
    if len(present) == 1:
        return q(present[0])
    return "MAX(" + ", ".join(f"COALESCE({q(c)}, -1)" for c in present) + ")"


def replay(conn, role_exprs, tg_expr, tg_rule, thr):
    """First-match elif-chain replay; returns {role: count} plus 'flagged'.

    role_exprs: [(role, sql_af_expr)] in chain order, 1000G excluded.
    tg_rule:    "presence" (af > 0, current code) or "threshold" (af > thr).
    """
    sels, seen = [], []
    chain = list(role_exprs) + [("thousandgenomes", tg_expr)]
    for role, e in chain:
        if role == "thousandgenomes":
            cond = f"{e} > 0" if tg_rule == "presence" else f"{e} > {thr}"
        else:
            cond = f"{e} > {thr}"
        guard = " AND ".join(f"NOT ({x})" for x in seen) if seen else "1"
        sels.append(f"SUM(CASE WHEN ({guard}) AND ({cond}) THEN 1 ELSE 0 END) AS {role}")
        seen.append(f"COALESCE({cond}, 0)")
    row = conn.execute(f"SELECT {', '.join(sels)} FROM variant").fetchone()
    out = {role: row[role] for role, _ in chain}
    out["flagged"] = sum(out.values())
    return out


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
        avail = sorted(c for c in cols if c.startswith(f"{slug}__") and is_af_col(c))
        print(f"    {slug}:")
        for c in avail or ["      (none)"]:
            print(f"      {c}" if avail else c)

    # Candidate columns for the "who else could have caught it" cross-tab.
    candidates = sorted(
        c for c in cols if c.split("__")[0] in MODULE_SLUGS and is_af_col(c)
    )

    def expr(col: str) -> str:
        """SQL for 'this column is present and non-null'."""
        return q(col) if col in cols else "NULL"

    # ---------------------------------------------------------------- (B) --
    section("2. Per-column coverage -- how much does each database actually say?")
    print("A column where '> 0' EQUALS '> thr' comes from a cohort too small for")
    print("this threshold: one observed allele already clears it, so the column")
    print("is a presence test in disguise -- unsafe inside a popmax.\n")
    print(f"  {'column':<34}{'non-null':>12}{'%':>8}{'> 0':>12}{'> thr':>12}  flag")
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
            flags = []
            if c in {col for _, col in CODE_COLUMNS}:
                flags.append("<- read by code")
            if gt0 and gt0 == gtt:
                flags.append("SMALL COHORT")
            print(f"  {c:<34}{nn:>12,}{pct:>7.1f}%{gt0:>12,}{gtt:>12,}  {' '.join(flags)}")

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
    section("6. Counterfactuals -- what is each candidate fix actually worth?")
    print("Each row re-runs the full first-match chain with one substitution.")
    print("'1000G' is the count attributed to 1000G; 'flagged' is total removed.\n")

    GNOMAD_POPS = ["gnomad4__af_afr", "gnomad4__af_ami", "gnomad4__af_amr",
                   "gnomad4__af_asj", "gnomad4__af_eas", "gnomad4__af_fin",
                   "gnomad4__af_mid", "gnomad4__af_nfe", "gnomad4__af_rem",
                   "gnomad4__af_sas"]
    # gvs_mid_af / gvs_oth_af are small enough that one allele clears 0.0004
    # (see the SMALL COHORT flags in section 2), so they are excluded here --
    # and AoU's own precomputed gvs_max_af includes them.
    AOU_POPS = ["allofus250k__gvs_afr_af", "allofus250k__gvs_amr_af",
                "allofus250k__gvs_eas_af", "allofus250k__gvs_eur_af",
                "allofus250k__gvs_sas_af"]
    ESP_POPS = ["esp6500__ea_pop_af", "esp6500__aa_pop_af"]

    base = {role: expr(col) for role, col in CODE_COLUMNS}
    gnomad_global = expr("gnomad4__af")
    gnomad_popmax = coalesce_max(set(cols), GNOMAD_POPS)
    # gnomAD's own grpmax excludes the bottleneck/founder groups -- a spike in
    # the Amish or Ashkenazi subset is not evidence the variant is common.
    GNOMAD_BOTTLENECK = {"gnomad4__af_ami", "gnomad4__af_asj",
                         "gnomad4__af_fin", "gnomad4__af_rem"}
    gnomad_grpmax = coalesce_max(
        set(cols), [c for c in GNOMAD_POPS if c not in GNOMAD_BOTTLENECK]
    )
    aou_maxaf = expr("allofus250k__gvs_max_af")   # AoU's own, includes small groups
    aou_popmax = coalesce_max(set(cols), AOU_POPS)  # large groups only
    esp_popmax = coalesce_max(set(cols), ESP_POPS)

    def variant(**over):
        d = dict(base)
        d.update(over)
        return [(r, d[r]) for r, _ in CODE_COLUMNS if r != "thousandgenomes"], d["thousandgenomes"]

    scenarios = [
        ("current (af_nfe; 1000G any presence)", variant(), "presence"),
        ("A: 1000G at af_threshold", variant(), "threshold"),
        ("B: gnomAD -> global af", variant(gnomad4=gnomad_global), "presence"),
        ("C: gnomAD -> popmax, all 10 groups", variant(gnomad4=gnomad_popmax), "presence"),
        ("C': gnomAD -> grpmax (no bottleneck)", variant(gnomad4=gnomad_grpmax), "presence"),
        ("D: ESP -> max(ea, aa)", variant(esp6500=esp_popmax), "presence"),
        ("E: AoU -> gvs_max_af (incl. small)", variant(aou=aou_maxaf), "presence"),
        ("E': AoU -> popmax, large groups", variant(aou=aou_popmax), "presence"),
        ("C'+D+E' (popmax, large cohorts)",
         variant(gnomad4=gnomad_grpmax, esp6500=esp_popmax, aou=aou_popmax), "presence"),
        ("A+C'+D+E' (large-cohort popmax + A)",
         variant(gnomad4=gnomad_grpmax, esp6500=esp_popmax, aou=aou_popmax), "threshold"),
    ]
    print(f"  {'scenario':<38}{'flagged':>10}{'1000G':>10}{'1000G %':>9}{'retained':>13}")
    for label, (roles, tge), rule in scenarios:
        r = replay(conn, roles, tge, rule, thr)
        pct = 100.0 * r["thousandgenomes"] / r["flagged"] if r["flagged"] else 0.0
        print(f"  {label:<38}{r['flagged']:>10,}{r['thousandgenomes']:>10,}"
              f"{pct:>8.1f}%{total - r['flagged']:>13,}")

    section("7. Is gnomAD even looking at the 1000G-only removals?")
    print("If gnomAD annotates a variant and reports it below threshold, that is")
    print("a positive 'rare' call from ~800k samples and 1000G's presence rule is")
    print("overriding it.  If gnomAD is NULL there, 1000G is the only evidence.\n")
    guard = " AND ".join(
        f"NOT (COALESCE({expr(col)} > {thr}, 0))"
        for role, col in CODE_COLUMNS if role != "thousandgenomes"
    )
    where = f"({guard}) AND ({tg}) > 0"
    gn = expr("gnomad4__af_nfe")
    gg = gnomad_global
    vals = conn.execute(
        f"SELECT COUNT(*),"
        f" SUM(CASE WHEN {gn} IS NOT NULL THEN 1 ELSE 0 END),"
        f" SUM(CASE WHEN {gg} IS NOT NULL AND {gg} > 0 THEN 1 ELSE 0 END),"
        f" SUM(CASE WHEN {gnomad_popmax} > {thr} THEN 1 ELSE 0 END)"
        f" FROM variant WHERE {where}"
    ).fetchone()
    n, seen_nfe, seen_global, popmax_hit = (v or 0 for v in vals)
    print(f"  1000G-only removals                         {n:>12,}")
    print(f"    gnomAD annotates the site at all          {seen_nfe:>12,}  {100.0*seen_nfe/n if n else 0:>5.1f}%")
    print(f"    gnomAD global af > 0 (gnomAD has seen it) {seen_global:>12,}  {100.0*seen_global/n if n else 0:>5.1f}%")
    print(f"    gnomAD ancestry popmax > threshold        {popmax_hit:>12,}  {100.0*popmax_hit/n if n else 0:>5.1f}%")

    # ------------------------------------------------------------------------
    if args.stats:
        section("8. Cross-check against germline_filter_stats.json")
        s = json.loads(args.stats.read_text())
        for k in sorted(s):
            print(f"  {k:<28}{s[k]:>14,}" if isinstance(s[k], int) else f"  {k:<28}{s[k]:>14}")
        print("\n  The replay in section 3 counts the same first-match reasons but skips")
        print("  PoN removal and hotspot rescue, so its buckets should be slightly larger.")

    conn.close()
    print()


if __name__ == "__main__":
    main()
