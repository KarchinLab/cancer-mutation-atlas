#!/usr/bin/env python3
"""Aggregate-only audit of every AACR-GENIE exclusion, per panel (CMA-122).

Pulls the GENIE artifact-filter outputs together into one report so the
exclusions can be reviewed side by side, outside the restricted environment:

  panels        One row per SEQ_ASSAY_ID: the panel-QC stats behind the
                data-driven dropout rules, the dropout decision and reason, the
                new bad-data counts (panel_bad_data_stats.tsv), and MAF-row
                attrition through each prep step -- panel dropout, site
                blacklist, liftover unmapped, hg38 ref validation.  The last
                two are only counted per study by the workflow; they are split
                per panel here by mapping each row's sample to its panel.
  bad_rows      From panel_bad_data_rows.tsv: counts per read-count check and
                per ref status, how many of those rows the existing exclusions
                already remove (dropped panel, site blacklist) and how many
                would reach the atlas, the ref-vs-genome substitution matrix for
                SNV mismatches, and whether each panel's bad rows are spread
                over many samples or concentrated in a few.
  depth_gap     From the raw MAF: the |alt + ref - depth| / depth distribution
                and row counts above several cutoffs, per panel and split SNV vs
                indel, for choosing bad_data.max_depth_discrepancy.
  study_stats   The study-level JSONs, embedded as-is.

Everything written is aggregate: counts, ratios, quantiles, and GENIE
SEQ_ASSAY_ID names.  No sample IDs, patient IDs or variant positions are
emitted.  --self-check (on by default) scans every string in the output for
known sample and patient IDs and refuses to write if it finds one.

Two roots are involved (see scripts/duplicate_audit_feasibility.py):

  <out>   the workflow's OUT tree, <cwd>/prepared, where <cwd> is workflow/.
  <base>  config.yaml's base_dir, holding data/.  Normally outside the repo.

Usage (from the repository root):
    A=<out>/AACR_genie
    uv run python scripts/genie_exclusion_audit.py \\
        --genie-maf            <base>/data/AACR_genie/v20/data_mutations_extended.txt \\
        --genie-clinical       <base>/data/AACR_genie/v20/data_clinical_sample.txt \\
        --bad-data-stats       $A/panel_bad_data_stats.tsv \\
        --bad-data-rows        $A/panel_bad_data_rows.tsv \\
        --freq-summary         $A/panel_freq_stats_summary.tsv \\
        --dropout-list         $A/panel_dropout_list.tsv \\
        --site-blacklist       $A/site_blacklist.tsv \\
        --filtered-maf         $A/mutations_artifact_filtered.txt \\
        --unmapped             $A/mutations_unmapped.bed \\
        --mutations            $A/mutations.tsv \\
        --artifact-stats       $A/artifact_filter_stats.json \\
        --samples-dropout-stats $A/samples_dropout_stats.json \\
        --ref-validation-stats $A/ref_validation_stats.json \\
        --prep-stats           $A/prep_stats.json \\
        --liftover-stats       $A/liftover_stats.json \\
        --out                  genie_exclusion_audit.json \\
        --out-panels           genie_exclusion_audit_panels.tsv

Every input is optional; sections whose inputs are absent are reported as
"skipped" so a partial run still returns something useful.  --genie-clinical
is needed for anything split per panel beyond panel_bad_data_*.tsv.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Iterator
from pathlib import Path
from typing import Any, cast

import pandas as pd

REPO = Path(__file__).resolve().parent.parent

#: Read-count checks, in the order compute_panel_bad_data_stats reports them.
DEPTH_CHECKS = ("negative_count", "alt_gt_depth", "depth_sum_mismatch")

#: Depth-gap cutoffs to count rows above (the workflow default is 0.10).
GAP_THRESHOLDS = (0.02, 0.05, 0.10, 0.20, 0.50)

QUANTILES = (0.50, 0.90, 0.95, 0.99)

NO_PANEL = "<no panel>"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    base = "<base>/data/AACR_genie/v20/"
    out = "<out>/AACR_genie/"
    for flag, where in [
        ("--genie-maf", base + "data_mutations_extended.txt (raw hg19 MAF)"),
        ("--genie-clinical", base + "data_clinical_sample.txt (sample -> panel)"),
        ("--bad-data-stats", out + "panel_bad_data_stats.tsv"),
        ("--bad-data-rows", out + "panel_bad_data_rows.tsv"),
        ("--freq-summary", out + "panel_freq_stats_summary.tsv"),
        ("--dropout-list", out + "panel_dropout_list.tsv"),
        ("--site-blacklist", out + "site_blacklist.tsv"),
        ("--filtered-maf", out + "mutations_artifact_filtered.txt"),
        ("--unmapped", out + "mutations_unmapped.bed"),
        ("--mutations", out + "mutations.tsv (final, hg38)"),
        ("--artifact-stats", out + "artifact_filter_stats.json"),
        ("--samples-dropout-stats", out + "samples_dropout_stats.json"),
        ("--ref-validation-stats", out + "ref_validation_stats.json"),
        ("--prep-stats", out + "prep_stats.json"),
        ("--liftover-stats", out + "liftover_stats.json"),
    ]:
        p.add_argument(flag, type=Path, default=None, help=where)
    p.add_argument("--curated-blacklist", type=Path,
                   default=REPO / "workflow/resources/genie_panel_blacklist.tsv",
                   help="Curated site blacklist (default: the repo's copy)")
    p.add_argument("--out", required=True, type=Path, help="Output JSON (aggregate-only)")
    p.add_argument("--out-panels", type=Path, default=None,
                   help="Optional per-panel TSV (the JSON's 'panels' section, flat)")
    p.add_argument("--self-check", action=argparse.BooleanOptionalAction, default=True,
                   help="Refuse to write if a sample/patient ID is in the output (default on)")
    return p.parse_args()


# --- helpers --------------------------------------------------------------

def _present(path: Path | None) -> bool:
    return path is not None and path.exists()


def _skipped(reason: str) -> dict:
    return {"status": "skipped", "reason": reason}


def _read_tsv(path: Path, **kw: Any) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", **kw)


# pandas' stubs type df[col] and df[[cols]] loosely; these pin the types.
def _col(df: pd.DataFrame, name: str) -> pd.Series:
    return cast(pd.Series, df[name])


def _cols(df: pd.DataFrame, names: list[str]) -> pd.DataFrame:
    return cast(pd.DataFrame, df[names])


def _num(df: pd.DataFrame, name: str) -> pd.Series:
    return cast(pd.Series, pd.to_numeric(df[name], errors="coerce"))


def _quantiles(values: pd.Series) -> dict:
    values = values.dropna()
    if values.empty:
        return {"n": 0}
    qs = values.quantile(list(QUANTILES))
    return {
        "n": len(values),
        "mean": round(float(values.mean()), 4),
        **{f"p{int(q * 100)}": round(float(qs.loc[q]), 4) for q in QUANTILES},
        "max": round(float(values.max()), 4),
    }


def _variant_class(ref: pd.Series, alt: pd.Series) -> pd.Series:
    """SNV / MNP / DEL / INS from MAF alleles ('-' marks an indel side)."""
    ref = ref.fillna("").astype(str)
    alt = alt.fillna("").astype(str)
    cls = pd.Series("OTHER", index=ref.index, dtype=object)
    same = ref.str.len() == alt.str.len()
    cls[same & (ref.str.len() == 1)] = "SNV"
    cls[same & (ref.str.len() > 1)] = "MNP"
    cls[(alt == "-") | (~same & (ref.str.len() > alt.str.len()))] = "DEL"
    cls[(ref == "-") | (~same & (ref.str.len() < alt.str.len()))] = "INS"
    return cls


def _sample_to_panel(clinical: Path | None) -> dict[str, str] | None:
    if not _present(clinical):
        return None
    df = _read_tsv(cast(Path, clinical), comment="#", dtype=str,
                   usecols=["SAMPLE_ID", "SEQ_ASSAY_ID"])
    return dict(zip(df["SAMPLE_ID"], df["SEQ_ASSAY_ID"], strict=True))


def _rows_per_panel(samples: pd.Series, s2p: dict[str, str]) -> pd.Series:
    return samples.map(s2p).fillna(NO_PANEL).value_counts()


def _unmapped_samples(path: Path) -> pd.Series:
    """Sample ids from a liftOver unmapped BED (name col = ref|alt|sample|ad|dp)."""
    samples = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            samples.append(fields[3].split("|")[2] if len(fields) > 3 else "")
    return pd.Series(samples, dtype=object)


# --- sections -------------------------------------------------------------

def panel_table(args: argparse.Namespace, s2p: dict[str, str] | None) -> pd.DataFrame:
    """One row per panel: QC stats, dropout decision, bad-data counts, attrition."""
    frames: list[pd.DataFrame] = []

    if _present(args.freq_summary):
        fs = _read_tsv(args.freq_summary)
        fs["artifact_ratio"] = fs["n_var_gt5pct"] / fs["n_unique_variants"].replace(0, pd.NA)
        frames.append(_cols(fs, ["panel", "n_samples", "n_samples_with_normal",
                                 "n_unique_variants", "n_var_gt5pct", "artifact_ratio"]))
    if _present(args.bad_data_stats):
        frames.append(_read_tsv(args.bad_data_stats))
    if _present(args.site_blacklist):
        sb = _read_tsv(args.site_blacklist, dtype=str)
        per_panel = cast(pd.Series, sb.groupby("panel").size())
        frames.append(per_panel.rename("n_site_blacklist_entries").reset_index())

    # Attrition through prep, all per MAF row.
    if s2p is not None:
        steps: dict[str, pd.Series] = {}
        if _present(args.genie_maf):
            maf = _read_tsv(args.genie_maf, dtype=str, usecols=["Tumor_Sample_Barcode"])
            steps["rows_raw"] = _rows_per_panel(_col(maf, "Tumor_Sample_Barcode"), s2p)
        if _present(args.filtered_maf):
            f = _read_tsv(args.filtered_maf, dtype=str, usecols=["Tumor_Sample_Barcode"])
            steps["rows_after_artifact_filter"] = _rows_per_panel(
                _col(f, "Tumor_Sample_Barcode"), s2p)
        if _present(args.unmapped):
            steps["rows_liftover_unmapped"] = _rows_per_panel(_unmapped_samples(args.unmapped), s2p)
        if _present(args.mutations):
            m = _read_tsv(args.mutations, dtype=str, usecols=["sample"])
            steps["rows_final"] = _rows_per_panel(_col(m, "sample"), s2p)
        if steps:
            frames.append(pd.DataFrame(steps).rename_axis("panel").reset_index())

    if _present(args.dropout_list):
        dl = _read_tsv(args.dropout_list)
        frames.append(_cols(dl, ["panel", "reason"])
                      .rename(columns={"reason": "dropout_reason"}))

    if not frames:
        return pd.DataFrame(columns=["panel"])
    table = frames[0]
    for f in frames[1:]:
        table = table.merge(f, on="panel", how="outer")
    if "dropout_reason" not in table.columns:
        table["dropout_reason"] = pd.NA
    table["dropped"] = table["dropout_reason"].notna()

    cols = set(table.columns)
    if {"rows_raw", "rows_after_artifact_filter"} <= cols:
        raw = table["rows_raw"].fillna(0)
        after = table["rows_after_artifact_filter"].fillna(0)
        table["rows_removed_panel_dropout"] = raw.where(table["dropped"], 0)
        table["rows_removed_site_blacklist"] = (raw - after).where(~table["dropped"], 0)
    if {"rows_after_artifact_filter", "rows_liftover_unmapped", "rows_final"} <= cols:
        # validate_refs is the only step between liftover and mutations.tsv
        # that drops rows, so the remainder is its per-panel drop count.
        table["rows_removed_hg38_ref"] = (
            table["rows_after_artifact_filter"].fillna(0)
            - table["rows_liftover_unmapped"].fillna(0)
            - table["rows_final"].fillna(0)
        )
    for c in table.columns:
        if c.startswith(("rows_", "n_")):
            table[c] = table[c].astype("Int64")
    return table.sort_values("panel").reset_index(drop=True)


def _site_blacklist_keys(args: argparse.Namespace) -> tuple[set, set] | None:
    """(panel, chrom, pos, ref, alt) keys, and wildcard (chrom, pos, ref, alt) keys."""
    frames = [_read_tsv(p, dtype=str) for p in (args.site_blacklist, args.curated_blacklist)
              if _present(p)]
    if not frames:
        return None
    bl = pd.concat(frames, ignore_index=True)
    key = ["chrom", "pos", "ref", "alt"]
    wild = bl["panel"] == "*"
    per_panel = set(bl.loc[~wild, ["panel", *key]].itertuples(index=False, name=None))
    anywhere = set(bl.loc[wild, key].itertuples(index=False, name=None))
    return per_panel, anywhere


def _fate(rows: pd.DataFrame, dropped: set[str], bl: tuple[set, set] | None) -> pd.Series:
    """Where each flagged row ends up: dropped_panel, site_blacklist, or reaches_atlas."""
    fate = pd.Series("reaches_atlas", index=rows.index, dtype=object)
    if bl is not None:
        per_panel, anywhere = bl
        keys = zip(rows["panel"], rows["contig"], rows["pos"], rows["ref"], rows["alt"],
                   strict=True)
        hit = [(k in per_panel) or (k[1:] in anywhere) for k in keys]
        fate[pd.Series(hit, index=rows.index)] = "site_blacklist"
    fate[rows["panel"].isin(sorted(dropped))] = "dropped_panel"
    return fate


def bad_rows_section(args: argparse.Namespace, dropped: set[str] | None) -> dict:
    if not _present(args.bad_data_rows):
        return _skipped("no --bad-data-rows")
    rows = _read_tsv(args.bad_data_rows, dtype=str, keep_default_na=False)
    bl = _site_blacklist_keys(args)
    rows["fate"] = _fate(rows, dropped or set(), bl)
    rows["variant_class"] = _variant_class(_col(rows, "ref"), _col(rows, "alt"))
    reason = _col(rows, "bad_depth_reason").fillna("")

    def by_fate(mask: pd.Series) -> dict:
        sub = rows.loc[mask]
        return {"n_rows": len(sub), "n_panels": int(sub["panel"].nunique()),
                **{f: int(n) for f, n in sub["fate"].value_counts().items()}}

    ref_flag = rows["ref_status"].isin(["mismatch", "revcomp"])
    snv_mm = rows.loc[(rows["ref_status"] == "mismatch") & (rows["variant_class"] == "SNV")]

    # Concentration: are a panel's bad rows spread over its samples, or a few?
    concentration = {}
    for panel, grp in rows.groupby("panel"):
        per_sample = cast(pd.Series, grp.groupby("sample").size())
        concentration[str(panel)] = {
            "n_flagged_rows": len(grp),
            "n_samples_with_flagged_rows": len(per_sample),
            "top_sample_share": round(float(per_sample.max() / len(grp)), 4),
            "top5_samples_share": round(float(per_sample.nlargest(5).sum() / len(grp)), 4),
        }

    return {
        "status": "ok",
        "fate_definitions": {
            "dropped_panel": "panel is in panel_dropout_list.tsv",
            "site_blacklist": "site in site_blacklist.tsv or the curated TSV (panel or '*')",
            "reaches_atlas": "neither; the row survives the artifact filter",
        },
        "site_blacklist_checked": bl is not None,
        "n_rows": len(rows),
        "depth_checks": {c: by_fate(reason.str.contains(c, regex=False)) for c in DEPTH_CHECKS},
        "depth_reason_combinations": {
            str(k): int(v) for k, v in reason.loc[reason != ""].value_counts().items()
        },
        "ref_status": {
            s: {cls: by_fate((rows["ref_status"] == s) & (rows["variant_class"] == cls))
                for cls in sorted(rows.loc[rows["ref_status"] == s, "variant_class"].unique())}
            for s in ("mismatch", "revcomp")
        },
        "depth_and_ref_both_flagged": int(((reason != "") & ref_flag).sum()),
        "snv_mismatch_substitutions": {
            f"{r}>{g}": int(n)
            for (r, g), n in snv_mm.groupby(["ref", "genome_ref"]).size().items()
        },
        "per_panel_concentration": concentration,
    }


def depth_gap_section(args: argparse.Namespace, s2p: dict[str, str] | None) -> dict:
    if not _present(args.genie_maf):
        return _skipped("no --genie-maf")
    want = ["Tumor_Sample_Barcode", "Reference_Allele", "Tumor_Seq_Allele2",
            "t_alt_count", "t_ref_count", "t_depth"]
    header = _read_tsv(args.genie_maf, nrows=0).columns
    maf = _read_tsv(args.genie_maf, dtype=str, usecols=[c for c in want if c in header])
    missing = [c for c in ("t_alt_count", "t_ref_count", "t_depth") if c not in maf.columns]
    if missing:
        return _skipped(f"raw MAF lacks {missing}")

    alt, ref, depth = (_num(maf, c) for c in ("t_alt_count", "t_ref_count", "t_depth"))
    # Same formula as bad_read_count_flags; rows with a count missing or
    # depth <= 0 are left out of the distribution.
    usable = alt.notna() & ref.notna() & depth.gt(0)
    gap = ((alt + ref - depth).abs() / depth).where(usable)
    kind = _variant_class(_col(maf, "Reference_Allele"), _col(maf, "Tumor_Seq_Allele2"))
    kind = kind.where(kind.isin(["SNV", "MNP"]), "indel").replace("MNP", "SNV")
    panel = (_col(maf, "Tumor_Sample_Barcode").map(s2p).fillna(NO_PANEL)
             if s2p is not None else pd.Series(NO_PANEL, index=maf.index))

    def summarise(mask: pd.Series) -> dict:
        g = gap[mask]
        return {
            "n_rows": int(mask.sum()),
            "n_with_all_counts": int(g.notna().sum()),
            "gap": _quantiles(g),
            **{f"n_gap_gt_{t:g}": int(g.gt(t).sum()) for t in GAP_THRESHOLDS},
        }

    everything = pd.Series(True, index=maf.index)
    return {
        "status": "ok",
        "formula": "|t_alt_count + t_ref_count - t_depth| / t_depth, rows with all counts and depth > 0",
        "cohort": {k: summarise(kind == k) for k in ("SNV", "indel")} | {
            "all": summarise(everything)},
        "per_panel": {
            str(p): {k: summarise((panel == p) & (kind == k)) for k in ("SNV", "indel")}
            for p in sorted(panel.unique())
        } if s2p is not None else _skipped("no --genie-clinical"),
    }


def study_stats(args: argparse.Namespace) -> dict:
    out = {}
    for name in ("artifact_stats", "samples_dropout_stats", "ref_validation_stats",
                 "prep_stats", "liftover_stats"):
        path = getattr(args, name)
        out[name] = json.loads(path.read_text()) if _present(path) else _skipped(f"no --{name.replace('_', '-')}")
    return out


# --- redaction ------------------------------------------------------------

def _strings(obj: Any) -> Iterator[str]:
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield str(k)
            yield from _strings(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _strings(v)
    elif isinstance(obj, str):
        yield obj


def assert_no_identifiers(report: dict, panels: pd.DataFrame, args: argparse.Namespace) -> None:
    """Refuse to write if a sample or patient ID appears anywhere in the output.

    Panel names are assay identifiers, not subject data, and are intended to
    appear.  Exact-match on every string (keys, values, TSV cells); the audit
    never builds strings out of IDs, so a substring leak would mean a bug of a
    different kind.
    """
    ids: set[str] = set()
    if _present(args.genie_clinical):
        c = _read_tsv(args.genie_clinical, comment="#", dtype=str,
                      usecols=lambda col: col in {"SAMPLE_ID", "PATIENT_ID"})
        for col in c.columns:
            ids |= set(c[col].dropna())
    if _present(args.bad_data_rows):
        ids |= set(_read_tsv(args.bad_data_rows, dtype=str, usecols=["sample"])["sample"].dropna())
    ids.discard("")
    if not ids:
        print("WARNING: no --genie-clinical or --bad-data-rows; ID self-check had no IDs to "
              "look for", file=sys.stderr)
        return

    out_strings = set(_strings(report))
    out_strings |= {str(v) for v in panels.astype(str).to_numpy().ravel()}
    out_strings |= set(map(str, panels.columns))
    leaked = out_strings & ids
    if leaked:
        raise SystemExit(
            f"REDACTION FAILURE: {len(leaked)} sample/patient identifier(s) in the output; "
            f"refusing to write. First: {next(iter(leaked))[:8]}..."
        )


def main() -> None:
    args = parse_args()
    s2p = _sample_to_panel(args.genie_clinical)

    panels = panel_table(args, s2p)
    dropped = (set(_read_tsv(args.dropout_list)["panel"])
               if _present(args.dropout_list) else None)

    report = {
        # File names only: the directory layout of the restricted environment
        # has no business leaving it.
        "inputs": {k: (v.name if _present(v) else None)
                   for k, v in vars(args).items()
                   if isinstance(v, Path) and k not in ("out", "out_panels")},
        "panels": json.loads(cast(str, panels.to_json(orient="records"))),
        "bad_rows": bad_rows_section(args, dropped),
        "depth_gap": depth_gap_section(args, s2p),
        "study_stats": study_stats(args),
    }

    if args.self_check:
        assert_no_identifiers(report, panels, args)

    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(f"wrote {args.out}")
    if args.out_panels is not None:
        panels.to_csv(args.out_panels, sep="\t", index=False)
        print(f"wrote {args.out_panels}")
    for key in ("bad_rows", "depth_gap"):
        if report[key].get("status") == "skipped":
            print(f"  {key}: skipped ({report[key]['reason']})")


if __name__ == "__main__":
    main()
