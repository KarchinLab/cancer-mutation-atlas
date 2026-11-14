#!/usr/bin/env python3
"""
Query GDC API for WXS capture design assignments for TCGA cases and MAFs.

Capture kit metadata is attached to the source BAM files (Aligned Reads),
not the derived MAF files.  This script links each masked MAF to its tumour and
normal BAMs (via their aliquot ids), classifies each BAM's capture design from its
read groups, and assigns each case one design.

Usage:
    # From a GDC manifest (gdc_manifest.TCGA.txt) — standalone, no pipeline needed:
    uv run scripts/gdc_tcga_capture_kits.py Manifests/gdc_manifest.TCGA.txt output.csv

    # From metadata produced by gdc-uuid-oncotree.py (used by the Snakefile):
    uv run scripts/gdc_tcga_capture_kits.py prepared/metadata/metadata.TCGA.txt output.csv \\
        --by-maf capture_kits_by_maf.TCGA.csv

Input:  Either a GDC manifest (tab-separated, must have an 'id' column) or a
        metadata CSV from gdc-uuid-oncotree.py (must have 'file_id' and
        'submitter_id').  The manifest path is auto-detected by the presence of
        the 'id' column.
Output: per-case CSV with columns:
          submitter_id
          kit_name          = raw GDC target_capture_kit_name of the BAM the
                              design came from (may be '|'-delimited)
          kit_target_region = that BAM's target_capture_kit_target_region URL
          kit_safe_name     = the coverage DESIGN (the panel id used downstream):
                              one of the TARGET_RULES / KIT_RULES designs, the
                              'intersection' fallback, or 'excluded' when every
                              MAF of the case comes from a BAM listing only
                              EXCLUDED_TARGETS BEDs
          design_source     = how kit_safe_name was decided: target_bed,
                              kit_name, fallback or excluded
          n_designs_seen    = distinct designs among the BAMs behind the case's
                              kept MAFs (>1 means the first BAM's design was used)
        --table TSV: design_table(), cases per (design, design_source,
          target_bed, kit_name) -- the audit view of the mapping.
        --by-maf CSV, one row per MAF: file_id, submitter_id, bam_file_ids,
          target_beds (BED basenames), designs, excluded, excluded_target.
          tcga_samples and tcga_mutations drop the MAFs with excluded=True.

The design is not the final coverage region: cancer_mutation_atlas.tcga_panels
turns each MAF's design into a coverage *panel* (agilent_1.1 or
'<design>_x_agilent_1.1' for MC3 samples, the design itself otherwise), and the
tcga_capture_kit_beds rule (prepare_tcga_capture_kits.py) builds one hg38 BED per
panel at prepared/TCGA/capture_kits/<panel>.bed.
"""

from __future__ import annotations

import argparse
import re
import sys
from typing import cast

import pandas as pd
import requests

GDC_FILES_URL = "https://api.gdc.cancer.gov/files"
CASE_BATCH = 500     # cases per API request
FILE_BATCH = 500     # file IDs per manifest-lookup request
BAM_PAGE_SIZE = 5000  # generous upper bound on BAMs returned per case batch

ALIQUOT_FIELD = "cases.samples.portions.analytes.aliquots.aliquot_id"

BAM_FIELDS = ",".join([
    "file_id",
    "cases.submitter_id",
    ALIQUOT_FIELD,
    "analysis.metadata.read_groups.target_capture_kit_name",
    "analysis.metadata.read_groups.target_capture_kit_target_region",
])

MAF_FIELDS = ",".join(["file_id", "cases.submitter_id", ALIQUOT_FIELD])


# Target-BED -> coverage-design mapping, the primary classifier.  GDC records each
# read group's target BED as a URL (target_capture_kit_target_region); the key is
# its last path segment, lower-cased, after any '#' (some URLs point inside a zip).
# Only BEDs whose design we can build are listed; any other value (empty,
# 'index.html', 'earray', hash-named BEDs, ...) falls through to KIT_RULES.
TARGET_RULES = {
    "whole_exome_agilent_1.1_refseq_plus_3_boosters.targetintervals.bed": "agilent_1.1",
    "whole_exome_agilent_designed_120.targetintervals.bed": "agilent_designed_120",
    "whole_exome_agilent_plus_tcga_6k.targetintervals.bed": "agilent_plus_tcga_6k",
    "tcga_6k_genes.targetintervals.bed": "tcga_6k_genes",
    "vcrome_2_1_hg19_primary_targets.bed": "vcrome",
    "seqcap_ez_exome_v3_capture.bed": "seqcap_ez_v3",
    "seqcap_ez_exome_v2.bed": "seqcap_ez_v2",
    # WashU's hg18 BED for NimbleGen exome v2 (dead FTP).  v3 was designed on
    # hg19, so an hg18 "version 2" design is SeqCap EZ v2; we use Roche's hg19 v2.
    "hg18_nimblegen_exome_version_2.bed": "seqcap_ez_v2",
    "2.1m_human_exome.bed": "nimblegen_2.1m",
}

# Gene panels among the TARGET_RULES designs.  A BAM whose lanes were captured on
# an exome and a gene panel covers their union, which is in practice the exome
# (tcga_6k_genes is 99.5-100% inside agilent_1.1 / agilent_plus_tcga_6k, 86%
# inside agilent_designed_120), so the exome wins.  Must match
# NOT_IN_INTERSECTION in prepare_tcga_capture_kits.py.
GENE_PANEL_DESIGNS = {"tcga_6k_genes"}

# Broad designs recorded under the "Custom V2 Exome Bait" kit name that we have no
# BED for.  A BAM listing only these is dropped, along with every MAF called from it
# (a MAF is a tumour/normal pair, so either BAM being excluded excludes the MAF).
# A BAM listing one of these next to a TARGET_RULES design gets that design: its
# true coverage is their union, so this can only understate it.
EXCLUDED_TARGETS = {
    "cancer_2000gene_shift170.targetintervals.bed",
    "whole_exome_refseq_coding.targetintervals.bed",
    "whole_exome_unique_gc_sorted.targetintervals.bed",
}

# Capture-kit-name -> coverage-design mapping, used only when a BAM's target BED
# gives no answer.  Substring match, first rule wins -- order matters ("SeqCap EZ
# HGSC VCRome" must hit 'vcrome' before 'seqcap').  "Custom V2 Exome Bait" has no
# rule: Broad used that name for six different designs (TARGET_RULES /
# EXCLUDED_TARGETS), so the name alone resolves to the fallback.
KIT_RULES = [
    ("sureselect",           "agilent_v2"),    # Agilent SureSelect 38/50 Mb, XT V5
    ("vcrome",               "vcrome"),         # NimbleGen VCRome family
    ("2.1m human exome",     "nimblegen_2.1m"), # NimbleGen Sequence Capture 2.1M Human Exome Array
    ("nimblegen exome version 2", "seqcap_ez_v2"),  # hg18 nimblegen exome version 2
    ("exome library v2",     "seqcap_ez_v2"),   # NimbleGen SeqCap EZ Human Exome Library v2.0
    ("ez exome v2",          "seqcap_ez_v2"),   # NimbleGen SeqCap EZ Exome V2.0
    ("seqcap",               "seqcap_ez_v3"),   # NimbleGen SeqCap EZ Exome v3
    ("nimblegen",            "seqcap_ez_v3"),   # other NimbleGen exome designs
    ("gapfiller",            "seqcap_ez_v3"),   # NimbleGen Gapfiller
]

# Design assigned to cases with no resolvable single design (unknown kit,
# multi-design, or no kit info).  prepare_tcga_capture_kits.py builds it as the
# regions every exome design covers; an MC3 MAF on it still gets the agilent_1.1
# panel (tcga_panels.maf_panel).
FALLBACK_DESIGN = "intersection"

# kit_safe_name of a case whose every MAF is excluded.  It has no BED; its samples
# never reach samples.tsv because tcga_samples drops the excluded MAFs first.
EXCLUDED_DESIGN = "excluded"


def target_basename(url: str) -> str:
    """The target BED's file name from a target_capture_kit_target_region URL:
    the last path segment after any '#', lower-cased ('' for no URL)."""
    u = (url or "").strip()
    if not u:
        return ""
    return u.rsplit("#", 1)[-1].rstrip("/").rsplit("/", 1)[-1].lower()


def target_basenames(urls: list[str]) -> set[str]:
    """Every target BED file name across a BAM's read groups.  One read group's
    value can hold several URLs joined by '|' (e.g. an HPV probe BED plus the
    exome BED), like the kit name; each is named separately ('' dropped)."""
    return {target_basename(part) for u in urls for part in (u or "").split("|")} - {""}


def _classify(kit_name: str):
    """Map one atomic kit name to a design, or None if unknown."""
    k = kit_name.lower()
    for needle, design in KIT_RULES:
        if needle in k:
            return design
    return None


def _is_supplement(part: str) -> bool:
    """True for probe-panel add-ons (HPV capture, custom pooled probes) layered on
    top of a base exome kit -- not standalone designs, so they don't determine
    coverage and are ignored when resolving a case's design."""
    p = part.lower().strip()
    return "pooled probes" in p or "hpv" in p or re.match(r"wo\d+", p) is not None


def resolve_design(raw_kit_name: str):
    """Resolve GDC's raw target_capture_kit_name to a single coverage design.

    GDC concatenates the kit name with '|' when a harmonized BAM merged reads
    from multiple lanes/kits (e.g. 'Custom V2...|Custom V2...' for a multi-lane
    run, or 'SureSelect...|hg18 nimblegen...' for a genuine multi-kit case).
    Split on '|', drop probe supplements, classify the remaining base kit(s), and
    return the design iff they all agree -- else None (unknown kit, or a sample
    spanning two different designs; both get the fallback downstream)."""
    parts = [p.strip() for p in raw_kit_name.split("|") if p.strip()]
    parts = [p for p in parts if not _is_supplement(p)]
    if not parts:
        return None
    designs = {_classify(p) for p in parts}
    return next(iter(designs)) if len(designs) == 1 else None


def bam_design(kit_names: list[str], urls: list[str]) -> tuple[str | None, str]:
    """Classify one BAM from its read groups' kit names and target-BED URLs.

    GDC merged lanes captured on different designs into one BAM, so a BAM can
    list several target BEDs; it covers their union.  Returns (design, source):
    'target_bed' when the TARGET_RULES designs listed reduce to one (an exome
    beats a gene panel; BEDs without a design are ignored); 'fallback' (design
    None) when two different exomes are listed; 'excluded' (design None) when
    the only recognised BEDs are EXCLUDED_TARGETS; else 'kit_name' when
    resolve_design gives one; else 'fallback'."""
    targets = target_basenames(urls)
    known = {TARGET_RULES[t] for t in targets if t in TARGET_RULES}
    if len(known) > 1:
        known -= GENE_PANEL_DESIGNS
    if known:
        return (known.pop(), "target_bed") if len(known) == 1 else (None, "fallback")
    if targets & EXCLUDED_TARGETS:
        return None, "excluded"
    names = [n for n in kit_names if n]
    design = resolve_design("|".join(names)) if names else None
    return (design, "kit_name") if design else (None, "fallback")


def _aliquots(hit: dict) -> list[str]:
    return [
        a["aliquot_id"]
        for c in hit.get("cases", [])
        for s in c.get("samples", [])
        for p in s.get("portions", [])
        for an in p.get("analytes", [])
        for a in an.get("aliquots", [])
        if a.get("aliquot_id")
    ]


def fetch_mafs(file_ids: list[str]) -> list[dict]:
    """Resolve MAF file UUIDs to {file_id, submitter_id, aliquots} via the GDC
    files API.  A masked MAF lists its tumour and matched-normal aliquots."""
    mafs = []
    for i in range(0, len(file_ids), FILE_BATCH):
        batch = file_ids[i : i + FILE_BATCH]
        resp = requests.post(
            GDC_FILES_URL,
            json={
                "filters": {"op": "in", "content": {"field": "file_id", "value": batch}},
                "fields": MAF_FIELDS,
                "format": "json",
                "size": FILE_BATCH,
            },
            timeout=60,
        )
        resp.raise_for_status()
        for hit in resp.json()["data"]["hits"]:
            sids = [c.get("submitter_id") for c in hit.get("cases", []) if c.get("submitter_id")]
            if sids:
                mafs.append({"file_id": hit["file_id"], "submitter_id": sids[0],
                             "aliquots": _aliquots(hit)})
        print(
            f"  resolved {min(i + FILE_BATCH, len(file_ids))}/{len(file_ids)} MAF file IDs",
            file=sys.stderr,
        )
    return mafs


def fetch_bams(case_ids: list[str]) -> list[dict]:
    """Return every WXS BAM of the given cases, in GDC's order, as
    {file_id, submitter_id, aliquots, kit_names, urls} (one entry per read group
    in kit_names/urls)."""
    bams = []
    for i in range(0, len(case_ids), CASE_BATCH):
        batch = case_ids[i : i + CASE_BATCH]
        resp = requests.post(
            GDC_FILES_URL,
            json={
                "filters": {
                    "op": "and",
                    "content": [
                        {"op": "in", "content": {"field": "cases.submitter_id", "value": batch}},
                        {"op": "=", "content": {"field": "data_type", "value": "Aligned Reads"}},
                        {"op": "=", "content": {"field": "experimental_strategy", "value": "WXS"}},
                    ],
                },
                "fields": BAM_FIELDS,
                "format": "json",
                "size": BAM_PAGE_SIZE,
            },
            timeout=120,
        )
        resp.raise_for_status()

        for hit in resp.json()["data"]["hits"]:
            rgs = hit.get("analysis", {}).get("metadata", {}).get("read_groups", [])
            for case in hit.get("cases", []):
                sid = case.get("submitter_id")
                if not sid:
                    continue
                bams.append({
                    "file_id": hit["file_id"],
                    "submitter_id": sid,
                    "aliquots": _aliquots(hit),
                    "kit_names": [rg.get("target_capture_kit_name") or "" for rg in rgs],
                    "urls": [rg.get("target_capture_kit_target_region") or "" for rg in rgs],
                })

        print(
            f"  {min(i + CASE_BATCH, len(case_ids))}/{len(case_ids)} cases queried, "
            f"{len(bams)} BAMs found so far",
            file=sys.stderr,
        )
    return bams


def assign_designs(case_ids: list[str], mafs: list[dict], bams: list[dict]):
    """Assign a design to every case and an excluded flag to every MAF.

    A MAF is excluded iff one of its BAMs is on an EXCLUDED_TARGETS design.  A
    case's design comes from the BAMs behind its kept MAFs (all of the case's
    non-excluded BAMs if none of its MAFs link to a BAM): the first such BAM, in
    GDC's order, that carries any capture metadata.  A case with MAFs but none
    kept gets EXCLUDED_DESIGN.  Returns (case_df, maf_df)."""
    for b in bams:
        b["design"], b["source"] = bam_design(b["kit_names"], b["urls"])
    bam_by_aliquot = {a: b for b in bams for a in b["aliquots"]}

    maf_rows = []
    kept_bams: dict[str, set[str]] = {}
    has_maf: set[str] = set()
    for m in mafs:
        linked = [bam_by_aliquot[a] for a in m["aliquots"] if a in bam_by_aliquot]
        excl = [t for b in linked if b["source"] == "excluded"
                for t in sorted(target_basenames(b["urls"]) & EXCLUDED_TARGETS)]
        sid = m["submitter_id"]
        has_maf.add(sid)
        if not excl:
            kept_bams.setdefault(sid, set()).update(b["file_id"] for b in linked)
        maf_rows.append({
            "file_id": m["file_id"],
            "submitter_id": sid,
            "bam_file_ids": "|".join(b["file_id"] for b in linked),
            "target_beds": "|".join(
                "+".join(sorted(target_basenames(b["urls"]))) for b in linked),
            "designs": "|".join(b["design"] or b["source"] for b in linked),
            "excluded": bool(excl),
            "excluded_target": excl[0] if excl else "",
        })

    bams_by_case: dict[str, list[dict]] = {}
    for b in bams:
        bams_by_case.setdefault(b["submitter_id"], []).append(b)

    case_rows = []
    for sid in case_ids:
        if sid in has_maf and sid not in kept_bams:
            case_rows.append({"submitter_id": sid, "kit_name": None, "kit_target_region": None,
                              "kit_safe_name": EXCLUDED_DESIGN, "design_source": "excluded",
                              "n_designs_seen": 0})
            continue
        case_bams = bams_by_case.get(sid, [])
        cands = [b for b in case_bams if b["file_id"] in kept_bams.get(sid, set())]
        if not cands:
            cands = [b for b in case_bams if b["source"] != "excluded"]
        cands = [b for b in cands if any(b["kit_names"]) or any(b["urls"])]
        first = cands[0] if cands else {"design": None, "kit_names": [], "urls": []}
        design = first["design"]
        case_rows.append({
            "submitter_id": sid,
            "kit_name": "|".join(dict.fromkeys(n for n in first["kit_names"] if n)) or None,
            "kit_target_region": next((u for u in first["urls"] if u), None),
            "kit_safe_name": design or FALLBACK_DESIGN,
            "design_source": first["source"] if design else "fallback",
            "n_designs_seen": len({b["design"] or FALLBACK_DESIGN for b in cands}),
        })
    return pd.DataFrame(case_rows), pd.DataFrame(maf_rows)


def design_table(df: pd.DataFrame) -> pd.DataFrame:
    """Contingency table of the per-case CSV: cases per (target BED, kit name,
    how the design was decided, design).  target_bed lists the BED file names of
    the BAM the design came from ('+'-joined); kit_name its base kits, probe
    add-ons dropped (' + '-joined).  '(none)' where GDC has neither."""
    def kits(name):
        if not isinstance(name, str):
            return "(none)"
        parts = [p.strip() for p in name.split("|") if p.strip() and not _is_supplement(p)]
        return " + ".join(dict.fromkeys(parts)) or "(supplement only)"

    counts = cast(pd.Series, (
        pd.DataFrame({
            "target_bed": df["kit_target_region"]
                .map(lambda u: "+".join(sorted(target_basenames([u]))) if isinstance(u, str) else "")
                .replace("", "(none)"),
            "kit_name": df["kit_name"].map(kits),
            "design_source": df["design_source"],
            "design": df["kit_safe_name"],
        })
        .groupby(["design", "design_source", "target_bed", "kit_name"])
        .size()
    ))
    table = counts.reset_index(name="cases")
    return table.sort_values(["design", "cases"], ascending=[True, False], ignore_index=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("input", help="GDC manifest ('id' column) or metadata CSV ('file_id')")
    ap.add_argument("output", help="per-case design CSV")
    ap.add_argument("--by-maf", help="also write the per-MAF design/exclusion CSV here")
    ap.add_argument("--table", help="also write the case contingency table (TSV) here")
    args = ap.parse_args()

    df_in = pd.read_csv(args.input, sep=None, engine="python")

    if "submitter_id" in df_in.columns and "file_id" in df_in.columns:
        # metadata CSV from gdc-uuid-oncotree.py
        file_ids = df_in["file_id"].dropna().unique().tolist()
        case_ids = df_in["submitter_id"].dropna().unique().tolist()
        print(f"Input: metadata CSV — {len(file_ids)} MAFs, {len(case_ids)} unique cases",
              file=sys.stderr)
        mafs = fetch_mafs(file_ids)
    elif "id" in df_in.columns:
        # GDC manifest (tab-separated, 'id' column = file UUID)
        file_ids = df_in["id"].dropna().tolist()
        print(f"Input: GDC manifest — resolving {len(file_ids)} MAF file IDs...",
              file=sys.stderr)
        mafs = fetch_mafs(file_ids)
        case_ids = list(dict.fromkeys(m["submitter_id"] for m in mafs))
        print(f"  → {len(case_ids)} unique cases", file=sys.stderr)
    else:
        print(
            "ERROR: input file must have either 'file_id' and 'submitter_id' columns "
            "(metadata CSV) or an 'id' column (GDC manifest).",
            file=sys.stderr,
        )
        sys.exit(1)

    print(f"Querying {len(case_ids)} TCGA cases for capture kit info...", file=sys.stderr)
    bams = fetch_bams(case_ids)
    df, maf_df = assign_designs(case_ids, mafs, bams)

    df.to_csv(args.output, index=False)
    if args.by_maf:
        maf_df.to_csv(args.by_maf, index=False)

    n_unlinked = int((maf_df["bam_file_ids"] == "").sum()) if len(maf_df) else 0
    excluded = cast(pd.DataFrame, maf_df[maf_df["excluded"]]) if len(maf_df) else maf_df
    print(f"\nMAFs: {len(maf_df)} ({n_unlinked} with no linked BAM); "
          f"{len(excluded)} excluded from "
          f"{excluded['submitter_id'].nunique() if len(excluded) else 0} cases:",
          file=sys.stderr)
    if len(excluded):
        for t, n in excluded["excluded_target"].value_counts().items():
            print(f"  {n:6d}  {t}", file=sys.stderr)

    # Cases whose kept MAFs come from BAMs on more than one design.  They take
    # the first BAM's design, so report how many that arbitrary pick covers.
    mixed = cast(pd.DataFrame, df[df["n_designs_seen"] > 1])
    if len(mixed):
        print(f"\nNOTE: {len(mixed)} case(s) have BAMs on more than one design; "
              "each is assigned the first BAM's design.", file=sys.stderr)

    print(f"\nCases per design path ({len(df)} cases):", file=sys.stderr)
    for src, n in df["design_source"].value_counts().items():
        print(f"  {n:6d}  {src}", file=sys.stderr)

    table = design_table(df)
    if args.table:
        table.to_csv(args.table, sep="\t", index=False)
    print("\nTarget BED / kit -> design (cases):", file=sys.stderr)
    for design, source, bed, kit, n in table.itertuples(index=False, name=None):
        print(f"  {n:6d}  {bed[:60]:60s} {kit[:45]:45s} {source:10s} -> {design}",
              file=sys.stderr)

    print("\nDesigns needed (built by tcga_capture_kit_beds, hg38):", file=sys.stderr)
    for d in sorted(set(df["kit_safe_name"]) - {EXCLUDED_DESIGN}):
        n = int(cast(pd.Series, df["kit_safe_name"] == d).sum())
        note = "  (intersection of the exome designs)" if d == FALLBACK_DESIGN else ""
        print(f"  {d}.bed   ({n} cases){note}", file=sys.stderr)
    print(f"Wrote {len(df)} rows to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
