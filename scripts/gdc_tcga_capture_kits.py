#!/usr/bin/env python3
"""
Query GDC API for WXS capture kit assignments for TCGA cases.

Capture kit metadata is attached to the source BAM files (Aligned Reads),
not the derived MAF files.  This script looks up WXS Aligned Reads for each
case and extracts target_capture_kit_name from their read groups.

Usage:
    # From a GDC manifest (gdc_manifest.TCGA.txt) — standalone, no pipeline needed:
    uv run scripts/gdc_tcga_capture_kits.py Manifests/gdc_manifest.TCGA.txt output.csv

    # From metadata produced by gdc-uuid-oncotree.py (used by the Snakefile):
    uv run scripts/gdc_tcga_capture_kits.py prepared/metadata/metadata.TCGA.txt output.csv

Input:  Either a GDC manifest (tab-separated, must have an 'id' column) or a
        metadata CSV from gdc-uuid-oncotree.py (must have 'submitter_id').
        The manifest path is auto-detected by the presence of the 'id' column.
Output: CSV with columns: submitter_id, kit_name, kit_safe_name
          kit_name      = raw GDC target_capture_kit_name (may be '|'-delimited)
          kit_safe_name = the coverage DESIGN the kit maps to (the panel id used
                          downstream): agilent_v2, vcrome, seqcap_ez_v3, or the
                          'intersection' fallback for unknown/mixed kits.

Each design has ONE hg38 BED, built by the tcga_capture_kit_beds rule
(prepare_tcga_capture_kits.py) at prepared/TCGA/capture_kits/<design>.bed.
Many vendor kits collapse onto each design (see KIT_RULES below); the per-kit
names themselves never become panels.
"""

import re
import sys
from typing import cast

import pandas as pd
import requests

GDC_FILES_URL = "https://api.gdc.cancer.gov/files"
CASE_BATCH = 500     # cases per API request
FILE_BATCH = 500     # file IDs per manifest-lookup request
BAM_PAGE_SIZE = 5000  # generous upper bound on BAMs returned per case batch

BAM_FIELDS = ",".join([
    "cases.submitter_id",
    "analysis.metadata.read_groups.target_capture_kit_name",
    "analysis.metadata.read_groups.target_capture_kit_target_region",
])

MAF_FIELDS = "file_id,cases.submitter_id"


# Capture-kit -> coverage-design mapping.  TCGA WXS used ~20 vendor kits but we
# only have hg38 target BEDs for a few canonical designs; each kit maps to the
# design whose regions best represent it.  prepare_tcga_capture_kits.py supplies
# the actual BED for each design.  Substring match, first rule wins -- order
# matters ("SeqCap EZ HGSC VCRome" must hit 'vcrome' before 'seqcap').
KIT_RULES = [
    ("custom v2 exome bait", "agilent_v2"),    # Broad custom Agilent bait
    ("sureselect",           "agilent_v2"),    # Agilent SureSelect 38/50 Mb, XT V5
    ("vcrome",               "vcrome"),         # NimbleGen VCRome family
    ("seqcap",               "seqcap_ez_v3"),   # NimbleGen SeqCap EZ Exome v2/v3
    ("nimblegen",            "seqcap_ez_v3"),   # other NimbleGen exome designs
    ("gapfiller",            "seqcap_ez_v3"),   # NimbleGen Gapfiller
]

# Panel assigned to cases with no resolvable single design (unknown kit,
# multi-design, or no kit info).  prepare_tcga_capture_kits.py builds its BED as
# the intersection of all real designs present.
FALLBACK_DESIGN = "intersection"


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
    spanning two different designs; both are dropped downstream)."""
    parts = [p.strip() for p in raw_kit_name.split("|") if p.strip()]
    parts = [p for p in parts if not _is_supplement(p)]
    if not parts:
        return None
    designs = {_classify(p) for p in parts}
    return next(iter(designs)) if len(designs) == 1 else None


def fetch_submitter_ids(file_ids: list[str]) -> list[str]:
    """Resolve MAF file UUIDs → unique case submitter_ids via the GDC files API.

    Deduplicated by case: the sample unit downstream is the case (submitter_id),
    so several aliquot MAFs from one case collapse to a single row."""
    submitter_ids = []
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
            for case in hit.get("cases", []):
                sid = case.get("submitter_id")
                if sid:
                    submitter_ids.append(sid)
        print(
            f"  resolved {min(i + FILE_BATCH, len(file_ids))}/{len(file_ids)} file IDs",
            file=sys.stderr,
        )
    return list(dict.fromkeys(submitter_ids))  # deduplicate, preserve order


def fetch_kit_by_case(case_ids: list[str]) -> tuple[dict[str, tuple[str, str]], dict[str, set[str]]]:
    """Return ({submitter_id: (kit_name, kit_url)}, {submitter_id: {kit_name, ...}}).

    The first is the kit the case is assigned: the first one GDC returns for it.
    The second records *every* distinct kit seen for the case, so a case whose
    aliquots were captured on different kits can be counted rather than silently
    resolved to whichever came back first.  Nothing acts on the second yet --
    assigning per-aliquot kits (and so giving such a patient the union of their
    designs at collation) would need the kit keyed by aliquot, not by case.
    """
    kit_by_case: dict[str, tuple[str, str]] = {}
    kits_seen: dict[str, set[str]] = {}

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
            for case in hit.get("cases", []):
                sid = case.get("submitter_id")
                if not sid:
                    continue
                for rg in (
                    hit.get("analysis", {})
                    .get("metadata", {})
                    .get("read_groups", [])
                ):
                    name = rg.get("target_capture_kit_name")
                    url = rg.get("target_capture_kit_target_region") or ""
                    if name:
                        kits_seen.setdefault(sid, set()).add(name)
                        kit_by_case.setdefault(sid, (name, url))
                        break

        n_done = min(i + CASE_BATCH, len(case_ids))
        print(
            f"  {n_done}/{len(case_ids)} cases queried, {len(kit_by_case)} kits found so far",
            file=sys.stderr,
        )

    return kit_by_case, kits_seen


def main() -> None:
    input_path = sys.argv[1]
    output_path = sys.argv[2]

    df_in = pd.read_csv(input_path, sep=None, engine="python")

    if "submitter_id" in df_in.columns:
        # metadata CSV from gdc-uuid-oncotree.py
        case_ids = df_in["submitter_id"].dropna().unique().tolist()
        print(
            f"Input: metadata CSV — {len(case_ids)} unique cases",
            file=sys.stderr,
        )
    elif "id" in df_in.columns:
        # GDC manifest (tab-separated, 'id' column = file UUID)
        file_ids = df_in["id"].dropna().tolist()
        print(
            f"Input: GDC manifest — resolving {len(file_ids)} file IDs to case submitter_ids...",
            file=sys.stderr,
        )
        case_ids = fetch_submitter_ids(file_ids)
        print(f"  → {len(case_ids)} unique cases", file=sys.stderr)
    else:
        print(
            "ERROR: input file must have either a 'submitter_id' column (metadata CSV) "
            "or an 'id' column (GDC manifest).",
            file=sys.stderr,
        )
        sys.exit(1)

    print(f"Querying {len(case_ids)} TCGA cases for capture kit info...", file=sys.stderr)

    kit_by_case, kits_seen = fetch_kit_by_case(case_ids)

    rows = []
    for sid in case_ids:
        name = kit_by_case[sid][0] if sid in kit_by_case else None
        design = resolve_design(name) if name else None
        rows.append({"submitter_id": sid, "kit_name": name, "kit_safe_name": design})

    df = pd.DataFrame(rows)

    # Cases we can't pin to a single design (unknown kit, multi-design, or no kit
    # info in GDC) fall back to the FALLBACK_DESIGN panel — the intersection of all
    # real designs (built by prepare_tcga_capture_kits.py).  The intersection is
    # the conservative denominator: regions covered by every kit, so a variant
    # there is assayable regardless of which kit the case actually used.
    n_fallback = int(cast(pd.Series, df["kit_safe_name"].isna()).sum())
    df["kit_safe_name"] = df["kit_safe_name"].fillna(FALLBACK_DESIGN)

    # Cases whose aliquots were captured on more than one kit.  They are assigned
    # the first kit GDC returned, so this is the size of what that arbitrary pick
    # papers over -- report it rather than leave it invisible.
    mixed = {sid: sorted(k) for sid, k in kits_seen.items() if len(k) > 1}
    df["n_kits_seen"] = df["submitter_id"].map(lambda s: len(kits_seen.get(s, ())))
    if mixed:
        print(
            f"\nNOTE: {len(mixed)} case(s) have aliquots on more than one capture kit; "
            "each is assigned the first kit GDC returned.", file=sys.stderr)
        for sid, kits in list(mixed.items())[:10]:
            print(f"    {sid}: {', '.join(kits)}", file=sys.stderr)
        if len(mixed) > 10:
            print(f"    ... and {len(mixed) - 10} more", file=sys.stderr)

    df.to_csv(output_path, index=False)

    # Summary: how each raw kit string resolved to a design.
    print(f"\nRaw kit -> design ({len(df)} cases):", file=sys.stderr)
    summary = cast(
        pd.Series,
        df.assign(kit_name=df["kit_name"].fillna("(no kit info in GDC)"))
        .groupby(["kit_name", "kit_safe_name"]).size(),
    ).sort_values(ascending=False)
    # A two-column groupby yields a MultiIndex, so each key is a (kit, design)
    # pair -- the stubs only promise Hashable.
    for key, count in summary.items():
        kit, design = cast(tuple[str, str], key)
        print(f"  {count:6d}  {kit:60s} -> {design}", file=sys.stderr)

    print("\nDesigns needed (built by tcga_capture_kit_beds, hg38):", file=sys.stderr)
    for d in sorted(df["kit_safe_name"].unique()):
        n = int(cast(pd.Series, df["kit_safe_name"] == d).sum())
        note = "  (intersection of the other designs)" if d == FALLBACK_DESIGN else ""
        print(f"  {d}.bed   ({n} cases){note}", file=sys.stderr)
    print(f"\nAll {len(df)} cases mapped ({n_fallback} via the "
          f"'{FALLBACK_DESIGN}' fallback).", file=sys.stderr)
    print(f"Wrote {len(df)} rows to {output_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
