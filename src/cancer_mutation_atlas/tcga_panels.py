"""TCGA coverage panels: which hg38 region each open masked MAF could hold calls in.

GDC's open masked MAFs went through MC3's masking.  For a MAF whose tumour sample
is in MC3, calls outside Broad's agilent_1.1 target region are almost all removed
whatever kit the sample was captured on, so its panel is agilent_1.1, or its
design intersected with agilent_1.1 when the design is smaller.  A MAF whose tumour
sample is not in MC3 is not consistently clipped, so its panel is its own capture
design.  See notes/2026-10-17-tcga-capture-beds.md.

Panel ids are the BED names prepare_tcga_capture_kits.py builds: a design id, or
'<design>_x_agilent_1.1' for a clipped smaller design.  Identical regions share an
id (every MC3 MAF on an exome gets 'agilent_1.1'), so a case's MAFs can be
compared by panel id.
"""

from __future__ import annotations

from collections.abc import Collection, Mapping
from typing import cast

import pandas as pd

BROAD_DESIGN = "agilent_1.1"
# Must match FALLBACK_DESIGN / EXCLUDED_DESIGN in scripts/gdc_tcga_capture_kits.py.
FALLBACK_DESIGN = "intersection"
EXCLUDED_DESIGN = "excluded"
# Designs that captured less than agilent_1.1; for MC3 MAFs they are clipped to it.
SMALLER_THAN_BROAD = frozenset(
    {"agilent_designed_120", "agilent_plus_tcga_6k", "tcga_6k_genes", "nimblegen_2.1m"}
)
CLIPPED_SUFFIX = f"_x_{BROAD_DESIGN}"
# Values the per-MAF 'designs' column holds for a BAM without a design.
_NO_DESIGN = {"", "fallback", EXCLUDED_DESIGN}


def maf_design(bam_designs: object, case_design: object) -> str:
    """A MAF's capture design: that of its linked BAMs when they name one design,
    else its case's design (the fallback when the case has none).

    `bam_designs` is capture_kits_by_maf.TCGA.csv's '|'-joined 'designs' column
    (tumour and normal BAM)."""
    parts = set(str(bam_designs).split("|")) if isinstance(bam_designs, str) else set()
    parts -= _NO_DESIGN
    if len(parts) == 1:
        return parts.pop()
    return case_design if isinstance(case_design, str) and case_design else FALLBACK_DESIGN


def maf_panel(design: str, in_mc3: bool) -> str:
    """The panel id for a MAF on `design` (see module docstring)."""
    if not in_mc3:
        return design
    if design in SMALLER_THAN_BROAD:
        return f"{design}{CLIPPED_SUFFIX}"
    return BROAD_DESIGN


def panel_design(panel: str) -> tuple[str, bool]:
    """(design, clipped to agilent_1.1) for a panel id."""
    if panel.endswith(CLIPPED_SUFFIX):
        return panel[: -len(CLIPPED_SUFFIX)], True
    return panel, False


def tumor_sample(barcode: object) -> str:
    """A tumour aliquot barcode cut to the sample vial (TCGA-XX-XXXX-01A)."""
    return str(barcode)[:16] if isinstance(barcode, str) else ""


def assign_panels(
    by_maf: pd.DataFrame,
    case_designs: pd.DataFrame,
    metadata: pd.DataFrame,
    mc3_samples: Collection[str],
) -> pd.DataFrame:
    """One row per MAF in `metadata`: file_id, submitter_id, tumor_sample_barcode,
    design, in_mc3, panel, excluded, excluded_target.

    `by_maf` is capture_kits_by_maf.TCGA.csv, `case_designs` capture_kits.TCGA.csv
    (submitter_id, kit_safe_name), `metadata` metadata.TCGA.txt (file_id,
    submitter_id, tumor_sample_barcode).  A MAF missing from `by_maf` takes its
    case's design; an excluded MAF gets no panel."""
    mc3 = list(set(mc3_samples))
    df = cast(pd.DataFrame, metadata[["file_id", "submitter_id", "tumor_sample_barcode"]])
    df = df.drop_duplicates(subset="file_id")
    df = df.merge(cast(pd.DataFrame, by_maf[["file_id", "designs", "excluded", "excluded_target"]]),
                  on="file_id", how="left")
    cases = cast(pd.DataFrame, case_designs[["submitter_id", "kit_safe_name"]])
    df = df.merge(cases.drop_duplicates(subset="submitter_id"), on="submitter_id", how="left")
    df["excluded"] = df["excluded"].astype("boolean").fillna(False).astype(bool) | (
        df["kit_safe_name"] == EXCLUDED_DESIGN
    )
    df["excluded_target"] = df["excluded_target"].fillna("")
    df["design"] = [maf_design(d, c) for d, c in zip(df["designs"], df["kit_safe_name"])]
    df["in_mc3"] = df["tumor_sample_barcode"].map(tumor_sample).isin(mc3)
    df["panel"] = [
        "" if excl else maf_panel(d, m)
        for d, m, excl in zip(df["design"], df["in_mc3"], df["excluded"])
    ]
    return cast(pd.DataFrame, df[["file_id", "submitter_id", "tumor_sample_barcode", "design",
                                  "in_mc3", "panel", "excluded", "excluded_target"]])


def select_largest_panel(panels: pd.DataFrame, panel_bp: Mapping[str, int]) -> pd.Series:
    """Per case, keep the MAFs on its largest panel.

    `panels` has submitter_id and panel (one row per MAF); `panel_bp` maps each
    panel that has a BED to its size.  A MAF is kept iff its panel is its case's
    largest (ties broken by panel id, so a case keeps one panel); MAFs on a panel
    with no BED are never kept.  Returns a boolean Series aligned to `panels`."""
    size = panels["panel"].map(lambda p: panel_bp.get(p, -1))
    ranked = pd.DataFrame({"case": panels["submitter_id"], "panel": panels["panel"], "size": size})
    ranked = cast(pd.DataFrame, ranked[ranked["size"] >= 0])
    ranked = ranked.sort_values(by=["size", "panel"], ascending=[False, True])
    best = cast(pd.Series, ranked.drop_duplicates(subset="case").set_index("case")["panel"])
    case = cast(pd.Series, panels["submitter_id"])
    return cast(pd.Series, panels["panel"]).eq(case.map(best))
