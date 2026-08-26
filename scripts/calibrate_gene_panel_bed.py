#!/usr/bin/env python3
"""
Measure how far `scripts/panel_to_hg38_bed.py`'s reconstruction sits from a real
capture design, using the one panel where the atlas holds both.

CMA-78 needs a coverage denominator for two studies that published only a gene
list, so the denominator has to be rebuilt from each gene's coding exons.  That
is an approximation of a capture design, and an unmeasured approximation in a
denominator is worse than no denominator: it does not fail, it just shifts every
prevalence in the study.

MDSIWG152 is the only panel for which both artifacts exist -- cBioPortal
publishes the 152-gene list, and CMA-76 banked the real IWG-PM target BED from
papaemmelab/IPSSMstudy.  Rebuilding that panel from its symbols and diffing it
against the real file is therefore the only available measure of the method's
error, and it is what this script reports.

Both sides are compared in hg19, the assembly the IWG-PM file is published in,
with the reconstruction built from UCSC's hg19 RefSeq Select table.  Lifting
either side to hg38 first would fold liftover artifacts into a number that is
supposed to measure gene-list-vs-design error and nothing else -- and because
UCSC publishes the same table for both builds, staying in hg19 costs nothing:
it is the same method the hg38 production build uses, not a substitute for it.

The real design is restricted to the same `genes_only` subset CMA-76 banks --
tiles naming a gene in MDSIWG152, after the HUGO-rename aliasing in
IWG_PM_GENE_ALIASES.  Comparing against every tile would charge the
reconstruction for the panel's rsID genotyping tiles and CNV probes, which no
gene list could ever imply and which the atlas does not ask it to.

Usage:
    python calibrate_gene_panel_bed.py --output calibration.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import fetch_cbioportal_panel_beds as fcpb
import panel_to_hg38_bed as builder

from cancer_mutation_atlas.intervals import (
    Interval,
    intersect_intervals,
    merge_intervals,
    pad_intervals,
)
from cancer_mutation_atlas.panel_beds import cbioportal_panel_genes, total_bp

PANEL_ID = "MDSIWG152"


def real_design_by_gene(
    cache_dir: Path, panel_genes: set[str]
) -> tuple[dict[str, list[Interval]], dict[str, object]]:
    """The banked IWG-PM target tiles, restricted to MDSIWG152 genes, per gene.

    Reuses CMA-76's own parser and alias table rather than re-deriving them, so
    this measurement is taken against exactly the tiles that
    `mds_iwg_pm.genes_only` banks -- if that filter changes, this number moves
    with it instead of quietly measuring something else.
    """
    path, sha = fcpb.fetch(fcpb.IWG_PM_TARGETS_URL, cache_dir)
    intervals, names, n_dropped = fcpb.parse_targets(path, "bed")
    aliases = {k.upper(): v for k, v in fcpb.IWG_PM_GENE_ALIASES.items()}
    upper = {g.upper(): g for g in panel_genes}

    by_gene: dict[str, list[Interval]] = {}
    n_kept = 0
    for interval, name in zip(intervals, names):
        hit = False
        for token in (name or "").split(";"):
            token = token.strip().upper()
            if not token:
                continue
            resolved = aliases.get(token, token).upper()
            if resolved in upper:
                by_gene.setdefault(upper[resolved], []).append(interval)
                hit = True
        n_kept += hit

    provenance = {
        "source_url": fcpb.IWG_PM_TARGETS_URL,
        "source_sha256": sha,
        "source_assembly": "hg19",
        "source_tiles": len(intervals),
        "tiles_dropped_non_canonical_contig": n_dropped,
        "tiles_naming_a_panel_gene": n_kept,
    }
    return {g: merge_intervals(v) for g, v in by_gene.items()}, provenance


def compare(
    built: dict[str, list[Interval]], real: dict[str, list[Interval]], pad: int
) -> dict[str, object]:
    """Interval-level agreement between the two footprints at a given pad.

    Both sides get the same pad: the question is how the atlas's *padded*
    denominator compares to what the atlas would have used had the real design
    been available, and the real design would have been padded too.
    """
    built_all = merge_intervals([iv for v in built.values() for iv in v])
    real_all = merge_intervals([iv for v in real.values() for iv in v])
    if pad:
        built_all = pad_intervals(built_all, pad)
        real_all = pad_intervals(real_all, pad)

    shared = intersect_intervals(built_all, real_all)
    built_bp, real_bp, shared_bp = total_bp(built_all), total_bp(real_all), total_bp(shared)

    return {
        "pad_bp": pad,
        "reconstruction_bp": built_bp,
        "real_design_bp": real_bp,
        "shared_bp": shared_bp,
        # Of the real design's footprint, how much the reconstruction covers.
        # A miss here understates the denominator, which OVERSTATES prevalence.
        "recall_of_real_design": round(shared_bp / real_bp, 4) if real_bp else None,
        "real_design_bp_missed": real_bp - shared_bp,
        # Footprint the reconstruction claims that the real assay never
        # targeted.  This inflates the denominator, which UNDERSTATES
        # prevalence -- and, unlike a miss, it admits variants from regions the
        # assay could not call.
        "precision_vs_real_design": round(shared_bp / built_bp, 4) if built_bp else None,
        "reconstruction_bp_not_in_design": built_bp - shared_bp,
        "size_ratio_reconstruction_over_real": round(built_bp / real_bp, 4) if real_bp else None,
    }


def per_gene_table(
    built: dict[str, list[Interval]], real: dict[str, list[Interval]]
) -> list[dict[str, object]]:
    """Unpadded per-gene recall, worst first -- where the aggregate number comes from."""
    rows = []
    for gene in sorted(set(built) | set(real)):
        b, r = built.get(gene, []), real.get(gene, [])
        b_bp, r_bp = total_bp(b), total_bp(r)
        shared_bp = total_bp(intersect_intervals(b, r)) if b and r else 0
        rows.append({
            "gene": gene,
            "reconstruction_bp": b_bp,
            "real_design_bp": r_bp,
            "shared_bp": shared_bp,
            "recall": round(shared_bp / r_bp, 4) if r_bp else None,
        })
    rows.sort(key=lambda x: (x["recall"] is None, x["recall"]))
    return rows


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--output", type=Path, required=True, help="where to write the JSON report")
    ap.add_argument("--cache-dir", type=Path, default=None, help="reuse downloads across runs")
    ap.add_argument(
        "--pad", type=int, action="append", default=None,
        help=(
            "pad to evaluate at, repeatable (default: 0 and the atlas-wide "
            "coverage_pad_bp from workflow/config.yaml)"
        ),
    )
    args = ap.parse_args()

    pads = args.pad or [0, builder.default_pad_bp(repo_root / "workflow" / "config.yaml")]
    cache_dir = args.cache_dir or args.output.parent / ".cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)

    panel_genes = cbioportal_panel_genes(PANEL_ID, cache_dir)
    print(f"{PANEL_ID}: {len(panel_genes)} genes", file=sys.stderr)

    real, real_provenance = real_design_by_gene(cache_dir, panel_genes)
    print(f"real design: {len(real)} genes with tiles", file=sys.stderr)

    print("rebuilding from gene symbols via UCSC hg19 RefSeq Select ...", file=sys.stderr)
    annotation, annotation_provenance = builder.load_annotation("hg19", cache_dir)
    built, diagnostics = builder.resolve_panel_cds(sorted(panel_genes), annotation)
    print(f"reconstruction: {len(built)} genes with CDS", file=sys.stderr)

    # Genes the real design covers but the gene-list route cannot reach at all.
    # Distinct from a partial miss: these contribute 0 bp, not merely less.
    report: dict[str, object] = {
        "generated_by": "scripts/calibrate_gene_panel_bed.py",
        "issue": "CMA-78",
        "panel": PANEL_ID,
        "compared_in_assembly": "hg19",
        "real_design": real_provenance,
        "reconstruction": {**annotation_provenance, **diagnostics},
        "genes_in_design_absent_from_reconstruction": sorted(set(real) - set(built)),
        "genes_in_reconstruction_absent_from_design": sorted(set(built) - set(real)),
        "aggregate": [compare(built, real, pad) for pad in pads],
        "per_gene_unpadded": per_gene_table(built, real),
    }
    args.output.write_text(json.dumps(report, indent=2) + "\n")

    print(f"\n{'pad':>5} {'recon bp':>12} {'real bp':>12} {'recall':>8} {'precision':>10}",
          file=sys.stderr)
    for row in report["aggregate"]:                                  # type: ignore[union-attr]
        print(f"{row['pad_bp']:>5} {row['reconstruction_bp']:>12,} {row['real_design_bp']:>12,} "
              f"{row['recall_of_real_design']:>8} {row['precision_vs_real_design']:>10}",
              file=sys.stderr)
    print(f"\nwrote {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
