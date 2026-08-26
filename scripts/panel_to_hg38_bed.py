#!/usr/bin/env python3
"""
Build a coverage BED for a panel that publishes only a *gene list*, by taking
the coding exons of each gene's representative RefSeq transcript.

This is CMA-48's "group 3": designs that cannot be downloaded because no
coordinate file was ever published.  Group 1 (a real target file behind a public
URL) is `scripts/fetch_cbioportal_panel_beds.py`; nothing here should be used
for a panel that script can fetch, because a reconstruction is strictly worse
than the real design -- see "This is an approximation" below.

Two inputs, both fetched with their SHA-256 recorded in the manifest:

  gene list    cBioPortal's gene-panel API, e.g.
               https://www.cbioportal.org/api/gene-panels/METABRIC_173
  coordinates  UCSC's `ncbiRefSeqSelect` table for the target build, one
               representative transcript per gene (RefSeq Select, which for
               coding genes on hg38 is the MANE Select transcript).

Recording both hashes matters because the output depends on both: the same gene
list against a newer RefSeq release can legitimately shift an exon boundary, and
the manifest diff is what makes that visible instead of silent.

Why a downloaded table and not a per-gene API: an earlier version of this script
resolved each symbol through Ensembl REST, which meant ~775 calls across the
registered panels, a retry/backoff layer for the 429s and 503s that came back,
and a hard dependency on an endpoint whose GRCh37 half was returning 500s for
every request during CMA-78.  `ncbiRefSeqSelect` is a single 2.5 MB download per
build, published for hg19 and hg38 alike, and it hashes to a fixed value -- so
the build is fast, reproducible, and needs no liftover for either assembly.

Usage:
    # every registered panel, into prepared/resources/panels/
    python panel_to_hg38_bed.py prepared/resources/panels \
        --manifest workflow/resources/gene_panel_sources.json

    # one panel
    python panel_to_hg38_bed.py prepared/resources/panels --only METABRIC_173

    # an ad-hoc gene list not in cBioPortal
    python panel_to_hg38_bed.py outdir --genes-file genes.txt --name my_panel

Padding
-------
Unlike `fetch_cbioportal_panel_beds.py`, which banks its designs unpadded and
leaves the pad to the study rule, --pad here defaults to the atlas-wide
`coverage_pad_bp` read from workflow/config.yaml (15 bp).  The reason the two
differ: CMA-76's designs are real target files, where an unpadded copy is a
faithful record of a published artifact and padding it would bake a policy
number into a committed resource.  There is no faithful unpadded artifact here
-- the exon boundaries are already this script's own reconstruction, so an
"unpadded" output has no independent standing to preserve.  Output is also
native to the requested build, so the pre-liftover ordering problem that forced
prad_p1000 to re-run the fetcher with --pad does not arise.

METABRIC's Methods describe a +/-500 bp window around each gene rather than the
atlas's 15 bp.  That describes the assay's bait layout, not the region the atlas
is willing to call variants in; applying it would give brca_metabric a
denominator ~30x more permissive at every exon edge than every other panel
study, which is the kind of per-study drift coverage_pad_bp exists to prevent.
Use the config value.

This is an approximation
------------------------
A reconstructed CDS footprint is not a capture design.  It misses UTRs, the TERT
promoter, OrigiMed's select introns of 39 rearrangement genes, every
non-canonical transcript, and any non-coding gene on the panel (a miRNA has no
CDS to take).  `scripts/calibrate_gene_panel_bed.py` measures the gap against
MDSIWG152 -- the one panel for which the atlas holds both a gene list and the
real target BED -- and the result is written up under "Calibration" in
notes/2026-08-25-cbioportal-panel-coverage.md.  Read it before trusting a
denominator built here.
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from cancer_mutation_atlas.intervals import Interval, merge_intervals, pad_intervals
from cancer_mutation_atlas.panel_beds import (
    CBIOPORTAL_GENE_PANEL,
    cbioportal_panel_genes,
    fetch,
    normalise_contig,
    total_bp,
    write_bed_gz,
)

# --- Annotation source -----------------------------------------------------

#: UCSC's RefSeq Select track: one representative transcript per gene.  Same
#: table name for both builds, so hg19 and hg38 reconstructions are the same
#: method rather than two different ones.
REFSEQ_SELECT_URL = (
    "https://hgdownload.soe.ucsc.edu/goldenPath/{build}/database/ncbiRefSeqSelect.txt.gz"
)
BUILDS = ("hg38", "hg19")

# genePred-with-bin column layout of ncbiRefSeqSelect.txt.gz.  Named here rather
# than indexed inline because getting one of these wrong shifts every exon
# silently.
_CHROM, _STRAND = 2, 3
_CDS_START, _CDS_END = 6, 7
_EXON_STARTS, _EXON_ENDS = 9, 10
_NAME2 = 12


# --- Panels ----------------------------------------------------------------


@dataclass(frozen=True)
class GenePanelSpec:
    """One panel whose design has to be rebuilt from its gene list."""

    name: str
    #: cBioPortal gene-panel id; the gene list and its SHA-256 come from here.
    cbioportal_panel_id: str
    studies: tuple[str, ...]
    description: str


GENE_PANELS: tuple[GenePanelSpec, ...] = (
    GenePanelSpec(
        name="pan_origimed_2020_panel",
        cbioportal_panel_id="pan_origimed_2020_panel",
        studies=("pan_origimed_2020",),
        description=(
            "OrigiMed CSYS 450-gene panel, reconstructed from RefSeq Select coding "
            "exons. Misses the select introns of 39 rearrangement genes the assay "
            "also targets"
        ),
    ),
    GenePanelSpec(
        name="METABRIC_173",
        cbioportal_panel_id="METABRIC_173",
        studies=("brca_metabric",),
        description=(
            "METABRIC 173-gene breast panel, reconstructed from RefSeq Select coding "
            "exons"
        ),
    ),
    GenePanelSpec(
        name="MDSIWG152",
        cbioportal_panel_id="MDSIWG152",
        # No study: mds_iwg_2022's denominator is the REAL IWG-PM target BED,
        # banked as mds_iwg_pm.genes_only by CMA-76.  This entry exists only so
        # calibrate_gene_panel_bed.py can rebuild the same panel from symbols
        # and measure the two against each other.  Nothing may wire it in as a
        # coverage input -- that would replace a real design with a guess at it.
        studies=(),
        description=(
            "IWG-PM 152-gene MDS panel, reconstructed from RefSeq Select coding exons. "
            "CALIBRATION ONLY: the real target file is banked as "
            "mds_iwg_pm.genes_only; never use this as a coverage denominator"
        ),
    ),
)


# --- Config ----------------------------------------------------------------


def default_pad_bp(config_path: Path) -> int:
    """The atlas-wide `coverage_pad_bp` from workflow/config.yaml.

    Read by hand rather than with PyYAML: this script runs from [test]-only
    installs that deliberately exclude the heavy [workflow] extra, and a single
    top-level `key: int` needs no parser.  A malformed or missing key is an
    error, not a silent fallback to a hardcoded 15 -- the point of reading the
    config is that the two cannot drift apart.
    """
    if not config_path.exists():
        sys.exit(f"ERROR: {config_path} not found; pass --pad explicitly")
    for line in config_path.read_text().splitlines():
        key, sep, value = line.partition(":")
        if sep and key.strip() == "coverage_pad_bp":
            return int(value.split("#")[0].strip())
    sys.exit(f"ERROR: no coverage_pad_bp in {config_path}; pass --pad explicitly")


# --- Reconstruction --------------------------------------------------------


def parse_refseq_select_cds(path: Path) -> dict[str, list[Interval]]:
    """genePred table -> gene symbol -> merged coding-exon intervals.

    Coordinates pass through untouched: genePred `txStart`/`exonStarts` are
    already 0-based half-open, the same convention as BED, unlike the 1-based
    sources elsewhere in this codebase (Picard interval_list, Ensembl REST).

    Each exon is clipped to [cdsStart, cdsEnd) so UTR portions of the first and
    last coding exons are excluded; a transcript with cdsStart == cdsEnd is
    non-coding and contributes nothing.
    """
    by_gene: dict[str, list[Interval]] = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= _NAME2:
                continue
            contig = normalise_contig(fields[_CHROM])
            if contig is None:                       # _alt / _random / _fix placement
                continue
            cds_start, cds_end = int(fields[_CDS_START]), int(fields[_CDS_END])
            if cds_start >= cds_end:                 # non-coding transcript
                continue
            symbol = fields[_NAME2]
            starts = [int(v) for v in fields[_EXON_STARTS].rstrip(",").split(",") if v]
            ends = [int(v) for v in fields[_EXON_ENDS].rstrip(",").split(",") if v]
            for start, end in zip(starts, ends):
                lo, hi = max(start, cds_start), min(end, cds_end)
                if lo < hi:
                    by_gene.setdefault(symbol, []).append((contig, lo, hi))
    return {g: merge_intervals(v) for g, v in by_gene.items()}


def load_annotation(build: str, cache_dir: Path) -> tuple[dict[str, list[Interval]], dict]:
    """Download and parse the RefSeq Select table for `build`."""
    url = REFSEQ_SELECT_URL.format(build=build)
    path, sha = fetch(url, cache_dir)
    by_gene = parse_refseq_select_cds(path)
    provenance = {
        "annotation_url": url,
        "annotation_sha256": sha,
        "annotation_track": "ncbiRefSeqSelect",
        "annotation_genes_with_cds": len(by_gene),
    }
    return by_gene, provenance


def resolve_panel_cds(
    genes: list[str], annotation: dict[str, list[Interval]]
) -> tuple[dict[str, list[Interval]], dict[str, object]]:
    """Pick out the panel's genes; report the ones the annotation has no CDS for.

    Genes that resolve to nothing are absent from the mapping and named in the
    diagnostics; the caller decides whether the shortfall is tolerable (see
    --min-gene-coverage).  The usual reason is a non-coding gene -- the six
    miRNAs on MDSIWG152 have no CDS to take, which is a real limit of the method
    rather than a lookup failure.
    """
    per_gene = {g: annotation[g] for g in genes if g in annotation}
    missing = sorted(set(genes) - set(per_gene))
    if missing:
        print(
            f"  {len(missing)} symbol(s) have no coding transcript in the annotation "
            f"(non-coding genes, or a symbol the panel and RefSeq disagree on): {missing}",
            file=sys.stderr,
        )
    diagnostics: dict[str, object] = {
        "genes_requested": len(genes),
        "genes_resolved": len(per_gene),
        "genes_without_coding_cds": missing,
    }
    return per_gene, diagnostics


# --- Build -----------------------------------------------------------------


def build_panel(
    name: str,
    genes: list[str],
    source: dict[str, object],
    annotation: dict[str, list[Interval]],
    args: argparse.Namespace,
) -> tuple[list[Interval], dict[str, object]]:
    """Reconstruct one panel; return (intervals, manifest record)."""
    print(f"[{name}] {len(genes)} unique gene symbols", file=sys.stderr)
    per_gene, diagnostics = resolve_panel_cds(genes, annotation)

    record: dict[str, object] = {
        "name": name,
        **source,
        "assembly": args.assembly,
        "transcript_set": "RefSeq Select, coding exons only",
        **diagnostics,
    }

    covered = len(per_gene)
    covered_frac = covered / len(genes)
    record["gene_coverage_frac"] = round(covered_frac, 4)

    # Refuse to emit a silently-truncated design.  This BED becomes a coverage
    # DENOMINATOR: a partial one does not fail loudly downstream, it understates
    # the footprint and overstates prevalence for every sample in the study.
    if not per_gene:
        sys.exit(
            f"ERROR: [{name}] resolved coding exons for 0/{len(genes)} genes - refusing "
            f"to write an empty BED."
        )
    if covered_frac < args.min_gene_coverage:
        sys.exit(
            f"ERROR: [{name}] only {covered}/{len(genes)} genes ({covered_frac:.1%}) resolved "
            f"to coding exons, below --min-gene-coverage {args.min_gene_coverage:.0%} - "
            f"refusing to write a partial BED.\n"
            f"  no coding CDS: {diagnostics['genes_without_coding_cds']}\n"
            f"  Lower the threshold deliberately if those genes are genuinely non-coding."
        )

    exons = [iv for intervals in per_gene.values() for iv in intervals]
    record["cds_exons"] = len(exons)

    merged = merge_intervals(exons)
    record["merged_intervals"] = len(merged)
    record["merged_bp"] = total_bp(merged)

    # Padded across the whole panel, not per gene: unlike the multi-panel
    # coverage BED4s (GENIE, TCGA) where merging two designs together would be
    # wrong, this is one design whose genes may legitimately abut -- and the
    # output is a plain BED3 with no gene column to keep them apart anyway.
    final = pad_intervals(merged, args.pad) if args.pad else merged
    record["pad_bp"] = args.pad
    record["output_intervals"] = len(final)
    record["output_bp"] = total_bp(final)

    print(
        f"  -> {covered}/{len(genes)} genes, {len(final):,} intervals, "
        f"{record['output_bp']:,} bp {args.assembly} (pad {args.pad})",
        file=sys.stderr,
    )
    return final, record


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "output_dir", type=Path, help="directory to write <name>.<build>.bed.gz into"
    )
    parser.add_argument(
        "--only", action="append", default=None, metavar="NAME",
        help="build only this registered panel (repeatable)",
    )
    parser.add_argument(
        "--genes-file", type=Path, default=None,
        help="ad-hoc mode: a text file of gene symbols, one per line, instead of the registry",
    )
    parser.add_argument(
        "--name", default=None, help="panel name for --genes-file mode (default: the file's stem)",
    )
    parser.add_argument(
        "--manifest", type=Path, default=None,
        help=(
            "where to write the provenance manifest (default <output_dir>/manifest.json). "
            "The BEDs are generated output and belong in prepared/; the manifest is the "
            "committed lock, so point this at workflow/resources/gene_panel_sources.json "
            "to refresh it"
        ),
    )
    parser.add_argument(
        "--assembly", choices=BUILDS, default="hg38",
        help="genome build to emit; the RefSeq Select table is fetched for this build",
    )
    parser.add_argument(
        "--pad", type=int, default=None,
        help=(
            "bp added to every interval per side before merging. Default: the atlas-wide "
            "coverage_pad_bp from workflow/config.yaml (see 'Padding' above)"
        ),
    )
    parser.add_argument(
        "--min-gene-coverage", type=float, default=0.95,
        help=(
            "fail rather than write the BED if fewer than this fraction of requested "
            "genes resolved to coding exons (default 0.95)"
        ),
    )
    parser.add_argument(
        "--cache-dir", type=Path, default=None,
        help="reuse downloads across runs (default: <output_dir>/.cache)",
    )
    args = parser.parse_args()

    if args.pad is None:
        args.pad = default_pad_bp(repo_root / "workflow" / "config.yaml")
    if args.genes_file and args.only:
        sys.exit("ERROR: --genes-file and --only are mutually exclusive")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    cache_dir = args.cache_dir or args.output_dir / ".cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    annotation, annotation_provenance = load_annotation(args.assembly, cache_dir)

    jobs: list[tuple[str, list[str], dict[str, object]]] = []
    if args.genes_file:
        name = args.name or args.genes_file.stem
        genes = sorted(
            {ln.strip() for ln in args.genes_file.read_text().splitlines() if ln.strip()}
        )
        if not genes:
            sys.exit(f"ERROR: no gene symbols in {args.genes_file}")
        jobs.append((name, genes, {"gene_list_source": str(args.genes_file), "studies": []}))
    else:
        by_name = {s.name: s for s in GENE_PANELS}
        specs = GENE_PANELS
        if args.only:
            unknown = sorted(set(args.only) - set(by_name))
            if unknown:
                sys.exit(f"ERROR: unknown panel(s) {unknown}; known: {sorted(by_name)}")
            specs = tuple(by_name[n] for n in args.only)
        for spec in specs:
            url = CBIOPORTAL_GENE_PANEL.format(panel_id=spec.cbioportal_panel_id)
            _path, sha = fetch(url, cache_dir)
            genes = sorted(cbioportal_panel_genes(spec.cbioportal_panel_id, cache_dir))
            jobs.append((
                spec.name,
                genes,
                {
                    "description": spec.description,
                    "studies": list(spec.studies),
                    "gene_panel_id": spec.cbioportal_panel_id,
                    "gene_list_source": url,
                    "gene_list_sha256": sha,
                    **annotation_provenance,
                },
            ))

    records = []
    for name, genes, source in jobs:
        intervals, record = build_panel(name, genes, source, annotation, args)
        dest = args.output_dir / f"{name}.{args.assembly}.bed.gz"
        write_bed_gz(intervals, dest)
        record["output_file"] = dest.name
        records.append(record)

    manifest_path = args.manifest or (args.output_dir / "manifest.json")
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest = {
        "generated_by": "scripts/panel_to_hg38_bed.py",
        "issue": "CMA-78 (group 3 of CMA-48)",
        "assembly": args.assembly,
        "bed_convention": "0-based half-open, merged, chr-prefixed canonical contigs",
        "pad_bp": args.pad,
        # These footprints are RECONSTRUCTIONS, not published designs.  See
        # "Calibration" in notes/2026-08-25-cbioportal-panel-coverage.md for how
        # far one sits from the real thing on the one panel where both exist.
        "method": "UCSC ncbiRefSeqSelect coding exons, per gene symbol",
        "panels": records,
    }
    # Merge rather than replace, so a --only run updates one panel's record and
    # leaves the others' provenance intact.
    if manifest_path.exists() and args.only:
        previous = json.loads(manifest_path.read_text())
        names = {r["name"] for r in records}
        kept = [p for p in previous.get("panels", []) if p["name"] not in names]
        manifest["panels"] = sorted(kept + records, key=lambda p: p["name"])
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"\nwrote {len(records)} panel(s) + {manifest_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
