#!/usr/bin/env python3
"""
Fetch the *directly downloadable* capture/panel target files for the cBioPortal
studies triaged in CMA-48, and normalise each one into an hg38 coverage BED.

CMA-48 split the coverage designs for the selected non-TCGA/MSK cBioPortal
studies into three groups: (1) a public URL that serves the design outright,
(2) a vendor portal or kit model number that needs a human to request the file,
and (3) a gene list that a BED has to be *built* from.  This script covers
group 1 only -- every design whose true target file can be fetched with an
unauthenticated GET.  Groups 2 and 3 stay manual by nature; nothing here
guesses at a design it could not download.

Each panel is written to <output_dir>/<name>.hg38.bed.gz, with a manifest
recording per panel the source URL, the SHA-256 of the bytes actually
downloaded, the source assembly, and the interval/bp counts before and after
every transformation.

**The BEDs are generated output and are not committed.**  Every source here is
a plain unauthenticated URL, which in this repo means fetch-at-run-time
(`prepared/resources/`) rather than a manual `tools/` download -- `tools/` is
the escape hatch for auth-gated files (Synapse, Illumina) that cannot be
fetched, and `prepare_tcga_capture_kits.py` already auto-downloads Agilent V2
and VCRome this same way.  Generate into `prepared/resources/panels/`.

What *is* committed is the manifest, at
`workflow/resources/cbioportal_panel_sources.json` (`--manifest`).  It is the
drift lock: regenerate to a scratch directory, diff it, and a changed
`source_sha256` means an upstream design file moved under us.  Byte-identical
output across runs makes that diff meaningful.

These are *banked designs*, not finished study coverage: they are unpadded, and
the studies that use them are not in STUDY_SPEC yet (CMA-73).  See "Padding" in
the notes file for why the pad is deliberately left to the study rule.

Panels covered
--------------
  impact341 / impact410 / impact468
        MSK-IMPACT, Picard interval_list on b37 contigs, from mskcc's public
        voyager_resources.  These serve NO study in the atlas.  CMA-47 decided
        to skip the primarily-MSK cBioPortal studies and rely on AACR GENIE as
        the de-duplicated source of MSK-IMPACT samples, which retires the
        studies these were fetched for (paired_bladder_2022 is entirely
        MSK-IMPACT; acc_2019's ~98-sample IMPACT arm is the part GENIE should
        supply).

        They are kept anyway, for one purpose: GENIE's own MSK-IMPACT panel
        disclosures in genomic_information.txt are now load-bearing for every
        MSK-IMPACT sample in the atlas, and MSK's published target files are
        the only independent check on them.  Comparing these BEDs against the
        GENIE-derived footprints is a QC job, not a coverage input -- nothing
        should wire them in as a denominator.

        IMPACT505 is absent from voyager_resources; it comes from GENIE
        (SEQ_ASSAY_ID = MSK-IMPACT505) like the rest of MSK-IMPACT now does.

  mds_iwg_pm.all / mds_iwg_pm.genes_only
        The IWG-PM (IPSS-M) targets BED from papaemmelab/IPSSMstudy, hg19.
        This file is NOT a pure gene panel: of its 3,819 tiles roughly a third
        are 100 bp rsID genotyping tiles, plus CNVGENESNP* copy-number probes,
        an HGMD-accession tile, a variant-specific tile, and a set of
        Y-chromosome probes (AMELY/SRY/ZFY/...) for Y-loss calling.  Both
        readings are emitted because they answer different questions -- `.all`
        is "where could this assay call a base?", `.genes_only` is "where does
        the study's MAF plausibly report?" -- and the choice belongs to
        whoever onboards mds_iwg_2022, not here.  `.genes_only` keeps the tiles
        whose name resolves to a gene in cBioPortal's own MDSIWG152 panel,
        which is also the cross-check CMA-48 asked for.

  prad_p1000_wes_intersect
        The authors' own intersected WES target BED (Supplementary Table 8 of
        Armenia et al. 2018, Nat Genet), hg19.  This is the real intersection
        the study called against, not a stand-in bait design.

  broad_ice_exome
        Broad "ICE" (whole_exome_illumina_coding_v1) targets, for
        cll_broad_2022.  Banked as a proxy by CMA-76; CONFIRMED by CMA-81,
        which could find no kit named in any source but showed ICE contains
        99.98% of the study's calls in every cohort while every alternative
        design leaves 0.5-13% of them in unbaited territory
        (scripts/cll_broad_2022_capture_design_check.py).  Broad publishes this
        design natively in hg38, so it is taken from the hg38 path directly and
        never lifted; the hg19 path is downloaded too, purely so the manifest
        records how far the two disagree.  Note the design covers the study's
        984 exome samples, not the 1,075 cBioPortal labels `WXS`.

Usage
-----
    uv run scripts/fetch_cbioportal_panel_beds.py workflow/resources/panels \\
        [--liftover PATH] [--chain PATH] [--pad N] [--cache-dir DIR] [--only NAME]

--liftover / --chain default to workflow/config.yaml's paths under a base_dir
of ../../.. (the same defaults prepare_tcga_capture_kits.py uses).  They are
required only for the hg19 panels; broad_ice_exome alone needs neither.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from cancer_mutation_atlas.intervals import Interval, merge_intervals, pad_intervals

# --- Sources ---------------------------------------------------------------

VOYAGER_TARGETS = (
    "https://raw.githubusercontent.com/mskcc/voyager_resources/master/targets/"
    "{panel}/b37/picard_targets.interval_list"
)
IWG_PM_TARGETS_URL = (
    "https://raw.githubusercontent.com/papaemmelab/IPSSMstudy/main/bed/iwg-pm-targets.bed"
)
PRAD_P1000_INTERSECT_URL = (
    "https://media.springernature.com/original/springer-static/esm/"
    "art%3A10.1038%2Fs41588-018-0078-z/MediaObjects/41588_2018_78_MOESM8_ESM.txt"
)
BROAD_ICE_URL = (
    "https://storage.googleapis.com/gcp-public-data--broad-references/{build}/v0/HybSelOligos/"
    "whole_exome_illumina_coding_v1/whole_exome_illumina_coding_v1."
    "Homo_sapiens_{assembly}.targets.interval_list"
)
CBIOPORTAL_GENE_PANEL = "https://www.cbioportal.org/api/gene-panels/{panel_id}?projection=DETAILED"

# The IWG-PM BED predates several HUGO renames, so its tile names cannot be
# matched against cBioPortal's MDSIWG152 gene list by string equality alone.
# Old name (as it appears in the BED) -> current symbol (as cBioPortal has it).
# Every entry here was confirmed present on both sides; an entry that stops
# being needed will surface as an unused-alias warning rather than silently
# rotting.
IWG_PM_GENE_ALIASES = {
    "MLL": "KMT2A",
    "MLL3": "KMT2C",
    "MLL2": "KMT2D",
    "H3F3A": "H3-3A",
    "H3F3B": "H3-3B",
    "WHSC1": "NSD2",
    "FAM175A": "ABRAXAS1",
    "PAPD5": "TENT4B",
    "MIR-516A": "MIR516A1",
    "MIR-516B": "MIR516B2",
    "MIRN1267": "MIR1267",
    "MIRN632": "MIR632",
    "MIRN891A": "MIR891A",
}

# Contigs kept in every output.  Anything else in a source file (unplaced,
# alt, decoy) is dropped and counted in the manifest.
CANONICAL = frozenset(
    [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
)


@dataclass(frozen=True)
class PanelSpec:
    """One banked coverage design."""

    name: str
    url: str
    fmt: str                       # "bed" | "interval_list"
    assembly: str                  # "hg19" (incl. b37 contig naming) | "hg38"
    studies: tuple[str, ...]
    description: str
    #: cBioPortal gene-panel id to restrict tiles to; None keeps every tile.
    gene_panel_id: str | None = None
    #: Extra URLs downloaded for provenance/comparison only, never emitted.
    reference_urls: dict[str, str] = field(default_factory=dict)


PANELS: tuple[PanelSpec, ...] = (
    PanelSpec(
        name="impact341",
        url=VOYAGER_TARGETS.format(panel="IMPACT341"),
        fmt="interval_list",
        assembly="hg19",
        # No study: CMA-47 routes all MSK-IMPACT through AACR GENIE.  Retained
        # as an independent check on GENIE's own MSK-IMPACT disclosures.
        studies=(),
        description=(
            "MSK-IMPACT 341-gene panel targets (b37 contigs). QC cross-check on "
            "GENIE's MSK-IMPACT footprints; not a coverage input for any study"
        ),
    ),
    PanelSpec(
        name="impact410",
        url=VOYAGER_TARGETS.format(panel="IMPACT410"),
        fmt="interval_list",
        assembly="hg19",
        # No study: CMA-47 routes all MSK-IMPACT through AACR GENIE.  Retained
        # as an independent check on GENIE's own MSK-IMPACT disclosures.
        studies=(),
        description=(
            "MSK-IMPACT 410-gene panel targets (b37 contigs). QC cross-check on "
            "GENIE's MSK-IMPACT footprints; not a coverage input for any study"
        ),
    ),
    PanelSpec(
        name="impact468",
        url=VOYAGER_TARGETS.format(panel="IMPACT468"),
        fmt="interval_list",
        assembly="hg19",
        # No study: CMA-47 routes all MSK-IMPACT through AACR GENIE.  Retained
        # as an independent check on GENIE's own MSK-IMPACT disclosures.
        studies=(),
        description=(
            "MSK-IMPACT 468-gene panel targets (b37 contigs). QC cross-check on "
            "GENIE's MSK-IMPACT footprints; not a coverage input for any study"
        ),
    ),
    PanelSpec(
        name="mds_iwg_pm.all",
        url=IWG_PM_TARGETS_URL,
        fmt="bed",
        assembly="hg19",
        studies=("mds_iwg_2022",),
        description=(
            "IWG-PM (IPSS-M) targets, every tile: gene exons + rsID genotyping "
            "tiles + CNV/Y-loss probes"
        ),
    ),
    PanelSpec(
        name="mds_iwg_pm.genes_only",
        url=IWG_PM_TARGETS_URL,
        fmt="bed",
        assembly="hg19",
        studies=("mds_iwg_2022",),
        description=(
            "IWG-PM (IPSS-M) targets, restricted to tiles naming a gene in "
            "cBioPortal's MDSIWG152 panel"
        ),
        gene_panel_id="MDSIWG152",
    ),
    PanelSpec(
        name="prad_p1000_wes_intersect",
        url=PRAD_P1000_INTERSECT_URL,
        fmt="bed",
        assembly="hg19",
        studies=("prad_p1000",),
        description=(
            "Armenia 2018 Supplementary Table 8: the authors' intersected WES "
            "target BED"
        ),
    ),
    PanelSpec(
        name="broad_ice_exome",
        url=BROAD_ICE_URL.format(build="hg38", assembly="assembly38"),
        fmt="interval_list",
        assembly="hg38",
        studies=("cll_broad_2022",),
        description=(
            "Broad ICE whole_exome_illumina_coding_v1 targets, native hg38. "
            "Confirmed as cll_broad_2022's design by CMA-81 (no kit is named in "
            "any source; ICE contains 99.98% of the study's calls in every "
            "cohort, every alternative design does not)"
        ),
        reference_urls={"hg19": BROAD_ICE_URL.format(build="hg19", assembly="assembly19")},
    ),
)


# --- Fetching --------------------------------------------------------------


def fetch(url: str, cache_dir: Path) -> tuple[Path, str]:
    """Download `url` into `cache_dir` (skipping an existing copy); return (path, sha256).

    The cache is keyed on the URL's own hash so two panels sharing a source URL
    (mds_iwg_pm.all and .genes_only) download it once.
    """
    key = hashlib.sha256(url.encode()).hexdigest()[:16]
    dest = cache_dir / f"{key}-{url.rsplit('/', 1)[-1][:60]}"
    if not dest.exists():
        print(f"  downloading {url}", file=sys.stderr)
        with urllib.request.urlopen(url) as r, open(dest, "wb") as f:
            shutil.copyfileobj(r, f)
    else:
        print(f"  cached      {url}", file=sys.stderr)
    return dest, hashlib.sha256(dest.read_bytes()).hexdigest()


def cbioportal_panel_genes(panel_id: str, cache_dir: Path) -> set[str]:
    """The HUGO symbols cBioPortal lists for a gene panel."""
    path, _sha = fetch(CBIOPORTAL_GENE_PANEL.format(panel_id=panel_id), cache_dir)
    payload = json.loads(path.read_text())
    return {g["hugoGeneSymbol"] for g in payload["genes"]}


# --- Parsing ---------------------------------------------------------------


def _normalise_contig(contig: str) -> str | None:
    """b37/hg19/hg38 contig -> UCSC 'chr' form, or None if not a canonical chromosome."""
    contig = contig.strip()
    if not contig.startswith("chr"):
        contig = "chr" + contig
    if contig == "chrMT":
        contig = "chrM"
    return contig if contig in CANONICAL else None


def parse_targets(path: Path, fmt: str) -> tuple[list[Interval], list[str | None], int]:
    """Read a BED or Picard interval_list.

    Returns (intervals, per-interval name column, count of non-canonical contigs
    dropped).  Both formats are converted to BED convention -- 0-based,
    half-open -- so an interval_list's 1-based closed start is decremented and a
    BED's coordinates pass through untouched.
    """
    intervals: list[Interval] = []
    names: list[str | None] = []
    n_dropped_contig = 0

    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("@", "#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            contig = _normalise_contig(fields[0])
            if contig is None:
                n_dropped_contig += 1
                continue
            if fmt == "interval_list":
                start, end = int(fields[1]) - 1, int(fields[2])
                name = fields[4] if len(fields) >= 5 else None
            else:
                start, end = int(fields[1]), int(fields[2])
                name = fields[3] if len(fields) >= 4 else None
            intervals.append((contig, start, end))
            names.append(name)

    if not intervals:
        sys.exit(f"ERROR: no usable intervals parsed from {path} (fmt={fmt})")
    return intervals, names, n_dropped_contig


def gene_tile_mask(
    names: list[str | None], panel_genes: set[str]
) -> tuple[list[bool], dict[str, object]]:
    """Which tiles name a gene in `panel_genes`, after alias and ';' handling.

    A tile's name column can carry several tokens joined by ';' -- 'CBL;RS2510152'
    and 'RS16754;WT1' are both a gene exon that happens to contain a genotyped
    SNP -- so a tile is kept when *any* token resolves to a panel gene.  Tokens
    are upper-cased before lookup because the file mixes 'rs1042522' and
    'RS2510152' casing.
    """
    aliases = {k.upper(): v for k, v in IWG_PM_GENE_ALIASES.items()}
    upper_genes = {g.upper(): g for g in panel_genes}

    mask: list[bool] = []
    matched: set[str] = set()
    unmatched: set[str] = set()
    used_aliases: set[str] = set()

    for name in names:
        hit = False
        for token in (name or "").split(";"):
            token = token.strip().upper()
            if not token:
                continue
            resolved = aliases.get(token, token)
            if resolved.upper() in upper_genes:
                matched.add(upper_genes[resolved.upper()])
                if token in aliases:
                    used_aliases.add(token)
                hit = True
        if not hit and name:
            unmatched.add(name)
        mask.append(hit)

    audit: dict[str, object] = {
        "panel_genes": len(panel_genes),
        "panel_genes_matched": len(matched),
        "panel_genes_without_tiles": sorted(panel_genes - matched),
        "tile_names_unmatched": len(unmatched),
        "aliases_unused": sorted(set(aliases) - used_aliases),
    }
    return mask, audit


# --- Liftover --------------------------------------------------------------


def liftover(
    intervals: list[Interval], liftover_bin: Path, chain: Path, tmp: Path, label: str
) -> tuple[list[Interval], int]:
    """Lift hg19 intervals to hg38 with UCSC liftOver; return (lifted, n_unmapped)."""
    if not liftover_bin.exists():
        sys.exit(f"ERROR: liftOver binary not found at {liftover_bin} (needed for {label})")
    if not chain.exists():
        sys.exit(f"ERROR: liftOver chain not found at {chain} (needed for {label})")

    src = tmp / f"{label}.hg19.bed"
    dst = tmp / f"{label}.hg38.bed"
    unmapped = tmp / f"{label}.unmapped.bed"
    with open(src, "w") as handle:
        handle.writelines(f"{contig}\t{start}\t{end}\n" for contig, start, end in intervals)

    print(f"  lifting {label} hg19 -> hg38", file=sys.stderr)
    subprocess.run([str(liftover_bin), str(src), str(chain), str(dst), str(unmapped)], check=True)

    lifted: list[Interval] = []
    for line in dst.read_text().splitlines():
        if not line.strip():
            continue
        contig, start, end = line.split("\t")[:3]
        normalised = _normalise_contig(contig)
        if normalised is not None:
            lifted.append((normalised, int(start), int(end)))

    n_unmapped = sum(
        1 for ln in unmapped.read_text().splitlines() if ln.strip() and not ln.startswith("#")
    )
    if not lifted:
        sys.exit(f"ERROR: liftOver produced no hg38 intervals for {label}")
    return lifted, n_unmapped


# --- Output ----------------------------------------------------------------


def total_bp(intervals: list[Interval]) -> int:
    return sum(end - start for _contig, start, end in intervals)


def write_bed_gz(intervals: list[Interval], dest: Path) -> None:
    """Write merged intervals as a gzipped 3-column BED.

    Gzipped because two of these designs are exome-scale (~200k intervals,
    ~5 MB plain each) and the rest of workflow/resources/ is a few hundred KB;
    the workflow already reads .gz BEDs elsewhere (prepare_tcga_capture_kits.py
    fetches VCRome that way).

    Written through GzipFile with mtime=0 and an explicitly empty filename
    rather than gzip.open, so a rebuild is byte-identical when nothing upstream
    changed.  Two separate header fields would otherwise leak in: gzip.open
    stamps the current time, and GzipFile given only a fileobj derives FNAME
    from `fileobj.name` -- which makes the bytes depend on the output path, so
    the same design written to a scratch directory and to prepared/ would not
    compare equal.  Both would turn a regeneration into a spurious diff, and the
    manifest's whole value is that a diff means something changed upstream.
    """
    with open(dest, "wb") as raw, gzip.GzipFile(
        fileobj=raw, mode="wb", mtime=0, filename=""
    ) as gz:
        gz.write(
            "".join(f"{contig}\t{start}\t{end}\n" for contig, start, end in intervals).encode()
        )


def build_panel(
    spec: PanelSpec, cache_dir: Path, tmp: Path, args: argparse.Namespace
) -> tuple[list[Interval], dict[str, object]]:
    """Download, normalise, filter, pad and lift one panel; return (intervals, record)."""
    print(f"[{spec.name}]", file=sys.stderr)
    path, sha256 = fetch(spec.url, cache_dir)
    intervals, names, n_dropped_contig = parse_targets(path, spec.fmt)

    record: dict[str, object] = {
        "name": spec.name,
        "description": spec.description,
        "studies": list(spec.studies),
        "source_url": spec.url,
        "source_sha256": sha256,
        "source_assembly": spec.assembly,
        "source_format": spec.fmt,
        "source_intervals": len(intervals),
        "source_merged_bp": total_bp(merge_intervals(intervals)),
        "dropped_non_canonical_contig_intervals": n_dropped_contig,
    }

    if spec.gene_panel_id:
        panel_genes = cbioportal_panel_genes(spec.gene_panel_id, cache_dir)
        mask, audit = gene_tile_mask(names, panel_genes)
        intervals = [iv for iv, keep in zip(intervals, mask) if keep]
        if not intervals:
            sys.exit(f"ERROR: gene filter for {spec.name} kept no tiles")
        record["gene_panel_id"] = spec.gene_panel_id
        record["gene_filter"] = audit
        record["intervals_after_gene_filter"] = len(intervals)
        print(
            f"  gene filter: kept {len(intervals)}/{len(mask)} tiles "
            f"({audit['panel_genes_matched']}/{audit['panel_genes']} panel genes)",
            file=sys.stderr,
        )

    merged = merge_intervals(intervals)
    record["merged_intervals"] = len(merged)
    record["merged_bp"] = total_bp(merged)

    if args.pad:
        merged = pad_intervals(merged, args.pad)
        record["pad_bp"] = args.pad
        record["padded_intervals"] = len(merged)
        record["padded_bp"] = total_bp(merged)

    if spec.assembly == "hg38":
        final = merged
        record["liftover"] = None
    else:
        lifted, n_unmapped = liftover(merged, args.liftover, args.chain, tmp, spec.name)
        final = merge_intervals(lifted)
        record["liftover"] = {
            "chain": str(args.chain),
            "intervals_in": len(merged),
            "intervals_unmapped": n_unmapped,
            "intervals_out_premerge": len(lifted),
            "bp_out_premerge": total_bp(lifted),
        }

    record["output_intervals"] = len(final)
    record["output_bp"] = total_bp(final)

    for label, url in spec.reference_urls.items():
        ref_path, ref_sha = fetch(url, cache_dir)
        ref_intervals, _ref_names, _ = parse_targets(ref_path, spec.fmt)
        ref_merged = merge_intervals(ref_intervals)
        record.setdefault("reference_only", {})  # type: ignore[union-attr]
        record["reference_only"][label] = {  # type: ignore[index]
            "url": url,
            "sha256": ref_sha,
            "merged_intervals": len(ref_merged),
            "merged_bp": total_bp(ref_merged),
        }

    print(
        f"  -> {len(final):,} intervals, {record['output_bp']:,} bp hg38",
        file=sys.stderr,
    )
    return final, record


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("output_dir", type=Path, help="directory to write <name>.hg38.bed.gz into")
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help=(
            "where to write the provenance manifest (default <output_dir>/manifest.json). "
            "The BEDs are generated output and belong in prepared/; the manifest is the "
            "committed lock, so point this at "
            "workflow/resources/cbioportal_panel_sources.json to refresh it"
        ),
    )
    parser.add_argument(
        "--liftover",
        type=Path,
        default=Path("../../../tools/liftOver"),
        help="UCSC liftOver binary (default matches workflow/config.yaml)",
    )
    parser.add_argument(
        "--chain",
        type=Path,
        default=Path("../../../tools/hg19ToHg38.over.chain.gz"),
        help="hg19 -> hg38 chain file (default matches workflow/config.yaml)",
    )
    parser.add_argument(
        "--pad",
        type=int,
        default=0,
        help=(
            "pad every interval by N bp per side before liftover, then merge. "
            "Default 0: these are banked designs, and the atlas's coverage_pad_bp "
            "belongs to the study rule that consumes them"
        ),
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="reuse downloads across runs (default: a temporary directory)",
    )
    parser.add_argument(
        "--only",
        action="append",
        default=None,
        metavar="NAME",
        help="build only this panel (repeatable)",
    )
    args = parser.parse_args()

    specs = PANELS
    if args.only:
        by_name = {s.name: s for s in PANELS}
        unknown = sorted(set(args.only) - set(by_name))
        if unknown:
            sys.exit(f"ERROR: unknown panel(s) {unknown}; known: {sorted(by_name)}")
        specs = tuple(by_name[n] for n in args.only)

    args.output_dir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        cache_dir = args.cache_dir or tmp / "cache"
        cache_dir.mkdir(parents=True, exist_ok=True)

        records = []
        for spec in specs:
            intervals, record = build_panel(spec, cache_dir, tmp, args)
            dest = args.output_dir / f"{spec.name}.hg38.bed.gz"
            write_bed_gz(intervals, dest)
            record["output_file"] = dest.name
            records.append(record)

    manifest_path = args.manifest or (args.output_dir / "manifest.json")
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest = {
        "generated_by": "scripts/fetch_cbioportal_panel_beds.py",
        "issue": "CMA-76 (subset of CMA-48)",
        "assembly": "hg38",
        "bed_convention": "0-based half-open, merged, chr-prefixed canonical contigs",
        "pad_bp": args.pad,
        # The BEDs themselves are generated output and are NOT committed; this
        # file is.  It is the drift lock: regenerate to a scratch directory and
        # diff it, and a changed source_sha256 means an upstream design file
        # moved under us.
        "panels": records,
    }
    # Merge rather than replace, so a --only run updates one panel's record and
    # leaves the others' provenance intact.
    if manifest_path.exists() and args.only:
        previous = json.loads(manifest_path.read_text())
        kept = [p for p in previous.get("panels", []) if p["name"] not in {s.name for s in specs}]
        manifest["panels"] = sorted(kept + records, key=lambda p: p["name"])
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"\nwrote {len(records)} panel(s) + {manifest_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
