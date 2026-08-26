"""Shared plumbing for building banked coverage-design BEDs from public sources.

Extracted from ``scripts/fetch_cbioportal_panel_beds.py`` (CMA-76) when CMA-78
added a second builder, ``scripts/panel_to_hg38_bed.py``, that needs the same
URL cache, the same cBioPortal gene-panel client, the same contig whitelist and
— above all — the same byte-reproducible gzip writer.  Two copies of
:func:`write_bed_gz` would be two chances to lose the ``mtime=0`` / empty-FNAME
detail that makes a regenerated BED compare equal to the banked one, which is
the whole basis of the manifest drift check.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import shutil
import sys
import urllib.request
from pathlib import Path

from cancer_mutation_atlas.intervals import Interval

CBIOPORTAL_GENE_PANEL = "https://www.cbioportal.org/api/gene-panels/{panel_id}?projection=DETAILED"

# Contigs kept in every output.  Anything else in a source file (unplaced,
# alt, decoy) is dropped and counted in the manifest.
CANONICAL = frozenset([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"])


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


def normalise_contig(contig: str) -> str | None:
    """b37/hg19/hg38 contig -> UCSC 'chr' form, or None if not a canonical chromosome."""
    contig = contig.strip()
    if not contig.startswith("chr"):
        contig = "chr" + contig
    if contig == "chrMT":
        contig = "chrM"
    return contig if contig in CANONICAL else None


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
