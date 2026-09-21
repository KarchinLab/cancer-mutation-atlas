"""Germline variant filtering for the Cancer Mutation Atlas.

Pipeline:
  1. Population frequency check (gnomAD4, ALFA, Regeneron/BRAVO, All of Us,
     ESP6500, 1000 Genomes): AF > threshold → germline candidate.  Every
     database is held to the same threshold.  For databases that report
     per-ancestry frequencies the highest ancestry group is used, not a
     pooled total — see AF_COLUMNS.
  2. Cancer Hotspots rescue: observed alleles overlapping the workbook's hotspot
     sites on selected transcripts are retained even if they would
     otherwise be flagged as germline candidates.
  3. Panel of Normals filter: variants in GDC or GATK PoN are removed with no
     rescue.

OpenCravat output is read from the SQLite database produced by ``oc run``.
Each annotator module has its own table; the ``variant`` table holds coordinates.
The exact module names and AF column names are configurable via the caller
(passed through from workflow/config.yaml).
"""

from __future__ import annotations

import contextlib
import csv
import gzip
import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import IO

from cancer_mutation_atlas.model import GermlineFilterStats, OutputRow

logger = logging.getLogger(__name__)

# (chrom, pos_1based, ref, alt)
VariantKey = tuple[str, int, str, str]


def load_oc_gene_annotations(oc_sqlite_path: Path) -> dict[VariantKey, tuple[str | None, str | None]]:
    """Load gene and preferred HGVS labels from an OpenCRAVAT result database.

    Coordinates come from ``original_input__*`` because OpenCRAVAT normalises
    indels in its ``base__*`` fields.  Protein HGVS is preferred for the compact
    QC chart label, with coding HGVS as a fallback.  Missing base-mapper columns
    simply produce no annotation, which keeps reports usable after a partial OC
    run and preserves compatibility with older databases.
    """
    import sqlite3

    coordinate_columns = (
        "original_input__chrom",
        "original_input__pos",
        "original_input__ref_base",
        "original_input__alt_base",
    )
    candidates = {
        "gene": ("base__hugo", "base__gene"),
        # OpenCRAVAT's base mapper calls these amino-acid/coding changes.
        # Keep the hgvsp/hgvsc aliases for compatibility with databases that
        # expose explicitly named HGVS columns.
        "hgvsp": ("base__achange", "base__hgvsp"),
        "hgvsc": ("base__cchange", "base__hgvsc"),
    }

    with contextlib.closing(sqlite3.connect(oc_sqlite_path)) as conn:
        conn.row_factory = sqlite3.Row
        existing = {row[1] for row in conn.execute("PRAGMA table_info(variant)")}
        if not set(coordinate_columns).issubset(existing):
            logger.warning("OpenCRAVAT variant table lacks original input coordinates")
            return {}

        selected = {
            name: next((column for column in columns if column in existing), None)
            for name, columns in candidates.items()
        }
        if not any(selected.values()):
            logger.warning("OpenCRAVAT variant table has no gene or HGVS columns")
            return {}

        select_parts = [f'"{column}"' for column in coordinate_columns]
        select_parts.extend(
            f'"{column}" AS {name}' if column else f"NULL AS {name}"
            for name, column in selected.items()
        )
        annotations: dict[VariantKey, tuple[str | None, str | None]] = {}
        for row in conn.execute(f"SELECT {', '.join(select_parts)} FROM variant"):
            chrom = str(row[coordinate_columns[0]] or "")
            if chrom and not chrom.startswith("chr"):
                chrom = f"chr{chrom}"
            try:
                pos = int(row[coordinate_columns[1]])
            except (TypeError, ValueError):
                continue
            ref = str(row[coordinate_columns[2]] or "")
            alt = str(row[coordinate_columns[3]] or "")
            if not (chrom and ref and alt):
                continue
            gene = str(row["gene"]).strip() if row["gene"] else None
            hgvsp = str(row["hgvsp"]).strip() if row["hgvsp"] else None
            hgvsc = str(row["hgvsc"]).strip() if row["hgvsc"] else None
            if hgvsp and not hgvsp.startswith("p."):
                hgvsp = f"p.{hgvsp}"
            if hgvsc and not hgvsc.startswith("c."):
                hgvsc = f"c.{hgvsc}"
            annotations[(chrom, pos, ref, alt)] = (gene, hgvsp or hgvsc)
    return annotations


# ---------------------------------------------------------------------------
# Resource loaders
# ---------------------------------------------------------------------------

def load_cancer_hotspots(path: Path) -> frozenset[VariantKey]:
    """Load observed hotspot-matching DNA alleles, with 1-based GRCh38 positions."""
    keys: set[VariantKey] = set()
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"Chromosome", "Start_Position", "Reference_Allele", "Variant_Allele"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(
                "Hotspots require a matched GRCh38 allele TSV; the raw Cancer "
                "Hotspots workbook must pass through germline_cancer_hotspots first"
            )
        for row in reader:
            chrom = row.get("Chromosome", "")
            if not chrom.startswith("chr"):
                chrom = f"chr{chrom}"
            try:
                pos = int(row["Start_Position"])
            except (KeyError, ValueError):
                continue
            ref = row.get("Reference_Allele", "")
            alt = row.get("Variant_Allele", "")
            if chrom and ref and alt:
                keys.add((chrom, pos, ref, alt))
    logger.info("Loaded %d Cancer Hotspot alleles from %s", len(keys), path)
    return frozenset(keys)


def load_pon_vcf(path: Path) -> frozenset[VariantKey]:
    """Load a Panel of Normals VCF (plain or gzipped) into a variant key set.

    Only CHROM, POS, REF, and the first ALT allele are used.  Multi-allelic
    sites are split (each alt treated independently).
    """
    keys: set[VariantKey] = set()
    opener = gzip.open if str(path).endswith(".gz") else open

    def _parse(fh: IO[str]) -> None:
        for line in fh:
            if isinstance(line, bytes):
                line = line.decode()
            if line.startswith("#"):
                continue
            parts = line.split("\t", 5)
            if len(parts) < 5:
                continue
            chrom, pos_str, _id, ref, alt_field = parts[:5]
            if not chrom.startswith("chr"):
                chrom = f"chr{chrom}"
            try:
                pos = int(pos_str)
            except ValueError:
                continue
            for alt in alt_field.split(","):
                alt = alt.strip()
                if alt and alt != ".":
                    keys.add((chrom, pos, ref, alt))

    with opener(path, "rt") as fh:  # type: ignore[arg-type]
        _parse(fh)

    logger.info("Loaded %d PoN variants from %s", len(keys), path)
    return frozenset(keys)


# ---------------------------------------------------------------------------
# OpenCravat output parser
# ---------------------------------------------------------------------------

# Columns in the OC ``variant`` table each database contributes, keyed by role.
# A role's AF is the MAXIMUM over whichever of its columns are present; missing
# columns are ignored, and a role with no present column yields None.
#
# gnomAD and ESP report per-ancestry frequencies and are read across all their
# ancestry groups.  Reading one group (previously gnomad4__af_nfe and
# esp6500__ea_pop_af, both European) misses variants common in another ancestry.
# A pooled total is not a substitute: pooling divides an ancestry-specific
# frequency by that group's share of the cohort, which can push a genuinely
# common variant back under the threshold.  ALFA, Regeneron and 1000 Genomes
# expose only a pooled total, so that is what they contribute.
AF_COLUMNS: dict[str, tuple[str, ...]] = {
    "gnomad4": (
        "gnomad4__af_afr", "gnomad4__af_amr", "gnomad4__af_asj",
        "gnomad4__af_eas", "gnomad4__af_fin", "gnomad4__af_mid",
        "gnomad4__af_nfe", "gnomad4__af_rem", "gnomad4__af_sas",
    ),
    "alfa": ("alfa__total_freq",),
    "regeneron": ("regeneron__ALL_AF",),
    "aou": (
        "allofus250k__gvs_afr_af", "allofus250k__gvs_amr_af",
        "allofus250k__gvs_eas_af", "allofus250k__gvs_eur_af",
        "allofus250k__gvs_oth_af", "allofus250k__gvs_sas_af",
    ),
    "esp6500": ("esp6500__aa_pop_af", "esp6500__ea_pop_af"),
    "thousandgenomes": ("thousandgenomes__af",),
}

# Deliberately NOT in AF_COLUMNS, and why.  Each of these is a cohort small
# enough that its smallest possible non-zero AF already exceeds the 0.0004
# threshold, so a single observed carrier would clear it — the same defect as
# the old "1000 Genomes presence" rule, reintroduced through a maximum.
#
#   gnomad4__af_ami            Amish, n ~ 450        (min non-zero AF ~ 0.001)
#   allofus250k__gvs_mid_af    Middle Eastern, small
#   allofus250k__gvs_max_af    AoU's own maximum — includes gvs_mid_af
#   thousandgenomes__{afr,amr,eas,eur,sas}_af
#                              superpopulations of ~500-1000 samples
#
# Verify against a given OC database with scripts/germline_1000g_audit.py: a
# column whose "> 0" count equals its "> threshold" count is in this class.
_EXCLUDED_SMALL_COHORT_COLUMNS = (
    "gnomad4__af_ami",
    "allofus250k__gvs_mid_af",
    "allofus250k__gvs_max_af",
    "thousandgenomes__afr_af",
    "thousandgenomes__amr_af",
    "thousandgenomes__eas_af",
    "thousandgenomes__eur_af",
    "thousandgenomes__sas_af",
)


@dataclass
class _OcModuleConfig:
    """Which OC ``variant`` columns each role reads.

    Column names must match those in the OC SQLite ``variant`` table, which
    uses the ``<module>__<field>`` convention for all annotator columns.
    """

    af_columns: dict[str, tuple[str, ...]] = field(
        default_factory=lambda: dict(AF_COLUMNS)
    )


def parse_oc_output(
    oc_sqlite_path: Path,
    module_config: _OcModuleConfig | None = None,
) -> dict[VariantKey, dict[str, float | None]]:
    """Parse OpenCravat SQLite output into a per-variant AF dict.

    Reads the ``*.sqlite`` database produced by ``oc run``.  Each annotator
    module has its own table; the ``variant`` table holds coordinates.  Tables
    or columns that are absent (e.g. because an annotator errored) are treated
    as if all AF values are None.

    Args:
        oc_sqlite_path: Path to the ``*.sqlite`` produced by ``oc run``.
        module_config: Module/field name overrides.  Uses defaults when None.

    Returns:
        Dict mapping (chrom, pos, ref, alt) → {role: AF_or_None}.
        Role keys: "gnomad4", "alfa", "regeneron", "aou", "esp6500", "thousandgenomes".
    """
    import sqlite3

    cfg = module_config or _OcModuleConfig()

    result: dict[VariantKey, dict[str, float | None]] = {}

    with contextlib.closing(sqlite3.connect(oc_sqlite_path)) as conn:
        conn.row_factory = sqlite3.Row

        # All annotator data lives in a single flat ``variant`` table.
        # Coordinate columns use the ``base__`` prefix; annotator columns use
        # ``<module>__<field>``.  Discover what's actually present.
        existing_cols = {
            row[1] for row in conn.execute("PRAGMA table_info(variant)")
        }

        # Use original_input__ columns for coordinates so indel keys match the
        # atlas VCF representation (base__ columns are OC-normalised and strip
        # the anchor base, shifting position by 1).
        selects = [
            '"original_input__chrom"',
            '"original_input__pos"',
            '"original_input__ref_base"',
            '"original_input__alt_base"',
        ]
        roles: list[str] = []

        for role, columns in cfg.af_columns.items():
            present = [c for c in columns if c in existing_cols]
            missing = [c for c in columns if c not in existing_cols]
            if missing:
                logger.warning(
                    "Columns %s not found in OC variant table for role '%s' — "
                    "annotator may have errored or the module version differs",
                    ", ".join(missing),
                    role,
                )
            if not present:
                logger.error(
                    "Role '%s' has no usable AF column; it will contribute no "
                    "germline calls.  Expected one of: %s",
                    role,
                    ", ".join(columns),
                )
                selects.append(f"NULL AS {role}_af")
            elif len(present) == 1:
                selects.append(f'"{present[0]}" AS {role}_af')
            else:
                # Highest ancestry group wins.  SQLite's scalar MAX() returns
                # NULL if ANY argument is NULL, so floor each column at -1 and
                # map the all-NULL result (-1) back to NULL.
                inner = ", ".join(f'COALESCE("{c}", -1)' for c in present)
                selects.append(f"NULLIF(MAX({inner}), -1) AS {role}_af")
            roles.append(role)

        query = f"SELECT {', '.join(selects)} FROM variant"

        for row in conn.execute(query):
            chrom = row["original_input__chrom"] or ""
            if not chrom.startswith("chr"):
                chrom = f"chr{chrom}"
            try:
                pos = int(row["original_input__pos"])
            except (TypeError, ValueError):
                continue
            ref = row["original_input__ref_base"] or ""
            alt = row["original_input__alt_base"] or ""
            if not (chrom and pos and ref and alt):
                continue

            afs: dict[str, float | None] = {}
            for role in roles:
                val = row[f"{role}_af"]
                try:
                    afs[role] = float(val) if val is not None else None
                except (TypeError, ValueError):
                    afs[role] = None

            result[(chrom, pos, ref, alt)] = afs

    logger.info("Parsed OC annotations for %d variants from %s", len(result), oc_sqlite_path)
    return result


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------

@dataclass
class _FilterCounters:
    removed_pon_gdc: int = 0
    removed_pon_gatk: int = 0
    removed_freq_gnomad4: int = 0
    removed_freq_alfa: int = 0
    removed_freq_regeneron: int = 0
    removed_freq_aou: int = 0
    removed_freq_esp6500: int = 0
    removed_freq_1000g: int = 0
    rescued_hotspot: int = 0


def _exceeds_af(afs: dict[str, float | None], role: str, threshold: float) -> bool:
    af = afs.get(role)
    return af is not None and af > threshold


def classify_variants(
    rows: list[OutputRow],
    oc_data: dict[VariantKey, dict[str, float | None]],
    hotspots: frozenset[VariantKey],
    pon_gdc: frozenset[VariantKey],
    pon_gatk: frozenset[VariantKey],
    af_threshold: float = 0.0004,
    hotspot_outcomes: dict[VariantKey, str] | None = None,
) -> tuple[list[OutputRow], GermlineFilterStats]:
    """Partition atlas rows into retained and germline-removed sets.

    Args:
        rows: OutputRows from the collated atlas.
        oc_data: Per-variant AF data from :func:`parse_oc_output`.
        hotspots: Observed alleles matched to protein hotspots (rescue set).
        pon_gdc: Variant keys from the GDC Panel of Normals.
        pon_gatk: Variant keys from the GATK best-practices Panel of Normals.
        hotspot_outcomes: Optional output dictionary recording the actual decision
            for each hotspot-matching allele (retained, rescued, or PoN excluded).
        af_threshold: Population AF above which a variant is a germline
            candidate.  Applied uniformly to every database, 1000 Genomes
            included — 1000 Genomes was previously removed on any non-zero AF,
            which its 2504 samples cannot distinguish from a single carrier.

    Returns:
        (retained_rows, stats)
    """
    counters = _FilterCounters()
    retained: list[OutputRow] = []

    for row in rows:
        key: VariantKey = (row.contig, row.start, row.ref, row.alt)

        if hotspot_outcomes is not None and key in hotspots:
            hotspot_outcomes[key] = "Found / retained"

        # --- PoN filter (no rescue) ---
        if key in pon_gdc:
            if hotspot_outcomes is not None and key in hotspots:
                hotspot_outcomes[key] = "PoN excluded"
            counters.removed_pon_gdc += 1
            continue
        if key in pon_gatk:
            if hotspot_outcomes is not None and key in hotspots:
                hotspot_outcomes[key] = "PoN excluded"
            counters.removed_pon_gatk += 1
            continue

        # --- Population frequency check ---
        afs = oc_data.get(key, {})
        germline_reason: str | None = None

        if _exceeds_af(afs, "gnomad4", af_threshold):
            germline_reason = "gnomad4"
        elif _exceeds_af(afs, "alfa", af_threshold):
            germline_reason = "alfa"
        elif _exceeds_af(afs, "regeneron", af_threshold):
            germline_reason = "regeneron"
        elif _exceeds_af(afs, "aou", af_threshold):
            germline_reason = "aou"
        elif _exceeds_af(afs, "esp6500", af_threshold):
            germline_reason = "esp6500"
        elif _exceeds_af(afs, "thousandgenomes", af_threshold):
            germline_reason = "thousandgenomes"

        if germline_reason is None:
            retained.append(row)
            continue

        # --- Cancer Hotspots rescue (allele-level) ---
        if key in hotspots:
            if hotspot_outcomes is not None:
                hotspot_outcomes[key] = "Rescued"
            counters.rescued_hotspot += 1
            retained.append(row)
            continue

        # Variant is germline — tally and discard
        if germline_reason == "gnomad4":
            counters.removed_freq_gnomad4 += 1
        elif germline_reason == "alfa":
            counters.removed_freq_alfa += 1
        elif germline_reason == "regeneron":
            counters.removed_freq_regeneron += 1
        elif germline_reason == "aou":
            counters.removed_freq_aou += 1
        elif germline_reason == "esp6500":
            counters.removed_freq_esp6500 += 1
        elif germline_reason == "thousandgenomes":
            counters.removed_freq_1000g += 1

    stats = GermlineFilterStats(
        total_input=len(rows),
        removed_pon_gdc=counters.removed_pon_gdc,
        removed_pon_gatk=counters.removed_pon_gatk,
        removed_freq_gnomad4=counters.removed_freq_gnomad4,
        removed_freq_alfa=counters.removed_freq_alfa,
        removed_freq_regeneron=counters.removed_freq_regeneron,
        removed_freq_aou=counters.removed_freq_aou,
        removed_freq_esp6500=counters.removed_freq_esp6500,
        removed_freq_1000g=counters.removed_freq_1000g,
        rescued_hotspot=counters.rescued_hotspot,
        total_retained=len(retained),
    )
    logger.info(
        "Germline filter: %d input, %d retained, %d removed (%d PoN, %d freq, %d rescued)",
        stats.total_input,
        stats.total_retained,
        stats.total_removed,
        stats.removed_pon_gdc + stats.removed_pon_gatk,
        stats.total_removed - stats.removed_pon_gdc - stats.removed_pon_gatk,
        stats.rescued_hotspot,
    )
    return retained, stats
