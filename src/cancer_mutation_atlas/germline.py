"""Germline variant filtering for the Cancer Mutation Atlas.

Pipeline:
  1. Population frequency check (gnomAD4 non-cancer, ALFA, Regeneron/BRAVO,
     All of Us, ESP6500): AF > threshold → germline candidate.
  2. 1000 Genomes presence check: any AF > 0 → germline candidate.
  3. Cancer Hotspots rescue (allele-level): if the exact (chrom, pos, ref, alt)
     appears in the Cancer Hotspots database the variant is retained even if it
     would otherwise be flagged as a germline candidate.
  4. Panel of Normals filter: variants in GDC or GATK PoN are removed with no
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
from dataclasses import dataclass
from pathlib import Path
from typing import IO

from cancer_mutation_atlas.model import GermlineFilterStats, OutputRow

logger = logging.getLogger(__name__)

# (chrom, pos_1based, ref, alt)
VariantKey = tuple[str, int, str, str]


# ---------------------------------------------------------------------------
# Resource loaders
# ---------------------------------------------------------------------------

def load_cancer_hotspots(path: Path) -> frozenset[VariantKey]:
    """Load Cancer Hotspots TSV (cancerhotspots.org v2 format) into a key set.

    Expected columns (tab-separated, with header): Hugo_Symbol, Reference_Amino_Acid,
    Amino_Acid_Position, Variant_Amino_Acid, Tumor_Count, Tumor_Type_Composition,
    Chromosome, Start_Position, End_Position, Reference_Allele, Variant_Allele, ...

    Positions are 1-based GRCh38.
    """
    keys: set[VariantKey] = set()
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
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

@dataclass
class _OcModuleConfig:
    """Mapping from logical role → OC module name + AF column name.

    Column names must match those in the OC SQLite ``variant`` table, which
    uses the ``<module>__<field>`` convention for all annotator columns.
    """

    gnomad4_module: str = "gnomad4"
    gnomad4_non_cancer_field: str = "af_nfe"      # non-Finnish European non-cancer AF
    alfa_module: str = "alfa"
    alfa_af_field: str = "total_freq"             # OC column: alfa__total_freq
    regeneron_module: str = "regeneron"
    regeneron_af_field: str = "ALL_AF"            # OC column: regeneron__ALL_AF
    aou_module: str = "allofus250k"
    aou_af_field: str = "gvs_all_af"             # OC column: allofus250k__gvs_all_af
    esp6500_module: str = "esp6500"
    esp6500_af_field: str = "ea_pop_af"           # OC column: esp6500__ea_pop_af (EA; no global AF)
    thousandgenomes_module: str = "thousandgenomes"
    thousandgenomes_af_field: str = "af"          # OC column: thousandgenomes__af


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

    module_roles = [
        (cfg.gnomad4_module, cfg.gnomad4_non_cancer_field, "gnomad4"),
        (cfg.alfa_module, cfg.alfa_af_field, "alfa"),
        (cfg.regeneron_module, cfg.regeneron_af_field, "regeneron"),
        (cfg.aou_module, cfg.aou_af_field, "aou"),
        (cfg.esp6500_module, cfg.esp6500_af_field, "esp6500"),
        (cfg.thousandgenomes_module, cfg.thousandgenomes_af_field, "thousandgenomes"),
    ]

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

        for module, field, role in module_roles:
            col = f"{module}__{field}"
            if col in existing_cols:
                selects.append(f'"{col}" AS {role}_af')
            else:
                logger.warning(
                    "Column '%s' not found in OC variant table — annotator may have errored",
                    col,
                )
                selects.append(f"NULL AS {role}_af")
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


def _any_1000g(afs: dict[str, float | None]) -> bool:
    af = afs.get("thousandgenomes")
    return af is not None and af > 0.0


def classify_variants(
    rows: list[OutputRow],
    oc_data: dict[VariantKey, dict[str, float | None]],
    hotspots: frozenset[VariantKey],
    pon_gdc: frozenset[VariantKey],
    pon_gatk: frozenset[VariantKey],
    af_threshold: float = 0.0004,
) -> tuple[list[OutputRow], GermlineFilterStats]:
    """Partition atlas rows into retained and germline-removed sets.

    Args:
        rows: OutputRows from the collated atlas.
        oc_data: Per-variant AF data from :func:`parse_oc_output`.
        hotspots: Allele-level Cancer Hotspot keys (rescue set).
        pon_gdc: Variant keys from the GDC Panel of Normals.
        pon_gatk: Variant keys from the GATK best-practices Panel of Normals.
        af_threshold: Population AF above which a variant is germline candidate.

    Returns:
        (retained_rows, stats)
    """
    counters = _FilterCounters()
    retained: list[OutputRow] = []

    for row in rows:
        key: VariantKey = (row.contig, row.start, row.ref, row.alt)

        # --- PoN filter (no rescue) ---
        if key in pon_gdc:
            counters.removed_pon_gdc += 1
            continue
        if key in pon_gatk:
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
        elif _any_1000g(afs):
            germline_reason = "thousandgenomes"

        if germline_reason is None:
            retained.append(row)
            continue

        # --- Cancer Hotspots rescue (allele-level) ---
        if key in hotspots:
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
