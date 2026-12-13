#!/usr/bin/env python3
"""What changes if the germline filter stops using the Panels of Normals (CMA-131)?

The script runs the real germline filter (germline.classify_variants) on the
unfiltered atlas three ways and compares the results:

  current             GDC + GATK PoN, as the pipeline runs today.  A PoN hit is
                      removed outright; hotspot rescue cannot bring it back.
  no_pon              No PoN.  Only the population-frequency checks remove
                      variants, and hotspot rescue applies as usual.
  pon_hotspot_rescue  PoN, but Cancer Hotspot alleles are exempt from it.

It reports, as counts only:

  * how many variants and carriers each arm keeps, overall and per study;
  * the germline filter's own removal counts for each arm;
  * for every variant the PoN removes today: which PoN lists it (GDC, GATK,
    both), and what the filter would do with it if the PoN were gone --
    removed by a population database anyway, rescued as a hotspot, or kept;
  * what the newly kept variants look like: carriers, studies, population AF,
    and -- with --per-patient -- VAF, compared with variants the filter keeps
    today and variants it removes on population frequency;
  * per-patient change in variant count (with --per-patient).

With --spotcheck it also writes a short TSV of 20 newly kept non-hotspot
variants for manual review: 8 with the most carriers, 6 drawn at random from
the rest of the multi-carrier variants, and 6 drawn at random from the
single-carrier variants.

Privacy.  The JSON (--out) holds counts, quantiles, study names and OncoTree
codes only: no patient IDs, and no variant coordinates.  The spot-check TSV
names variants, because they cannot be looked up otherwise; it never names
patients, and for single-carrier variants it leaves out study and OncoTree
type, which together with a rare variant could point to one person.  Both
contracts are checked in code before anything is written.  Keep the
spot-check TSV out of git (.gitignore covers pon_removal_spotcheck*.tsv).

Every input is optional; checks whose inputs are absent are reported as
"skipped".  Paths, relative to the workflow's output tree <out> (normally
workflow/prepared/):

    uv run python scripts/pon_removal_audit.py \\
        --atlas       <out>/atlas.germline_unfiltered.tsv \\
        --oc-output   <out>/oc_output/oc_input.tsv.sqlite \\
        --hotspots    <out>/resources/cancer_hotspots.tsv \\
        --pon         <out>/resources/gatk_pon.vcf.gz \\
        --pon         <base>/tools/gdc_pon.gatk4_mutect2_4136.vcf.gz \\
        --per-patient <out>/atlas.germline_unfiltered.per_patient.parquet \\
        --out         pon_removal_audit.json \\
        --spotcheck   pon_removal_spotcheck.tsv

As in the pipeline (cli._cmd_germline_filter), a --pon file with "gdc" in its
name is counted as the GDC PoN and any other as the GATK PoN.
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import gzip
import json
import logging
import random
import re
import statistics
import sys
from collections import Counter, defaultdict
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from cancer_mutation_atlas.germline import (
    VariantKey,
    classify_variants,
    load_cancer_hotspots,
    load_oc_gene_annotations,
    load_pon_vcf,
    parse_oc_output,
)
from cancer_mutation_atlas.io import read_output
from cancer_mutation_atlas.model import GermlineFilterStats, OutputRow

logger = logging.getLogger("pon_removal_audit")

ARMS = ("current", "no_pon", "pon_hotspot_rescue")

# Population databases in the order classify_variants checks them, with the
# GermlineFilterStats counter each one increments.
FREQ_COUNTERS = {
    "gnomad4": "removed_freq_gnomad4",
    "alfa": "removed_freq_alfa",
    "regeneron": "removed_freq_regeneron",
    "aou": "removed_freq_aou",
    "esp6500": "removed_freq_esp6500",
    "thousandgenomes": "removed_freq_1000g",
}

CARRIER_BINS = ((1, 1), (2, 5), (6, 20), (21, 100), (101, None))
COUNT_BINS = ((1, 1), (2, 2), (3, 5), (6, None))
VAF_EDGES = (0.0, 0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 0.9, 1.0)
AF_EDGES = (0.0, 1e-5, 1e-4, 4e-4)
# af_label() values, lowest population frequency first.
AF_BIN_ORDER = (
    "no_af_annotation", "af_0", "af_[0,1e-05)", "af_[1e-05,0.0001)",
    "af_[0.0001,0.0004)", "af_>=0.0004",
)

SPOTCHECK_STRATA = (("top_carriers", 8), ("multi_carrier_random", 6), ("single_carrier_random", 6))
SPOTCHECK_COLUMNS = (
    "stratum", "contig", "start", "ref", "alt", "gene", "hgvs", "variant_type",
    "carriers", "n_studies", "n_oncotree_types", "studies", "oncotree_types",
    "max_population_af", "max_population_af_source", "pon_source",
    "pon_info_gdc", "pon_info_gatk", "median_vaf", "n_vaf",
)


# --- small helpers -----------------------------------------------------------

def row_key(row: OutputRow) -> VariantKey:
    return (row.contig, row.start, row.ref, row.alt)


def carriers(row: OutputRow) -> int:
    """Patients carrying the variant.

    Summed over studies, not OncoTree types: a patient belongs to one study,
    but may sit in two OncoTree units.
    """
    return sum(row.study_variant_counts)


def variant_type(ref: str, alt: str) -> str:
    if len(ref) == len(alt) == 1:
        return "snv"
    if len(ref) == len(alt):
        return "mnv"
    return "indel"


def bin_label(value: int, bins: Iterable[tuple[int, int | None]]) -> str:
    for lo, hi in bins:
        if value >= lo and (hi is None or value <= hi):
            if hi is None:
                return f"{lo}+"
            return str(lo) if lo == hi else f"{lo}-{hi}"
    return "other"


def edge_label(value: float, edges: tuple[float, ...]) -> str:
    """Label for a half-open bin [edges[i], edges[i+1]); the last bin is closed."""
    for lo, hi in zip(edges, edges[1:]):
        if lo <= value < hi:
            return f"[{lo:g},{hi:g})"
    if value == edges[-1]:
        lo = edges[-2]
        return f"[{lo:g},{edges[-1]:g})"
    return f">={edges[-1]:g}"


def max_population_af(afs: dict[str, float | None]) -> tuple[float | None, str | None]:
    best: tuple[float | None, str | None] = (None, None)
    for role, af in afs.items():
        if af is not None and (best[0] is None or af > best[0]):
            best = (af, role)
    return best


def af_label(afs: dict[str, float | None] | None) -> str:
    if not afs or all(v is None for v in afs.values()):
        return "no_af_annotation"
    af, _ = max_population_af(afs)
    assert af is not None
    if af == 0:
        return "af_0"
    return f"af_{edge_label(af, AF_EDGES)}"


def stats_dict(stats: GermlineFilterStats) -> dict[str, int]:
    out = dataclasses.asdict(stats)
    out["total_removed"] = stats.total_removed
    out["removed_pon_total"] = stats.removed_pon_gdc + stats.removed_pon_gatk
    out["removed_freq_total"] = stats.total_removed - out["removed_pon_total"]
    return out


def quantiles(values: list[float], qs: tuple[float, ...] = (0.5, 0.9, 0.99, 1.0)) -> dict[str, float]:
    if not values:
        return {}
    ordered = sorted(values)
    out = {}
    for q in qs:
        idx = min(len(ordered) - 1, max(0, round(q * (len(ordered) - 1))))
        out[f"p{round(q * 100)}"] = ordered[idx]
    return out


# --- loading -----------------------------------------------------------------

def load_pons(paths: list[Path]) -> tuple[frozenset[VariantKey], frozenset[VariantKey]]:
    """Split PoN files into GDC and GATK sets, as cli._cmd_germline_filter does."""
    gdc: frozenset[VariantKey] = frozenset()
    gatk: frozenset[VariantKey] = frozenset()
    for path in paths:
        if "gdc" in path.name.lower():
            gdc = gdc | load_pon_vcf(path)
        else:
            gatk = gatk | load_pon_vcf(path)
    return gdc, gatk


def pon_info(paths: list[Path], wanted: set[VariantKey]) -> dict[str, dict[VariantKey, str]]:
    """INFO field of each wanted variant, per PoN ("gdc" / "gatk").

    PoN INFO often carries how many normals showed the allele, which separates
    a few normals (contamination, clonal haematopoiesis) from many (artifact).
    """
    out: dict[str, dict[VariantKey, str]] = {"gdc": {}, "gatk": {}}
    if not wanted:
        return out
    for path in paths:
        which = "gdc" if "gdc" in path.name.lower() else "gatk"
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as fh:  # type: ignore[operator]
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t", 8)
                if len(parts) < 8:
                    continue
                chrom = parts[0] if parts[0].startswith("chr") else f"chr{parts[0]}"
                try:
                    pos = int(parts[1])
                except ValueError:
                    continue
                for alt in parts[4].split(","):
                    key = (chrom, pos, parts[3], alt.strip())
                    if key in wanted:
                        out[which][key] = parts[7][:200]
    return out


# --- the three arms ----------------------------------------------------------

def run_arms(
    rows: list[OutputRow],
    oc_data: dict[VariantKey, dict[str, float | None]],
    hotspots: frozenset[VariantKey],
    pon_gdc: frozenset[VariantKey],
    pon_gatk: frozenset[VariantKey],
    af_threshold: float,
) -> dict[str, tuple[set[VariantKey], GermlineFilterStats]]:
    """Run the pipeline's germline filter once per arm.

    pon_hotspot_rescue removes hotspot alleles from the PoN sets: a hotspot
    then reaches the frequency check, where it is kept either way (retained if
    under the threshold, rescued if over), which is exactly "PoN, with hotspot
    rescue".
    """
    pon_sets = {
        "current": (pon_gdc, pon_gatk),
        "no_pon": (frozenset(), frozenset()),
        "pon_hotspot_rescue": (pon_gdc - hotspots, pon_gatk - hotspots),
    }
    out = {}
    for arm in ARMS:
        gdc, gatk = pon_sets[arm]
        retained, stats = classify_variants(
            rows, oc_data, hotspots=hotspots, pon_gdc=gdc, pon_gatk=gatk,
            af_threshold=af_threshold,
        )
        out[arm] = ({row_key(r) for r in retained}, stats)
    return out


def outcome_without_pon(
    row: OutputRow,
    oc_data: dict[VariantKey, dict[str, float | None]],
    hotspots: frozenset[VariantKey],
    af_threshold: float,
) -> str:
    """What the filter does to one variant when there is no PoN.

    Runs classify_variants on the single row so the decision is the
    pipeline's own, then reads which counter moved.
    """
    retained, stats = classify_variants(
        [row], oc_data, hotspots=hotspots, pon_gdc=frozenset(), pon_gatk=frozenset(),
        af_threshold=af_threshold,
    )
    if retained:
        if stats.rescued_hotspot:
            return "rescued_hotspot"
        afs = oc_data.get(row_key(row))
        if not afs or all(v is None for v in afs.values()):
            return "kept_no_af_annotation"
        return "kept_af_below_threshold"
    for role, counter in FREQ_COUNTERS.items():
        if getattr(stats, counter):
            return f"removed_by_{role}"
    return "removed_other"


# --- summaries ---------------------------------------------------------------

def atlas_summary(rows: Iterable[OutputRow]) -> dict[str, Any]:
    by_type: Counter[str] = Counter()
    per_study: dict[str, dict[str, int]] = defaultdict(lambda: {"variants": 0, "carriers": 0})
    n = total = 0
    for row in rows:
        n += 1
        total += carriers(row)
        by_type[variant_type(row.ref, row.alt)] += 1
        for study, count in zip(row.studies, row.study_variant_counts):
            if count:
                per_study[study]["variants"] += 1
                per_study[study]["carriers"] += count
    return {
        "variants": n,
        "carriers": total,
        "by_type": dict(sorted(by_type.items())),
        "per_study": dict(sorted(per_study.items())),
    }


def summary_delta(new: dict[str, Any], base: dict[str, Any]) -> dict[str, Any]:
    studies = sorted(set(new["per_study"]) | set(base["per_study"]))
    zero = {"variants": 0, "carriers": 0}
    return {
        "variants": new["variants"] - base["variants"],
        "carriers": new["carriers"] - base["carriers"],
        "variants_pct": _pct(new["variants"] - base["variants"], base["variants"]),
        "carriers_pct": _pct(new["carriers"] - base["carriers"], base["carriers"]),
        "per_study": {
            s: {
                k: new["per_study"].get(s, zero)[k] - base["per_study"].get(s, zero)[k]
                for k in ("variants", "carriers")
            }
            for s in studies
        },
    }


def _pct(delta: int, base: int) -> float | None:
    return round(100 * delta / base, 3) if base else None


def profile(
    rows: list[OutputRow],
    oc_data: dict[VariantKey, dict[str, float | None]],
    hotspots: frozenset[VariantKey],
) -> dict[str, Any]:
    """Shape of a set of variants: counts in bins, never the variants themselves."""
    return {
        "variants": len(rows),
        "carriers": sum(carriers(r) for r in rows),
        "hotspot_alleles": sum(1 for r in rows if row_key(r) in hotspots),
        "by_type": dict(sorted(Counter(variant_type(r.ref, r.alt) for r in rows).items())),
        "by_carriers": _ordered(Counter(bin_label(carriers(r), CARRIER_BINS) for r in rows), CARRIER_BINS),
        "by_n_studies": _ordered(
            Counter(bin_label(sum(1 for c in r.study_variant_counts if c), COUNT_BINS) for r in rows),
            COUNT_BINS,
        ),
        "by_n_oncotree_types": _ordered(
            Counter(bin_label(sum(1 for c in r.oncotree_variant_counts if c), COUNT_BINS) for r in rows),
            COUNT_BINS,
        ),
        "by_max_population_af": dict(sorted(Counter(af_label(oc_data.get(row_key(r))) for r in rows).items())),
    }


def _ordered(counts: Counter[str], bins: Iterable[tuple[int, int | None]]) -> dict[str, int]:
    labels = [bin_label(lo, bins) for lo, _ in bins]
    return {label: counts.get(label, 0) for label in labels}


def pon_transitions(
    pon_rows: list[OutputRow],
    pon_gdc: frozenset[VariantKey],
    pon_gatk: frozenset[VariantKey],
    oc_data: dict[VariantKey, dict[str, float | None]],
    hotspots: frozenset[VariantKey],
    af_threshold: float,
) -> dict[str, Any]:
    """For variants the PoN removes today: which PoN, and their fate without it."""
    table: dict[str, dict[str, dict[str, int]]] = defaultdict(
        lambda: defaultdict(lambda: {"variants": 0, "carriers": 0})
    )
    for row in pon_rows:
        key = row_key(row)
        source = pon_source(key, pon_gdc, pon_gatk)
        fate = outcome_without_pon(row, oc_data, hotspots, af_threshold)
        for s in (source, "all"):
            table[s][fate]["variants"] += 1
            table[s][fate]["carriers"] += carriers(row)
    return {s: dict(sorted(fates.items())) for s, fates in sorted(table.items())}


def pon_source(key: VariantKey, pon_gdc: frozenset[VariantKey], pon_gatk: frozenset[VariantKey]) -> str:
    in_gdc, in_gatk = key in pon_gdc, key in pon_gatk
    if in_gdc and in_gatk:
        return "both"
    if in_gdc:
        return "gdc_only"
    if in_gatk:
        return "gatk_only"
    return "neither"


# --- substitution spectrum ---------------------------------------------------

SUB_CLASSES = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def substitution_class(ref: str, alt: str) -> str | None:
    """SNV class on the pyrimidine strand (G>T counts as C>A); None for non-SNVs."""
    if len(ref) != 1 or len(alt) != 1:
        return None
    ref, alt = ref.upper(), alt.upper()
    if ref in ("G", "A"):
        ref, alt = ref.translate(_COMPLEMENT), alt.translate(_COMPLEMENT)
    label = f"{ref}>{alt}"
    return label if label in SUB_CLASSES else None


def _spectrum(counts: Counter[str]) -> dict[str, Any]:
    n = sum(counts.values())
    return {
        "snvs": n,
        "counts": {c: counts.get(c, 0) for c in SUB_CLASSES},
        "fractions": {c: round(counts.get(c, 0) / n, 4) if n else None for c in SUB_CLASSES},
    }


def substitution_spectra(
    rows: list[OutputRow],
    arms: dict[str, tuple[set[VariantKey], GermlineFilterStats]],
    hotspots: frozenset[VariantKey],
) -> dict[str, Any]:
    """SNV substitution classes of kept, frequency-removed and newly kept variants.

    Counts distinct variants, not carriers, so a few recurrent variants do not
    dominate.  Split by study as well, because a study's tumour mix moves the
    spectrum (smoking-related lung cancers are rich in C>A).
    """
    kept_today = arms["current"][0]
    kept_no_pon = arms["no_pon"][0]
    overall: dict[str, Counter[str]] = defaultdict(Counter)
    per_study: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    for row in rows:
        sub = substitution_class(row.ref, row.alt)
        if sub is None:
            continue
        key = row_key(row)
        if key in kept_today:
            groups = ["kept_today"]
        elif key not in kept_no_pon:
            groups = ["removed_by_frequency"]
        elif key in hotspots:
            continue
        else:
            groups = [
                "newly_kept_non_hotspot",
                "newly_kept_non_hotspot_single_carrier" if carriers(row) == 1
                else "newly_kept_non_hotspot_multi_carrier",
            ]
        for g in groups:
            overall[g][sub] += 1
        for study, count in zip(row.studies, row.study_variant_counts):
            if count:
                per_study[study][groups[0]][sub] += 1
    order = (
        "kept_today", "removed_by_frequency", "newly_kept_non_hotspot",
        "newly_kept_non_hotspot_single_carrier", "newly_kept_non_hotspot_multi_carrier",
    )
    return {
        "unit": "distinct SNVs, on the pyrimidine strand",
        "overall": {g: _spectrum(overall[g]) for g in order},
        "by_study": {
            study: {g: _spectrum(groups[g]) for g in ("kept_today", "removed_by_frequency", "newly_kept_non_hotspot")}
            for study, groups in sorted(per_study.items())
        },
    }


# --- per-patient: VAF and per-patient variant counts --------------------------

VAF_CLASSES = ("kept_today", "removed_by_frequency", "newly_kept_non_hotspot", "newly_kept_hotspot")


def per_patient_checks(
    path: Path | None,
    rows: list[OutputRow],
    arms: dict[str, tuple[set[VariantKey], GermlineFilterStats]],
    hotspots: frozenset[VariantKey],
    oc_data: dict[VariantKey, dict[str, float | None]],
) -> tuple[dict[str, Any], dict[VariantKey, list[float]], set[str]]:
    """VAF by variant class and per-patient-unit variant counts.

    Newly kept non-hotspot VAFs are also split by population-AF bin and by
    study, each study set beside its own kept-today and removed-by-frequency
    baselines: tumour-only panels carry more germline than matched-normal
    calls, so a germline peak should show in the higher AF bins of
    tumour-only studies if rare germline is getting through.

    Returns the report section, the VAFs of newly kept variants (for the
    spot-check), and the set of patient IDs seen (for the redaction check).
    A patient unit is (study, patient, OncoTree type), as in the atlas.
    """
    if path is None:
        return {"status": "skipped", "reason": "no --per-patient"}, {}, set()
    if not path.exists():
        return {"status": "skipped", "reason": f"{path} not found"}, {}, set()

    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    kept = {arm: arms[arm][0] for arm in ARMS}
    newly = kept["no_pon"] - kept["current"]

    keys = [row_key(r) for r in rows]
    vaf_class = []
    for k in keys:
        if k in kept["current"]:
            vaf_class.append("kept_today")
        elif k in newly:
            vaf_class.append("newly_kept_hotspot" if k in hotspots else "newly_kept_non_hotspot")
        else:
            vaf_class.append("removed_by_frequency")
    status = pa.table({
        "contig": [k[0] for k in keys],
        "start": pa.array([k[1] for k in keys], pa.int32()),
        "ref": [k[2] for k in keys],
        "alt": [k[3] for k in keys],
        "vaf_class": vaf_class,
        "af_bin": [af_label(oc_data.get(k)) for k in keys],
        "kept_current": pa.array([int(k in kept["current"]) for k in keys], pa.int32()),
        "kept_no_pon": pa.array([int(k in kept["no_pon"]) for k in keys], pa.int32()),
        "kept_pon_hotspot_rescue": pa.array([int(k in kept["pon_hotspot_rescue"]) for k in keys], pa.int32()),
    })

    table = pq.read_table(
        path, columns=["contig", "start", "ref", "alt", "patient", "oncotree", "study", "vaf"]
    )
    for name, typ in (("contig", pa.string()), ("start", pa.int32()), ("ref", pa.string()), ("alt", pa.string())):
        table = table.set_column(table.schema.get_field_index(name), name, pc.cast(table[name], typ))
    joined = table.join(status, keys=["contig", "start", "ref", "alt"], join_type="inner")
    patient_ids = set(pc.unique(joined["patient"]).to_pylist())

    # Per-carrier VAF histogram for each class.
    vaf_section = {
        cls: _vaf_summary(joined.filter(pc.equal(joined["vaf_class"], cls))["vaf"])
        for cls in VAF_CLASSES
    }

    # Newly kept non-hotspot VAFs, split by population-AF bin and by study.
    new_nh = joined.filter(pc.equal(joined["vaf_class"], "newly_kept_non_hotspot"))

    def by_af_bin(tbl: Any, full: bool) -> dict[str, Any]:
        present = set(tbl["af_bin"].to_pylist())
        out = {}
        for b in sorted(present, key=lambda x: AF_BIN_ORDER.index(x) if x in AF_BIN_ORDER else 99):
            summary = _vaf_summary(tbl.filter(pc.equal(tbl["af_bin"], b))["vaf"])
            out[b] = summary if full else _brief(summary)
        return out

    by_study: dict[str, Any] = {}
    for study in sorted(pc.unique(joined["study"]).to_pylist()):
        in_study = joined.filter(pc.equal(joined["study"], study))
        sub = new_nh.filter(pc.equal(new_nh["study"], study))
        by_study[study] = {
            "kept_today": _brief(_vaf_summary(
                in_study.filter(pc.equal(in_study["vaf_class"], "kept_today"))["vaf"])),
            "removed_by_frequency": _brief(_vaf_summary(
                in_study.filter(pc.equal(in_study["vaf_class"], "removed_by_frequency"))["vaf"])),
            "newly_kept_non_hotspot": _vaf_summary(sub["vaf"]),
            "newly_kept_non_hotspot_by_af_bin": by_af_bin(sub, full=False),
        }

    # Per-variant median VAF for newly kept variants (small set).
    new_rows = joined.filter(
        pc.is_in(joined["vaf_class"], pa.array(["newly_kept_non_hotspot", "newly_kept_hotspot"]))
    ).select(["contig", "start", "ref", "alt", "vaf"]).to_pylist()
    new_vafs: dict[VariantKey, list[float]] = defaultdict(list)
    for r in new_rows:
        if r["vaf"] is not None:
            new_vafs[(r["contig"], r["start"], r["ref"], r["alt"])].append(r["vaf"])
    median_bins: Counter[str] = Counter(
        edge_label(statistics.median(v), VAF_EDGES) for v in new_vafs.values()
    )

    # Per-patient-unit variant counts, per arm.
    per_unit = joined.group_by(["study", "patient", "oncotree"]).aggregate([
        ("kept_current", "sum"), ("kept_no_pon", "sum"), ("kept_pon_hotspot_rescue", "sum"),
    ])
    base = per_unit["kept_current_sum"].to_pylist()
    tmb: dict[str, Any] = {"patient_units": per_unit.num_rows, "variants_per_unit_current": quantiles(base)}
    for arm in ("no_pon", "pon_hotspot_rescue"):
        added = [a - b for a, b in zip(per_unit[f"kept_{arm}_sum"].to_pylist(), base)]
        rel = [a / b for a, b in zip(added, base) if b > 0]
        tmb[arm] = {
            "units_gaining_variants": sum(1 for a in added if a > 0),
            "added_per_unit": quantiles(added),
            "added_relative_to_current": {k: round(v, 4) for k, v in quantiles(rel).items()},
        }

    section = {
        "status": "ok",
        "note": "A patient unit is (study, patient, OncoTree type). Units with no "
        "variants in the unfiltered per-patient table are not counted.",
        "vaf_by_class": vaf_section,
        "newly_kept_non_hotspot_vaf_by_af_bin": by_af_bin(new_nh, full=True),
        "vaf_by_study": by_study,
        "newly_kept_median_vaf_per_variant": {
            "variants_with_vaf": len(new_vafs),
            "histogram": dict(sorted(median_bins.items())),
        },
        "variants_per_patient_unit": tmb,
    }
    return section, new_vafs, patient_ids


def _vaf_summary(vafs: Any) -> dict[str, Any]:
    """Histogram of a pyarrow VAF column, and its share near 0.5 or 1.0."""
    import pyarrow as pa
    import pyarrow.compute as pc

    n_with = len(vafs) - vafs.null_count
    hist = {}
    for i, (lo, hi) in enumerate(zip(VAF_EDGES, VAF_EDGES[1:])):
        last = i == len(VAF_EDGES) - 2
        mask = pc.and_(
            pc.greater_equal(vafs, lo),
            pc.less_equal(vafs, hi) if last else pc.less(vafs, hi),
        )
        hist[f"[{lo:g},{hi:g}{']' if last else ')'}"] = int(pc.sum(pc.cast(mask, pa.int64())).as_py() or 0)
    germline_like = hist["[0.4,0.6)"] + hist["[0.9,1]"]
    return {
        "carrier_rows": len(vafs),
        "carrier_rows_with_vaf": n_with,
        "histogram": hist,
        "share_germline_like": round(germline_like / n_with, 4) if n_with else None,
    }


def _brief(summary: dict[str, Any]) -> dict[str, Any]:
    return {k: summary[k] for k in ("carrier_rows_with_vaf", "share_germline_like")}


# --- spot-check --------------------------------------------------------------

def pick_spotcheck(candidates: list[OutputRow], seed: int) -> list[tuple[str, OutputRow]]:
    rng = random.Random(seed)
    ordered = sorted(candidates, key=lambda r: (-carriers(r), row_key(r)))
    top = ordered[: SPOTCHECK_STRATA[0][1]]
    top_keys = {row_key(r) for r in top}
    multi = sorted(
        (r for r in candidates if carriers(r) >= 2 and row_key(r) not in top_keys), key=row_key
    )
    single = sorted((r for r in candidates if carriers(r) == 1 and row_key(r) not in top_keys), key=row_key)
    picks = [("top_carriers", r) for r in top]
    picks += [("multi_carrier_random", r) for r in rng.sample(multi, min(SPOTCHECK_STRATA[1][1], len(multi)))]
    picks += [("single_carrier_random", r) for r in rng.sample(single, min(SPOTCHECK_STRATA[2][1], len(single)))]
    return picks


def spotcheck_rows(
    picks: list[tuple[str, OutputRow]],
    oc_data: dict[VariantKey, dict[str, float | None]],
    genes: dict[VariantKey, tuple[str | None, str | None]],
    pon_gdc: frozenset[VariantKey],
    pon_gatk: frozenset[VariantKey],
    info: dict[str, dict[VariantKey, str]],
    vafs: dict[VariantKey, list[float]],
) -> list[dict[str, Any]]:
    out = []
    for stratum, row in picks:
        key = row_key(row)
        n = carriers(row)
        af, af_src = max_population_af(oc_data.get(key, {}))
        gene, hgvs = genes.get(key, (None, None))
        v = vafs.get(key, [])
        single = n <= 1
        out.append({
            "stratum": stratum,
            "contig": row.contig,
            "start": row.start,
            "ref": row.ref,
            "alt": row.alt,
            "gene": gene or "",
            "hgvs": hgvs or "",
            "variant_type": variant_type(row.ref, row.alt),
            "carriers": n,
            "n_studies": sum(1 for c in row.study_variant_counts if c),
            "n_oncotree_types": sum(1 for c in row.oncotree_variant_counts if c),
            # Withheld for single-carrier variants: see the module docstring.
            "studies": "" if single else _top_counts(row.studies, row.study_variant_counts),
            "oncotree_types": "" if single else _top_counts(row.oncotree_types, row.oncotree_variant_counts),
            "max_population_af": "" if af is None else f"{af:.3g}",
            "max_population_af_source": af_src or "",
            "pon_source": pon_source(key, pon_gdc, pon_gatk),
            "pon_info_gdc": info["gdc"].get(key, ""),
            "pon_info_gatk": info["gatk"].get(key, ""),
            "median_vaf": f"{statistics.median(v):.3f}" if v else "",
            "n_vaf": len(v),
        })
    return out


def _top_counts(names: list[str], counts: list[int], limit: int = 5) -> str:
    pairs = sorted(((c, n) for n, c in zip(names, counts) if c), key=lambda p: (-p[0], p[1]))
    return ",".join(f"{n}:{c}" for c, n in pairs[:limit])


# --- redaction -----------------------------------------------------------------

# A variant written as chr<N> followed by a position, in any separator style.
_VARIANT_COORD = re.compile(r"chr[0-9XYMT]{1,2}[\s:_\-,'\"\]\[(]+\d{2,}")


def _strings(obj: Any) -> Iterable[str]:
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield str(k)
            yield from _strings(v)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            yield from _strings(v)
    elif isinstance(obj, str):
        yield obj


def assert_report_redacted(report: dict[str, Any], patient_ids: set[str]) -> None:
    """The JSON must hold no patient ID and no variant coordinate."""
    leaked = [s for s in _strings(report) if s in patient_ids]
    if leaked:
        raise SystemExit(f"REDACTION FAILURE: {len(leaked)} patient ID(s) in the JSON; nothing written.")
    blob = json.dumps(report)
    if _VARIANT_COORD.search(blob):
        raise SystemExit("REDACTION FAILURE: a variant coordinate is in the JSON; nothing written.")


def assert_spotcheck_redacted(rows: list[dict[str, Any]], patient_ids: set[str]) -> None:
    """The spot-check must hold no patient ID, and no study/type for singletons."""
    for row in rows:
        for value in row.values():
            if isinstance(value, str) and value and value in patient_ids:
                raise SystemExit("REDACTION FAILURE: a patient ID is in the spot-check; nothing written.")
        if row["carriers"] <= 1 and (row["studies"] or row["oncotree_types"]):
            raise SystemExit(
                "REDACTION FAILURE: study or OncoTree type shown for a single-carrier "
                "variant; nothing written."
            )


# --- main ----------------------------------------------------------------------

def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--atlas", type=Path, help="atlas.germline_unfiltered.tsv")
    p.add_argument("--oc-output", type=Path, help="OpenCRAVAT oc_input.tsv.sqlite")
    p.add_argument("--hotspots", type=Path, help="resources/cancer_hotspots.tsv")
    p.add_argument("--pon", type=Path, action="append", default=[], help="PoN VCF (repeatable)")
    p.add_argument("--per-patient", type=Path, help="atlas.germline_unfiltered.per_patient.parquet")
    p.add_argument("--af-threshold", type=float, default=0.0004,
                   help="population AF threshold (default 0.0004, as in workflow/config.yaml)")
    p.add_argument("--seed", type=int, default=131, help="random seed for the spot-check draw")
    p.add_argument("--out", type=Path, required=True, help="aggregate JSON report")
    p.add_argument("--spotcheck", type=Path, help="spot-check TSV (names variants; keep out of git)")
    return p.parse_args(argv)


def _input_status(path: Path | None) -> str:
    if path is None:
        return "skipped"
    return "ok" if path.exists() else "missing"


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    # classify_variants logs one line per call; the per-variant calls would flood.
    logging.getLogger("cancer_mutation_atlas.germline").setLevel(logging.WARNING)
    args = parse_args(argv)

    inputs = {
        "atlas": _input_status(args.atlas),
        "oc_output": _input_status(args.oc_output),
        "hotspots": _input_status(args.hotspots),
        "pon": {p.name: _input_status(p) for p in args.pon} or "skipped",
        "per_patient": _input_status(args.per_patient),
    }
    report: dict[str, Any] = {
        "issue": "CMA-131",
        "inputs": inputs,
        "settings": {"af_threshold": args.af_threshold, "seed": args.seed},
    }

    if inputs["atlas"] != "ok":
        report["status"] = "skipped"
        report["reason"] = "no --atlas; nothing to compare"
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print(f"wrote {args.out} (skipped: no atlas)")
        return 0

    rows = read_output(args.atlas)
    oc_data = parse_oc_output(args.oc_output) if inputs["oc_output"] == "ok" else {}
    hotspots = load_cancer_hotspots(args.hotspots) if inputs["hotspots"] == "ok" else frozenset()
    pon_paths = [p for p in args.pon if p.exists()]
    pon_gdc, pon_gatk = load_pons(pon_paths)
    warnings = []
    if not oc_data:
        warnings.append("no OpenCRAVAT data: the frequency checks remove nothing in any arm")
    if not pon_paths:
        warnings.append("no PoN loaded: all three arms are identical")
    if not hotspots:
        warnings.append("no hotspots loaded: pon_hotspot_rescue equals current")
    report["warnings"] = warnings

    arms = run_arms(rows, oc_data, hotspots, pon_gdc, pon_gatk, args.af_threshold)
    rows_by_key = {row_key(r): r for r in rows}

    summaries = {arm: atlas_summary(rows_by_key[k] for k in arms[arm][0]) for arm in ARMS}
    report["arms"] = {
        arm: {"germline_filter_stats": stats_dict(arms[arm][1]), "atlas": summaries[arm]}
        for arm in ARMS
    }
    report["change_vs_current"] = {
        arm: summary_delta(summaries[arm], summaries["current"]) for arm in ("no_pon", "pon_hotspot_rescue")
    }

    pon_any = pon_gdc | pon_gatk
    pon_rows = [r for r in rows if row_key(r) in pon_any]
    report["pon_listed_atlas_variants"] = dict(
        sorted(Counter(pon_source(row_key(r), pon_gdc, pon_gatk) for r in pon_rows).items())
    )
    report["pon_removed_today_fate_without_pon"] = pon_transitions(
        pon_rows, pon_gdc, pon_gatk, oc_data, hotspots, args.af_threshold
    )

    newly = {arm: arms[arm][0] - arms["current"][0] for arm in ("no_pon", "pon_hotspot_rescue")}
    report["newly_kept_profile"] = {
        arm: profile([rows_by_key[k] for k in sorted(keys)], oc_data, hotspots)
        for arm, keys in newly.items()
    }

    report["substitution_spectrum"] = substitution_spectra(rows, arms, hotspots)

    per_patient, new_vafs, patient_ids = per_patient_checks(args.per_patient, rows, arms, hotspots, oc_data)
    report["per_patient"] = per_patient

    spot_rows: list[dict[str, Any]] = []
    if args.spotcheck:
        candidates = [rows_by_key[k] for k in sorted(newly["no_pon"]) if k not in hotspots]
        picks = pick_spotcheck(candidates, args.seed)
        info = pon_info(pon_paths, {row_key(r) for _, r in picks})
        genes = load_oc_gene_annotations(args.oc_output) if inputs["oc_output"] == "ok" else {}
        spot_rows = spotcheck_rows(picks, oc_data, genes, pon_gdc, pon_gatk, info, new_vafs)
        report["spotcheck"] = {
            "status": "ok",
            "candidates_non_hotspot": len(candidates),
            "rows": len(spot_rows),
            "by_stratum": dict(Counter(r["stratum"] for r in spot_rows)),
        }
    else:
        report["spotcheck"] = {"status": "skipped", "reason": "no --spotcheck"}

    assert_report_redacted(report, patient_ids)
    if args.spotcheck:
        assert_spotcheck_redacted(spot_rows, patient_ids)

    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(f"wrote {args.out}")
    if args.spotcheck:
        with args.spotcheck.open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=SPOTCHECK_COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(spot_rows)
        print(f"wrote {args.spotcheck} ({len(spot_rows)} variants; keep out of git)")

    for arm in ("no_pon", "pon_hotspot_rescue"):
        d = report["change_vs_current"][arm]
        print(f"  {arm}: {d['variants']:+d} variants ({d['variants_pct']}%), "
              f"{d['carriers']:+d} carriers ({d['carriers_pct']}%)")
    for w in warnings:
        print(f"  WARNING: {w}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
