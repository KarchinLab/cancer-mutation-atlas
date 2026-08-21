"""File I/O for Cancer Mutation Atlas input and output formats."""

from __future__ import annotations

import csv
import dataclasses
import json
from collections import defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from cancer_mutation_atlas.model import (
    AtlasStats,
    CollateDropoutStats,
    GermlineFilterStats,
    Interval,
    LiftoverStats,
    Mutation,
    OutputRow,
    PanelLiftoverStats,
    PanelStats,
    PatientCollapseStats,
    PatientCoverageRecord,
    PatientRow,
    PatientVariantDistribution,
    RefValidationStats,
    Sample,
    StudyPrepStats,
    StudyStats,
    TmbDistribution,
    TopVariantEntry,
    UncoveredVariant,
    VariantTypeStats,
)


def read_coverage(path: Path, panel_col: int | None = None) -> list[Interval]:
    """Read a BED coverage file (no header).

    Args:
        path: Path to the BED file.
        panel_col: Optional 0-based column index containing a panel identifier.
    """
    intervals: list[Interval] = []
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if not row or row[0].startswith("#") or row[0].startswith("track"):
                continue
            panel = row[panel_col] if panel_col is not None else None
            intervals.append(Interval(row[0], int(row[1]), int(row[2]), panel=panel))
    return intervals


def read_mutations(path: Path) -> list[Mutation]:
    """Read a mutations TSV file with header.

    start is the 1-based VCF position as read from the file.
    Depth columns (alt_depth, total_depth) are optional for backward compat.
    """
    mutations: list[Mutation] = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        has_depth = reader.fieldnames is not None and "alt_depth" in reader.fieldnames
        for row in reader:
            alt_depth: int | None = None
            total_depth: int | None = None
            if has_depth:
                alt_depth = int(row["alt_depth"]) if row["alt_depth"] else None
                total_depth = int(row["total_depth"]) if row["total_depth"] else None
            mutations.append(
                Mutation(
                    contig=row["contig"],
                    start=int(row["start"]),
                    ref=row["ref"],
                    alt=row["alt"],
                    sample=row["sample"],
                    alt_depth=alt_depth,
                    total_depth=total_depth,
                )
            )
    return mutations


def read_samples(path: Path, panel_col: str | None = None) -> list[Sample]:
    """Read a samples TSV file with header.

    The ``patient`` column is required.  Collation counts patients, not samples,
    so a study that omitted it would have each of its samples counted as a
    separate patient -- a silent inflation of both numerator and denominator.
    Studies whose sample unit is already the patient repeat the sample id there.

    Args:
        path: Path to the samples TSV file.
        panel_col: Optional column name containing a panel identifier.
    """
    samples: list[Sample] = []
    seen_ids: set[str] = set()
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        if "patient" not in fields:
            raise ValueError(
                f"{path}: samples file has no 'patient' column (found: "
                f"{', '.join(fields)}).  Every study must state which patient each "
                "sample belongs to; repeat the sample id when they are the same."
            )
        for row in reader:
            panel = row[panel_col] if panel_col is not None else None
            patient = (row["patient"] or "").strip()
            if not patient:
                raise ValueError(
                    f"{path}: sample {row['sample']!r} has a blank patient identifier"
                )
            # A sample id listed twice is bad data that used to be caught by the
            # coverage index, whose keys were sample ids.  Those keys are patient
            # units now, so nothing downstream would notice: two rows claiming one
            # sample for two patients put both patients in the denominator while
            # the sample's mutations reach only one of them.
            if row["sample"] in seen_ids:
                raise ValueError(
                    f"{path}: sample {row['sample']!r} is listed more than once; "
                    "sample identifiers must be unique within a study"
                )
            seen_ids.add(row["sample"])
            samples.append(
                Sample(
                    sample_id=row["sample"],
                    oncotree=row["oncotree"],
                    study=row["study"],
                    panel=panel,
                    patient=patient,
                )
            )
    return samples


def read_oncotree_codes(path: Path) -> set[str]:
    """Read the MSK OncoTree taxonomy JSON and return the set of valid codes.

    The MSK tumorTypes API (oncotree.mskcc.org/api/tumorTypes) returns a flat
    JSON array of tumor-type objects, each with a ``"code"`` field (e.g.
    ``"LUAD"``).  Blank/missing codes are skipped.
    """
    with open(path) as f:
        taxonomy = json.load(f)
    return {
        code.strip()
        for entry in taxonomy
        if (code := entry.get("code")) and code.strip()
    }


def read_manifest(path: Path) -> dict:
    """Read a test data manifest.json and resolve relative paths.

    Returns the parsed dict with file paths resolved relative to the
    manifest's parent directory.
    """
    base_dir = path.parent
    with open(path) as f:
        manifest = json.load(f)

    for study in manifest["studies"]:
        study["coverage"] = base_dir / study["coverage"]
        study["mutations"] = base_dir / study["mutations"]
        study["samples"] = base_dir / study["samples"]

    if "expected_output" in manifest:
        manifest["expected_output"] = base_dir / manifest["expected_output"]
    return manifest


OUTPUT_HEADER = [
    "contig",
    "start",
    "ref",
    "alt",
    "oncotree_types",
    "oncotree_variant_counts",
    "oncotree_patient_counts",
    "studies",
    "study_variant_counts",
    "study_patient_counts",
]


def read_output(path: Path) -> list[OutputRow]:
    """Read a CMA atlas TSV (written by write_output) back into OutputRow objects."""
    rows: list[OutputRow] = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rows.append(OutputRow(
                contig=row["contig"],
                start=int(row["start"]),
                ref=row["ref"],
                alt=row["alt"],
                oncotree_types=row["oncotree_types"].split(",") if row["oncotree_types"] else [],
                oncotree_variant_counts=[int(x) for x in row["oncotree_variant_counts"].split(",") if x],
                oncotree_patient_counts=[int(x) for x in row["oncotree_patient_counts"].split(",") if x],
                studies=row["studies"].split(",") if row["studies"] else [],
                study_variant_counts=[int(x) for x in row["study_variant_counts"].split(",") if x],
                study_patient_counts=[int(x) for x in row["study_patient_counts"].split(",") if x],
            ))
    return rows


def write_prep_stats(path: Path, stats: StudyPrepStats) -> None:
    """Write StudyPrepStats as a formatted JSON file."""
    with open(path, "w") as f:
        json.dump(dataclasses.asdict(stats), f, indent=2)
        f.write("\n")


def read_prep_stats(path: Path) -> StudyPrepStats:
    """Read a StudyPrepStats object from a JSON file."""
    with open(path) as f:
        d = json.load(f)
    return StudyPrepStats(
        study=d["study"],
        input_mutation_records=d["input_mutation_records"],
        output_mutation_records=d["output_mutation_records"],
        dropped_mutation_records=d["dropped_mutation_records"],
        input_samples=d["input_samples"],
        output_samples=d["output_samples"],
        dropped_samples=d["dropped_samples"],
        # Absent in prep_stats.json written before sample_warnings existed.
        sample_warnings=d.get("sample_warnings", {}),
    )


def write_germline_filter_stats(path: Path, stats: GermlineFilterStats) -> None:
    """Write GermlineFilterStats as a formatted JSON file."""
    with open(path, "w") as f:
        json.dump(dataclasses.asdict(stats), f, indent=2)
        f.write("\n")


def read_germline_filter_stats(path: Path) -> GermlineFilterStats:
    """Read a GermlineFilterStats object from a JSON file."""
    with open(path) as f:
        d = json.load(f)
    return GermlineFilterStats(**d)


def write_uncovered(path: Path, variants: list[UncoveredVariant]) -> None:
    """Write uncovered variants (no carrier within any coverage region) as TSV."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["contig", "start", "ref", "alt", "carriers"])
        for v in variants:
            writer.writerow([v.contig, v.start, v.ref, v.alt, ",".join(sorted(v.carriers))])


def write_dropout_stats(path: Path, stats: CollateDropoutStats) -> None:
    """Write CollateDropoutStats as a formatted JSON file."""
    with open(path, "w") as f:
        json.dump(dataclasses.asdict(stats), f, indent=2)
        f.write("\n")


def write_liftover_stats(path: Path, stats: LiftoverStats) -> None:
    """Write LiftoverStats as a formatted JSON file."""
    with open(path, "w") as f:
        json.dump(dataclasses.asdict(stats), f, indent=2)
        f.write("\n")


def read_liftover_stats(path: Path) -> LiftoverStats:
    """Read a LiftoverStats object from a JSON file written by write_liftover_stats()."""
    with open(path) as f:
        d = json.load(f)
    return LiftoverStats(
        study=d["study"],
        panels={
            k: PanelLiftoverStats(**v) for k, v in d["panels"].items()
        },
        total_bp_before=d["total_bp_before"],
        total_bp_after=d["total_bp_after"],
        total_bp_lost=d["total_bp_lost"],
        total_pct_lost=d["total_pct_lost"],
    )


def write_ref_validation_stats(path: Path, stats: RefValidationStats) -> None:
    """Write RefValidationStats as a formatted JSON file."""
    with open(path, "w") as f:
        json.dump(dataclasses.asdict(stats), f, indent=2)
        f.write("\n")


def read_ref_validation_stats(path: Path) -> RefValidationStats:
    """Read a RefValidationStats object from a JSON file."""
    with open(path) as f:
        return RefValidationStats(**json.load(f))


def _tmb_from_dict(d: dict | None) -> TmbDistribution | None:
    return TmbDistribution(**d) if d is not None else None


def _panel_stats_from_dict(d: dict) -> PanelStats:
    return PanelStats(
        n_patients=d["n_patients"],
        coverage_bp=d["coverage_bp"],
        tmb_per_mb=_tmb_from_dict(d.get("tmb_per_mb")),
        patients_below_min_tmb_coverage=d.get("patients_below_min_tmb_coverage", 0),
    )


def _study_stats_from_dict(d: dict) -> StudyStats:
    return StudyStats(
        total_patients=d["total_patients"],
        patients_with_any_mutation=d["patients_with_any_mutation"],
        patients_with_covered_mutation=d["patients_with_covered_mutation"],
        total_mutation_records=d["total_mutation_records"],
        unique_variants=d["unique_variants"],
        covered_unique_variants=d["covered_unique_variants"],
        coverage_bp=d["coverage_bp"],
        variant_types=VariantTypeStats(**d["variant_types"]),
        tmb_per_mb=_tmb_from_dict(d.get("tmb_per_mb")),
        panels={k: _panel_stats_from_dict(v) for k, v in d.get("panels", {}).items()},
    )


def read_dropout_stats(path: Path) -> CollateDropoutStats:
    """Read a CollateDropoutStats object from a JSON file written by write_dropout_stats()."""
    with open(path) as f:
        d = json.load(f)
    return CollateDropoutStats(
        per_study={k: _study_stats_from_dict(v) for k, v in d["per_study"].items()},
        unknown_samples_in_mutations=d["unknown_samples_in_mutations"],
        unknown_mutation_records=d.get("unknown_mutation_records", 0),
        samples_missing_oncotree=d.get("samples_missing_oncotree", {}),
        patients_below_min_tmb_coverage=d.get("patients_below_min_tmb_coverage", {}),
        total_unique_variants=d["total_unique_variants"],
        covered_unique_variants=d["covered_unique_variants"],
        uncovered_unique_variants=d["uncovered_unique_variants"],
        uncovered_carrier_mismatch=d.get("uncovered_carrier_mismatch", 0),
        oncotree_patient_counts=d["oncotree_patient_counts"],
        patient_collapse={
            k: PatientCollapseStats(**v) for k, v in d.get("patient_collapse", {}).items()
        },
    )


def write_patient_coverage(path: Path, records: list[PatientCoverageRecord]) -> None:
    """Write per-patient-unit coverage records as a JSON file."""
    with open(path, "w") as f:
        json.dump([dataclasses.asdict(r) for r in records], f, indent=2)
        f.write("\n")


def read_patient_coverage(path: Path) -> list[PatientCoverageRecord]:
    """Read patient coverage records written by write_patient_coverage()."""
    with open(path) as f:
        data = json.load(f)
    return [PatientCoverageRecord(**r) for r in data]


def write_atlas_stats(path: Path, stats: AtlasStats) -> None:
    """Write AtlasStats as a formatted JSON file."""
    with open(path, "w") as f:
        json.dump(dataclasses.asdict(stats), f, indent=2)
        f.write("\n")


def read_atlas_stats(path: Path) -> AtlasStats:
    """Read an AtlasStats object from a JSON file written by write_atlas_stats()."""
    with open(path) as f:
        d = json.load(f)
    return AtlasStats(
        per_study={k: _study_stats_from_dict(v) for k, v in d["per_study"].items()},
        oncotree_patient_counts=d["oncotree_patient_counts"],
        oncotree_covered_variant_counts=d["oncotree_covered_variant_counts"],
        variant_types=VariantTypeStats(**d["variant_types"]),
        covered_variants_per_patient=PatientVariantDistribution(**d["covered_variants_per_patient"]),
        top_variants=[TopVariantEntry(**e) for e in d["top_variants"]],
        top_variants_count=[TopVariantEntry(**e) for e in d.get("top_variants_count", [])],
        top_variants_by_oncotree={
            k: [TopVariantEntry(**e) for e in v]
            for k, v in d["top_variants_by_oncotree"].items()
        },
        top_variants_by_oncotree_count={
            k: [TopVariantEntry(**e) for e in v]
            for k, v in d.get("top_variants_by_oncotree_count", {}).items()
        },
        total_unique_variants=d["total_unique_variants"],
        covered_unique_variants=d["covered_unique_variants"],
        patients_below_min_tmb_coverage=d.get("patients_below_min_tmb_coverage", {}),
    )


def write_output(path: Path, rows: list[OutputRow]) -> None:
    """Write the final CMA output as a TSV file with header."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(OUTPUT_HEADER)
        for row in rows:
            writer.writerow(
                [
                    row.contig,
                    row.start,
                    row.ref,
                    row.alt,
                    ",".join(row.oncotree_types),
                    ",".join(str(c) for c in row.oncotree_variant_counts),
                    ",".join(str(c) for c in row.oncotree_patient_counts),
                    ",".join(row.studies),
                    ",".join(str(c) for c in row.study_variant_counts),
                    ",".join(str(c) for c in row.study_patient_counts),
                ]
            )


_ONCOTREE_SCHEMA = pa.schema([
    pa.field("contig", pa.string()),
    pa.field("start", pa.int32()),
    pa.field("ref", pa.string()),
    pa.field("alt", pa.string()),
    pa.field("oncotree_type", pa.string()),
    pa.field("variant_count", pa.int32()),
    pa.field("patient_count", pa.int32()),
    pa.field("frequency", pa.float32()),
])

_STUDY_SCHEMA = pa.schema([
    pa.field("contig", pa.string()),
    pa.field("start", pa.int32()),
    pa.field("ref", pa.string()),
    pa.field("alt", pa.string()),
    pa.field("study", pa.string()),
    pa.field("variant_count", pa.int32()),
    pa.field("patient_count", pa.int32()),
    pa.field("frequency", pa.float32()),
])

_PATIENT_SCHEMA = pa.schema([
    pa.field("contig", pa.string()),
    pa.field("start", pa.int32()),
    pa.field("ref", pa.string()),
    pa.field("alt", pa.string()),
    pa.field("patient", pa.string()),
    pa.field("oncotree", pa.string()),
    pa.field("study", pa.string()),
    pa.field("alt_depth", pa.int32()),
    pa.field("total_depth", pa.int32()),
    pa.field("vaf", pa.float32()),
])


def write_parquet_oncotree(path: Path, rows: list[OutputRow]) -> None:
    """Write oncotree-partitioned patient counts as parquet (one row per variant+oncotree_type)."""
    contigs, starts, refs, alts, types, vcounts, scounts, freqs = [], [], [], [], [], [], [], []
    for row in rows:
        for otype, vc, sc in zip(row.oncotree_types, row.oncotree_variant_counts, row.oncotree_patient_counts):
            contigs.append(row.contig)
            starts.append(row.start)
            refs.append(row.ref)
            alts.append(row.alt)
            types.append(otype)
            vcounts.append(vc)
            scounts.append(sc)
            freqs.append(vc / sc if sc > 0 else None)
    table = pa.table({
        "contig": contigs, "start": starts, "ref": refs, "alt": alts,
        "oncotree_type": types, "variant_count": vcounts, "patient_count": scounts,
        "frequency": freqs,
    }, schema=_ONCOTREE_SCHEMA)
    pq.write_table(table, path, compression="snappy")


def write_parquet_study(path: Path, rows: list[OutputRow]) -> None:
    """Write study-partitioned patient counts as parquet (one row per variant+study)."""
    contigs, starts, refs, alts, studies, vcounts, scounts, freqs = [], [], [], [], [], [], [], []
    for row in rows:
        for study, vc, sc in zip(row.studies, row.study_variant_counts, row.study_patient_counts):
            contigs.append(row.contig)
            starts.append(row.start)
            refs.append(row.ref)
            alts.append(row.alt)
            studies.append(study)
            vcounts.append(vc)
            scounts.append(sc)
            freqs.append(vc / sc if sc > 0 else None)
    table = pa.table({
        "contig": contigs, "start": starts, "ref": refs, "alt": alts,
        "study": studies, "variant_count": vcounts, "patient_count": scounts,
        "frequency": freqs,
    }, schema=_STUDY_SCHEMA)
    pq.write_table(table, path, compression="snappy")


def filter_parquet_per_patient(
    input_path: Path,
    output_path: Path,
    retained_keys: set[tuple[str, int, str, str]],
) -> int:
    """Read an unfiltered per-patient parquet, keep only retained variant keys, and write."""
    table = pq.read_table(input_path)
    contigs = table.column("contig").to_pylist()
    starts = table.column("start").to_pylist()
    refs = table.column("ref").to_pylist()
    alts = table.column("alt").to_pylist()
    mask = [
        (c, s, r, a) in retained_keys
        for c, s, r, a in zip(contigs, starts, refs, alts)
    ]
    filtered = table.filter(mask)
    pq.write_table(filtered, output_path, compression="snappy")
    return len(filtered)


def write_parquet_per_patient(path: Path, rows: list[PatientRow]) -> None:
    """Write per-patient-unit variant observations as parquet."""
    table = pa.table({
        "contig": [r.contig for r in rows],
        "start": [r.start for r in rows],
        "ref": [r.ref for r in rows],
        "alt": [r.alt for r in rows],
        "patient": [r.patient for r in rows],
        "oncotree": [r.oncotree for r in rows],
        "study": [r.study for r in rows],
        "alt_depth": [r.alt_depth for r in rows],
        "total_depth": [r.total_depth for r in rows],
        "vaf": [r.vaf for r in rows],
    }, schema=_PATIENT_SCHEMA)
    pq.write_table(table, path, compression="snappy")


def write_oc_input(atlas_path: Path, output_path: Path) -> None:
    """Write a deduplicated OpenCravat input TSV from an atlas TSV.

    OC input format (no header): Chromosome, Position (1-based), Strand, Ref, Alt.
    Only unique (contig, start, ref, alt) tuples are written.
    """
    seen: set[tuple[str, int, str, str]] = set()
    with open(atlas_path, newline="") as fin, open(output_path, "w", newline="") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        writer = csv.writer(fout, delimiter="\t", lineterminator="\n")
        for row in reader:
            key = (row["contig"], int(row["start"]), row["ref"], row["alt"])
            if key in seen:
                continue
            seen.add(key)
            writer.writerow([row["contig"], row["start"], "+", row["ref"], row["alt"]])


def _sum_bp_by_panel(path: Path) -> dict[str, int]:
    """Sum base-pair spans per panel from a BED4 file.

    Skips blank lines and lines starting with '#'. Uses column 4 (index 3) as
    the panel name; falls back to '__unknown__' for BED3 rows.
    """
    bp: dict[str, int] = defaultdict(int)
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            panel = parts[3] if len(parts) > 3 else "__unknown__"
            bp[panel] += int(parts[2]) - int(parts[1])
    return dict(bp)


def compute_liftover_stats(
    study: str,
    before_bed: Path,
    unmapped_bed: Path,
) -> LiftoverStats:
    """Compute per-panel and total liftover statistics from BED files.

    Args:
        study: Study identifier string stored in the output JSON.
        before_bed: BED4 file of intervals before liftover (coverage_hg19.bed).
        unmapped_bed: BED4 file produced by liftOver for unmapped intervals.

    Returns:
        A LiftoverStats object ready to pass to write_liftover_stats.
    """
    bp_before = _sum_bp_by_panel(before_bed)
    bp_lost = _sum_bp_by_panel(unmapped_bed)

    panels: dict[str, PanelLiftoverStats] = {}
    for panel in sorted(set(bp_before) | set(bp_lost)):
        before = bp_before.get(panel, 0)
        lost = bp_lost.get(panel, 0)
        after = before - lost
        pct = 100.0 * lost / before if before else 0.0
        panels[panel] = PanelLiftoverStats(
            bp_before=before, bp_after=after, bp_lost=lost, pct_lost=pct
        )

    total_before = sum(bp_before.values())
    total_lost = sum(bp_lost.values())
    total_after = total_before - total_lost
    total_pct = 100.0 * total_lost / total_before if total_before else 0.0

    return LiftoverStats(
        study=study,
        panels=panels,
        total_bp_before=total_before,
        total_bp_after=total_after,
        total_bp_lost=total_lost,
        total_pct_lost=total_pct,
    )
