#!/usr/bin/env python3
"""
Steps 2-5 of the analysis. Reads the raw per-study files written by
download_metadata.py out of metadata/<study_id>/ and produces:

  output/master_sample_table.csv
      One row per sample, every study, with:
      study_id, sample_id, patient_id, sample_type_raw, specimen_type_raw,
      sample_class_raw, tumor_category, has_mutation_data, sequencing_strategy

  output/study_summary.csv
      One row per study: sample/patient counts by tumor_category, mutation
      data counts, and whether the study passes the >=MIN_TUMOR_PATIENTS
      filter.

  output/excluded_studies.csv
      Studies dropped at step 3, with the reason.

  output/study_by_sequencing_strategy_matrix.csv
      The final deliverable (step 5): rows = qualifying studies, columns =
      sequencing strategy, values = count of tumor-biopsy samples with
      mutation data run on that strategy.

Usage (from this note's directory):
    uv run --extra test python -m cbio.classify_and_build_matrix
"""
from __future__ import annotations

import csv
import logging
from collections import Counter, defaultdict
from pathlib import Path

from cbio.config import (
    METADATA_DIR,
    MIN_TUMOR_PATIENTS,
    OUTPUT_DIR,
    STUDIES,
    STUDY_LEVEL_ANALYTE,
    TUMOR_BIOPSY_CATEGORIES,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger("classify_and_build_matrix")

# ---------------------------------------------------------------------
# Tumor / non-tumor classification
# ---------------------------------------------------------------------
# IMPORTANT: the `sampleType` field returned by /studies/{id}/samples is
# deliberately NOT used here. On the live API it is the constant string
# "Primary Solid Tumor" for every sample in all 28 of these studies -
# including the two clonal-hematopoiesis blood cohorts and both ctDNA
# cohorts - so it carries zero information. It is still carried through to
# master_sample_table.csv as `api_sample_type_raw` for auditing.
#
# Classification instead runs off the study's own sample-level clinical
# attributes, in this priority order:
#   1. SAMPLE_CLASS   - the analyte ("Tumor", "cfDNA", ...). Most decisive.
#   2. SPECIMEN_TYPE  - collection method ("Biopsy", "Resection", "Cytology",
#                       and in other MSK studies "Xenograft"/"Cell line").
#   3. SAMPLE_TYPE    - tumor site ("Primary", "Metastasis", "Local
#                       Recurrence", "Unknown").
# Studies publishing none of the three fall back to STUDY_LEVEL_ANALYTE.

# Non-tumor analytes, checked first: order matters, since e.g. a
# "Primary Xenograft" must be a xenograft, not a primary tumor.
NON_TUMOR_KEYWORDS = [
    ("pdx_xenograft", ["xenograft", "pdx"]),
    ("cell_line", ["cell line", "cell-line", "organoid"]),
    ("cfdna_ctdna", ["cfdna", "ctdna", "circulating tumor dna", "cell-free", "plasma"]),
    ("blood_normal", ["normal", "buccal", "control analyte", "blood"]),
]

# Tumor-site keywords applied to SAMPLE_TYPE, most specific first.
TUMOR_SITE_KEYWORDS = [
    ("tumor_metastasis", ["metasta"]),
    ("tumor_recurrence", ["recurren"]),
    ("tumor_primary", ["primary"]),
]

UNINFORMATIVE = {"", "unknown", "n/a", "#n/a", "na", "not available", "not applicable"}


def classify_sample(
    sample_class: str,
    specimen_type: str,
    sample_type: str,
    study_id: str = "",
) -> str:
    """Classify one sample from its *study-published* clinical attributes.

    Returns one of: tumor_primary, tumor_metastasis, tumor_recurrence,
    tumor_unspecified, cfdna_ctdna, pdx_xenograft, cell_line, blood_normal,
    heme_marrow_blood, unknown.
    """
    values = [(v or "").strip() for v in (sample_class, specimen_type, sample_type)]
    joined = " | ".join(v for v in values if v.lower() not in UNINFORMATIVE).lower()

    if not joined:
        # No per-sample signal at all - fall back to the curated study-level fact.
        return STUDY_LEVEL_ANALYTE.get(study_id, ("unknown", ""))[0]

    for category, keywords in NON_TUMOR_KEYWORDS:
        if any(kw in joined for kw in keywords):
            return category

    site = (sample_type or "").strip().lower()
    for category, keywords in TUMOR_SITE_KEYWORDS:
        if any(kw in site for kw in keywords):
            return category

    # Known to be tumor material (SAMPLE_CLASS=Tumor, or a tissue collection
    # method) but with no usable primary/metastatic call.
    if "tumor" in joined or any(
        kw in joined for kw in ("biopsy", "resection", "cytology", "surgical")
    ):
        return "tumor_unspecified"

    return "unknown"


# ---------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------
def read_csv(path: Path) -> list[dict]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def read_lines(path: Path) -> set[str]:
    if not path.exists():
        return set()
    return {ln.strip() for ln in path.read_text().splitlines() if ln.strip()}


def write_csv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    fieldnames = fieldnames or list(rows[0].keys())
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


# ---------------------------------------------------------------------
# per-study processing
# ---------------------------------------------------------------------
def build_sample_rows_for_study(study_id: str) -> list[dict]:
    study_dir = METADATA_DIR / study_id
    samples = read_csv(study_dir / "samples.csv")
    if not samples:
        return []

    # long-format clinical data -> {(sampleId, attr): value}
    clin_long = read_csv(study_dir / "clinical_data_sample_long.csv")
    clin_lookup: dict[tuple[str, str], str] = {}
    for row in clin_long:
        clin_lookup[(row["sampleId"], row["clinicalAttributeId"])] = row.get("value", "")

    sequenced_ids = read_lines(study_dir / "sequenced_sample_ids.txt")

    gene_panel_rows = read_csv(study_dir / "gene_panel_data.csv")
    gene_panel_lookup: dict[str, dict] = {r["sampleId"]: r for r in gene_panel_rows}

    out = []
    for s in samples:
        sample_id = s["sampleId"]
        api_sample_type = s.get("sampleType", "")  # constant "Primary Solid Tumor"; audit only
        sample_type = clin_lookup.get((sample_id, "SAMPLE_TYPE"), "")
        specimen_type = clin_lookup.get((sample_id, "SPECIMEN_TYPE"), "")
        sample_class = clin_lookup.get((sample_id, "SAMPLE_CLASS"), "")

        tumor_category = classify_sample(sample_class, specimen_type, sample_type, study_id)
        has_mut = sample_id in sequenced_ids

        # sequencing strategy: prefer authoritative gene-panel-data endpoint,
        # fall back to the GENE_PANEL clinical attribute, else Unknown.
        gp_row = gene_panel_lookup.get(sample_id)
        if gp_row is not None:
            panel_id = gp_row.get("genePanelId") or ""
            if panel_id:
                strategy = panel_id
            elif str(gp_row.get("profiled", "")).lower() == "true":
                strategy = "WES/WGS (no discrete gene panel)"
            else:
                strategy = "Unknown"
        else:
            gp_attr = clin_lookup.get((sample_id, "GENE_PANEL"), "")
            strategy = gp_attr if gp_attr else ("Unknown" if has_mut else "n/a (no mutation data)")

        out.append(
            {
                "study_id": study_id,
                "sample_id": sample_id,
                "patient_id": s.get("patientId", ""),
                "api_sample_type_raw": api_sample_type,
                "sample_type_raw": sample_type,
                "specimen_type_raw": specimen_type,
                "sample_class_raw": sample_class,
                "tumor_category": tumor_category,
                "has_mutation_data": has_mut,
                "sequencing_strategy": strategy,
            }
        )
    return out


def summarize_study(study_id: str, sample_rows: list[dict]) -> dict:
    n_samples_total = len(sample_rows)
    patients_total = {r["patient_id"] for r in sample_rows}

    by_category = Counter(r["tumor_category"] for r in sample_rows)

    tumor_rows = [r for r in sample_rows if r["tumor_category"] in TUMOR_BIOPSY_CATEGORIES]
    tumor_patients = {r["patient_id"] for r in tumor_rows}

    tumor_mut_rows = [r for r in tumor_rows if r["has_mutation_data"]]
    tumor_mut_patients = {r["patient_id"] for r in tumor_mut_rows}

    return {
        "study_id": study_id,
        "n_samples_total": n_samples_total,
        "n_patients_total": len(patients_total),
        "n_tumor_biopsy_samples": len(tumor_rows),
        "n_tumor_biopsy_patients": len(tumor_patients),
        "n_tumor_biopsy_samples_with_mutation_data": len(tumor_mut_rows),
        "n_tumor_biopsy_patients_with_mutation_data": len(tumor_mut_patients),
        "n_tumor_primary_samples": by_category.get("tumor_primary", 0),
        "n_tumor_metastasis_samples": by_category.get("tumor_metastasis", 0),
        "n_tumor_recurrence_samples": by_category.get("tumor_recurrence", 0),
        "n_tumor_unspecified_samples": by_category.get("tumor_unspecified", 0),
        "n_pdx_xenograft_samples": by_category.get("pdx_xenograft", 0),
        "n_cell_line_samples": by_category.get("cell_line", 0),
        "n_cfdna_ctdna_samples": by_category.get("cfdna_ctdna", 0),
        "n_blood_normal_samples": by_category.get("blood_normal", 0),
        "n_heme_marrow_blood_samples": by_category.get("heme_marrow_blood", 0),
        "n_unknown_samples": by_category.get("unknown", 0),
        "study_level_analyte_override": STUDY_LEVEL_ANALYTE.get(study_id, ("", ""))[0],
    }


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    all_sample_rows: list[dict] = []
    study_summaries: list[dict] = []

    for study_id in STUDIES:
        rows = build_sample_rows_for_study(study_id)
        if not rows:
            logger.warning("[%s] no downloaded samples found - skipping (did download_metadata.py run?)", study_id)
            study_summaries.append({"study_id": study_id, "n_samples_total": 0})
            continue
        all_sample_rows.extend(rows)
        study_summaries.append(summarize_study(study_id, rows))

    write_csv(
        OUTPUT_DIR / "master_sample_table.csv",
        all_sample_rows,
        fieldnames=[
            "study_id",
            "sample_id",
            "patient_id",
            "api_sample_type_raw",
            "sample_type_raw",
            "specimen_type_raw",
            "sample_class_raw",
            "tumor_category",
            "has_mutation_data",
            "sequencing_strategy",
        ],
    )

    summary_fields = [
        "study_id",
        "n_samples_total",
        "n_patients_total",
        "n_tumor_biopsy_samples",
        "n_tumor_biopsy_patients",
        "n_tumor_biopsy_samples_with_mutation_data",
        "n_tumor_biopsy_patients_with_mutation_data",
        "n_tumor_primary_samples",
        "n_tumor_metastasis_samples",
        "n_tumor_recurrence_samples",
        "n_tumor_unspecified_samples",
        "n_pdx_xenograft_samples",
        "n_cell_line_samples",
        "n_cfdna_ctdna_samples",
        "n_blood_normal_samples",
        "n_heme_marrow_blood_samples",
        "n_unknown_samples",
        "study_level_analyte_override",
        "passes_threshold",
    ]
    for s in study_summaries:
        # Step 3 threshold: patients with a tumor-biopsy sample that has
        # mutation data (see README "Interpreting the >=1000 threshold").
        s["passes_threshold"] = s.get("n_tumor_biopsy_patients_with_mutation_data", 0) >= MIN_TUMOR_PATIENTS
    write_csv(OUTPUT_DIR / "study_summary.csv", study_summaries, fieldnames=summary_fields)

    excluded = [s for s in study_summaries if not s.get("passes_threshold")]
    write_csv(
        OUTPUT_DIR / "excluded_studies.csv",
        [
            {
                "study_id": s["study_id"],
                "n_tumor_biopsy_patients_with_mutation_data": s.get("n_tumor_biopsy_patients_with_mutation_data", 0),
                "reason": "below MIN_TUMOR_PATIENTS threshold"
                if s.get("n_samples_total", 0) > 0
                else "no metadata downloaded",
            }
            for s in excluded
        ],
    )

    qualifying_ids = {s["study_id"] for s in study_summaries if s.get("passes_threshold")}

    # Step 4/5: sequencing-strategy x study count matrix, restricted to
    # tumor-biopsy samples with mutation data from qualifying studies.
    matrix: dict[str, Counter] = defaultdict(Counter)
    strategies: set[str] = set()
    for r in all_sample_rows:
        if r["study_id"] not in qualifying_ids:
            continue
        if r["tumor_category"] not in TUMOR_BIOPSY_CATEGORIES or not r["has_mutation_data"]:
            continue
        matrix[r["study_id"]][r["sequencing_strategy"]] += 1
        strategies.add(r["sequencing_strategy"])

    strategy_cols = sorted(strategies)
    matrix_rows = []
    for study_id in sorted(qualifying_ids):
        row = {"study_id": study_id}
        row.update({strat: matrix[study_id].get(strat, 0) for strat in strategy_cols})
        row["TOTAL"] = sum(matrix[study_id].values())
        matrix_rows.append(row)
    write_csv(
        OUTPUT_DIR / "study_by_sequencing_strategy_matrix.csv",
        matrix_rows,
        fieldnames=["study_id"] + strategy_cols + ["TOTAL"],
    )

    logger.info("Done.")
    logger.info("  %s studies qualify (>= %s tumor-biopsy patients w/ mutation data)", len(qualifying_ids), MIN_TUMOR_PATIENTS)
    logger.info("  %s studies excluded", len(excluded))
    logger.info("  Final matrix: %s", OUTPUT_DIR / "study_by_sequencing_strategy_matrix.csv")


if __name__ == "__main__":
    main()
