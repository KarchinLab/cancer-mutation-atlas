#!/usr/bin/env python3
"""Generate synthetic Snakemake integration-test fixtures from a bootstrapped base directory.

Run this once on the remote system that has the real data.  It samples a small
subset of each study's real files, anonymizes all patient/sample identifiers,
and writes the results to an output directory that can be committed to the repo.

Real genomic coordinates are preserved so that liftOver and ref-allele
validation still work against real reference files.  Nothing that could
identify a patient is retained.

Usage
-----
    uv run python scripts/generate_snakemake_test_fixtures.py \\
        --base-dir /path/to/bootstrapped/base \\
        --output-dir test_data/snakemake \\
        --n-genie-samples 5 \\
        --n-rebc-cases 3

The --base-dir argument should have data/, tools/, etc. from bootstrapping,
as well as a prepared/ directory from running the pipeline once (needed for
REBC metadata, which is generated from data/).

The output directory is self-contained except for the external tools
(liftOver binary, chain file, reference FASTA) which remain on the host
system and are supplied via environment variables when running the tests.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import sys
import uuid
from pathlib import Path

import pandas as pd


# ---------------------------------------------------------------------------
# GENIE
# ---------------------------------------------------------------------------

def _anonymize_genie(
    base_dir: Path,
    out_dir: Path,
    n_samples: int,
    seed: int,
) -> None:
    genie_src = base_dir / "data" / "AACR_genie"
    genie_out = out_dir / "data" / "AACR_genie"
    genie_out.mkdir(parents=True, exist_ok=True)

    # --- Clinical sample file ------------------------------------------------
    clinical_path = genie_src / "data_clinical_sample.txt"
    # Skip comment lines (start with '#') when reading; preserve them in output
    comment_lines = []
    with open(clinical_path) as fh:
        for line in fh:
            if line.startswith("#"):
                comment_lines.append(line)
            else:
                break
    clinical = pd.read_csv(clinical_path, sep="\t", comment="#")

    # Sample n_samples distinct samples, preferring samples with a known oncotree
    has_onco = clinical[clinical["ONCOTREE_CODE"].notna()]
    sampled = (
        has_onco.sample(n=min(n_samples, len(has_onco)), random_state=seed)
        if len(has_onco) >= n_samples
        else clinical.sample(n=min(n_samples, len(clinical)), random_state=seed)
    )
    real_ids = set(sampled["SAMPLE_ID"])

    # Build anonymization map: real_id → SYN_GENIE_NNNN
    id_map = {rid: f"SYN_GENIE_{i:04d}" for i, rid in enumerate(sorted(real_ids), 1)}

    # Anonymize and write clinical file
    out_clinical = sampled.copy()
    out_clinical["SAMPLE_ID"] = out_clinical["SAMPLE_ID"].map(id_map)
    if "PATIENT_ID" in out_clinical.columns:
        # Patient IDs: map each unique real ID to SYN_PATIENT_NNNN
        real_pids = out_clinical["PATIENT_ID"].unique()
        pid_map = {p: f"SYN_PATIENT_{i:04d}" for i, p in enumerate(sorted(real_pids), 1)}
        out_clinical["PATIENT_ID"] = out_clinical["PATIENT_ID"].map(pid_map)

    with open(genie_out / "data_clinical_sample.txt", "w") as fh:
        fh.writelines(comment_lines)
        out_clinical.to_csv(fh, sep="\t", index=False)

    print(f"  GENIE clinical: {len(out_clinical)} samples → {genie_out / 'data_clinical_sample.txt'}")

    # --- Mutation file (MAF) -------------------------------------------------
    print("  Loading GENIE MAF (may take a moment)…")
    maf = pd.read_csv(genie_src / "data_mutations_extended.txt", sep="\t", dtype=str, low_memory=False)
    maf_subset = maf[maf["Tumor_Sample_Barcode"].isin(real_ids)].copy()
    maf_subset["Tumor_Sample_Barcode"] = maf_subset["Tumor_Sample_Barcode"].map(id_map)
    maf_subset.to_csv(genie_out / "data_mutations_extended.txt", sep="\t", index=False)
    print(f"  GENIE MAF: {len(maf_subset)} rows → {genie_out / 'data_mutations_extended.txt'}")

    # --- Coverage (genomic_information.txt) ----------------------------------
    # Keep only panels referenced by the selected samples
    selected_panels: set[str] = set()
    if "SEQ_ASSAY_ID" in sampled.columns:
        selected_panels = set(sampled["SEQ_ASSAY_ID"].dropna())

    cov = pd.read_csv(genie_src / "genomic_information.txt", sep="\t", dtype=str, low_memory=False)
    if selected_panels and "SEQ_ASSAY_ID" in cov.columns:
        cov_subset = cov[cov["SEQ_ASSAY_ID"].isin(selected_panels)]
    else:
        cov_subset = cov  # keep all if we can't filter by panel
    cov_subset.to_csv(genie_out / "genomic_information.txt", sep="\t", index=False)
    print(f"  GENIE coverage: {len(cov_subset)} rows → {genie_out / 'genomic_information.txt'}")


# ---------------------------------------------------------------------------
# REBC
# ---------------------------------------------------------------------------

def _deterministic_uuid(seed_str: str) -> str:
    """Generate a deterministic UUID from a seed string so fixtures are reproducible."""
    digest = hashlib.md5(seed_str.encode()).digest()
    return str(uuid.UUID(bytes=digest))


def _anonymize_vcf(src: Path, dst: Path, normal_id: str, tumor_id: str) -> None:
    """Copy a (possibly gzipped) MuTect2 VCF, replacing sample identifiers."""
    open_fn = gzip.open if src.suffix == ".gz" or src.suffixes[-2:] == [".vcf", ".gz"] else open
    dst.parent.mkdir(parents=True, exist_ok=True)

    with open_fn(src, "rt") as fin, gzip.open(dst, "wt") as fout:
        for line in fin:
            if line.startswith("##normal_sample="):
                fout.write(f"##normal_sample={normal_id}\n")
            elif line.startswith("##tumor_sample="):
                fout.write(f"##tumor_sample={tumor_id}\n")
            else:
                fout.write(line)


def _anonymize_rebc(
    base_dir: Path,
    out_dir: Path,
    n_cases: int,
    seed: int,
) -> None:
    rebc_data_src = base_dir / "data" / "REBC"
    rebc_data_out = out_dir / "data" / "REBC"
    manifests_out = out_dir / "Manifests"
    metadata_out = out_dir / "prepared" / "metadata"

    rebc_data_out.mkdir(parents=True, exist_ok=True)
    manifests_out.mkdir(parents=True, exist_ok=True)
    metadata_out.mkdir(parents=True, exist_ok=True)

    # --- Real metadata -------------------------------------------------------
    # We pre-compute metadata so the GDC API call is bypassed in tests.
    real_metadata_path = base_dir / "prepared" / "metadata" / "metadata.REBC.txt"
    if not real_metadata_path.exists():
        # Fallback: look in Metadata/ (older layout)
        real_metadata_path = base_dir / "Metadata" / "metadata.REBC.txt"
    if not real_metadata_path.exists():
        print("  WARNING: REBC metadata not found; skipping REBC fixture generation.", file=sys.stderr)
        return

    metadata = pd.read_csv(real_metadata_path)

    # Filter to MuTect2 raw SNV rows (same filter as the Snakefile)
    mutect2_rows = metadata[
        (metadata["workflow_type"] == "GATK4 MuTect2")
        & (metadata["data_type"] == "Raw Simple Somatic Mutation")
    ]
    if mutect2_rows.empty:
        print("  WARNING: no MuTect2 rows in REBC metadata; skipping.", file=sys.stderr)
        return

    # Sample n_cases unique submitter_ids
    unique_ids = mutect2_rows["submitter_id"].dropna().unique()
    chosen_ids = pd.Series(unique_ids).sample(
        n=min(n_cases, len(unique_ids)), random_state=seed
    ).tolist()
    chosen_rows = mutect2_rows[mutect2_rows["submitter_id"].isin(chosen_ids)].copy()

    # Build anonymization maps
    id_map = {rid: f"SYN-REBC-{i:04d}" for i, rid in enumerate(sorted(chosen_ids), 1)}
    new_file_ids: list[str] = []
    new_filenames: list[str] = []
    new_submitter_ids: list[str] = []

    for i, row in enumerate(chosen_rows.itertuples(), 1):
        syn_submitter = id_map[row.submitter_id]
        syn_file_id = _deterministic_uuid(f"rebc-file-{i}-{seed}")
        syn_filename = f"SYN_REBC_{i:04d}.mutect2.vcf.gz"

        new_file_ids.append(syn_file_id)
        new_filenames.append(syn_filename)
        new_submitter_ids.append(syn_submitter)

        # Anonymize and copy the VCF
        src_vcf = rebc_data_src / row.file_id / row.file_name
        dst_vcf = rebc_data_out / syn_file_id / syn_filename

        if not src_vcf.exists():
            print(f"  WARNING: VCF not found, skipping: {src_vcf}", file=sys.stderr)
            continue

        _anonymize_vcf(
            src_vcf, dst_vcf,
            normal_id=f"SYN_NORMAL_{i:04d}",
            tumor_id=syn_submitter,
        )
        print(f"  REBC VCF {i}: {src_vcf.name} → {dst_vcf}")

    # Update the chosen_rows with synthetic identifiers
    chosen_rows = chosen_rows.copy()
    chosen_rows["submitter_id"] = new_submitter_ids
    chosen_rows["file_id"] = new_file_ids
    chosen_rows["file_name"] = new_filenames
    # Scrub columns that could identify individuals
    for col in ["case_id", "primary_diagnosis", "tissue_or_organ_of_origin"]:
        if col in chosen_rows.columns:
            chosen_rows[col] = "SYNTHETIC"

    # Write pre-computed metadata (bypasses GDC API in tests)
    chosen_rows.to_csv(metadata_out / "metadata.REBC.txt", index=False)
    print(f"  REBC metadata: {len(chosen_rows)} rows → {metadata_out / 'metadata.REBC.txt'}")

    # Write synthetic GDC manifest
    manifest_rows = []
    for fid, fname in zip(new_file_ids, new_filenames):
        manifest_rows.append({
            "id": fid,
            "filename": fname,
            "md5": "0" * 32,
            "size": 0,
            "state": "released",
        })
    pd.DataFrame(manifest_rows).to_csv(
        manifests_out / "gdc_manifest.REBC.txt", sep="\t", index=False
    )
    print(f"  REBC manifest → {manifests_out / 'gdc_manifest.REBC.txt'}")


# ---------------------------------------------------------------------------
# Snakemake config template
# ---------------------------------------------------------------------------

_CONFIG_TEMPLATE = """\
# Snakemake integration-test config.
# base_dir is set dynamically by the test runner via --config base_dir=...
# Tool paths are injected from environment variables by the test runner.
base_dir: "__BASE_DIR__"
liftover_bin: "__LIFTOVER_BIN__"
liftover_chain: "__LIFTOVER_CHAIN__"
reference_fasta: "__REFERENCE_FASTA__"
oc_bin: "/dev/null"   # not used in integration tests (stop before germline filter)

germline_filter:
  af_threshold: 0.0004
  min_tumor_ad: 5
  cancer_hotspots_xls: "/dev/null"
  gdc_pon_url: null
  oc_modules: {}
"""


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--base-dir", required=True, type=Path, help="Path to the bootstrapped base directory.")
    parser.add_argument("--output-dir", default="test_data/snakemake", type=Path, help="Output directory for fixtures.")
    parser.add_argument("--n-genie-samples", type=int, default=5, help="Number of GENIE samples to include.")
    parser.add_argument("--n-rebc-cases", type=int, default=3, help="Number of REBC cases to include.")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for reproducibility.")
    args = parser.parse_args()

    base_dir = args.base_dir.resolve()
    out_dir = args.output_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"Base dir : {base_dir}")
    print(f"Output   : {out_dir}")
    print(f"Seed     : {args.seed}")
    print()

    print("=== GENIE ===")
    genie_src = base_dir / "data" / "AACR_genie"
    if genie_src.exists():
        _anonymize_genie(base_dir, out_dir, args.n_genie_samples, args.seed)
    else:
        print(f"  Skipping: {genie_src} not found")

    print()
    print("=== REBC ===")
    _anonymize_rebc(base_dir, out_dir, args.n_rebc_cases, args.seed)

    # Write config template
    config_path = out_dir / "config.template.yaml"
    config_path.write_text(_CONFIG_TEMPLATE)
    print()
    print(f"Config template → {config_path}")
    print()
    print("Done.  Commit test_data/snakemake/ to the repo.")
    print("Run tests with:")
    print("  TOOLS_DIR=/path/to/tools pytest -m snakemake_integration")
    print()
    print("TOOLS_DIR must be a directory containing:")
    print("  liftOver, hg19ToHg38.over.chain.gz, hg38.fa (+ hg38.fa.fai)")
    print()
    print("Note: REBC tests are skipped if REBC fixture generation was skipped above.")
    print("      To generate REBC fixtures, first run:")
    print("        snakemake prepared/metadata/metadata.REBC.txt")
    print("      then re-run this script.")


if __name__ == "__main__":
    main()
