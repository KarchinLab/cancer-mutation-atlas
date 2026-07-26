"""Parse Mutect2 VCF files and convert to CMA mutations format."""

from __future__ import annotations

import csv
import gzip
import logging
from pathlib import Path
from typing import IO, Literal

from cancer_mutation_atlas.model import Variant, VcfFilterCounts

logger = logging.getLogger(__name__)


def _normalize_contig(chrom: str) -> str:
    """Prepend 'chr' if the contig name doesn't already have it.

    GDC VCFs aligned to GRCh38 use bare numeric names ('1', '2', …);
    UCSC-derived coverage BEDs use the 'chr' prefix ('chr1', 'chr2', …).
    """
    return chrom if chrom.startswith("chr") else f"chr{chrom}"


def _open_vcf(path: Path) -> IO[str]:
    """Open a VCF file, handling .gz transparently."""
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def parse_mutect2_vcf(
    path: Path,
    min_tumor_ad: int = 3,
) -> tuple[str, list[tuple[Variant, int | None, int | None]], VcfFilterCounts]:
    """Parse a single-sample Mutect2 VCF and extract somatic variants.

    Returns:
        A tuple of (tumor_sample_name, variants, counts) where variants is a
        list of (variant, alt_depth, total_depth) triples and counts records
        how many records were dropped at each filter step.
        Positions are 1-based (VCF). alt_depth and total_depth are None when
        the VCF has no AD field.

    A variant is included only if:
    - FILTER is PASS or .
    - Tumor genotype is non-reference (not 0/0 or ./.)
    - Normal genotype is reference (0/0)
    - Tumor alt allelic depth >= min_tumor_ad
    """
    tumor_sample: str | None = None
    normal_sample: str | None = None
    tumor_col: int | None = None
    normal_col: int | None = None
    variants: list[tuple[Variant, int | None, int | None]] = []

    n_filter = 0
    n_normal_gt = 0
    n_tumor_ref = 0
    n_low_ad = 0
    n_malformed = 0

    with _open_vcf(path) as f:
        for line in f:
            line = line.rstrip("\n\r")

            # Metadata lines
            if line.startswith("##"):
                if line.startswith("##tumor_sample="):
                    tumor_sample = line.split("=", 1)[1]
                elif line.startswith("##normal_sample="):
                    normal_sample = line.split("=", 1)[1]
                continue

            # Header line
            if line.startswith("#CHROM"):
                cols = line.split("\t")
                # Find tumor and normal column indices by matching sample names
                if tumor_sample is None:
                    raise ValueError(f"No ##tumor_sample found in {path}")
                if normal_sample is None:
                    raise ValueError(f"No ##normal_sample found in {path}")
                for i, col_name in enumerate(cols):
                    if col_name == tumor_sample:
                        tumor_col = i
                    elif col_name == normal_sample:
                        normal_col = i
                # Fall back to positional: last two columns are NORMAL, TUMOR
                if tumor_col is None or normal_col is None:
                    tumor_col = len(cols) - 1
                    normal_col = len(cols) - 2
                continue

            # Data lines
            if tumor_col is None or normal_col is None:
                raise ValueError(f"No #CHROM header found before data in {path}")

            try:
                fields = line.split("\t")
                chrom = _normalize_contig(fields[0])
                pos = int(fields[1])
                ref = fields[3]
                alt_str = fields[4]
                filt = fields[6]
                fmt = fields[8]

                # Check FILTER
                if filt not in ("PASS", "."):
                    n_filter += 1
                    continue

                # Parse FORMAT field indices
                fmt_fields = fmt.split(":")
                try:
                    gt_idx = fmt_fields.index("GT")
                except ValueError:
                    n_malformed += 1
                    continue
                try:
                    ad_idx = fmt_fields.index("AD")
                except ValueError:
                    ad_idx = None

                # Parse tumor and normal genotype data
                tumor_data = fields[tumor_col].split(":")
                normal_data = fields[normal_col].split(":")

                tumor_gt = tumor_data[gt_idx]
                normal_gt = normal_data[gt_idx]

                # Normal must be ref (0/0 or 0|0)
                normal_alleles = normal_gt.replace("|", "/").split("/")
                if not all(a == "0" for a in normal_alleles):
                    n_normal_gt += 1
                    continue

                # Tumor must be non-ref (not 0/0 and not ./.)
                tumor_alleles = tumor_gt.replace("|", "/").split("/")
                if all(a == "0" for a in tumor_alleles) or all(a == "." for a in tumor_alleles):
                    n_tumor_ref += 1
                    continue

                # Get the non-ref allele indices from the tumor GT
                alt_indices = {int(a) for a in tumor_alleles if a != "0" and a != "."}

                # Parse AD if available and check threshold
                tumor_ads: list[int] | None = None
                if ad_idx is not None and ad_idx < len(tumor_data):
                    ad_values = tumor_data[ad_idx]
                    if ad_values != ".":
                        tumor_ads = [int(x) if x != "." else 0 for x in ad_values.split(",")]

                # Split multi-allelic ALTs
                alts = alt_str.split(",")
                for alt_idx_0based, alt in enumerate(alts):
                    alt_idx_1based = alt_idx_0based + 1
                    if alt_idx_1based not in alt_indices:
                        continue

                    # Check tumor AD threshold for this specific alt
                    alt_depth: int | None = None
                    total_depth: int | None = None
                    if tumor_ads is not None:
                        if alt_idx_1based < len(tumor_ads):
                            if tumor_ads[alt_idx_1based] < min_tumor_ad:
                                n_low_ad += 1
                                continue
                            alt_depth = tumor_ads[alt_idx_1based]
                            total_depth = sum(tumor_ads)
                        else:
                            n_low_ad += 1
                            continue

                    variants.append((Variant(chrom, pos, ref, alt), alt_depth, total_depth))

            # Deliberately broad: any record this parser cannot make sense of is
            # counted as malformed and skipped rather than aborting the whole file.
            except Exception:  # noqa: BLE001
                n_malformed += 1
                continue

    if tumor_sample is None:
        raise ValueError(f"No ##tumor_sample found in {path}")

    counts = VcfFilterCounts(
        passed=len(variants),
        dropped_filter=n_filter,
        dropped_normal_gt=n_normal_gt,
        dropped_tumor_ref=n_tumor_ref,
        dropped_low_ad=n_low_ad,
        dropped_malformed=n_malformed,
    )
    logger.info(
        "Parsed %d somatic variants from %s (%s); dropped: filter=%d normal_gt=%d tumor_ref=%d low_ad=%d malformed=%d",
        len(variants), path, tumor_sample,
        n_filter, n_normal_gt, n_tumor_ref, n_low_ad, n_malformed,
    )
    return tumor_sample, variants, counts


def vcfs_to_mutations(
    vcf_paths: list[Path],
    output_path: Path,
    min_tumor_ad: int = 3,
    sample_id_override: dict[Path, str] | None = None,
    on_vcf_error: Literal["raise", "warn"] = "raise",
) -> dict[str, int]:
    """Convert multiple Mutect2 VCFs into a single CMA mutations.tsv.

    Args:
        vcf_paths: Paths to Mutect2 VCF files.
        output_path: Destination mutations TSV.
        min_tumor_ad: Minimum tumor alt-allele depth to include a variant.
        sample_id_override: Optional mapping from VCF path to sample ID. When
            provided, overrides the ##tumor_sample name from the VCF header.
            Use this when the VCF carries an aliquot-level barcode that must
            be replaced with a case-level identifier (e.g. GDC submitter_id).
        on_vcf_error: What to do when a VCF fails to parse entirely. "raise"
            (default) propagates the exception; "warn" logs it and skips the
            file, counting it under "vcf_parse_error" in the returned dict.

    Returns:
        A dict mapping drop-reason label to count, aggregated across all VCFs.
        Keys: "vcf_filter", "normal_not_ref", "tumor_ref", "low_alt_depth",
              "malformed", "vcf_parse_error".
    """
    totals: dict[str, int] = {
        "vcf_filter": 0,
        "normal_not_ref": 0,
        "tumor_ref": 0,
        "low_alt_depth": 0,
        "malformed": 0,
        "vcf_parse_error": 0,
    }
    with open(output_path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"])
        for vcf_path in vcf_paths:
            try:
                vcf_sample, variants, counts = parse_mutect2_vcf(vcf_path, min_tumor_ad=min_tumor_ad)
            except Exception as exc:
                if on_vcf_error == "raise":
                    raise
                logger.warning("Skipping %s: %s", vcf_path, exc)
                totals["vcf_parse_error"] += 1
                continue
            totals["vcf_filter"]    += counts.dropped_filter
            totals["normal_not_ref"] += counts.dropped_normal_gt
            totals["tumor_ref"]     += counts.dropped_tumor_ref
            totals["low_alt_depth"] += counts.dropped_low_ad
            totals["malformed"]     += counts.dropped_malformed
            sample_name = (
                sample_id_override[vcf_path]
                if sample_id_override and vcf_path in sample_id_override
                else vcf_sample
            )
            for v, alt_depth, total_depth in variants:
                writer.writerow([
                    v.contig, v.start, v.ref, v.alt, sample_name,
                    "" if alt_depth is None else alt_depth,
                    "" if total_depth is None else total_depth,
                ])
    return totals
