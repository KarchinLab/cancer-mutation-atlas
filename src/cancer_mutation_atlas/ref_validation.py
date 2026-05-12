"""Validate and fix ref alleles against an hg38 reference FASTA."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pyfaidx

from cancer_mutation_atlas.io import write_ref_validation_stats
from cancer_mutation_atlas.model import RefValidationStats

_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def _revcomp(s: str) -> str:
    return s.upper().translate(_COMP)[::-1]


def left_normalize(
    contig: str,
    pos: int,
    ref: str,
    alt: str,
    fasta: pyfaidx.Fasta,
) -> tuple[int, str, str]:
    """Left-normalize an indel variant in-place using the reference FASTA.

    SNPs and MNPs (same-length alleles) are returned unchanged.
    pos is 1-based VCF. ref/alt are uppercased on return.

    Algorithm:
    1. Right-trim common suffix.
    2. While one allele is length-1 and pos > 1, extend both alleles one base
       to the left, decrement pos, right-trim again.  The extension is accepted
       only if the trimmed candidate still has at least one allele at length 1
       (i.e., we haven't crossed a non-repetitive "barrier" base).
    """
    ref = ref.upper()
    alt = alt.upper()

    if len(ref) == len(alt):
        return pos, ref, alt

    # Right-trim common suffix
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]

    # Left-shift
    while pos > 1 and (len(ref) == 1 or len(alt) == 1):
        prev = str(fasta[contig][pos - 2 : pos - 1]).upper()
        cref = prev + ref
        calt = prev + alt
        # Right-trim candidate
        while len(cref) > 1 and len(calt) > 1 and cref[-1] == calt[-1]:
            cref = cref[:-1]
            calt = calt[:-1]
        # If the extension crossed a barrier, neither allele will be minimal — stop.
        if len(cref) > 1 and len(calt) > 1:
            break
        ref, alt, pos = cref, calt, pos - 1

    return pos, ref, alt


def validate_refs(
    input_tsv: Path,
    fasta_path: Path,
    output_tsv: Path,
    stats_path: Path,
    study: str,
) -> RefValidationStats:
    """Validate ref alleles against hg38 FASTA; RC-fix or drop mismatches.

    For each variant:
    - If ref matches the FASTA base(s) at that position → keep as-is.
    - If revcomp(ref) matches → reverse-complement both ref and alt, keep.
    - Otherwise → drop the variant.

    Writes the validated mutations TSV to output_tsv and stats JSON to stats_path.
    """
    fasta = pyfaidx.Fasta(str(fasta_path))
    df = pd.read_csv(input_tsv, sep="\t", dtype=str)

    kept = rc_fixed = dropped = left_normalized = 0
    rows: list[pd.Series] = []
    for _, row in df.iterrows():
        ref = str(row["ref"]).upper()
        alt = str(row["alt"]).upper()
        pos1 = int(str(row["start"]))
        contig = str(row["contig"])
        try:
            hg38_ref = str(fasta[contig][pos1 - 1 : pos1 - 1 + len(ref)]).upper()
        except (KeyError, ValueError):
            dropped += 1
            continue
        if ref == hg38_ref:
            kept += 1
        elif _revcomp(ref) == hg38_ref:
            ref = _revcomp(ref)
            alt = _revcomp(alt)
            rc_fixed += 1
        else:
            dropped += 1
            continue

        new_row = row.copy()
        new_row["ref"] = ref
        new_row["alt"] = alt
        if len(ref) != len(alt):
            norm_pos, norm_ref, norm_alt = left_normalize(contig, pos1, ref, alt, fasta)
            if (norm_pos, norm_ref, norm_alt) != (pos1, ref, alt):
                new_row["start"] = str(norm_pos)
                new_row["ref"] = norm_ref
                new_row["alt"] = norm_alt
                left_normalized += 1
        rows.append(new_row)

    _COLS = ["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]
    out_df = pd.DataFrame(rows)[_COLS] if rows else pd.DataFrame(columns=_COLS)
    out_df.to_csv(output_tsv, sep="\t", index=False)

    stats = RefValidationStats(
        study=study, kept=kept, rc_fixed=rc_fixed, dropped=dropped,
        left_normalized=left_normalized,
    )
    write_ref_validation_stats(stats_path, stats)
    return stats
