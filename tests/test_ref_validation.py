"""Tests for ref_validation: validate_refs, left_normalize, and IO round-trip."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pyfaidx
import pytest

from cancer_mutation_atlas.io import read_ref_validation_stats, write_ref_validation_stats
from cancer_mutation_atlas.model import RefValidationStats
from cancer_mutation_atlas.ref_validation import (
    _revcomp,
    anchor_maf_indel,
    left_normalize,
    validate_refs,
)

# ---------------------------------------------------------------------------
# FASTA fixture
#
# chr1: ACGTACGT  (positions 1-8, 1-based)
#   Used for SNP kept/RC-fixed/dropped and multi-base ref-validation cases.
#
# chr2: AAACCC   (positions 1-6)
#   Tandem-repeat insertion in the "AAA" run: can shift all the way to pos=1.
#
# chr3: AAATAAAA (positions 1-8)
#   Insertion/deletion around a "T" barrier at position 4.
# ---------------------------------------------------------------------------

_FASTA_BODY = ">chr1\nACGTACGT\n>chr2\nAAACCC\n>chr3\nAAATAAAA\n"

# Pre-computed .fai (name, length, byte-offset-of-seq, bases-per-line, bytes-per-line)
# chr1: seq starts at byte 6  (">chr1\n" = 6 bytes)
# chr2: seq starts at byte 21 (prev block = 6+9=15 bytes, then ">chr2\n"=6)
# chr3: seq starts at byte 34 (prev block = 15+6+7=28 bytes, then ">chr3\n"=6)
_FAI_BODY = "chr1\t8\t6\t8\t9\nchr2\t6\t21\t6\t7\nchr3\t8\t34\t8\t9\n"


@pytest.fixture()
def fasta_path(tmp_path: Path) -> Path:
    fa = tmp_path / "ref.fa"
    fa.write_text(_FASTA_BODY)
    (tmp_path / "ref.fa.fai").write_text(_FAI_BODY)
    return fa


@pytest.fixture()
def fasta(fasta_path: Path) -> pyfaidx.Fasta:
    return pyfaidx.Fasta(str(fasta_path))


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _write_mutations(path: Path, rows: list[dict]) -> None:
    cols = ["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]
    pd.DataFrame(rows)[cols].to_csv(path, sep="\t", index=False)


# ---------------------------------------------------------------------------
# _revcomp
# ---------------------------------------------------------------------------

def test_revcomp_snp() -> None:
    assert _revcomp("A") == "T"
    assert _revcomp("T") == "A"
    assert _revcomp("C") == "G"
    assert _revcomp("G") == "C"


def test_revcomp_multibase() -> None:
    # ACG → CGT revcomp
    assert _revcomp("ACG") == "CGT"


def test_revcomp_lowercase() -> None:
    assert _revcomp("acgt") == "ACGT"


def test_revcomp_palindrome() -> None:
    assert _revcomp("AT") == "AT"


# ---------------------------------------------------------------------------
# validate_refs
# ---------------------------------------------------------------------------

def test_kept_snp(tmp_path: Path, fasta_path: Path) -> None:
    """Ref matches hg38 → kept unchanged."""
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 1, "ref": "A", "alt": "T",
                              "sample": "S1", "alt_depth": "10", "total_depth": "100"}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.kept == 1
    assert stats.rc_fixed == 0
    assert stats.dropped == 0
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert out.iloc[0]["ref"] == "A"
    assert out.iloc[0]["alt"] == "T"


def test_rc_fixed_snp(tmp_path: Path, fasta_path: Path) -> None:
    """revcomp(ref) matches hg38 → ref and alt both RC'd."""
    # chr1 pos=1 is "A"; ref="T" → revcomp("T")="A" matches → rc_fixed
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 1, "ref": "T", "alt": "A",
                              "sample": "S1", "alt_depth": "5", "total_depth": "50"}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.kept == 0
    assert stats.rc_fixed == 1
    assert stats.dropped == 0
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert out.iloc[0]["ref"] == "A"   # revcomp("T")
    assert out.iloc[0]["alt"] == "T"   # revcomp("A")


def test_dropped_snp(tmp_path: Path, fasta_path: Path) -> None:
    """Neither ref nor revcomp(ref) matches → dropped, not in output."""
    # chr1 pos=1 is "A"; ref="G" → G≠A, revcomp("G")="C"≠A → drop
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 1, "ref": "G", "alt": "C",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.kept == 0
    assert stats.rc_fixed == 0
    assert stats.dropped == 1
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert len(out) == 0


def test_unknown_contig_dropped(tmp_path: Path, fasta_path: Path) -> None:
    """Contig not in FASTA → dropped."""
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chrZ", "start": 1, "ref": "A", "alt": "T",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.dropped == 1


def test_multibase_kept(tmp_path: Path, fasta_path: Path) -> None:
    """Multi-base ref matches hg38 → kept unchanged."""
    # chr1 pos=1 ref="ACG" matches chr1[0:3]="ACG"
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 1, "ref": "ACG", "alt": "TTT",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.kept == 1


def test_multibase_rc_fixed(tmp_path: Path, fasta_path: Path) -> None:
    """Multi-base revcomp match → ref and alt both RC'd."""
    # chr1 pos=1 ref="CGT" → revcomp("CGT")="ACG"=chr1[0:3] → rc_fixed
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 1, "ref": "CGT", "alt": "CAT",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.rc_fixed == 1
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert out.iloc[0]["ref"] == "ACG"   # revcomp("CGT")
    assert out.iloc[0]["alt"] == "ATG"   # revcomp("CAT")


def test_mixed_all_three_cases(tmp_path: Path, fasta_path: Path) -> None:
    """One kept, one RC-fixed, one dropped → correct counts and output rows."""
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [
        {"contig": "chr1", "start": 1, "ref": "A",  "alt": "T", "sample": "S1",
         "alt_depth": "", "total_depth": ""},  # kept
        {"contig": "chr1", "start": 1, "ref": "T",  "alt": "A", "sample": "S2",
         "alt_depth": "", "total_depth": ""},  # rc_fixed
        {"contig": "chr1", "start": 1, "ref": "G",  "alt": "C", "sample": "S3",
         "alt_depth": "", "total_depth": ""},  # dropped
    ])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.kept == 1
    assert stats.rc_fixed == 1
    assert stats.dropped == 1
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert len(out) == 2


def test_depth_fields_preserved(tmp_path: Path, fasta_path: Path) -> None:
    """alt_depth / total_depth columns are passed through to the output."""
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 1, "ref": "A", "alt": "T",
                              "sample": "S1", "alt_depth": "7", "total_depth": "42"}])
    validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert out.iloc[0]["alt_depth"] == "7"
    assert out.iloc[0]["total_depth"] == "42"


# ---------------------------------------------------------------------------
# validate_refs: left-normalization integration
# ---------------------------------------------------------------------------

def test_validate_refs_indel_shifts_left(tmp_path: Path, fasta_path: Path) -> None:
    """Indel in tandem-A run shifts to leftmost position; left_normalized count reflects it."""
    # chr2="AAACCC"; insertion at pos=3 (ref="A", alt="AA") → shifts to pos=1
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr2", "start": 3, "ref": "A", "alt": "AA",
                              "sample": "S1", "alt_depth": "10", "total_depth": "50"}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.kept == 1
    assert stats.left_normalized == 1
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t")
    assert int(out.iloc[0]["start"]) == 1
    assert out.iloc[0]["ref"] == "A"
    assert out.iloc[0]["alt"] == "AA"


def test_validate_refs_indel_already_normalized(tmp_path: Path, fasta_path: Path) -> None:
    """Indel already at leftmost position: kept but not counted as left_normalized."""
    # chr2="AAACCC"; pos=1 is already the leftmost A
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr2", "start": 1, "ref": "A", "alt": "AA",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.kept == 1
    assert stats.left_normalized == 0
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t")
    assert int(out.iloc[0]["start"]) == 1


def test_validate_refs_snp_not_left_normalized(tmp_path: Path, fasta_path: Path) -> None:
    """SNPs are never counted as left_normalized."""
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 1, "ref": "A", "alt": "T",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.kept == 1
    assert stats.left_normalized == 0


def test_validate_refs_left_normalized_in_stats_json(tmp_path: Path, fasta_path: Path) -> None:
    """left_normalized field appears in the written JSON stats."""
    import json
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr2", "start": 3, "ref": "A", "alt": "AA",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    data = json.loads((tmp_path / "stats.json").read_text())
    assert "left_normalized" in data
    assert data["left_normalized"] == 1


# ---------------------------------------------------------------------------
# anchor_maf_indel (unit) + validate_refs MAF '-'-indel integration
#
# MAF encodes indels with a literal '-' and MAF coordinates:
#   deletion:  ref=<deleted>, alt='-', start = first deleted base
#   insertion: ref='-', alt=<inserted>, start = base 5' of the insertion
# anchor_maf_indel rewrites these to anchored VCF ref/alt using the FASTA.
# ---------------------------------------------------------------------------

def test_anchor_maf_indel_deletion(fasta: pyfaidx.Fasta) -> None:
    """Deletion of 'CG' at chr1 pos 2-3 → anchor 'A' at pos 1."""
    # chr1="ACGTACGT"; delete CG (pos 2-3): ref="CG", alt="-", start=2
    assert anchor_maf_indel("chr1", 2, "CG", "-", fasta) == (1, "ACG", "A")


def test_anchor_maf_indel_insertion(fasta: pyfaidx.Fasta) -> None:
    """Insertion of 'T' after chr1 pos 2 → anchor 'C' at pos 2, start unchanged."""
    # chr1="ACGTACGT"; insert T after pos 2: ref="-", alt="T", start=2
    assert anchor_maf_indel("chr1", 2, "-", "T", fasta) == (2, "C", "CT")


def test_anchor_maf_indel_both_dash_is_none(fasta: pyfaidx.Fasta) -> None:
    assert anchor_maf_indel("chr1", 2, "-", "-", fasta) is None


def test_anchor_maf_indel_deletion_at_contig_start_is_none(fasta: pyfaidx.Fasta) -> None:
    """A deletion whose first base is pos 1 has no 5' anchor base."""
    assert anchor_maf_indel("chr1", 1, "A", "-", fasta) is None


def test_anchor_maf_indel_non_acgtn_is_none(fasta: pyfaidx.Fasta) -> None:
    assert anchor_maf_indel("chr1", 2, "-", "X", fasta) is None


def test_anchor_maf_indel_unknown_contig_is_none(fasta: pyfaidx.Fasta) -> None:
    assert anchor_maf_indel("chrZ", 2, "CG", "-", fasta) is None


def test_validate_refs_maf_deletion_anchored(tmp_path: Path, fasta_path: Path) -> None:
    """MAF '-' deletion is anchored, validated, and kept."""
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 2, "ref": "CG", "alt": "-",
                              "sample": "S1", "alt_depth": "10", "total_depth": "50"}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.indels_anchored == 1
    assert stats.kept == 1
    assert stats.dropped == 0
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert int(out.iloc[0]["start"]) == 1
    assert out.iloc[0]["ref"] == "ACG"
    assert out.iloc[0]["alt"] == "A"


def test_validate_refs_maf_insertion_anchored(tmp_path: Path, fasta_path: Path) -> None:
    """MAF '-' insertion is anchored, validated, and kept."""
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 2, "ref": "-", "alt": "T",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.indels_anchored == 1
    assert stats.kept == 1
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert int(out.iloc[0]["start"]) == 2
    assert out.iloc[0]["ref"] == "C"
    assert out.iloc[0]["alt"] == "CT"


def test_validate_refs_maf_deletion_anchored_then_left_normalized(
    tmp_path: Path, fasta_path: Path
) -> None:
    """A '-' deletion in a tandem run is anchored, then shifts left."""
    # chr2="AAACCC"; delete the A at pos 3: ref="A", alt="-", start=3
    # → anchored to (2,"AA","A") → left-normalized to (1,"AA","A")
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr2", "start": 3, "ref": "A", "alt": "-",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.indels_anchored == 1
    assert stats.left_normalized == 1
    assert stats.kept == 1
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert int(out.iloc[0]["start"]) == 1
    assert out.iloc[0]["ref"] == "AA"
    assert out.iloc[0]["alt"] == "A"


def test_validate_refs_unanchorable_indel_dropped(tmp_path: Path, fasta_path: Path) -> None:
    """A malformed '-' row (both alleles '-') is dropped and counted."""
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 2, "ref": "-", "alt": "-",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    stats = validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    assert stats.indels_anchored == 0
    assert stats.dropped == 1
    out = pd.read_csv(tmp_path / "out.tsv", sep="\t", dtype=str)
    assert len(out) == 0


def test_validate_refs_indels_anchored_in_stats_json(tmp_path: Path, fasta_path: Path) -> None:
    """indels_anchored field appears in the written JSON stats."""
    import json
    muts = tmp_path / "muts.tsv"
    _write_mutations(muts, [{"contig": "chr1", "start": 2, "ref": "CG", "alt": "-",
                              "sample": "S1", "alt_depth": "", "total_depth": ""}])
    validate_refs(muts, fasta_path, tmp_path / "out.tsv", tmp_path / "stats.json", "test")
    data = json.loads((tmp_path / "stats.json").read_text())
    assert data["indels_anchored"] == 1


# ---------------------------------------------------------------------------
# write_ref_validation_stats / read_ref_validation_stats round-trip
# ---------------------------------------------------------------------------

def test_stats_roundtrip(tmp_path: Path) -> None:
    stats = RefValidationStats(study="MyStudy", kept=100, rc_fixed=5, dropped=2)
    path = tmp_path / "stats.json"
    write_ref_validation_stats(path, stats)
    loaded = read_ref_validation_stats(path)
    assert loaded.study == "MyStudy"
    assert loaded.kept == 100
    assert loaded.rc_fixed == 5
    assert loaded.dropped == 2


def test_stats_json_is_readable(tmp_path: Path) -> None:
    import json
    stats = RefValidationStats(
        study="X", kept=1, rc_fixed=2, dropped=3, left_normalized=4, indels_anchored=5,
    )
    path = tmp_path / "stats.json"
    write_ref_validation_stats(path, stats)
    data = json.loads(path.read_text())
    assert data == {
        "study": "X", "kept": 1, "rc_fixed": 2, "dropped": 3,
        "left_normalized": 4, "indels_anchored": 5,
    }


# ---------------------------------------------------------------------------
# left_normalize
# ---------------------------------------------------------------------------

def test_left_normalize_snp_no_op(fasta: pyfaidx.Fasta) -> None:
    """SNPs are returned unchanged."""
    assert left_normalize("chr1", 1, "A", "T", fasta) == (1, "A", "T")


def test_left_normalize_mnp_no_op(fasta: pyfaidx.Fasta) -> None:
    """MNPs (same-length alleles) are returned unchanged."""
    assert left_normalize("chr1", 1, "AC", "GT", fasta) == (1, "AC", "GT")


def test_left_normalize_insertion_no_repeat(fasta: pyfaidx.Fasta) -> None:
    """Insertion at a non-repetitive site: can't shift left past a barrier."""
    # chr1="ACGTACGT", pos=2 ref="C", alt="CA"
    # prev_base="A"; candidate "AC"→"ACA" → no trim (C≠A) → barrier → no shift
    assert left_normalize("chr1", 2, "C", "CA", fasta) == (2, "C", "CA")


def test_left_normalize_deletion_no_repeat(fasta: pyfaidx.Fasta) -> None:
    """Deletion at a non-repetitive site: can't shift left."""
    # chr1="ACGTACGT", pos=2 ref="CG", alt="C" (delete G at pos 3)
    # prev_base="A"; "ACG"/"AC" → no trim (G≠C) → barrier → no shift
    assert left_normalize("chr1", 2, "CG", "C", fasta) == (2, "CG", "C")


def test_left_normalize_tandem_insertion_shifts_to_left(fasta: pyfaidx.Fasta) -> None:
    """Insertion in a tandem-A run shifts all the way to position 1."""
    # chr2="AAACCC", pos=3 ref="A", alt="AA"
    # Each step the prepended "A" trims away → shifts left to pos=1
    assert left_normalize("chr2", 3, "A", "AA", fasta) == (1, "A", "AA")


def test_left_normalize_tandem_deletion_shifts_to_anchor(fasta: pyfaidx.Fasta) -> None:
    """Deletion in a tandem-A run shifts left to the T anchor."""
    # chr3="AAATAAAA", pos=5 ref="AA", alt="A" (delete one A from the post-T run)
    # Shifts to pos=4, ref="TA", alt="T" (the T acts as the natural anchor)
    assert left_normalize("chr3", 5, "AA", "A", fasta) == (4, "TA", "T")


def test_left_normalize_insertion_stops_at_barrier(fasta: pyfaidx.Fasta) -> None:
    """Insertion in the post-T A-run: shifts left but stops at the T barrier."""
    # chr3="AAATAAAA", pos=6 ref="A", alt="AA"
    # Can shift through A's, but crossing the T barrier produces a non-equivalent
    # representation → stops at pos=4, ref="T", alt="TA"
    assert left_normalize("chr3", 6, "A", "AA", fasta) == (4, "T", "TA")


def test_left_normalize_already_normalized(fasta: pyfaidx.Fasta) -> None:
    """Variant already at leftmost position is returned unchanged."""
    assert left_normalize("chr2", 1, "A", "AA", fasta) == (1, "A", "AA")


def test_left_normalize_lowercases_input(fasta: pyfaidx.Fasta) -> None:
    """Input alleles are uppercased in the output."""
    _pos, ref, alt = left_normalize("chr1", 1, "a", "t", fasta)
    assert ref == "A"
    assert alt == "T"


# ---------------------------------------------------------------------------
# Report: ref-validation table rendered in data quality section
# ---------------------------------------------------------------------------

def _make_report_fixtures(tmp_path: Path):  # type: ignore[return]
    """Shared setup for report tests: returns (dropout_stats, atlas_stats)."""
    from collections import Counter

    from cancer_mutation_atlas.collate import (
        collapse_to_patients,
        collate,
        compute_atlas_stats,
    )
    from cancer_mutation_atlas.model import CoverageIndex, Interval, Mutation, Sample

    collapsed = collapse_to_patients(
        [Sample("S1", "LUAD", "Study1")],
        [Mutation("chr1", 500_000, "A", "T", "S1")],
        "Study1",
    )
    itc = CoverageIndex()
    itc.add_coverage("Study1", [Interval("chr1", 0, 1_000_000)])
    itc.add_patients(collapsed.units)

    rows, _, dropout_stats, patient_rows, patient_coverage = collate(
        itc, collapsed.mutations
    )
    patient_variant_counts: dict[tuple[str, str], int] = Counter(
        (r.patient, r.oncotree) for r in patient_rows
    )
    atlas_stats = compute_atlas_stats(
        rows=rows,
        patient_coverage=patient_coverage,
        patient_variant_counts=patient_variant_counts,
        oncotree_patient_counts=dropout_stats.oncotree_patient_counts,
        patients_below_min_tmb_coverage=dropout_stats.patients_below_min_tmb_coverage,
    )
    return dropout_stats, atlas_stats


def test_report_ref_validation_table_rendered(tmp_path: Path) -> None:
    """generate_report includes the ref-validation table when stats are supplied."""
    from cancer_mutation_atlas.report import generate_report

    dropout_stats, atlas_stats = _make_report_fixtures(tmp_path)
    ref_val = [RefValidationStats(study="Study1", kept=90, rc_fixed=5, dropped=2, left_normalized=3)]
    out = tmp_path / "report.html"
    generate_report(dropout_stats, atlas_stats, out, ref_validation_stats=ref_val)
    html = out.read_text()
    assert "Ref-allele validation" in html
    assert "Study1" in html
    assert "RC-fixed" in html
    assert "Left-normalized" in html


def test_report_dropped_highlighted_in_red(tmp_path: Path) -> None:
    """Dropped > 0 is rendered in red."""
    from cancer_mutation_atlas.report import generate_report

    dropout_stats, atlas_stats = _make_report_fixtures(tmp_path)
    ref_val = [RefValidationStats(study="Study1", kept=100, rc_fixed=0, dropped=3)]
    out = tmp_path / "report.html"
    generate_report(dropout_stats, atlas_stats, out, ref_validation_stats=ref_val)
    html = out.read_text()
    assert "#dc2626" in html   # red highlight color used elsewhere in the report


def test_report_no_ref_validation_stats_renders_normally(tmp_path: Path) -> None:
    """generate_report without ref_validation_stats produces a valid report (backward compat)."""
    from cancer_mutation_atlas.report import generate_report

    dropout_stats, atlas_stats = _make_report_fixtures(tmp_path)
    out = tmp_path / "report.html"
    generate_report(dropout_stats, atlas_stats, out)
    html = out.read_text()
    assert html.startswith("<!DOCTYPE html>")
    assert "Ref-allele validation" not in html
