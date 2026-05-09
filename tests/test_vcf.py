"""Tests for Mutect2 VCF parsing."""

import gzip
from pathlib import Path

import pytest

from cancer_mutation_atlas.model import Variant, VcfFilterCounts
from cancer_mutation_atlas.vcf import parse_mutect2_vcf, vcfs_to_mutations

# A minimal Mutect2 VCF with a mix of variants for testing filters.
# Columns: CHROM POS ID REF ALT QUAL FILTER INFO FORMAT NORMAL TUMOR
MUTECT2_VCF = """\
##fileformat=VCFv4.2
##normal_sample=NORMAL_01
##tumor_sample=TUMOR_01
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	NORMAL_01	TUMOR_01
chr7	140753336	.	A	T	.	PASS	.	GT:AD	0/0:50,0	0/1:10,25
chr7	140753337	.	C	G	.	PASS	.	GT:AD	0/0:40,0	0/1:15,2
chr7	140753338	.	G	A	.	germline	.	GT:AD	0/0:30,0	0/1:5,20
chr7	140753339	.	T	C	.	PASS	.	GT:AD	0/1:20,5	0/1:8,15
chr7	140753340	.	A	G	.	PASS	.	GT:AD	0/0:45,0	0/0:30,0
chr12	25245347	.	C	T,A	.	PASS	.	GT:AD	0/0:60,0,0	0/1:8,12,5
"""


@pytest.fixture()
def vcf_path(tmp_path: Path) -> Path:
    p = tmp_path / "sample.vcf"
    p.write_text(MUTECT2_VCF)
    return p


@pytest.fixture()
def vcf_gz_path(tmp_path: Path) -> Path:
    p = tmp_path / "sample.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write(MUTECT2_VCF)
    return p


def test_tumor_sample_name(vcf_path: Path) -> None:
    sample_name, _, _counts = parse_mutect2_vcf(vcf_path)
    assert sample_name == "TUMOR_01"


def test_pass_filter(vcf_path: Path) -> None:
    """Only FILTER=PASS variants are included; 'germline' at pos 140753338 is excluded."""
    _, variants, counts = parse_mutect2_vcf(vcf_path, min_tumor_ad=1)
    positions = {v.start for v, _, _ in variants}
    assert 140753338 not in positions
    assert counts.dropped_filter == 1


def test_normal_nonref_excluded(vcf_path: Path) -> None:
    """Variants where normal is non-ref (0/1) are excluded (pos 140753339)."""
    _, variants, counts = parse_mutect2_vcf(vcf_path, min_tumor_ad=1)
    positions = {v.start for v, _, _ in variants}
    assert 140753339 not in positions
    assert counts.dropped_normal_gt == 1


def test_tumor_ref_excluded(vcf_path: Path) -> None:
    """Variants where tumor is 0/0 are excluded (pos 140753340)."""
    _, variants, counts = parse_mutect2_vcf(vcf_path, min_tumor_ad=1)
    positions = {v.start for v, _, _ in variants}
    assert 140753340 not in positions
    assert counts.dropped_tumor_ref == 1


def test_min_tumor_ad_filter(vcf_path: Path) -> None:
    """With min_tumor_ad=3, pos 140753337 (tumor alt AD=2) is excluded."""
    _, variants, counts = parse_mutect2_vcf(vcf_path, min_tumor_ad=3)
    positions = {v.start for v, _, _ in variants}
    assert 140753336 in positions  # AD=25, passes
    assert 140753337 not in positions  # AD=2, below threshold
    assert counts.dropped_low_ad >= 1


def test_multiallelic_split(vcf_path: Path) -> None:
    """Multi-allelic ALT at pos 25245347 (C -> T,A) with GT 0/1 produces one row for T."""
    _, variants, _counts = parse_mutect2_vcf(vcf_path, min_tumor_ad=3)
    chr12_variants = [v for v, _, _ in variants if v.contig == "chr12"]
    assert len(chr12_variants) == 1
    assert chr12_variants[0] == Variant("chr12", 25245347, "C", "T")


def test_vcf_depth_captured(vcf_path: Path) -> None:
    """alt_depth and total_depth are returned for variants with AD fields."""
    _, variants, _counts = parse_mutect2_vcf(vcf_path, min_tumor_ad=3)
    by_pos = {v.start: (alt_d, tot_d) for v, alt_d, tot_d in variants}
    # chr7:140753336 tumor AD=10,25 -> alt_depth=25, total_depth=35
    assert by_pos[140753336] == (25, 35)


def test_vcf_filter_counts_returned(vcf_path: Path) -> None:
    """parse_mutect2_vcf returns a VcfFilterCounts with per-reason tallies."""
    _, variants, counts = parse_mutect2_vcf(vcf_path, min_tumor_ad=3)
    assert isinstance(counts, VcfFilterCounts)
    assert counts.passed == len(variants)
    # The test VCF has: 1 germline-filtered, 1 normal-nonref, 1 tumor-ref, 1 low-AD
    assert counts.dropped_filter == 1
    assert counts.dropped_normal_gt == 1
    assert counts.dropped_tumor_ref == 1
    assert counts.dropped_low_ad >= 1


def test_gzipped_vcf(vcf_gz_path: Path) -> None:
    """Gzipped VCF files are read correctly."""
    sample_name, variants, _counts = parse_mutect2_vcf(vcf_gz_path, min_tumor_ad=3)
    assert sample_name == "TUMOR_01"
    assert len(variants) > 0


def test_vcfs_to_mutations_output(vcf_path: Path, tmp_path: Path) -> None:
    """End-to-end: vcfs_to_mutations produces a valid mutations.tsv."""
    output = tmp_path / "mutations.tsv"
    vcfs_to_mutations([vcf_path], output, min_tumor_ad=3)

    lines = output.read_text().splitlines()
    assert lines[0] == "contig\tstart\tref\talt\tsample\talt_depth\ttotal_depth"
    # Should have the passing variants
    data_lines = lines[1:]
    assert len(data_lines) >= 1
    # Each line should have the tumor sample name and depth fields
    for line in data_lines:
        fields = line.split("\t")
        assert len(fields) == 7
        assert fields[4] == "TUMOR_01"


def test_vcfs_to_mutations_returns_drop_counts(vcf_path: Path, tmp_path: Path) -> None:
    """vcfs_to_mutations returns a dict of per-reason drop counts aggregated across files."""
    output = tmp_path / "mutations.tsv"
    counts = vcfs_to_mutations([vcf_path], output, min_tumor_ad=3)

    assert set(counts) == {"vcf_filter", "normal_not_ref", "tumor_ref", "low_alt_depth", "malformed", "vcf_parse_error"}
    # The test VCF has 1 germline-filtered, 1 normal non-ref, 1 tumor ref, >=1 low AD
    assert counts["vcf_filter"] == 1
    assert counts["normal_not_ref"] == 1
    assert counts["tumor_ref"] == 1
    assert counts["low_alt_depth"] >= 1
    assert counts["vcf_parse_error"] == 0


def test_vcfs_to_mutations_on_vcf_error_warn(vcf_path: Path, tmp_path: Path) -> None:
    """on_vcf_error='warn' skips unreadable VCFs and records them under vcf_parse_error."""
    bad_path = tmp_path / "nonexistent.vcf"
    output = tmp_path / "mutations.tsv"
    counts = vcfs_to_mutations(
        [vcf_path, bad_path], output, min_tumor_ad=3, on_vcf_error="warn"
    )

    assert counts["vcf_parse_error"] == 1
    # The good VCF's variants are still written
    lines = output.read_text().splitlines()
    assert len(lines) > 1  # header + at least one data row
