"""Tests for the germline filtering module."""

from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

from cancer_mutation_atlas.germline import (
    classify_variants,
    load_cancer_hotspots,
    load_pon_vcf,
    parse_oc_output,
)
from cancer_mutation_atlas.model import OutputRow


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _row(chrom: str, pos: int, ref: str, alt: str) -> OutputRow:
    return OutputRow(
        contig=chrom,
        start=pos,
        ref=ref,
        alt=alt,
        oncotree_types=["LUAD"],
        oncotree_variant_counts=[1],
        oncotree_sample_counts=[100],
        studies=["TEST"],
        study_variant_counts=[1],
        study_sample_counts=[100],
    )


# ---------------------------------------------------------------------------
# load_cancer_hotspots
# ---------------------------------------------------------------------------

def test_load_cancer_hotspots(tmp_path: Path) -> None:
    tsv = tmp_path / "hotspots.tsv"
    tsv.write_text(
        "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tVariant_Allele\n"
        "BRAF\t7\t140453136\t140453136\tA\tT\n"
        "TP53\tchr17\t7674220\t7674220\tC\tT\n",
    )
    keys = load_cancer_hotspots(tsv)
    assert ("chr7", 140453136, "A", "T") in keys
    assert ("chr17", 7674220, "C", "T") in keys
    assert len(keys) == 2


def test_load_cancer_hotspots_skips_bad_rows(tmp_path: Path) -> None:
    tsv = tmp_path / "hotspots.tsv"
    tsv.write_text(
        "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\tVariant_Allele\n"
        "BRAF\t7\tnot_a_number\tA\tT\n",  # bad position
    )
    keys = load_cancer_hotspots(tsv)
    assert len(keys) == 0


# ---------------------------------------------------------------------------
# load_pon_vcf
# ---------------------------------------------------------------------------

VCF_CONTENT = textwrap.dedent("""\
    ##fileformat=VCFv4.2
    ##source=Mutect2
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
    chr1\t100\t.\tA\tG\t.\t.\t.
    1\t200\t.\tC\tT\t.\t.\t.
    chr2\t300\t.\tG\tA,C\t.\t.\t.
""")


def test_load_pon_vcf_plain(tmp_path: Path) -> None:
    vcf = tmp_path / "pon.vcf"
    vcf.write_text(VCF_CONTENT)
    keys = load_pon_vcf(vcf)
    assert ("chr1", 100, "A", "G") in keys
    assert ("chr1", 200, "C", "T") in keys  # chr prefix added
    # multi-allelic split
    assert ("chr2", 300, "G", "A") in keys
    assert ("chr2", 300, "G", "C") in keys


def test_load_pon_vcf_gzipped(tmp_path: Path) -> None:
    import gzip
    vcf = tmp_path / "pon.vcf.gz"
    vcf.write_bytes(gzip.compress(VCF_CONTENT.encode()))
    keys = load_pon_vcf(vcf)
    assert ("chr1", 100, "A", "G") in keys


# ---------------------------------------------------------------------------
# parse_oc_output
# ---------------------------------------------------------------------------

OC_OUTPUT = textwrap.dedent("""\
    #OC version 2.x
    Chrom\tPosition\tRef_Base\tAlt_Base\tgnomad4__af_nfe\talfa__total_af\tregeneron__af\tallofus250k__af\tesp6500__af\tthousandgenomes__af
    chr7\t140453136\tA\tT\t0.00001\t.\t.\t.\t.\t.
    chr1\t100\tA\tG\t0.001\t0.0005\t.\t.\t.\t.
    chr17\t7674220\tC\tT\t.\t.\t.\t.\t.\t0.01
""")


def test_parse_oc_output(tmp_path: Path) -> None:
    tsv = tmp_path / "oc.tsv"
    tsv.write_text(OC_OUTPUT)
    data = parse_oc_output(tsv)

    braf = data[("chr7", 140453136, "A", "T")]
    assert braf["gnomad4"] == pytest.approx(0.00001)
    assert braf["alfa"] is None

    high_freq = data[("chr1", 100, "A", "G")]
    assert high_freq["gnomad4"] == pytest.approx(0.001)
    assert high_freq["alfa"] == pytest.approx(0.0005)

    tpf = data[("chr17", 7674220, "C", "T")]
    assert tpf["thousandgenomes"] == pytest.approx(0.01)


# ---------------------------------------------------------------------------
# classify_variants
# ---------------------------------------------------------------------------

def _make_oc(key: tuple, **afs) -> dict:
    roles = ["gnomad4", "alfa", "regeneron", "allofus250k", "esp6500", "thousandgenomes"]
    return {key: {r: afs.get(r) for r in roles}}


def test_classify_keeps_clean_variant() -> None:
    row = _row("chr7", 1000, "A", "T")
    retained, stats = classify_variants(
        [row],
        oc_data={},
        hotspots=frozenset(),
        pon_gdc=frozenset(),
        pon_gatk=frozenset(),
    )
    assert len(retained) == 1
    assert stats.total_retained == 1
    assert stats.total_removed == 0


def test_classify_removes_high_gnomad4() -> None:
    row = _row("chr1", 100, "A", "G")
    oc = _make_oc(("chr1", 100, "A", "G"), gnomad4=0.001)
    retained, stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 0
    assert stats.removed_freq_gnomad4 == 1


def test_classify_removes_1000g_presence() -> None:
    row = _row("chr1", 200, "C", "T")
    oc = _make_oc(("chr1", 200, "C", "T"), thousandgenomes=0.0001)
    retained, stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 0
    assert stats.removed_freq_1000g == 1


def test_classify_rescues_hotspot() -> None:
    row = _row("chr7", 140453136, "A", "T")
    oc = _make_oc(("chr7", 140453136, "A", "T"), gnomad4=0.001)
    hotspots = frozenset({("chr7", 140453136, "A", "T")})
    retained, stats = classify_variants([row], oc_data=oc, hotspots=hotspots,
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 1
    assert stats.rescued_hotspot == 1
    assert stats.removed_freq_gnomad4 == 0


def test_classify_hotspot_rescue_is_allele_level() -> None:
    """A different alt at a hotspot position is NOT rescued."""
    row = _row("chr7", 140453136, "A", "C")  # not the hotspot allele
    oc = _make_oc(("chr7", 140453136, "A", "C"), gnomad4=0.001)
    hotspots = frozenset({("chr7", 140453136, "A", "T")})  # only T is a hotspot
    retained, stats = classify_variants([row], oc_data=oc, hotspots=hotspots,
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 0
    assert stats.rescued_hotspot == 0


def test_classify_removes_pon_gdc_no_rescue() -> None:
    """PoN hits are removed even if the allele is a Cancer Hotspot."""
    row = _row("chr7", 140453136, "A", "T")
    oc = _make_oc(("chr7", 140453136, "A", "T"))
    hotspots = frozenset({("chr7", 140453136, "A", "T")})
    pon_gdc = frozenset({("chr7", 140453136, "A", "T")})
    retained, stats = classify_variants([row], oc_data=oc, hotspots=hotspots,
                                        pon_gdc=pon_gdc, pon_gatk=frozenset())
    assert len(retained) == 0
    assert stats.removed_pon_gdc == 1
    assert stats.rescued_hotspot == 0


def test_classify_removes_pon_gatk() -> None:
    row = _row("chr1", 300, "G", "A")
    pon_gatk = frozenset({("chr1", 300, "G", "A")})
    retained, stats = classify_variants([row], oc_data={}, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=pon_gatk)
    assert len(retained) == 0
    assert stats.removed_pon_gatk == 1


def test_classify_stats_total_removed_property() -> None:
    rows = [
        _row("chr1", 100, "A", "G"),
        _row("chr1", 200, "C", "T"),
        _row("chr7", 140453136, "A", "T"),
    ]
    oc = {}
    oc.update(_make_oc(("chr1", 100, "A", "G"), gnomad4=0.002))
    oc.update(_make_oc(("chr1", 200, "C", "T"), thousandgenomes=0.0001))
    retained, stats = classify_variants(rows, oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert stats.total_input == 3
    assert stats.total_retained == 1
    assert stats.total_removed == 2


def test_classify_af_exactly_at_threshold_is_kept() -> None:
    """AF == threshold is not strictly > threshold, so should be retained."""
    row = _row("chr1", 400, "A", "C")
    oc = _make_oc(("chr1", 400, "A", "C"), gnomad4=0.0004)
    retained, stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 1


def test_classify_keeps_variant_missing_from_oc_output() -> None:
    """Variant not annotated by OC (no entry in oc_data) is treated as AF=0 and retained."""
    row = _row("chr1", 999, "G", "C")
    retained, stats = classify_variants(
        [row],
        oc_data={},  # empty — variant not present in OC output
        hotspots=frozenset(),
        pon_gdc=frozenset(),
        pon_gatk=frozenset(),
    )
    assert len(retained) == 1
    assert stats.total_retained == 1
    assert stats.total_removed == 0


def test_classify_1000g_af_zero_is_not_germline() -> None:
    """1000G AF = 0.0 should NOT trigger the germline filter (check is AF > 0)."""
    row = _row("chr1", 500, "A", "T")
    oc = _make_oc(("chr1", 500, "A", "T"), thousandgenomes=0.0)
    retained, stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 1
    assert stats.removed_freq_1000g == 0
