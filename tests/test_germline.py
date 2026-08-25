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
        oncotree_patient_counts=[100],
        studies=["TEST"],
        study_variant_counts=[1],
        study_patient_counts=[100],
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

def _write_oc_sqlite(path: Path, rows: list[dict]) -> None:
    """Create a minimal OC-style SQLite database for testing.

    Mirrors the real OC schema: all annotator data in a single flat ``variant``
    table with ``base__`` prefixed coordinate columns and ``module__field``
    annotator columns.
    """
    import sqlite3
    with sqlite3.connect(path) as conn:
        conn.execute("""
            CREATE TABLE variant (
                "base__uid"                  INTEGER PRIMARY KEY,
                "base__chrom"                TEXT,
                "base__pos"                  INTEGER,
                "base__ref_base"             TEXT,
                "base__alt_base"             TEXT,
                "original_input__chrom"      TEXT,
                "original_input__pos"        INTEGER,
                "original_input__ref_base"   TEXT,
                "original_input__alt_base"   TEXT,
                "gnomad4__af_nfe"            REAL,
                "alfa__total_freq"           REAL,
                "thousandgenomes__af"        REAL,
                "regeneron__ALL_AF"          REAL,
                "allofus250k__gvs_all_af"    REAL,
                "esp6500__ea_pop_af"         REAL
            )
        """)
        for uid, row in enumerate(rows, start=1):
            conn.execute(
                "INSERT INTO variant VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (
                    uid,
                    row["chrom"], row["pos"], row["ref"], row["alt"],
                    row["chrom"], row["pos"], row["ref"], row["alt"],  # original_input mirrors input
                    row.get("gnomad4_af_nfe"),
                    row.get("alfa_total_freq"),
                    row.get("thousandgenomes_af"),
                    row.get("regeneron_ALL_AF"),
                    row.get("allofus250k_gvs_all_af"),
                    row.get("esp6500_ea_pop_af"),
                ),
            )


def test_parse_oc_output(tmp_path: Path) -> None:
    db = tmp_path / "oc.sqlite"
    _write_oc_sqlite(db, [
        {"chrom": "chr7", "pos": 140453136, "ref": "A", "alt": "T",
         "gnomad4_af_nfe": 0.00001},
        {"chrom": "chr1", "pos": 100, "ref": "A", "alt": "G",
         "gnomad4_af_nfe": 0.001, "alfa_total_freq": 0.0005},
        {"chrom": "chr17", "pos": 7674220, "ref": "C", "alt": "T",
         "thousandgenomes_af": 0.01},
    ])
    data = parse_oc_output(db)

    braf = data[("chr7", 140453136, "A", "T")]
    assert braf["gnomad4"] == pytest.approx(0.00001)
    assert braf["alfa"] is None

    high_freq = data[("chr1", 100, "A", "G")]
    assert high_freq["gnomad4"] == pytest.approx(0.001)
    assert high_freq["alfa"] == pytest.approx(0.0005)

    tpf = data[("chr17", 7674220, "C", "T")]
    assert tpf["thousandgenomes"] == pytest.approx(0.01)


def test_parse_oc_output_null_af_values(tmp_path: Path) -> None:
    """NULL AF values in the variant table (annotator produced no data) → None."""
    db = tmp_path / "oc.sqlite"
    _write_oc_sqlite(db, [
        {"chrom": "chr1", "pos": 100, "ref": "A", "alt": "G"},
        # no AF fields set → all columns will be NULL
    ])
    data = parse_oc_output(db)
    row = data[("chr1", 100, "A", "G")]
    assert row["gnomad4"] is None
    assert row["alfa"] is None
    assert row["thousandgenomes"] is None


def test_parse_oc_output_adds_chr_prefix(tmp_path: Path) -> None:
    """Chromosomes stored without 'chr' prefix are normalised."""
    db = tmp_path / "oc.sqlite"
    _write_oc_sqlite(db, [
        {"chrom": "7", "pos": 140453136, "ref": "A", "alt": "T",
         "gnomad4_af_nfe": 0.001},
    ])
    data = parse_oc_output(db)
    assert ("chr7", 140453136, "A", "T") in data
    assert data[("chr7", 140453136, "A", "T")]["gnomad4"] == pytest.approx(0.001)


def test_parse_oc_output_column_missing(tmp_path: Path) -> None:
    """Expected AF column absent from variant table → role AF is None."""
    import sqlite3
    db = tmp_path / "oc.sqlite"
    with sqlite3.connect(db) as conn:
        # variant table with gnomad4__af_exome instead of the expected gnomad4__af_nfe
        conn.execute("""
            CREATE TABLE variant (
                "base__uid" INTEGER PRIMARY KEY,
                "base__chrom" TEXT, "base__pos" INTEGER,
                "base__ref_base" TEXT, "base__alt_base" TEXT,
                "original_input__chrom" TEXT, "original_input__pos" INTEGER,
                "original_input__ref_base" TEXT, "original_input__alt_base" TEXT,
                "gnomad4__af_exome" REAL
            )
        """)
        conn.execute(
            "INSERT INTO variant VALUES (1,'chr1',100,'A','G','chr1',100,'A','G',0.002)"
        )

    data = parse_oc_output(db)
    # gnomad4__af_nfe absent → NULL → None
    assert data[("chr1", 100, "A", "G")]["gnomad4"] is None


def test_parse_oc_output_indel_key_uses_original_input(tmp_path: Path) -> None:
    """OC normalises indels (strips anchor base, uses '-'), but we key on
    original_input__ columns so the atlas VCF representation matches."""
    db = tmp_path / "oc.sqlite"
    # Simulate a 1-base deletion: atlas sent CT→C at pos 61549669;
    # OC normalised to T→- at pos 61549670 in base__ columns.
    import sqlite3
    with sqlite3.connect(db) as conn:
        conn.execute("""
            CREATE TABLE variant (
                "base__uid" INTEGER PRIMARY KEY,
                "base__chrom" TEXT, "base__pos" INTEGER,
                "base__ref_base" TEXT, "base__alt_base" TEXT,
                "original_input__chrom" TEXT, "original_input__pos" INTEGER,
                "original_input__ref_base" TEXT, "original_input__alt_base" TEXT,
                "gnomad4__af_nfe" REAL
            )
        """)
        conn.execute(
            "INSERT INTO variant VALUES "
            "(1,'chr14',61549670,'T','-','chr14',61549669,'CT','C',0.003)"
        )

    data = parse_oc_output(db)
    # Key should use the original VCF representation, not OC's normalised form
    assert ("chr14", 61549669, "CT", "C") in data
    assert ("chr14", 61549670, "T", "-") not in data
    assert data[("chr14", 61549669, "CT", "C")]["gnomad4"] == pytest.approx(0.003)


# ---------------------------------------------------------------------------
# classify_variants
# ---------------------------------------------------------------------------

def _make_oc(key: tuple, **afs) -> dict:
    roles = ["gnomad4", "alfa", "regeneron", "aou", "esp6500", "thousandgenomes"]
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


def _write_ancestry_oc_sqlite(path: Path, rows: list[dict]) -> None:
    """OC database with gnomAD/ESP/AoU per-ancestry columns, as OC really emits."""
    import sqlite3
    cols = [
        "gnomad4__af_afr", "gnomad4__af_amr", "gnomad4__af_asj", "gnomad4__af_eas",
        "gnomad4__af_fin", "gnomad4__af_mid", "gnomad4__af_nfe", "gnomad4__af_rem",
        "gnomad4__af_sas", "gnomad4__af_ami", "gnomad4__af",
        "esp6500__aa_pop_af", "esp6500__ea_pop_af",
        "allofus250k__gvs_afr_af", "allofus250k__gvs_amr_af",
        "allofus250k__gvs_eas_af", "allofus250k__gvs_eur_af",
        "allofus250k__gvs_oth_af", "allofus250k__gvs_sas_af",
        "allofus250k__gvs_mid_af", "allofus250k__gvs_max_af",
        "alfa__total_freq", "regeneron__ALL_AF", "thousandgenomes__af",
    ]
    with sqlite3.connect(path) as conn:
        conn.execute(
            'CREATE TABLE variant ("original_input__chrom" TEXT, '
            '"original_input__pos" INTEGER, "original_input__ref_base" TEXT, '
            '"original_input__alt_base" TEXT, '
            + ", ".join(f'"{c}" REAL' for c in cols) + ")"
        )
        for row in rows:
            conn.execute(
                f"INSERT INTO variant VALUES ({','.join('?' * (4 + len(cols)))})",
                (row["chrom"], row["pos"], row["ref"], row["alt"],
                 *(row.get(c) for c in cols)),
            )


def test_parse_oc_takes_max_across_ancestry_groups(tmp_path: Path) -> None:
    """A role's AF is the highest of its ancestry columns, not one group's."""
    db = tmp_path / "oc.sqlite"
    _write_ancestry_oc_sqlite(db, [
        {"chrom": "chr1", "pos": 100, "ref": "A", "alt": "G",
         "gnomad4__af_nfe": 0.0, "gnomad4__af_sas": 0.003, "gnomad4__af_afr": 0.0001,
         "esp6500__ea_pop_af": 0.0, "esp6500__aa_pop_af": 0.002},
    ])
    afs = parse_oc_output(db)[("chr1", 100, "A", "G")]
    assert afs["gnomad4"] == pytest.approx(0.003)
    assert afs["esp6500"] == pytest.approx(0.002)


def test_parse_oc_all_null_ancestry_columns_yield_none(tmp_path: Path) -> None:
    """MAX() over columns that are all NULL must stay None, not become -1."""
    db = tmp_path / "oc.sqlite"
    _write_ancestry_oc_sqlite(db, [
        {"chrom": "chr1", "pos": 100, "ref": "A", "alt": "G", "alfa__total_freq": 0.01},
    ])
    afs = parse_oc_output(db)[("chr1", 100, "A", "G")]
    assert afs["gnomad4"] is None
    assert afs["esp6500"] is None
    assert afs["aou"] is None
    assert afs["alfa"] == pytest.approx(0.01)


def test_parse_oc_ignores_small_cohort_columns(tmp_path: Path) -> None:
    """Bottleneck groups are excluded: one carrier there already clears 0.0004.

    gnomad4__af_ami (Amish, n~450) and allofus250k__gvs_mid_af cannot express
    an AF below the threshold at all, so including them would reinstate the
    presence rule this filter just removed.  allofus250k__gvs_max_af is AoU's
    own maximum and includes gvs_mid_af, so it is excluded too.
    """
    db = tmp_path / "oc.sqlite"
    _write_ancestry_oc_sqlite(db, [
        {"chrom": "chr1", "pos": 100, "ref": "A", "alt": "G",
         "gnomad4__af_ami": 0.002, "gnomad4__af_nfe": 0.0,
         "allofus250k__gvs_mid_af": 0.002, "allofus250k__gvs_max_af": 0.002,
         "allofus250k__gvs_eur_af": 0.0},
    ])
    afs = parse_oc_output(db)[("chr1", 100, "A", "G")]
    assert afs["gnomad4"] == pytest.approx(0.0)
    assert afs["aou"] == pytest.approx(0.0)


def test_classify_removes_variant_common_in_one_non_european_ancestry() -> None:
    """The bug this replaced: gnomAD was read on af_nfe only.

    A variant at 0.3% in South Asians and absent in Europeans cleared the old
    af_nfe check, and pooled AF would not catch it either (~0.00015 once
    divided by the SAS share of the cohort).
    """
    row = _row("chr1", 100, "A", "G")
    oc = _make_oc(("chr1", 100, "A", "G"), gnomad4=0.003)
    retained, stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 0
    assert stats.removed_freq_gnomad4 == 1


def test_classify_removes_1000g_above_threshold() -> None:
    row = _row("chr1", 200, "C", "T")
    oc = _make_oc(("chr1", 200, "C", "T"), thousandgenomes=0.01)
    retained, stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 0
    assert stats.removed_freq_1000g == 1


def test_classify_keeps_1000g_below_threshold() -> None:
    """1000G is held to af_threshold like every other database.

    It used to be removed on any AF > 0.  1000G phase 3 is 2504 samples /
    5008 haplotypes, so its smallest non-zero AF (~0.0002) is below the
    0.0004 every other database must clear — the presence rule removed
    single-carrier observations that gnomAD, with ~800k samples, calls rare.
    """
    row = _row("chr1", 200, "C", "T")
    oc = _make_oc(("chr1", 200, "C", "T"), thousandgenomes=0.0002)
    retained, stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 1
    assert stats.removed_freq_1000g == 0


def test_classify_removes_high_aou() -> None:
    row = _row("chr1", 200, "C", "T")
    oc = _make_oc(("chr1", 200, "C", "T"), aou=0.001)
    retained, stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 0
    assert stats.removed_freq_aou == 1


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
    oc.update(_make_oc(("chr1", 200, "C", "T"), thousandgenomes=0.01))
    _retained, stats = classify_variants(rows, oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert stats.total_input == 3
    assert stats.total_retained == 1
    assert stats.total_removed == 2


def test_classify_af_exactly_at_threshold_is_kept() -> None:
    """AF == threshold is not strictly > threshold, so should be retained."""
    row = _row("chr1", 400, "A", "C")
    oc = _make_oc(("chr1", 400, "A", "C"), gnomad4=0.0004)
    retained, _stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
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
    """1000G AF = 0.0 is not germline (the check is AF > af_threshold)."""
    row = _row("chr1", 500, "A", "T")
    oc = _make_oc(("chr1", 500, "A", "T"), thousandgenomes=0.0)
    retained, stats = classify_variants([row], oc_data=oc, hotspots=frozenset(),
                                        pon_gdc=frozenset(), pon_gatk=frozenset())
    assert len(retained) == 1
    assert stats.removed_freq_1000g == 0
