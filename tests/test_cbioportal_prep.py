"""Tests for the shared cBioPortal download/parse module (CMA-82).

Everything here is offline: the HTTP calls in scripts/cbioportal_download.py
are not exercised (same convention as test_cbioportal_panel_beds.py's network
half). What matters most is the NCBI_Build split -- prad_p1000's own data
mixes GRCh37/GRCh38/unset per row (see cbioportal_prep's module docstring),
so getting that routing wrong silently double-lifts or silently drops real
variants -- and the liftover BED pack/unpack round trip, since a transposed
field there shifts every position by one column without failing anywhere
downstream.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from cancer_mutation_atlas.cbioportal_prep import (
    map_oncotree_from_clinical,
    mutation_record_to_maf_row,
    normalize_contig,
    pack_liftover_bed,
    read_data_clinical_sample,
    read_data_mutations,
    split_by_build,
    unpack_liftover_bed,
    write_data_clinical_sample,
    write_data_mutations,
)

# --- normalize_contig --------------------------------------------------------


@pytest.mark.parametrize("raw,expected", [
    ("1", "chr1"),
    ("chr1", "chr1"),
    ("X", "chrX"),
    ("23", "chrX"),      # cBioPortal's Entrez-style numeral for X
    ("24", "chrY"),      # ... and Y
    ("MT", "chrM"),
    ("GL000009.2", None),  # unplaced scaffold: not canonical
])
def test_normalize_contig(raw, expected):
    assert normalize_contig(raw) == expected


# --- mutation_record_to_maf_row ---------------------------------------------


def _mutation_record(**overrides) -> dict:
    base = {
        "sampleId": "S1",
        "entrezGeneId": 175,
        "gene": {"hugoGeneSymbol": "AGA"},
        "startPosition": 100,
        "endPosition": 100,
        "referenceAllele": "C",
        "variantAllele": "A",
        "ncbiBuild": "GRCh37",
        "variantType": "SNP",
        "chr": "4",
        "tumorAltCount": 4,
        "tumorRefCount": 52,
    }
    base.update(overrides)
    return base


def test_mutation_record_to_maf_row_snp():
    row = mutation_record_to_maf_row(_mutation_record())
    assert row["Chromosome"] == "4"           # no 'chr' prefix: real MAF convention
    assert row["Tumor_Sample_Barcode"] == "S1"
    assert row["Reference_Allele"] == "C"
    assert row["Tumor_Seq_Allele2"] == "A"
    assert row["t_ref_count"] == 52
    assert row["t_alt_count"] == 4
    assert row["t_depth"] == 56               # ref + alt: no independent total in the API


def test_mutation_record_to_maf_row_sex_chrom_numeral():
    """cBioPortal's 'chr': '23'/'24' resolve to X/Y text, like a real MAF."""
    assert mutation_record_to_maf_row(_mutation_record(chr="23"))["Chromosome"] == "X"
    assert mutation_record_to_maf_row(_mutation_record(chr="24"))["Chromosome"] == "Y"


def test_mutation_record_to_maf_row_deletion_dash_convention():
    """MAF '-'-encoded deletion passes through unchanged (anchor_maf_indel
    handles it downstream, same as a real GDC/GENIE MAF)."""
    row = mutation_record_to_maf_row(_mutation_record(
        referenceAllele="TT", variantAllele="-", variantType="DEL",
    ))
    assert row["Reference_Allele"] == "TT"
    assert row["Tumor_Seq_Allele2"] == "-"


def test_mutation_record_to_maf_row_missing_depth():
    row = mutation_record_to_maf_row(_mutation_record(tumorAltCount=None, tumorRefCount=None))
    assert row["t_alt_count"] == ""
    assert row["t_ref_count"] == ""
    assert row["t_depth"] == ""


# --- round trip through the reconstructed files -----------------------------


def test_write_read_data_mutations_round_trip(tmp_path: Path):
    rows = [
        mutation_record_to_maf_row(_mutation_record(sampleId="S1", startPosition=100)),
        mutation_record_to_maf_row(_mutation_record(
            sampleId="S2", startPosition=200, ncbiBuild="GRCh38", chr="11",
        )),
        mutation_record_to_maf_row(_mutation_record(
            sampleId="S3", startPosition=300, ncbiBuild="NA",
        )),
    ]
    path = tmp_path / "data_mutations.txt"
    write_data_mutations(rows, path)

    df = read_data_mutations(path)
    assert list(df.columns) == [
        "contig", "start", "ref", "alt", "sample",
        "alt_depth", "total_depth", "ncbi_build",
    ]
    assert len(df) == 3
    assert df.loc[df["sample"] == "S1", "contig"].iloc[0] == "chr4"
    assert df.loc[df["sample"] == "S2", "contig"].iloc[0] == "chr11"


def test_split_by_build():
    df = pd.DataFrame({
        "contig": ["chr1", "chr2", "chr3"],
        "start": [1, 2, 3],
        "ref": ["A", "A", "A"],
        "alt": ["T", "T", "T"],
        "sample": ["S1", "S2", "S3"],
        "alt_depth": [5, 5, 5],
        "total_depth": [10, 10, 10],
        "ncbi_build": ["GRCh37", "GRCh38", "NA"],
    })
    hg19, hg38, n_unknown = split_by_build(df)
    assert list(hg19["sample"]) == ["S1"]
    assert list(hg38["sample"]) == ["S2"]
    assert n_unknown == 1
    # ncbi_build is consumed by the split -- callers don't need it downstream.
    assert "ncbi_build" not in hg19.columns
    assert "ncbi_build" not in hg38.columns


def test_split_by_build_recognises_hg19_hg38_aliases():
    """Not every source spells the build 'GRCh37'/'GRCh38' (see AACR_genie's
    'hg19' MAFs); both spellings must route the same way."""
    df = pd.DataFrame({
        "contig": ["chr1", "chr2"], "start": [1, 2], "ref": ["A", "A"],
        "alt": ["T", "T"], "sample": ["S1", "S2"],
        "alt_depth": [5, 5], "total_depth": [10, 10],
        "ncbi_build": ["hg19", "hg38"],
    })
    hg19, hg38, n_unknown = split_by_build(df)
    assert len(hg19) == 1 and len(hg38) == 1 and n_unknown == 0


# --- liftover BED pack/unpack round trip ------------------------------------


def test_pack_unpack_liftover_bed_round_trip():
    df = pd.DataFrame({
        "contig": ["chr1", "chr2"],
        "start": [1000, 2000],       # 1-based
        "ref": ["A", "TT"],
        "alt": ["G", "-"],           # includes a MAF-dash deletion
        "sample": ["S1", "S2"],
        "alt_depth": pd.array([5, pd.NA], dtype="Int64"),
        "total_depth": pd.array([10, pd.NA], dtype="Int64"),
    })
    bed = pack_liftover_bed(df)
    assert list(bed.columns) == ["chrom", "start0", "end", "name"]
    # BED is 0-based half-open: start0 = start - 1, end = start.
    assert bed.loc[0, "start0"] == 999
    assert bed.loc[0, "end"] == 1000
    assert bed.loc[1, "name"] == "TT|-|S2||"   # missing depths -> empty fields

    # Simulate liftOver output: same 4 columns, unheadered, positions possibly
    # shifted -- here identity, since only the pack/unpack contract is under test.
    lifted = bed.rename(columns={"chrom": "contig"})
    back = unpack_liftover_bed(lifted)

    assert list(back.columns) == [
        "contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth",
    ]
    assert back["start"].tolist() == [1000, 2000]
    assert back["ref"].tolist() == ["A", "TT"]
    assert back["alt"].tolist() == ["G", "-"]
    assert back["alt_depth"].tolist() == ["5", ""]


# --- clinical sample round trip ---------------------------------------------


def test_write_read_data_clinical_sample_round_trip(tmp_path: Path):
    rows = [
        {"SAMPLE_ID": "S1", "PATIENT_ID": "P1", "ONCOTREE_CODE": "PRAD"},
        {"SAMPLE_ID": "S2", "PATIENT_ID": "P2", "ONCOTREE_CODE": ""},
    ]
    path = tmp_path / "data_clinical_sample.txt"
    write_data_clinical_sample(rows, path)

    # The '#'-commented header block is real cBioPortal shape and must be
    # tolerated by comment="#" readers the same way AACR_genie's is.
    text = path.read_text()
    assert text.startswith("#SAMPLE_ID\n#PATIENT_ID\n#ONCOTREE_CODE\n")

    df = read_data_clinical_sample(path)
    assert list(df.columns) == ["sample", "patient", "oncotree"]
    assert df["sample"].tolist() == ["S1", "S2"]
    assert df["patient"].tolist() == ["P1", "P2"]


def test_read_data_clinical_sample_missing_column_errors(tmp_path: Path):
    path = tmp_path / "bad.txt"
    path.write_text("SAMPLE_ID\tPATIENT_ID\nS1\tP1\n")  # no ONCOTREE_CODE
    with pytest.raises(ValueError, match="ONCOTREE_CODE"):
        read_data_clinical_sample(path)


def test_write_clinical_sample_preserves_requested_attributes(tmp_path: Path):
    path = tmp_path / "clinical.txt"
    write_data_clinical_sample([{
        "SAMPLE_ID": "S1", "PATIENT_ID": "P1", "ONCOTREE_CODE": "",
        "WHO_2016": "MDS-EB1", "MDS_TYPE": "s_t_MDS",
    }], path)
    df = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    assert df.loc[0, "WHO_2016"] == "MDS-EB1"
    assert df.loc[0, "MDS_TYPE"] == "s_t_MDS"


def test_map_oncotree_from_clinical_uses_context_and_blank_as_exact_key():
    clinical = pd.DataFrame({
        "SAMPLE_ID": ["S1", "S2", "S3"],
        "WHO_2016": ["MDS-EB1"] * 3,
        "MDS_TYPE": ["primary", "s_t_MDS", None],
    })
    mapping = pd.DataFrame({
        "WHO_2016": ["MDS-EB1"] * 3,
        "MDS_TYPE": ["primary", "s_t_MDS", None],
        "oncotree_code": ["MDSEB1", "TMDS", "MDSEB1"],
    })
    got = map_oncotree_from_clinical(
        clinical, mapping, diagnosis_col="WHO_2016", context_col="MDS_TYPE",
    )
    assert got.tolist() == ["MDSEB1", "TMDS", "MDSEB1"]


def test_map_oncotree_from_clinical_errors_on_unreviewed_combination():
    clinical = pd.DataFrame({
        "SAMPLE_ID": ["S1"], "WHO_2016": ["new subtype"], "MDS_TYPE": ["primary"],
    })
    mapping = pd.DataFrame({
        "WHO_2016": ["MDS-EB1"], "MDS_TYPE": ["primary"], "oncotree_code": ["MDSEB1"],
    })
    with pytest.raises(ValueError, match="S1.*new subtype"):
        map_oncotree_from_clinical(
            clinical, mapping, diagnosis_col="WHO_2016", context_col="MDS_TYPE",
        )
