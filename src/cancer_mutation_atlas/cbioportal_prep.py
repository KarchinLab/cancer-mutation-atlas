"""Shared parsing for cBioPortal-sourced studies (CMA-82 and the studies queued
behind it -- CMA-69's "study_prep" consolidation, cBioPortal edition).

cBioPortal's public REST API (not the datahub tarball -- see
``scripts/cbioportal_download.py`` for why) returns mutation and clinical-sample
data as JSON, not as the ``data_mutations.txt`` / ``data_clinical_sample.txt``
files the datahub tarball would contain.  The download script reconstructs both
files in their real, MAF-shaped form (same column names a tarball checkout
would have) so that this module -- and every ``.smk`` mutations rule that reads
its output -- is oblivious to which mechanism fetched the bytes.  "The existing
MAF handling is the reference" (CMA-82) holds literally: a GDC MAF and a
reconstructed cBioPortal MAF share column names and the same ``-``-encoded
indel convention (confirmed against prad_p1000's live data), so
``ref_validation.anchor_maf_indel`` handles both without modification.

What is genuinely different from the GDC studies, and the reason this isn't
just another copy of ``tcga_mutations``: cBioPortal mutation records carry a
**per-row** ``NCBI_Build``, not a per-file/per-study one.  prad_p1000's own
data mixes them -- of 61,495 rows, 61,441 are GRCh37, 52 are GRCh38, and 2 are
unset -- so "cBioPortal studies are commonly hg19 and would need liftover"
(CMA-82) is only true of *most* rows, never assume it of all of them.
:func:`split_by_build` buckets rows so the hg19 ones can be lifted and the
hg38 ones passed through unchanged; unrecognised builds are dropped and
counted rather than guessed at.
"""

from __future__ import annotations

from pathlib import Path
from typing import cast

import pandas as pd

# Contigs kept in every output; anything else (unplaced/alt/decoy scaffolds)
# is dropped and should be counted by the caller.  Mirrors CANONICAL in
# scripts/fetch_cbioportal_panel_beds.py (kept separate: that module has no
# `requests` dependency and this one must stay importable without it too).
CANONICAL_CONTIGS = frozenset([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"])

#: cBioPortal's mutation JSON uses Entrez-style numeric chromosome names for
#: the sex chromosomes ("23"/"24") rather than MAF's "X"/"Y" text.  Only
#: applied to the two-character numeral; every other value passes through.
_CHR_ALIASES = {"23": "X", "24": "Y", "MT": "M"}

#: NCBI_Build strings this module recognises, and the assembly bucket they
#: belong to.  Anything else (including cBioPortal's own "NA") is "unknown".
_BUILD_BUCKETS = {
    "GRCh37": "hg19", "hg19": "hg19",
    "GRCh38": "hg38", "hg38": "hg38",
}

#: Column order for the reconstructed data_mutations.txt -- real MAF column
#: names, so the file is indistinguishable downstream from one out of the
#: datahub tarball.  t_depth is t_ref_count + t_alt_count: cBioPortal's API
#: exposes only the two counts, not an independent total-depth field, so this
#: is the same approximation every consumer of cBioPortal mutation data makes.
MAF_COLUMNS = [
    "Hugo_Symbol", "Entrez_Gene_Id", "Chromosome", "Start_Position", "End_Position",
    "Reference_Allele", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "NCBI_Build",
    "Variant_Type", "t_ref_count", "t_alt_count", "t_depth",
]

#: Column order for the reconstructed data_clinical_sample.txt.  Real
#: cBioPortal exports carry many more clinical attributes; only the three the
#: atlas actually consumes are reconstructed (CMA-82 scope).
CLINICAL_SAMPLE_COLUMNS = ["SAMPLE_ID", "PATIENT_ID", "ONCOTREE_CODE"]


def normalize_contig(raw: str) -> str | None:
    """cBioPortal/MAF contig name -> UCSC 'chr' form, or None if not canonical.

    Mirrors ``vcf._normalize_contig`` (prepend 'chr') plus the sex-chromosome
    and mitochondrial aliasing ``fetch_cbioportal_panel_beds._normalise_contig``
    also needs -- three independent copies of ~5 lines rather than a shared
    import, so each stays importable without the other's dependencies
    (this module has none; that script needs none of pandas' I/O).
    """
    raw = raw.strip()
    raw = _CHR_ALIASES.get(raw, raw)
    contig = raw if raw.startswith("chr") else f"chr{raw}"
    if contig == "chrMT":
        contig = "chrM"
    return contig if contig in CANONICAL_CONTIGS else None


def mutation_record_to_maf_row(m: dict) -> dict:
    """One cBioPortal ``/mutations/fetch`` JSON record -> one real-MAF-shaped row.

    Chromosome is written *without* the 'chr' prefix (GDC MAF convention;
    added back downstream, same as ``tcga_mutations``/``fm_mutations``) but
    *with* X/Y/MT resolved to text, since a real MAF never carries "23"/"24".
    Ref/alt pass through cBioPortal's own MAF-style '-' indel encoding
    unchanged (confirmed on prad_p1000: a Frame_Shift_Del row has
    ``referenceAllele="T", variantAllele="-"``, the identical convention GDC
    MAFs use), so ``ref_validation.anchor_maf_indel`` needs no cBioPortal
    special-case.
    """
    chrom = m["chr"]
    chrom = _CHR_ALIASES.get(chrom, chrom)
    ref_count = m.get("tumorRefCount")
    alt_count = m.get("tumorAltCount")
    total = (
        ref_count + alt_count
        if ref_count is not None and alt_count is not None
        else None
    )
    return {
        "Hugo_Symbol": (m.get("gene") or {}).get("hugoGeneSymbol", ""),
        "Entrez_Gene_Id": m.get("entrezGeneId", ""),
        "Chromosome": chrom,
        "Start_Position": m["startPosition"],
        "End_Position": m["endPosition"],
        "Reference_Allele": m["referenceAllele"],
        "Tumor_Seq_Allele2": m["variantAllele"],
        "Tumor_Sample_Barcode": m["sampleId"],
        "NCBI_Build": m.get("ncbiBuild", ""),
        "Variant_Type": m.get("variantType", ""),
        "t_ref_count": ref_count if ref_count is not None else "",
        "t_alt_count": alt_count if alt_count is not None else "",
        "t_depth": total if total is not None else "",
    }


def write_data_mutations(rows: list[dict], path: Path) -> None:
    """Write reconstructed mutation rows as a real-MAF-shaped TSV."""
    pd.DataFrame(rows, columns=MAF_COLUMNS).to_csv(path, sep="\t", index=False)


def write_data_clinical_sample(rows: list[dict], path: Path) -> None:
    """Write reconstructed clinical-sample rows as a cBioPortal-shaped TSV.

    Real cBioPortal exports prefix a 4-line column-metadata block with '#',
    which every reader in this codebase already tolerates
    (``pd.read_csv(..., comment="#")``, e.g. ``genie_samples``).  Written here
    too so a reconstructed file is indistinguishable from a tarball one."""
    columns = list(CLINICAL_SAMPLE_COLUMNS)
    if rows:
        columns.extend(c for c in rows[0] if c not in columns)
    with open(path, "w") as f:
        f.writelines(f"#{col}\n" for col in columns)
        f.write("\t".join(columns) + "\n")
        f.writelines(
            "\t".join(str(row.get(c, "")) for c in columns) + "\n" for row in rows
        )


def read_data_clinical_sample(path: Path) -> pd.DataFrame:
    """Read a (real or reconstructed) data_clinical_sample.txt.

    Returns columns [sample, patient, oncotree]; raises if any of
    SAMPLE_ID/PATIENT_ID/ONCOTREE_CODE is missing, so a study whose clinical
    file doesn't carry ONCOTREE_CODE directly fails loudly here rather than
    writing a samples.tsv collation will silently mishandle."""
    df = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    missing = [c for c in CLINICAL_SAMPLE_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing required column(s) {missing}")
    return pd.DataFrame({
        "sample": df["SAMPLE_ID"],
        "patient": df["PATIENT_ID"],
        "oncotree": df["ONCOTREE_CODE"],
    })


def map_oncotree_from_clinical(
    clinical: pd.DataFrame, mapping: pd.DataFrame,
    *, diagnosis_col: str, context_col: str,
) -> pd.Series:
    """Resolve reviewed diagnosis/context mappings, failing on any gap.

    Blank context is a real reviewed key, not a wildcard. This matters for
    therapy-related MDS, where the same WHO label intentionally maps to a
    different OncoTree code when ``MDS_TYPE`` is ``s_t_MDS``.
    """
    required_clinical = {"SAMPLE_ID", diagnosis_col, context_col}
    required_mapping = {diagnosis_col, context_col, "oncotree_code"}
    if missing := required_clinical - set(clinical):
        raise ValueError(f"clinical data missing required column(s): {sorted(missing)}")
    if missing := required_mapping - set(mapping):
        raise ValueError(f"OncoTree mapping missing required column(s): {sorted(missing)}")

    keys = [diagnosis_col, context_col]
    clinical_keys = clinical[keys].fillna("").apply(lambda c: c.str.strip())
    mapping = mapping.copy()
    mapping[keys] = mapping[keys].fillna("").apply(lambda c: c.str.strip())
    if mapping.duplicated(keys).any():
        dupes = mapping.loc[mapping.duplicated(keys, keep=False), keys]
        raise ValueError(f"duplicate OncoTree mapping keys:\n{dupes.to_string(index=False)}")

    resolved = clinical_keys.merge(mapping, on=keys, how="left", validate="many_to_one")
    missing_mask = resolved["oncotree_code"].fillna("").str.strip().eq("")
    if missing_mask.any():
        unresolved = pd.concat(
            [clinical.loc[missing_mask, ["SAMPLE_ID"]].reset_index(drop=True),
             clinical_keys.loc[missing_mask].reset_index(drop=True)], axis=1,
        ).drop_duplicates()
        raise ValueError(
            "unresolved clinical OncoTree mapping(s):\n"
            + unresolved.to_string(index=False)
        )
    return cast(pd.Series, resolved["oncotree_code"].reset_index(drop=True))


def read_data_mutations(path: Path) -> pd.DataFrame:
    """Read a (real or reconstructed) data_mutations.txt into normalised columns.

    Returns [contig, start, ref, alt, sample, alt_depth, total_depth,
    ncbi_build], with contig 'chr'-prefixed (GDC MAF convention: the source
    file has no prefix) and non-canonical-contig rows dropped.  Depths are
    nullable (``Int64``) so a row with no t_alt_count/t_depth survives as an
    empty field rather than "nan", matching ``read_mutations``'s expectation.
    """
    df = pd.read_csv(path, sep="\t", dtype=str)
    contig = df["Chromosome"].apply(normalize_contig)
    df = df.assign(_contig=contig)
    df = df[df["_contig"].notna()]

    def _to_int64(col: str) -> pd.Series:
        return cast(pd.Series, pd.to_numeric(df[col], errors="coerce")).astype("Int64")

    out = pd.DataFrame({
        "contig": df["_contig"],
        "start": _to_int64("Start_Position"),
        "ref": df["Reference_Allele"],
        "alt": df["Tumor_Seq_Allele2"],
        "sample": df["Tumor_Sample_Barcode"],
        "alt_depth": _to_int64("t_alt_count"),
        "total_depth": _to_int64("t_depth"),
        "ncbi_build": df["NCBI_Build"],
    })
    return out.reset_index(drop=True)


def split_by_build(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, int]:
    """Bucket mutation rows by assembly; drop rows with an unrecognised build.

    Returns (hg19_rows, hg38_rows, n_dropped_unknown_build). Both returned
    frames keep the ``ncbi_build`` column dropped -- callers no longer need it
    once the split has happened."""
    bucket = cast(pd.Series, df["ncbi_build"].map(_BUILD_BUCKETS.get))
    hg19 = df.loc[bucket == "hg19"].drop(columns=["ncbi_build"]).reset_index(drop=True)
    hg38 = df.loc[bucket == "hg38"].drop(columns=["ncbi_build"]).reset_index(drop=True)
    n_unknown = int(bucket.isna().sum())
    return hg19, hg38, n_unknown


def pack_liftover_bed(df: pd.DataFrame) -> pd.DataFrame:
    """Mutation rows -> 0-based BED4 for UCSC liftOver.

    Non-coordinate fields ride through in the BED name column (col 4) so
    liftOver doesn't try to interpret them as typed BED fields -- the same
    packing ``genie_mutations_hg19`` uses for AACR_genie's hg19 MAF calls.
    ``start`` is the 1-based MAF/VCF position; ``start0`` is one less."""
    alt_depth = df["alt_depth"].astype("string").fillna("")
    total_depth = df["total_depth"].astype("string").fillna("")
    return pd.DataFrame({
        "chrom": df["contig"],
        "start0": df["start"].astype(int) - 1,
        "end": df["start"].astype(int),
        "name": (
            df["ref"] + "|" + df["alt"] + "|" + df["sample"] + "|"
            + alt_depth + "|" + total_depth
        ),
    })


def unpack_liftover_bed(bed: pd.DataFrame) -> pd.DataFrame:
    """Inverse of :func:`pack_liftover_bed`, applied to a lifted BED4.

    ``bed`` has columns [contig, start0, end, name] (liftOver's output order,
    unheadered). Returns [contig, start, ref, alt, sample, alt_depth,
    total_depth] with start back to 1-based -- mirrors ``genie_mutations_tsv``."""
    out = bed.copy()
    out[["ref", "alt", "sample", "alt_depth", "total_depth"]] = (
        out["name"].str.split("|", expand=True)
    )
    out["start"] = out["start0"] + 1
    return cast(
        pd.DataFrame,
        out[["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]],
    )
