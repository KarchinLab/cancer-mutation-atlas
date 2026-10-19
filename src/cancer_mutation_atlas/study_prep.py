"""Shared GDC MAF ingestion; coverage, samples and prep ledgers remain study-owned.

Filter each file before unioning aliquots. Replicates of a tumour sample collapse
here; distinct samples of a patient collapse later in collation. Header-only
MAFs are valid zero-call results, while missing or unparseable files are warnings
and do not remove samples from the denominator.
"""

from __future__ import annotations

import json
import sys
from collections.abc import Collection
from dataclasses import dataclass
from pathlib import Path
from typing import cast

import pandas as pd

from .artifact_filter import dedupe_case_variants, gdc_sample_ids, min_alt_depth_mask
from .studies._spec import StudySpec

MAF_COLUMNS = {
    "Chromosome": "contig",
    "Start_Position": "start",
    "Reference_Allele": "ref",
    "Tumor_Seq_Allele2": "alt",
    "t_alt_count": "alt_depth",
    "t_depth": "total_depth",
}
OUTPUT_COLUMNS = ["contig", "start", "ref", "alt", "sample", "alt_depth", "total_depth"]
GERMLINE_FLAGS = ["gdc_pon", "common_in_gnomAD"]


@dataclass(frozen=True)
class MafPrepSpec:
    """Source layout and legacy output conventions, alongside registry policy.

    Policy owns depth filtering, source QC and aliquot handling. These options
    only describe source selection, formatting and existing drop-count schemas.
    """

    study: StudySpec
    unique_files: bool = False
    sort_files: bool = False
    data_type: str | None = None
    prefix_contigs: bool = True
    nullable_depths: bool = False
    file_counts: str = "none"
    dedup_count_key: str = "variants_deduped"


def prepare_maf(
    spec: MafPrepSpec,
    *,
    metadata: str | Path,
    data_dir: str | Path,
    mutations: str | Path,
    drop_counts: str | Path,
    min_tumor_ad: int,
    samples: str | Path | None = None,
    exclude_files: Collection[str] | None = None,
) -> None:
    """Read selected MAFs, filter, deduplicate and write TSV plus drop counts.

    FM charges flagged shallow rows to source QC first and keeps the first
    duplicate from its single-file source. Merge-all studies choose the best
    supported duplicate using the same ranking as patient collation.
    ``exclude_files`` names MAF file_ids never to open (TCGA: MAFs called from a
    BAM on a capture design with no BED, or not on their case's largest coverage
    panel); their count is recorded when given.
    """
    policy = spec.study.policy
    policy.validate(spec.study.name)
    if policy.source_qc_filter not in {"none", "gdc_filter_flags"}:
        raise ValueError("MAF preparation does not support this source QC policy")
    if policy.artifact_filter != "none":
        raise ValueError("MAF preparation does not support cohort artifact filtering")
    label = f"{spec.study.name.lower()}_mutations"
    meta = pd.read_csv(metadata)
    if spec.data_type is not None:
        meta = cast(pd.DataFrame, meta[meta["data_type"] == spec.data_type]).copy()
        if meta.empty:
            raise ValueError(
                f"No {spec.data_type!r} rows found in {metadata} - check data_type values"
            )
    # ALCHEMIST historically removes duplicate file records before sample IDs;
    # TCGA does so after selecting the samples with usable capture designs.
    if spec.unique_files and samples is None:
        meta = meta.drop_duplicates(subset="file_id")
    n_excluded = 0
    if exclude_files is not None:
        drop = meta["file_id"].isin(list(exclude_files))
        n_excluded = int(meta.loc[drop, "file_id"].nunique())
        meta = cast(pd.DataFrame, meta[~drop]).copy()
    meta["cma_sample"], _ = gdc_sample_ids(meta)
    if samples is not None:
        kept = list(pd.read_csv(samples, sep="\t")["sample"])
        meta = cast(pd.DataFrame, meta[meta["cma_sample"].isin(kept)])
        if spec.unique_files:
            meta = meta.drop_duplicates(subset="file_id")
    counts = {}
    if exclude_files is not None:
        counts["files_excluded"] = n_excluded
    if spec.file_counts == "replicates":
        counts.update(
            files_read=len(meta), extra_aliquot_mafs_merged=len(meta) - meta["cma_sample"].nunique()
        )
    elif spec.file_counts == "cases":
        counts.update(
            input_files=len(meta),
            input_cases=meta["submitter_id"].nunique(),
            cases_with_multiple_maf_combined=int((meta["submitter_id"].value_counts() > 1).sum()),
        )
    if spec.sort_files:
        meta = meta.sort_values(["submitter_id", "tumor_sample_barcode", "file_id"])
    counts.update(
        files_missing=0,
        files_error=0,
        files_no_variant_rows=0,
        variants_total_raw=0,
        dropped_low_depth=0,
    )
    source_qc = policy.source_qc_filter == "gdc_filter_flags"
    census: dict[str, int] = {}
    flagged = {flag: 0 for flag in GERMLINE_FLAGS}
    chunks = []
    for file_id, file_name, sample in meta[["file_id", "file_name", "cma_sample"]].itertuples(
        index=False, name=None
    ):
        path = Path(data_dir) / str(file_id) / str(file_name)
        if not path.exists():
            print(f"WARNING [{label}]: missing {path}", file=sys.stderr)
            counts["files_missing"] += 1
            continue
        try:
            chunk = pd.read_csv(
                path,
                sep="\t",
                comment="#",
                compression="gzip",
                usecols=list(MAF_COLUMNS) + (["GDC_FILTER"] if source_qc else []),
                dtype=str,
                low_memory=False,
            )
        except Exception as exc:  # noqa: BLE001 -- preserve per-file read-error accounting
            print(f"WARNING [{label}]: error reading {path}: {exc}", file=sys.stderr)
            counts["files_error"] += 1
            continue
        if chunk.empty:
            counts["files_no_variant_rows"] += 1
            continue
        counts["variants_total_raw"] += len(chunk)
        if source_qc:
            flags = chunk["GDC_FILTER"].fillna("").apply(lambda s: set(s.split(";")))
            for flag_set in flags:
                for flag in flag_set:
                    if flag:
                        census[flag] = census.get(flag, 0) + 1
            reasons = flags.apply(lambda s: next((f for f in GERMLINE_FLAGS if f in s), None))
            for flag in GERMLINE_FLAGS:
                flagged[flag] += int((reasons == flag).sum())
            chunk = cast(pd.DataFrame, chunk[reasons.isna()])
        chunk = chunk.rename(columns=MAF_COLUMNS)
        chunk["sample"] = sample
        if spec.nullable_depths:
            for col in ("alt_depth", "total_depth"):
                chunk[col] = pd.to_numeric(chunk[col], errors="coerce")
        if policy.min_tumor_ad:
            keep = min_alt_depth_mask(cast(pd.Series, chunk["alt_depth"]), min_tumor_ad)
            counts["dropped_low_depth"] += int((~keep).sum())
            chunk = cast(pd.DataFrame, chunk[keep])
        chunks.append(chunk)
    if not chunks:
        raise ValueError(
            f"No {spec.study.name} MAF files could be read — check that files are downloaded"
            f" into {data_dir}/<file_id>/<file_name>"
        )
    df = pd.concat(chunks, ignore_index=True)
    if spec.prefix_contigs:
        df["contig"] = df["contig"].apply(lambda c: c if str(c).startswith("chr") else f"chr{c}")
    counts["variants_before_dedup"] = len(df)
    if policy.aliquot_policy == "merge_all":
        df, n_dedup = dedupe_case_variants(df)
    else:
        before = len(df)
        df = df.drop_duplicates(subset=["contig", "start", "ref", "alt", "sample"])
        n_dedup = before - len(df)
    counts[spec.dedup_count_key] = n_dedup
    if spec.nullable_depths:
        for col in ("alt_depth", "total_depth"):
            df[col] = df[col].astype("Int64")
    df[OUTPUT_COLUMNS].to_csv(mutations, sep="\t", index=False)
    counts["variants_output"] = len(df)
    if source_qc:
        counts.update(
            gdc_filter_flag_census=dict(sorted(census.items(), key=lambda kv: -kv[1])),
            gdc_filter_flags_filtered_on=GERMLINE_FLAGS,
            fm_flagged_gdc_pon=flagged["gdc_pon"],
            fm_flagged_common_in_gnomad=flagged["common_in_gnomAD"],
        )
        unhandled = sorted(set(census) - set(GERMLINE_FLAGS))
        if unhandled:
            print(
                f"INFO [{label}]: GDC_FILTER flags present but not filtered on: "
                + ", ".join(f"{f}={census[f]:,}" for f in unhandled)
                + f". Filtered flags: {', '.join(GERMLINE_FLAGS)}. Full census in {drop_counts}.",
                file=sys.stderr,
            )
    Path(drop_counts).write_text(json.dumps(counts, indent=2) + "\n")
