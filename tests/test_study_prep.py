"""Exercise the four rule adapters without external reference/tool downloads."""

from __future__ import annotations

import gzip
import json
import textwrap
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from cancer_mutation_atlas.studies import STUDY_REGISTRY

STUDIES = ["TCGA", "FM", "CPTAC_open", "ALCHEMIST"]
RULES = Path(__file__).resolve().parents[1] / "workflow" / "rules"


def run_rule(study, root, rule_path=None, threshold=5):
    source = (rule_path or RULES / f"{study}.smk").read_text()
    start = source.index("    run:", source.index(f"rule {study.lower()}_mutations:"))
    end = source.index("\n\nrule ", start)
    body = textwrap.dedent(source[start + len("    run:\n") : end])
    output = SimpleNamespace(tsv=str(root / "mutations.tsv"), drop_counts=str(root / "drops.json"))
    exec(  # noqa: S102 -- execute the repository's rule adapter, not external input
        compile(body, str(rule_path or RULES / f"{study}.smk"), "exec"),
        {
            "pd": pd,
            "Path": Path,
            "STUDY_REGISTRY": STUDY_REGISTRY,
            f"{study.upper()}_DATA_DIR": str(root),
            "input": SimpleNamespace(
                metadata=str(root / "meta.csv"),
                samples=str(root / "samples.tsv"),
                maf_selection=str(root / "maf_selection.tsv"),
            ),
            "output": output,
            "params": SimpleNamespace(min_tumor_ad=threshold),
        },
    )
    return Path(output.tsv).read_text(), json.loads(Path(output.drop_counts).read_text())


def make_inputs(root):
    header = "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\tt_alt_count\tt_depth\tGDC_FILTER\n"
    # Duplicate, shallow duplicate, two QC flags, non-QC flag, missing depth,
    # and another tumour sample from the same patient.
    rows = [
        "1\t10\tA\tC\t6\t20\t\n",
        "1\t10\tA\tC\t9\t30\t\n",
        "1\t10\tA\tC\t2\t100\t\n",
        "1\t11\tA\tC\t2\t20\tgdc_pon;common_in_gnomAD\n",
        "1\t12\tA\tC\t8\t20\tcommon_in_gnomAD\n",
        "1\t13\tA\tC\t8\t20\tNonExonic\n",
        "1\t14\tA\tC\t\t20\t\n",
    ]
    contents = {
        "a": header + "".join(rows),
        "b": header + rows[1],
        "c": header + rows[0],
        "empty": header,
        "bad": "# no header\n",
    }
    records = []
    for name in [*contents, "missing"]:
        if name in contents:
            (root / name).mkdir()
            with gzip.open(root / name / "calls.maf.gz", "wt") as stream:
                stream.write(contents[name])
        records.append(
            {
                "file_id": name,
                "file_name": "calls.maf.gz",
                "submitter_id": "patient",
                "tumor_sample_barcode": "other" if name == "c" else "sample",
                "data_type": "Aggregated Somatic Mutation",
            }
        )
    pd.DataFrame(records).to_csv(root / "meta.csv", index=False)
    pd.DataFrame({"sample": ["sample", "other"]}).to_csv(
        root / "samples.tsv", sep="\t", index=False
    )
    pd.DataFrame({"file_id": [r["file_id"] for r in records], "selected": True}).to_csv(
        root / "maf_selection.tsv", sep="\t", index=False
    )


@pytest.mark.parametrize("study", STUDIES)
def test_rule_filters_and_accounting(tmp_path, study):
    make_inputs(tmp_path)
    tsv, drops = run_rule(study, tmp_path)
    assert drops["files_missing"] == drops["files_error"] == drops["files_no_variant_rows"] == 1
    assert drops["variants_total_raw"] == 9
    fm = study == "FM"
    assert drops["dropped_low_depth"] == (1 if fm else 2)
    dedup_key = "variants_deduped_across_aliquots" if study == "ALCHEMIST" else "variants_deduped"
    assert drops[dedup_key] == 2
    assert drops["variants_output"] == (4 if fm else 5)
    assert drops["variants_before_dedup"] == drops[dedup_key] + drops["variants_output"]
    frame = pd.read_csv(tmp_path / "mutations.tsv", sep="\t")
    repeated = frame[(frame.start == 10) & (frame["sample"] == "sample")].iloc[0]
    assert repeated.alt_depth == (6 if fm else 9)
    assert set(frame["sample"]) == {"sample", "other"}
    if fm:
        assert drops["fm_flagged_gdc_pon"] == drops["fm_flagged_common_in_gnomad"] == 1
        assert drops["gdc_filter_flag_census"] == {
            "common_in_gnomAD": 2,
            "gdc_pon": 1,
            "NonExonic": 1,
        }
    else:
        assert "chr1" in tsv


@pytest.mark.parametrize("study", STUDIES)
def test_all_filtered_still_writes_header(tmp_path, study):
    make_inputs(tmp_path)
    with gzip.open(tmp_path / "a" / "calls.maf.gz", "rt") as stream:
        contents = stream.read().replace("\t\t20\t", "\t1\t20\t")
    with gzip.open(tmp_path / "a" / "calls.maf.gz", "wt") as stream:
        stream.write(contents)
    _, drops = run_rule(study, tmp_path, threshold=1000)
    assert drops["variants_output"] == 0
    assert pd.read_csv(tmp_path / "mutations.tsv", sep="\t").empty


def test_tcga_does_not_open_excluded_samples(tmp_path):
    make_inputs(tmp_path)
    pd.DataFrame({"sample": ["other"]}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    _, drops = run_rule("TCGA", tmp_path)
    assert drops["files_read"] == 1
    assert drops["variants_total_raw"] == 1
    assert drops["files_error"] == drops["files_missing"] == 0


def test_tcga_does_not_open_unselected_mafs(tmp_path):
    """A MAF tcga_samples did not select (excluded design, or not on its case's
    largest panel) is never opened, even though another MAF keeps its sample."""
    make_inputs(tmp_path)
    selection = pd.read_csv(tmp_path / "maf_selection.tsv", sep="\t")
    selection["selected"] = selection["file_id"] != "b"
    selection.to_csv(tmp_path / "maf_selection.tsv", sep="\t", index=False)
    _, drops = run_rule("TCGA", tmp_path)
    assert drops["files_excluded"] == 1
    assert drops["files_read"] == 5
    assert drops["variants_total_raw"] == 8


@pytest.mark.parametrize("study", STUDIES)
def test_no_readable_variant_files_fails(tmp_path, study):
    make_inputs(tmp_path)
    meta = pd.read_csv(tmp_path / "meta.csv")
    meta[meta.file_id.isin(["bad", "empty", "missing"])].to_csv(tmp_path / "meta.csv", index=False)
    with pytest.raises(ValueError, match="No .* MAF files could be read"):
        run_rule(study, tmp_path)
