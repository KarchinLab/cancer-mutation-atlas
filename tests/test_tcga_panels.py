"""TCGA coverage panels: per-MAF design, MC3-dependent panel, largest-panel pick.

GDC's open MAFs keep calls only near Broad's agilent_1.1 for tumour samples in
MC3, so those MAFs are covered by agilent_1.1 (clipped further for smaller
designs); other MAFs by their own design.  A case keeps only the MAFs on its
largest panel.  Getting these wrong silently misstates denominators.
"""

from __future__ import annotations

import json
import textwrap
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from cancer_mutation_atlas import tcga_panels as tp


def test_maf_design_prefers_its_own_bams():
    assert tp.maf_design("seqcap_ez_v3|seqcap_ez_v3", "agilent_1.1") == "seqcap_ez_v3"
    assert tp.maf_design("seqcap_ez_v3|fallback", "agilent_1.1") == "seqcap_ez_v3"
    # Tumour and normal BAMs disagree, or none is linked: the case's design.
    assert tp.maf_design("agilent_v2|agilent_1.1", "agilent_v2") == "agilent_v2"
    assert tp.maf_design(float("nan"), "vcrome") == "vcrome"
    assert tp.maf_design("", float("nan")) == tp.FALLBACK_DESIGN


def test_maf_panel_depends_on_mc3():
    assert tp.maf_panel("seqcap_ez_v3", in_mc3=True) == "agilent_1.1"
    assert tp.maf_panel("intersection", in_mc3=True) == "agilent_1.1"
    assert tp.maf_panel("tcga_6k_genes", in_mc3=True) == "tcga_6k_genes_x_agilent_1.1"
    assert tp.maf_panel("seqcap_ez_v3", in_mc3=False) == "seqcap_ez_v3"
    assert tp.panel_design("tcga_6k_genes_x_agilent_1.1") == ("tcga_6k_genes", True)
    assert tp.panel_design("vcrome") == ("vcrome", False)


def test_assign_panels():
    meta = pd.DataFrame({
        "file_id": ["m1", "m2", "m3"],
        "submitter_id": ["A", "A", "B"],
        "tumor_sample_barcode": ["TCGA-AA-0001-01A-11D-X-10", "TCGA-AA-0001-01B-11D-X-10",
                                 "TCGA-BB-0002-01A-11D-X-08"],
    })
    by_maf = pd.DataFrame({"file_id": ["m1", "m2", "m3"],
                           "designs": ["vcrome|vcrome", "vcrome|vcrome", "agilent_1.1|agilent_1.1"],
                           "excluded": [False, False, True], "excluded_target": ["", "", "x.bed"]})
    kits = pd.DataFrame({"submitter_id": ["A", "B"], "kit_safe_name": ["vcrome", "agilent_1.1"]})
    got = tp.assign_panels(by_maf, kits, meta, {"TCGA-AA-0001-01A"}).set_index("file_id")
    assert list(got["in_mc3"]) == [True, False, False]
    assert got.loc["m1", "panel"] == "agilent_1.1"
    assert got.loc["m2", "panel"] == "vcrome"
    assert got.loc["m3", "panel"] == "" and got.loc["m3", "excluded"]
    assert got.loc["m3", "excluded_target"] == "x.bed"


def test_select_largest_panel():
    mafs = pd.DataFrame({
        "submitter_id": ["A", "A", "A", "B", "C"],
        "panel": ["agilent_1.1", "vcrome", "agilent_1.1", "nimblegen_2.1m", "agilent_1.1"],
    })
    bp = {"agilent_1.1": 33, "vcrome": 37}
    # A keeps its larger panel only; B's panel has no BED; C keeps its one panel.
    assert list(tp.select_largest_panel(mafs, bp)) == [False, True, False, False, True]


RULES = Path(__file__).resolve().parents[1] / "workflow" / "rules" / "TCGA.smk"


def _run_tcga_samples(root: Path) -> tuple[pd.DataFrame, dict, pd.DataFrame]:
    """Execute the tcga_samples rule body against files under `root`."""
    source = RULES.read_text()
    start = source.index("    run:", source.index("rule tcga_samples:"))
    end = source.index("\n\n\n", start)
    body = textwrap.dedent(source[start + len("    run:\n") : end])
    output = SimpleNamespace(samples=str(root / "samples.tsv"), stats=str(root / "stats.json"),
                             maf_selection=str(root / "selection.tsv"))
    inputs = SimpleNamespace(metadata=str(root / "meta.csv"), panels=str(root / "panels.csv"),
                             coverage=str(root / "coverage.bed"))
    exec(compile(body, str(RULES), "exec"),  # noqa: S102 -- the repository's own rule body
         {"pd": pd, "Path": Path, "input": inputs, "output": output})
    return (pd.read_csv(output.samples, sep="\t"), json.loads(Path(output.stats).read_text()),
            pd.read_csv(output.maf_selection, sep="\t"))


def test_tcga_samples_keeps_each_case_largest_panel(tmp_path):
    # Case A: one sample in MC3 (agilent_1.1) and one not (vcrome, larger).
    # Case B: an excluded MAF and a kept one.  Case C: a panel with no BED.
    pd.DataFrame({
        "file_id": ["a1", "a2", "b1", "b2", "c1"],
        "submitter_id": ["A", "A", "B", "B", "C"],
        "tumor_sample_barcode": ["TCGA-AA-0001-01A-1", "TCGA-AA-0001-06A-1", "TCGA-BB-0002-01A-1",
                                 "TCGA-BB-0002-01A-1", "TCGA-CC-0003-01A-1"],
        "oncotree_code": ["COAD"] * 5,
    }).to_csv(tmp_path / "meta.csv", index=False)
    pd.DataFrame({
        "file_id": ["a1", "a2", "b1", "b2", "c1"],
        "panel": ["agilent_1.1", "vcrome", "", "agilent_1.1", "nimblegen_2.1m"],
        "excluded": [False, False, True, False, False],
        "excluded_target": ["", "", "x.bed", "", ""],
    }).to_csv(tmp_path / "panels.csv", index=False)
    (tmp_path / "coverage.bed").write_text(
        "chr1\t0\t330\tagilent_1.1\nchr1\t0\t370\tvcrome\n")
    samples, stats, selection = _run_tcga_samples(tmp_path)
    assert dict(zip(samples["sample"], samples["panel"])) == {
        "TCGA-AA-0001-06A-1": "vcrome", "TCGA-BB-0002-01A-1": "agilent_1.1"}
    assert dict(zip(selection["file_id"], selection["selected"])) == {
        "a1": False, "a2": True, "b1": False, "b2": True, "c1": False}
    assert stats["dropped_smaller_panel"] == 1
    assert stats["dropped_uncovered_kit"] == 1 and stats["dropped_by_kit"] == {"nimblegen_2.1m": 1}
    assert stats["excluded_design_mafs"] == 1 and stats["dropped_excluded_design"] == 0
