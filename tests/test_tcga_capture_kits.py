"""Offline tests for TCGA capture-design resolution (CMA-135).

Covers scripts/gdc_tcga_capture_kits.py: classifying a BAM by its GDC target-BED
URL before its kit name, excluding MAFs called from a BAM on a design with no
BED, and choosing each case's design.  The GDC queries are not exercised.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

_SPEC = importlib.util.spec_from_file_location(
    "gdc_tcga_capture_kits",
    Path(__file__).resolve().parent.parent / "scripts" / "gdc_tcga_capture_kits.py",
)
assert _SPEC and _SPEC.loader
kits = importlib.util.module_from_spec(_SPEC)
sys.modules["gdc_tcga_capture_kits"] = kits
_SPEC.loader.exec_module(kits)

CGHUB = "https://bitbucket.org/cghub/cghub-capture-kit-info/raw/abc/BI/vendor/Agilent/"
CUSTOM_V2 = "Custom V2 Exome Bait, 48 RXN X 16 tubes"
AGILENT_11 = CGHUB + "whole_exome_agilent_1.1_refseq_plus_3_boosters.targetIntervals.bed"
SIX_K = CGHUB + "tcga_6k_genes.targetIntervals.bed"
GENE_2000 = CGHUB + "cancer_2000gene_shift170.targetIntervals.bed"
EARRAY = "https://earray.chem.agilent.com/earray/"


def test_target_basename():
    assert kits.target_basename(AGILENT_11) == (
        "whole_exome_agilent_1.1_refseq_plus_3_boosters.targetintervals.bed"
    )
    zipped = "https://x/seqcapez_exome_v3.0_design_annotation_files.zip#seqcap_ez_exome_v3_capture.bed"
    assert kits.target_basename(zipped) == "seqcap_ez_exome_v3_capture.bed"
    assert kits.target_basename(EARRAY) == "earray"
    assert kits.target_basename("") == ""


def test_target_bed_beats_kit_name():
    # The bug CMA-135 fixes: "Custom V2" was sent to agilent_v2 by name.
    assert kits.bam_design([CUSTOM_V2], [AGILENT_11]) == ("agilent_1.1", "target_bed")
    assert kits.bam_design([CUSTOM_V2, CUSTOM_V2], [SIX_K, SIX_K]) == ("tcga_6k_genes", "target_bed")


def test_kit_name_when_target_bed_gives_no_answer():
    sureselect = "SureSelect Human All Exon 38 Mb v2"
    assert kits.bam_design([sureselect], [EARRAY]) == ("agilent_v2", "kit_name")
    assert kits.bam_design(["VCRomeV2.1-PKv1"], ["https://x/index.html"]) == ("vcrome", "kit_name")
    # "Custom V2" alone is ambiguous (six Broad designs), so no name rule.
    assert kits.bam_design([CUSTOM_V2], [""]) == (None, "fallback")
    assert kits.bam_design([], []) == (None, "fallback")


def test_pipe_joined_target_urls():
    # GDC joins several URLs in one read group with '|'; the exome BED may come
    # first or last, after a probe-supplement BED that TARGET_RULES ignores.
    hpv = "ftp://genome.wustl.edu/pub/custom_capture/HPV_IDT_all_pooled_probes/37b1fc41.bed"
    v3 = "http://www.nimblegen.com/x.zip#SeqCap_EZ_Exome_v3_capture.bed"
    name = "Nimblegen EZ Exome v3.0|HPV IDT all pooled probes"
    assert kits.bam_design([name], [f"{v3}|{hpv}"]) == ("seqcap_ez_v3", "target_bed")
    assert kits.bam_design([name], [f"{hpv}|{v3}"]) == ("seqcap_ez_v3", "target_bed")
    assert kits.bam_design([CUSTOM_V2], [f"{hpv}|{GENE_2000}"]) == (None, "excluded")


def test_several_target_beds_cover_their_union():
    # Exome + gene panel -> the exome, whether listed in one value or per read group.
    assert kits.bam_design([CUSTOM_V2], [f"{SIX_K}|{AGILENT_11}"]) == ("agilent_1.1", "target_bed")
    assert kits.bam_design([CUSTOM_V2, CUSTOM_V2], [AGILENT_11, SIX_K]) == (
        "agilent_1.1", "target_bed")
    # A BED with no source next to one we have -> the one we have.
    assert kits.bam_design([CUSTOM_V2], [f"{GENE_2000}|{SIX_K}"]) == ("tcga_6k_genes", "target_bed")
    # Two different exomes -> fallback.
    designed_120 = CGHUB + "whole_exome_agilent_designed_120.targetIntervals.bed"
    assert kits.bam_design([CUSTOM_V2], [f"{AGILENT_11}|{designed_120}"]) == (None, "fallback")


def test_excluded_target_bed():
    assert kits.bam_design([CUSTOM_V2], [GENE_2000]) == (None, "excluded")


def _bam(fid, sid, aliquot, url, name=CUSTOM_V2):
    return {"file_id": fid, "submitter_id": sid, "aliquots": [aliquot],
            "kit_names": [name], "urls": [url]}


def test_assign_designs_excludes_mafs_and_cases():
    bams = [
        # Case A: one pair on cancer_2000gene (excluded), one on SureSelect.
        _bam("bA1", "A", "aA1", GENE_2000),
        _bam("bA2", "A", "aA2", GENE_2000),
        _bam("bA3", "A", "aA3", EARRAY, "SureSelect Human All Exon 38 Mb v2"),
        _bam("bA4", "A", "aA4", EARRAY, "SureSelect Human All Exon 38 Mb v2"),
        # Case B: only an excluded pair (the normal alone is enough).
        _bam("bB1", "B", "aB1", AGILENT_11),
        _bam("bB2", "B", "aB2", GENE_2000),
        # Case C: Agilent 1.1.
        _bam("bC1", "C", "aC1", AGILENT_11),
        _bam("bC2", "C", "aC2", AGILENT_11),
    ]
    mafs = [
        {"file_id": "mA1", "submitter_id": "A", "aliquots": ["aA1", "aA2"]},
        {"file_id": "mA2", "submitter_id": "A", "aliquots": ["aA3", "aA4"]},
        {"file_id": "mB", "submitter_id": "B", "aliquots": ["aB1", "aB2"]},
        {"file_id": "mC", "submitter_id": "C", "aliquots": ["aC1", "aC2"]},
    ]
    cases, by_maf = kits.assign_designs(["A", "B", "C", "D"], mafs, bams)
    excluded = by_maf.set_index("file_id")["excluded"].to_dict()
    assert excluded == {"mA1": True, "mA2": False, "mB": True, "mC": False}
    assert by_maf.set_index("file_id").loc["mB", "excluded_target"] == (
        "cancer_2000gene_shift170.targetintervals.bed"
    )
    got = cases.set_index("submitter_id")[["kit_safe_name", "design_source"]]
    # A's design comes from its kept MAF's BAMs, not its first (excluded) BAM.
    assert tuple(got.loc["A"]) == ("agilent_v2", "kit_name")
    assert tuple(got.loc["B"]) == (kits.EXCLUDED_DESIGN, "excluded")
    assert tuple(got.loc["C"]) == ("agilent_1.1", "target_bed")
    # No BAMs or MAFs at all in GDC -> fallback.
    assert tuple(got.loc["D"]) == (kits.FALLBACK_DESIGN, "fallback")


def test_seqcap_v2_by_target_bed_and_kit_name():
    v2 = "http://www.nimblegen.com/x.zip#Design_Annotation_files/Target_Regions/SeqCap_EZ_Exome_v2.bed"
    assert kits.bam_design(["SeqCap EZ Human Exome Library v2.0"], [v2]) == (
        "seqcap_ez_v2", "target_bed")
    assert kits.resolve_design("Nimblegen SeqCap EZ Human Exome Library v2.0") == "seqcap_ez_v2"
    assert kits.resolve_design("SeqCap EZ Exome V2.0") == "seqcap_ez_v2"
    assert kits.resolve_design("Nimblegen SeqCap EZ Human Exome Library v3.0") == "seqcap_ez_v3"


def test_older_nimblegen_designs():
    """WashU's hg18 exome v2 is SeqCap EZ v2; the 2.1M array is its own design."""
    hg18 = ("ftp://genome.wustl.edu/pub/custom_capture/hg18_nimblegen_exome_version_2/"
            "hg18_nimblegen_exome_version_2.bed")
    array = ("http://www.nimblegen.com/downloads/annotation/seqcap_exome/"
             "2.1M_Human_Exome_Annotation.zip#2.1M_Human_Exome.bed")
    assert kits.bam_design(["hg18 nimblegen exome version 2"], [hg18]) == (
        "seqcap_ez_v2", "target_bed")
    assert kits.bam_design(["NimbleGen Sequence Capture 2.1M Human Exome Array"], [array]) == (
        "nimblegen_2.1m", "target_bed")
    assert kits.resolve_design("hg18 nimblegen exome version 2") == "seqcap_ez_v2"
    assert kits.resolve_design("NimbleGen Sequence Capture 2.1M Human Exome Array") == "nimblegen_2.1m"
    assert kits.resolve_design("Gapfiller_7m") == "seqcap_ez_v3"


def test_design_table_counts_cases_per_mapping():
    import pandas as pd

    df = pd.DataFrame({
        "submitter_id": ["A", "B", "C"],
        "kit_name": [CUSTOM_V2, CUSTOM_V2, "Nimblegen EZ Exome v3.0|HPV IDT all pooled probes"],
        "kit_target_region": [AGILENT_11, AGILENT_11, None],
        "kit_safe_name": ["agilent_1.1", "agilent_1.1", "seqcap_ez_v3"],
        "design_source": ["target_bed", "target_bed", "kit_name"],
    })
    table = kits.design_table(df)
    assert list(table.columns) == ["design", "design_source", "target_bed", "kit_name", "cases"]
    rows = {(r.design, r.target_bed, r.kit_name): r.cases for r in table.itertuples()}
    assert rows == {
        ("agilent_1.1",
         "whole_exome_agilent_1.1_refseq_plus_3_boosters.targetintervals.bed", CUSTOM_V2): 2,
        ("seqcap_ez_v3", "(none)", "Nimblegen EZ Exome v3.0"): 1,
    }


_PREP = importlib.util.spec_from_file_location(
    "prepare_tcga_capture_kits",
    Path(__file__).resolve().parent.parent / "scripts" / "prepare_tcga_capture_kits.py",
)
assert _PREP and _PREP.loader
prep = importlib.util.module_from_spec(_PREP)
sys.modules["prepare_tcga_capture_kits"] = prep
_PREP.loader.exec_module(prep)


def test_panel_beds_build_from_designs():
    """A panel's BED: the design, the fallback's overlap of every exome, or a
    design clipped to agilent_1.1."""
    built = {d: ["chr1\t0\t1000"] for d in prep.EXOME_DESIGNS}
    built["agilent_1.1"] = ["chr1\t100\t200"]
    built["vcrome"] = ["chr1\t150\t900"]
    built["tcga_6k_genes"] = ["chr1\t180\t500"]
    assert prep.panel_lines("vcrome", built) == ["chr1\t150\t900"]
    assert prep.panel_lines("intersection", built) == ["chr1\t150\t200"]
    assert prep.panel_lines("tcga_6k_genes_x_agilent_1.1", built) == ["chr1\t180\t200"]
    assert prep.designs_needed(["tcga_6k_genes_x_agilent_1.1"]) == {"tcga_6k_genes", "agilent_1.1"}
    assert "tcga_6k_genes" not in prep.designs_needed(["intersection"])


def test_target_track_keeps_only_targets():
    lines = [
        'track name=target_region description="Target Regions"\n',
        "chr1\t10\t20\n",
        'track name=tiled_region description="NimbleGen Tiled Regions"\n',
        "chr1\t5\t25\n",
    ]
    assert list(prep.target_track(lines)) == ["chr1\t10\t20\n"]
    assert list(prep.target_track(["chr1\t1\t2\n"])) == ["chr1\t1\t2\n"]


def test_write_bed3_skips_stray_lines(tmp_path):
    dest = tmp_path / "out.bed"
    assert prep.write_bed3(["chr\n", "chr1\t1\t5\ttarget_1\t+\n"], dest) == 1
    assert dest.read_text() == "chr1\t1\t5\n"
