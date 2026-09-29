"""Regression tests for hotspot-site overlap, transcript selection, and QC."""

import json
import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from cancer_mutation_atlas.germline import VariantKey, classify_variants, load_cancer_hotspots
from cancer_mutation_atlas.hotspot_qc import (
    evaluate_hotspots,
    hotspot_section,
    write_hotspot_supplements,
)
from cancer_mutation_atlas.hotspots import (
    coding_span,
    load_oncokb_transcripts,
    overlaps_site,
    prepare_hotspots,
)
from cancer_mutation_atlas.io import write_output
from cancer_mutation_atlas.model import OutputRow


@pytest.fixture
def resources(tmp_path):
    book = tmp_path / "hotspots.xls"
    cols = [
        "Hugo_Symbol",
        "Codon_Position",
        "Reference_Amino_Acid",
        "Variant_Amino_Acid",
        "Hotspot_Version",
    ]
    with pd.ExcelWriter(book, engine="openpyxl") as writer:
        pd.DataFrame(
            [
                ["EGFR", "790", "T", "M", "v2"],
                ["EGFR", "790", "T", "T", "v3"],
                ["EGFR", "1", "M", "V", "v2"],
                ["TP53", "187", "X", "sp", "v2"],
                ["TP53", "261", "X", "sp", "v2"],
                ["RBM10", "91", "X", "sp", "v2"],
                ["RBM10", "153", "R", "*", "v2"],
                ["UNKNOWN", "2", "A", "V", "v3"],
            ],
            columns=cols,
        ).to_excel(writer, sheet_name="SNV_Variants", index=False)
        pd.DataFrame([["EGFR", "746", "E", "E746_A750del", "v2"]], columns=cols).to_excel(
            writer, sheet_name="INDEL_Variants", index=False
        )
    oncokb = tmp_path / "oncokb.tsv"
    oncokb.write_text(
        "Hugo Symbol\tGRCh38 Isoform\tGene Aliases\n"
        "EGFR\tENST1\tOLD_EGFR\nTP53\tENST00000269305\t\nRBM10\tENST00000377604\t\n"
    )
    db = tmp_path / "oc.sqlite"
    with sqlite3.connect(db) as conn:
        conn.execute(
            "CREATE TABLE variant(original_input__chrom, original_input__pos, original_input__ref_base, original_input__alt_base, base__all_mappings)"
        )
    return book, oncokb, db, tmp_path / "matches.tsv", tmp_path / "audit.json"


def insert(
    db, pos, coding, gene="EGFR", transcript="ENST1.7", protein="p.?", so="MIS", ref="C", alt="T"
):
    with sqlite3.connect(db) as conn:
        conn.execute(
            "INSERT INTO variant VALUES ('chr7',?,?,?,?)",
            (pos, ref, alt, json.dumps({gene: [["P", protein, so, transcript, coding]]})),
        )


def test_site_rescue_ignores_alternate_protein_and_preserves_alleles(resources):
    db = resources[2]
    insert(db, 100, "c.2369C>T", protein="p.Thr790Met")
    insert(db, 101, "c.2370G>A", protein="p.Thr790=")
    insert(db, 102, "c.2369C>G", protein="p.Thr790Arg")
    insert(db, 103, "c.2371A>T")  # adjacent codon
    insert(db, 104, "c.1A>T", protein="p.Met1?")
    insert(db, 105, "c.2360_2380del", ref="A" * 21, alt="A")
    entries = prepare_hotspots(*resources)
    site = next(e for e in entries if e["gene"] == "EGFR" and e["start_codon"] == 790)
    assert {a[1] for a in site["alleles"]} == {100, 101, 102, 105}
    assert site["source_changes"] == ["T790M", "T790T"]
    assert site["versions"] == ["v2", "v3"]
    keys = load_cancer_hotspots(resources[3])
    assert ("chr7", 105, "A" * 21, "A") in keys
    assert ("chr7", 104, "C", "T") in keys
    rows = [
        OutputRow("chr7", p, "C", "T", ["A"], [1], [100], ["s"], [1], [100])
        for p in (100, 101, 102, 103)
    ]
    afs: dict[VariantKey, dict[str, float | None]] = {
        ("chr7", p, "C", "T"): {"gnomad4": 0.1} for p in (100, 101, 102, 103)
    }
    outcomes: dict[VariantKey, str] = {}
    kept, stats = classify_variants(
        rows,
        afs,
        keys,
        frozenset(),
        frozenset({("chr7", 102, "C", "T")}),
        hotspot_outcomes=outcomes,
    )
    assert outcomes == {
        ("chr7", 100, "C", "T"): "Rescued",
        ("chr7", 101, "C", "T"): "Rescued",
        ("chr7", 102, "C", "T"): "PoN excluded",
    }
    assert [r.start for r in kept] == [100, 101]
    assert stats.rescued_hotspot == 2 and stats.removed_pon_gatk == 1


@pytest.mark.parametrize(
    "hgvs,expected",
    [
        ("c.2368A>G", True),
        ("c.2370G>A", True),
        ("c.2371A>G", False),
        ("c.2368+1G>A", False),
        ("c.2369-1G>A", False),
        ("c.2368+1_2369-1del", False),
        ("c.2368+1_2370del", True),
        ("c.2360_2380del", True),
        ("c.2368_2369insA", True),
        ("c.2367_2368insA", False),
        ("c.2368+1_2368+2insA", False),
        ("c.*1A>G", False),
    ],
)
def test_coding_overlap_preserves_intron_boundaries(hgvs, expected):
    span = coding_span(hgvs)
    assert span is not None
    assert (
        overlaps_site({"kind": "protein", "start_codon": 790, "end_codon": 790}, span) == expected
    )


def test_indel_interval_and_wrong_transcripts(resources):
    db = resources[2]
    insert(db, 100, "c.2230_2255del", protein="p.?")
    insert(db, 101, "c.2240A>G", protein="p.Glu747Gly")
    insert(db, 102, "c.2251A>G")
    insert(db, 103, "c.2240A>G", transcript="ENST9.1")
    entries = prepare_hotspots(*resources)
    site = next(e for e in entries if e["start_codon"] == 746)
    assert {a[1] for a in site["alleles"]} == {100, 101}
    assert any("Selected transcript absent" in s for s in site["issues"])


def test_splice_targets_include_exceptions_without_broad_window(resources):
    db = resources[2]
    for pos, hgvs in enumerate(
        [
            "c.559+1G>A",
            "c.560-2A>G",
            "c.560G>A",
            "c.559+3G>A",
            "c.560-3A>G",
            "c.558_561del",
            "c.782+3G>A",
            "c.782+4G>A",
        ],
        100,
    ):
        insert(db, pos, hgvs, gene="TP53", transcript="ENST00000269305.9", so="SYN")
    entries = prepare_hotspots(*resources)
    sites = {e["start_codon"]: e for e in entries if e["gene"] == "TP53"}
    assert {a[1] for a in sites[187]["alleles"]} == {100, 101, 102, 105}
    assert {a[1] for a in sites[261]["alleles"]} == {106}


def test_rbm10_override_applies_to_both_sites(resources):
    db = resources[2]
    insert(db, 100, "c.272-1G>A", gene="RBM10", transcript="ENST00000345781.6")
    insert(db, 101, "c.457C>T", gene="RBM10", transcript="ENST00000345781.6")
    insert(db, 102, "c.457C>T", gene="RBM10", transcript="ENST00000377604.3")
    entries = prepare_hotspots(*resources)
    sites = {e["start_codon"]: e for e in entries if e["gene"] == "RBM10"}
    assert {a[1] for a in sites[91]["alleles"]} == {100}
    assert {a[1] for a in sites[153]["alleles"]} == {101}
    assert sites[91]["transcript_override"]


def test_aliases_and_missing_annotations_are_audited(resources):
    insert(resources[2], 100, "c.2369C>T", gene="OLD_EGFR")
    insert(resources[2], 101, "c.?")
    entries = prepare_hotspots(*resources)
    e = next(e for e in entries if e["start_codon"] == 790)
    assert len(e["alleles"]) == 1
    assert any("coding HGVS" in issue for issue in e["issues"])
    assert next(e for e in entries if e["gene"] == "UNKNOWN")["issues"]
    payload = json.loads(resources[4].read_text())
    assert payload["matching_policy"] == "site_overlap"
    assert "splice_sites" in payload["provenance"]


def test_conflicting_selected_transcript_intervals_do_not_rescue(resources):
    with sqlite3.connect(resources[2]) as conn:
        conn.execute(
            "INSERT INTO variant VALUES ('chr7',100,'C','T',?)",
            (
                json.dumps(
                    {
                        "EGFR": [
                            ["P", "", "MIS", "ENST1.1", "c.2369C>T"],
                            ["P", "", "MIS", "ENST1.2", "c.2400C>T"],
                        ]
                    }
                ),
            ),
        )
    entries = prepare_hotspots(*resources)
    e = next(e for e in entries if e["start_codon"] == 790)
    assert not e["alleles"] and any("conflicting" in s for s in e["issues"])


def test_empty_annotation_is_error(resources):
    with sqlite3.connect(resources[2]) as conn:
        conn.execute("INSERT INTO variant VALUES ('chr7',1,'C','T','{}')")
    with pytest.raises(ValueError, match="empty for every variant"):
        prepare_hotspots(*resources)


def test_ambiguous_aliases_and_official_symbol_precedence(tmp_path):
    path = tmp_path / "oncokb.tsv"
    path.write_text(
        "Hugo Symbol\tGRCh38 Isoform\tGene Aliases\nA\tENST1\tOLD, SHARED, B\nB\tENST2\tSHARED\n"
    )
    transcripts, aliases = load_oncokb_transcripts(path)
    assert transcripts == {"A": "ENST1", "B": "ENST2"}
    assert aliases == {"OLD": "A"}


def test_audited_splice_resource():
    path = Path(__file__).parents[1] / "src/cancer_mutation_atlas/data/hotspot_splice_sites.json"
    sites = json.loads(path.read_text())["sites"]
    assert len(sites) == 86
    assert sum(len(s["source_positions"]) for s in sites) == 214
    st = next(s for s in sites if s["gene"] == "STK11" and s["codon"] == 97)
    assert [289, 0] in st["targets"]
    rb = next(s for s in sites if s["gene"] == "RBM10")
    assert rb["targets"] == [[271, 1], [271, 2], [272, -2], [272, -1]]


def test_qc_rollup_missing_and_unresolved(tmp_path):
    audit, atlas, before, coverage, tree = (
        tmp_path / n for n in ("audit.json", "atlas.tsv", "before.tsv", "c.sqlite", "tree.json")
    )
    entries = [
        {
            "gene": "EGFR",
            "position": "790",
            "change": "M",
            "sheet": "SNV-hotspots",
            "source_positions": "7:55249071_59",
            "alleles": [["chr7", p, "C", "T"]],
            "issues": [],
        }
        for p in (100, 101, 102, 500)
    ]
    entries.append({**entries[0], "gene": "UNRESOLVED", "alleles": [], "issues": ["Unmapped"]})
    audit.write_text(json.dumps(entries))
    row = OutputRow("chr7", 100, "C", "T", ["A", "B"], [3, 3], [30, 30], ["s"], [6], [60])
    removed = OutputRow("chr7", 101, "C", "T", ["A"], [1], [30], ["s"], [1], [30])
    write_output(atlas, [row])
    write_output(before, [row, removed])
    with sqlite3.connect(coverage) as conn:
        conn.executescript(
            "CREATE TABLE coverage(chromosome, start, end, counts_id);"
            "CREATE TABLE coverage_counts(counts_id, direct_counts);"
        )
        conn.execute("INSERT INTO coverage VALUES ('chr7', 0, 200, 1)")
        # C has no carriers but MUST contribute to the global denominator.
        # A and B individually fail >50; their parent P qualifies after rollup.
        conn.execute(
            "INSERT INTO coverage_counts VALUES (1, ?)", (json.dumps({"A": 30, "B": 30, "C": 50}),)
        )
    tree.write_text(
        json.dumps(
            [
                {"code": "TISSUE", "parent": None, "level": 0},
                {"code": "P", "parent": "TISSUE", "level": 1},
                {"code": "C", "parent": "TISSUE", "level": 1},
                {"code": "A", "parent": "P", "level": 2},
                {"code": "B", "parent": "P", "level": 2},
            ]
        )
    )
    outcomes = tmp_path / "outcomes.tsv"
    outcomes.write_text(
        "contig\tstart\tref\talt\tstatus\nchr7\t100\tC\tT\tRescued\nchr7\t101\tC\tT\tPoN excluded\n"
    )
    qc = evaluate_hotspots(audit, atlas, before, coverage, tree, outcomes)
    first = qc["alleles"][0]
    assert first["frequency"] == pytest.approx(6 / 110)
    assert first["best_node"] == "P"
    assert first["best_frequency"] == 0.1
    assert [r["status"] for r in qc["alleles"]] == [
        "Rescued",
        "PoN excluded",
        "Not found",
        "Not found",
    ]
    assert qc["found"] == 1 and qc["missing"] == 2 and qc["unresolved"] == 1
    html = hotspot_section(qc, rescued=12, artifact_rescued=34)
    assert "CHECK:" in html and "UNRESOLVED" not in html
    assert "Distinct variants rescued" in html and "REBC artifacts" not in html
    assert "Every source hotspot" not in html
    assert "Every matching nucleotide variant" not in html
    assert "hotspot_sites.tsv" in html and "hotspot_variants.tsv" in html
    assert qc["alleles"][1]["frequency"] == pytest.approx(1 / 110)
    write_hotspot_supplements(qc, tmp_path)
    assert "UNRESOLVED" in (tmp_path / "hotspot_sites.tsv").read_text()
    assert "PoN excluded" in (tmp_path / "hotspot_variants.tsv").read_text()
    assert qc["summary"]["SNV-hotspots"]["Rescued"] == 1
    # Exactly 50 does not qualify, even when that node has the highest frequency.
    row.oncotree_types.append("C")
    row.oncotree_variant_counts.append(40)
    row.oncotree_patient_counts.append(50)
    write_output(atlas, [row])
    write_output(before, [row, removed])
    qc = evaluate_hotspots(audit, atlas, before, coverage, tree)
    assert qc["alleles"][0]["best_node"] == "TISSUE"
    with sqlite3.connect(coverage) as conn:
        conn.execute(
            "UPDATE coverage_counts SET direct_counts=?", (json.dumps({"A": 30, "B": 30, "C": 51}),)
        )
    qc = evaluate_hotspots(audit, atlas, before, coverage, tree)
    assert qc["alleles"][0]["best_node"] == "C"


def test_ccnq_splice_source_label_maps_to_current_donor(resources):
    book, oncokb, db, _, _ = resources
    with pd.ExcelWriter(book, engine="openpyxl", mode="a", if_sheet_exists="replace") as writer:
        pd.DataFrame(
            [
                {
                    "Hugo_Symbol": "FAM58A",
                    "Codon_Position": "141",
                    "Reference_Amino_Acid": "X",
                    "Variant_Amino_Acid": "sp",
                    "Hotspot_Version": "v2",
                }
            ]
        ).to_excel(writer, sheet_name="SNV_Variants", index=False)
    oncokb.write_text("Hugo Symbol\tGRCh38 Isoform\tGene Aliases\nCCNQ\tENST00000576892\tFAM58A\n")
    for pos, change in enumerate(
        ["c.423+1G>A", "c.429+1G>A", "c.429+2T>C", "c.429+3A>G", "c.428_429+2del"],
        start=100,
    ):
        insert(db, pos, change, gene="CCNQ", transcript="ENST00000576892.8")
    entry = prepare_hotspots(*resources)[0]
    assert entry["gene"] == "CCNQ"
    assert entry["start_codon"] == 141
    assert entry["targets"] == [[429, 1], [429, 2]]
    assert entry["source_targets"] == [[423, 1], [423, 2]]
    assert "ENST00000406277.2" in entry["coordinate_correction"]
    assert {allele[1] for allele in entry["alleles"]} == {101, 102, 104}
    assert not entry["issues"]
    assert not entry["transcript_override"]


def test_site_outcome_precedence_and_gene_wide_annotation_warning(tmp_path):
    from collections import Counter

    audit, atlas, before, coverage, tree, outcomes = (
        tmp_path / n
        for n in (
            "audit.json",
            "atlas.tsv",
            "before.tsv",
            "coverage.sqlite",
            "tree.json",
            "outcomes.tsv",
        )
    )

    def entry(gene, positions, issues=None, sheet="SNV_Variants"):
        return {
            "gene": gene,
            "change": "codon 1",
            "sheet": sheet,
            "alleles": [["chr7", p, "C", "T"] for p in positions],
            "issues": issues or [],
        }

    entries = [
        entry("MIXED", [1, 2, 3], sheet="INDEL_Variants + SNV_Variants"),
        entry("RESCUED", [1, 2]),
        entry("RETAINED", [2]),
        entry("PON", [3]),
        entry("ABSENT", [], ["Selected transcript absent for 43 variants annotated to this gene"]),
        entry("UNASSESSED", [], ["No OncoKB GRCh38 ENST transcript"]),
    ]
    audit.write_text(json.dumps({"entries": entries, "variants_without_mappings": 43}))
    rows = [OutputRow("chr7", p, "C", "T", ["A"], [p], [100], ["s"], [p], [100]) for p in (1, 2, 3)]
    write_output(before, rows)
    write_output(atlas, rows[:2])
    outcomes.write_text(
        "contig\tstart\tref\talt\tstatus\n"
        "chr7\t1\tC\tT\tRescued\n"
        "chr7\t2\tC\tT\tFound / retained\n"
        "chr7\t3\tC\tT\tPoN excluded\n"
    )
    with sqlite3.connect(coverage) as conn:
        conn.executescript(
            "CREATE TABLE coverage(chromosome, start, end, counts_id);"
            "CREATE TABLE coverage_counts(counts_id, direct_counts);"
            "INSERT INTO coverage VALUES ('chr7', 0, 10, 1);"
            """INSERT INTO coverage_counts VALUES (1, '{"A":100}');"""
        )
    tree.write_text(json.dumps([{"code": "A", "parent": None, "level": 0}]))
    qc = evaluate_hotspots(audit, atlas, before, coverage, tree, outcomes)
    # A PoN-excluded variant outranks surviving variants at the same site.
    assert [e["status"] for e in qc["entries"]] == [
        "PoN excluded",
        "Rescued",
        "Found / retained",
        "PoN excluded",
        "Not found",
        "Unassessed",
    ]
    assert [(e["carriers"], e["pon_excluded_carriers"]) for e in qc["entries"][:4]] == [
        (6, 3),
        (3, 0),
        (2, 0),
        (3, 3),
    ]
    assert sum(sum(c.values()) for c in qc["summary"].values()) == 6
    assert qc["summary"]["INDEL_Variants + SNV_Variants"] == Counter({"PoN excluded": 1})
    assert qc["alleles"][2]["frequency"] == 0.03
