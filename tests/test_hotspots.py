"""Regression tests for real workbook syntax, liftover, and hotspot reporting."""

import json
import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from cancer_mutation_atlas.germline import load_cancer_hotspots
from cancer_mutation_atlas.hotspot_qc import evaluate_hotspots, hotspot_section
from cancer_mutation_atlas.hotspots import _matches_deletion, candidates, prepare_hotspots
from cancer_mutation_atlas.io import write_output
from cancer_mutation_atlas.model import OutputRow


def egfr(change="M:59"):
    return {
        "Hugo_Symbol": "EGFR",
        "Amino_Acid_Position": "790",
        "Variant_Amino_Acid": change,
        "Codon_Change": "aCg/aTg:59|acG/acA:1",
        "Genomic_Position": "7:55249071_59|7:55249072_1",
    }


def test_egfr_separates_missense_and_synonymous():
    missense, issues = candidates(egfr(), "SNV-hotspots")
    synonymous, _ = candidates(egfr("T:1"), "SNV-hotspots")
    assert not issues
    assert set(missense) == {"aCg/aTg:59"}
    assert set(synonymous) == {"acG/acA:1"}
    assert any(
        c.start == 55249069 and c.ref == "ACG" and c.alt == "ATG" for c in missense["aCg/aTg:59"]
    )


@pytest.mark.parametrize("reverse", [False, True])
def test_workbook_conversion_and_reverse_chain(tmp_path, monkeypatch, reverse):
    class Book:
        def __init__(self, path):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def parse(self, sheet):
            if sheet == "SNV-hotspots":
                return pd.DataFrame([egfr(), egfr(), egfr("T:1")])
            return pd.DataFrame(
                [
                    {
                        "Hugo_Symbol": "TEST",
                        "Amino_Acid_Position": "1",
                        "Variant_Amino_Acid": "K1del:2",
                        "Codon_Change": "AAA/-:2|AAG/-:2",
                        "Genomic_Position": "7:55249071_2",
                    }
                ]
            )

    def lift(args, check):
        # Model a chain displacement, optionally reversing the destination.
        lines = []
        for line in Path(args[2]).read_text().splitlines():
            chrom, start, _end, index, score, strand = line.split("\t")
            if int(start) == 55249069:
                strand = "-" if reverse else "+"
                lines.append(f"{chrom}\t100\t103\t{index}\t{score}\t{strand}")
        Path(args[4]).write_text("\n".join(lines) + "\n")
        Path(args[5]).write_text("")

    monkeypatch.setattr(pd, "ExcelFile", Book)
    monkeypatch.setattr("cancer_mutation_atlas.hotspots.subprocess.run", lift)
    fasta = tmp_path / "hg38.fa"
    fasta.write_text(">chr7\n" + "N" * 100 + ("CGT" if reverse else "ACG") + "N" * 10 + "\n")
    output, audit = tmp_path / "hotspots.tsv", tmp_path / "audit.json"
    result = prepare_hotspots(
        Path("book.xls"), Path("chain"), Path("liftOver"), fasta, output, audit
    )
    assert len(result) == 3  # duplicate EGFR source row merged, unresolved retained
    expected = (
        [("chr7", 102, "G", "A"), ("chr7", 101, "C", "T")]
        if reverse
        else [("chr7", 102, "C", "T"), ("chr7", 103, "G", "A")]
    )
    assert result[0].alleles == [expected[0]]
    assert result[1].alleles == [expected[1]]
    assert result[2].issues and not result[2].alleles
    assert load_cancer_hotspots(output) == set(expected)
    assert len(json.loads(audit.read_text())) == 3


def test_raw_resource_rejected(tmp_path):
    path = tmp_path / "raw.tsv"
    path.write_text("Hugo_Symbol\tGenomic_Position\nEGFR\t7:55249071_59\n")
    with pytest.raises(ValueError, match="converted GRCh38"):
        load_cancer_hotspots(path)


def test_indel_protein_identity_not_just_matching_counts():
    assert _matches_deletion("CAGAAG", "CAG", "K546del")
    assert not _matches_deletion("CAGAAG", "CAG", "Q546del")
    assert not _matches_deletion("CAGAAG", "CAG", "K546_R547del")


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
    qc = evaluate_hotspots(audit, atlas, before, coverage, tree)
    first = qc["alleles"][0]
    assert first["frequency"] == pytest.approx(6 / 110)
    assert first["best_node"] == "P"
    assert first["best_frequency"] == 0.1
    assert [r["status"] for r in qc["alleles"]] == [
        "Found",
        "Removed by germline/PoN filter",
        "Absent before germline filter",
        "No coverage",
    ]
    assert qc["found"] == 1 and qc["missing"] == 4 and qc["unresolved"] == 1
    html = hotspot_section(qc, rescued=12, artifact_rescued=34)
    assert "CHECK:" in html and "UNRESOLVED" in html
    assert "Distinct variants rescued" in html and "REBC artifacts" in html
    assert "12" in html and "34" in html
    # Exactly 50 does not qualify, even when that node has the highest frequency.
    row.oncotree_types.append("C")
    row.oncotree_variant_counts.append(40)
    row.oncotree_patient_counts.append(50)
    write_output(atlas, [row])
    qc = evaluate_hotspots(audit, atlas, before, coverage, tree)
    assert qc["alleles"][0]["best_node"] == "TISSUE"
    with sqlite3.connect(coverage) as conn:
        conn.execute(
            "UPDATE coverage_counts SET direct_counts=?", (json.dumps({"A": 30, "B": 30, "C": 51}),)
        )
    qc = evaluate_hotspots(audit, atlas, before, coverage, tree)
    assert qc["alleles"][0]["best_node"] == "C"
