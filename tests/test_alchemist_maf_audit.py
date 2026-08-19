"""Tests for the CMA-68 ALCHEMIST MAF classification.

The point of the audit is telling apart the three things alchemist_mutations
collapses into "no rows from this file": an intact MAF with no calls, a file
that never finished downloading, and a file the pipeline's own column list
rejected.  Each case below builds the corresponding file on disk.
"""

from __future__ import annotations

import gzip
import hashlib
import importlib.util
import sys
from pathlib import Path

_SPEC = importlib.util.spec_from_file_location(
    "alchemist_maf_audit",
    Path(__file__).resolve().parent.parent / "scripts" / "alchemist_maf_audit.py",
)
assert _SPEC and _SPEC.loader
ama = importlib.util.module_from_spec(_SPEC)
sys.modules["alchemist_maf_audit"] = ama
_SPEC.loader.exec_module(ama)

HEADER = (
    "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele"
    "\tTumor_Seq_Allele2\tt_alt_count\tt_depth"
)
ROW = "EGFR\tchr7\t55191822\tT\tG\t30\t100"
COMMENT = "#version gdc-1.0.0"


def write_maf(data_dir: Path, file_id: str, lines: list[str]) -> Path:
    """Write a gzipped MAF at the GDC layout <data_dir>/<file_id>/<file_name>."""
    path = data_dir / file_id / f"{file_id}.maf.gz"
    path.parent.mkdir(parents=True)
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def expected_for(path: Path) -> dict[str, str]:
    """The manifest entry a correctly-downloaded copy of `path` would have."""
    return {
        "md5": hashlib.md5(path.read_bytes()).hexdigest(),
        "size": str(path.stat().st_size),
    }


def audit(data_dir: Path, file_id: str, expected: dict[str, str] | None = None):
    return ama.audit_one(file_id, f"{file_id}.maf.gz", "ALCH-AAAA", data_dir, expected)


def test_maf_with_calls_is_ok(tmp_path: Path):
    write_maf(tmp_path, "f1", [COMMENT, HEADER, ROW])
    result = audit(tmp_path, "f1")
    assert result.state == "ok"
    assert result.data_rows == 1


def test_intact_empty_maf_is_a_real_result(tmp_path: Path):
    """Header, no variant rows, md5 agreeing with the manifest -- nothing to include."""
    path = write_maf(tmp_path, "f2", [COMMENT, HEADER])
    result = audit(tmp_path, "f2", expected_for(path))
    assert result.state == "empty_no_calls"
    assert result.md5_matches is True
    assert result.data_rows == 0


def test_empty_maf_without_manifest_still_classifies(tmp_path: Path):
    """Without --manifest the md5 check is skipped, not failed."""
    write_maf(tmp_path, "f3", [COMMENT, HEADER])
    result = audit(tmp_path, "f3")
    assert result.state == "empty_no_calls"
    assert result.md5_matches is None


def test_missing_file(tmp_path: Path):
    result = audit(tmp_path, "f4")
    assert result.state == "missing"
    assert result.state in ama.RECOVERABLE


def test_truncated_gzip(tmp_path: Path):
    """A download cut mid-stream: the bytes decompress until they don't."""
    path = write_maf(tmp_path, "f5", [COMMENT, HEADER] + [ROW] * 500)
    path.write_bytes(path.read_bytes()[: len(path.read_bytes()) // 2])
    result = audit(tmp_path, "f5")
    assert result.state == "truncated"
    assert result.state in ama.RECOVERABLE


def test_header_only_but_md5_disagrees_is_truncated(tmp_path: Path):
    """The case md5 exists to catch: looks empty, but is a cut-down real MAF."""
    path = write_maf(tmp_path, "f6", [COMMENT, HEADER])
    stale = {"md5": "0" * 32, "size": str(path.stat().st_size + 4096)}
    result = audit(tmp_path, "f6", stale)
    assert result.state == "truncated"
    assert result.md5_matches is False


def test_schema_mismatch_is_the_pipelines_fault(tmp_path: Path):
    """Real calls, but no t_depth column -- the file is fine, usecols is not."""
    header = HEADER.replace("\tt_depth", "")
    write_maf(tmp_path, "f7", [COMMENT, header, ROW.rsplit("\t", 1)[0]])
    result = audit(tmp_path, "f7")
    assert result.state == "schema_mismatch"
    assert result.missing_columns == ["t_depth"]


def test_report_counts_and_recoverables(tmp_path: Path, capsys):
    write_maf(tmp_path, "g1", [COMMENT, HEADER, ROW])
    write_maf(tmp_path, "g2", [COMMENT, HEADER])
    audits = [audit(tmp_path, "g1"), audit(tmp_path, "g2"), audit(tmp_path, "g3")]

    summary = ama.report(audits, n_cases=1)

    assert summary["counts"] == {"ok": 1, "empty_no_calls": 1, "missing": 1}
    assert [p["file_id"] for p in summary["problems"]] == ["g2", "g3"]
    out = capsys.readouterr().out
    assert "1 file(s) across 1 case(s) hold calls" in out


def test_report_says_nothing_to_include_when_all_empty(tmp_path: Path, capsys):
    path = write_maf(tmp_path, "h1", [COMMENT, HEADER])
    ama.report([audit(tmp_path, "h1", expected_for(path))], n_cases=1)
    assert "Nothing to include" in capsys.readouterr().out


def test_zero_byte_file_is_not_an_empty_maf(tmp_path: Path):
    """A file with no bytes is a broken download, not a sample with no calls."""
    path = tmp_path / "z1" / "z1.maf.gz"
    path.parent.mkdir(parents=True)
    path.write_bytes(b"")
    result = audit(tmp_path, "z1")
    assert result.state == "truncated"
    assert result.state in ama.RECOVERABLE


def test_headerless_file_is_not_an_empty_maf(tmp_path: Path):
    """Valid gzip holding only comment lines: nothing to parse, so not a zero.

    This is the case the pipeline's own read reports as files_error rather than
    files_no_variant_rows — pandas raises EmptyDataError with no header to find.
    """
    write_maf(tmp_path, "z2", [COMMENT])
    result = audit(tmp_path, "z2")
    assert result.state == "truncated"
    assert result.detail == "no header line at all"
