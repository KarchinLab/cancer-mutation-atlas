"""Match observed DNA variants to Hotspots v3 on OncoKB's GRCh38 transcripts.

OpenCRAVAT supplies the protein consequence of each observed variant. A variant
matches when its affected coding interval overlaps a listed hotspot site on the
selected transcript. Alternate protein identity does not restrict rescue.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path

from cancer_mutation_atlas.opencravat import normalize_protein_change


def protein_key(value: str) -> str:
    """Unify one/three-letter HGVS and synonymous notation, preserving positions."""
    value = value.rsplit(":", 1)[-1].removeprefix("p.").strip("()")
    # Only convert three-letter notation when the leading residue uses it.
    # In one-letter delins, an inserted sequence such as MET means three residues.
    key = (
        (normalize_protein_change(value) or "")
        if re.match(r"[A-Za-z]{3}\d", value)
        else value.upper()
    )
    key = re.sub(r"^([A-Z*])(\d+)=$", r"\1\2\1", key)
    # The workbook identifies a stop-loss by the replacement residue; HGVS
    # additionally describes the extension to the next stop.
    return re.sub(r"^(\*\d+[A-Z])EXT\*(?:\d+|\?)$", r"\1", key)


def load_protein_hotspots(workbook: Path) -> list[dict]:
    import pandas as pd

    entries: dict[tuple, dict] = {}
    # The v3 download has an .xls suffix but contains an XLSX workbook.
    with pd.ExcelFile(workbook, engine="openpyxl") as book:
        for sheet in ("SNV_Variants", "INDEL_Variants"):
            frame = book.parse(sheet, dtype=str)
            assert isinstance(frame, pd.DataFrame)
            frame = frame.fillna("")
            required = {
                "Hugo_Symbol",
                "Codon_Position",
                "Reference_Amino_Acid",
                "Variant_Amino_Acid",
                "Hotspot_Version",
            }
            if not required <= set(frame.columns):
                raise ValueError(f"{sheet}: missing columns {required - set(frame.columns)}")
            for row in frame.to_dict("records"):
                gene = row["Hugo_Symbol"].strip()
                position = row["Codon_Position"].strip()
                change = row["Variant_Amino_Acid"].strip()
                kind = "splice" if change == "sp" else "protein"
                if sheet == "SNV_Variants":
                    change = (
                        f"X{position}_splice"
                        if kind == "splice"
                        else row["Reference_Amino_Acid"].strip() + position + change
                    )
                change = protein_key(change)
                if not gene or not change or not re.search(r"\d", change):
                    raise ValueError(f"Invalid hotspot in {sheet}: {row}")
                bounds = re.match(r"^[A-Z*](\d+)(?:_[A-Z*](\d+))?", change)
                if not bounds:
                    raise ValueError(f"Cannot identify hotspot interval: {gene} {change}")
                start, end = int(bounds[1]), int(bounds[2] or bounds[1])
                label = (
                    f"splice {start}"
                    if kind == "splice"
                    else f"codon {start}"
                    if start == end
                    else f"codons {start}–{end}"
                )
                entry = entries.setdefault(
                    (gene, kind, start, end),
                    {
                        "gene": gene,
                        "position": position,
                        "change": label,
                        "source_changes": [],
                        "start_codon": start,
                        "end_codon": end,
                        "sheet": sheet,
                        "sheets": [],
                        "kind": kind,
                        "versions": [],
                        "alleles": [],
                        "issues": [],
                        "transcript": "",
                        "transcripts_used": [],
                    },
                )
                if sheet not in entry["sheets"]:
                    entry["sheets"].append(sheet)
                entry["sheet"] = " + ".join(sorted(entry["sheets"]))
                if change not in entry["source_changes"]:
                    entry["source_changes"].append(change)
                version = row["Hotspot_Version"]
                if version not in entry["versions"]:
                    entry["versions"].append(version)
    if not entries:
        raise ValueError("Hotspots workbook contains no variant entries")
    return list(entries.values())


def load_oncokb_transcripts(path: Path) -> tuple[dict[str, str], dict[str, str]]:
    """Read a saved OncoKB Cancer Gene List, requiring its GRCh38 ENST column."""
    selected: dict[str, str] = {}
    candidates: dict[str, set[str]] = defaultdict(set)
    symbols = set()
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"Hugo Symbol", "GRCh38 Isoform"} <= set(reader.fieldnames or []):
            raise ValueError("Expected OncoKB Cancer Gene List with GRCh38 Isoform column")
        for row in reader:
            gene, transcript = row["Hugo Symbol"].strip(), row["GRCh38 Isoform"].strip()
            symbols.add(gene)
            for alias in row.get("Gene Aliases", "").split(","):
                if alias.strip():
                    candidates[alias.strip()].add(gene)
            if not re.fullmatch(r"ENST\d+(?:\.\d+)?", transcript):
                continue
            if gene in selected and selected[gene] != transcript:
                raise ValueError(f"Conflicting OncoKB transcripts for {gene}")
            selected[gene] = transcript
    if not selected:
        raise ValueError("OncoKB file contains no GRCh38 ENST transcripts")
    # Official symbols take precedence; an alias shared by genes is not resolved.
    aliases = {
        alias: next(iter(genes))
        for alias, genes in candidates.items()
        if len(genes) == 1 and alias not in symbols
    }
    return selected, aliases


def transcript_matches(selected: str, observed: str) -> bool:
    return selected == (observed if "." in selected else observed.split(".")[0])


def coding_span(value: str) -> tuple[tuple[int, int], tuple[int, int], bool] | None:
    """Read the affected transcript interval; intronic offsets remain intronic."""
    point = r"(-?\d+|\*\d+)([+-]\d+)?"
    match = re.fullmatch(
        r"c\."
        + point
        + r"(?:_"
        + point
        + r")?(delins[ACGTN]+|del[ACGTN]*|dup[ACGTN]*|ins[ACGTN]+|[ACGTN]+>[ACGTN]+)",
        value,
    )
    if not match:
        return None

    def parse(base: str, offset: str | None) -> tuple[int, int]:
        return (10**12 + int(base[1:]) if base.startswith("*") else int(base), int(offset or 0))

    start = parse(match[1], match[2])
    end = parse(match[3], match[4]) if match[3] else start
    if end < start:
        return None
    return start, end, match[5].startswith("ins")


def overlaps_site(entry: dict, span: tuple[tuple[int, int], tuple[int, int], bool]) -> bool:
    start, end, insertion = span
    if entry["kind"] == "splice":
        targets = {tuple(p) for p in entry["targets"]}
        if insertion:
            return start in targets and end in targets
        return any(start <= point <= end for point in targets)
    lo, hi = entry["start_codon"] * 3 - 2, entry["end_codon"] * 3
    if insertion:
        return start[1] == end[1] == 0 and (lo, 0) <= start < end <= (hi, 0)
    # Exclude purely intronic changes, even when a codon is split by that intron.
    first_coding = start[0] + (start[1] > 0)
    last_coding = end[0] - (end[1] < 0)
    return max(lo, first_coding) <= min(hi, last_coding)


def prepare_hotspots(
    workbook: Path,
    oncokb: Path,
    oc_database: Path,
    output: Path,
    audit: Path,
    splice_reference: Path | None = None,
) -> list[dict]:
    entries = load_protein_hotspots(workbook)
    transcripts, aliases = load_oncokb_transcripts(oncokb)
    # Both X91 and R153 agree with this exon-4-skipping isoform.
    # See notes/2026-09-19-hotspot-splice-site-distribution.md.
    transcripts["RBM10"] = "ENST00000345781"
    splice_path = splice_reference or Path(__file__).parent / "data" / "hotspot_splice_sites.json"
    splice_sites = {
        (r["gene"], r["codon"]): r for r in json.loads(splice_path.read_text())["sites"]
    }
    merged = {}
    for entry in entries:
        source_gene = entry["gene"]
        entry["gene"] = aliases.get(source_gene, source_gene)
        entry["source_genes"] = [source_gene]
        key = (entry["gene"], entry["kind"], entry["start_codon"], entry["end_codon"])
        if key in merged:
            existing = merged[key]
            for field in ("source_genes", "versions", "source_changes", "sheets"):
                existing[field] = sorted(set(existing[field] + entry[field]))
            existing["sheet"] = " + ".join(existing["sheets"])
        else:
            merged[key] = entry
        if entry["kind"] == "splice":
            source = splice_sites.get((source_gene, entry["start_codon"]))
            entry["targets"] = source["targets"] if source else []
            if source and source.get("coordinate_correction"):
                entry["coordinate_correction"] = source["coordinate_correction"]
                entry["source_targets"] = source["source_targets"]
            if not source:
                entry["issues"].append("No audited splice targets for this source entry")
            elif not transcript_matches(source["transcript"], transcripts.get(str(entry["gene"]), "")):
                entry["issues"].append("Splice targets were validated on a different transcript")
                entry["targets"] = []
            elif source.get("issue"):
                entry["issues"].append(source["issue"])
                entry["targets"] = []
    entries = list(merged.values())
    by_gene: dict[str, list[int]] = defaultdict(list)
    for index, entry in enumerate(entries):
        by_gene[entry["gene"]].append(index)
    alleles: dict[int, set] = defaultdict(set)
    used: dict[str, set[str]] = defaultdict(set)
    missing_transcript: Counter[str] = Counter()
    unparsed: Counter[str] = Counter()
    conflicts: Counter[str] = Counter()
    total = empty = 0
    columns = [
        "original_input__chrom",
        "original_input__pos",
        "original_input__ref_base",
        "original_input__alt_base",
        "base__all_mappings",
    ]
    with closing(sqlite3.connect(oc_database.resolve().as_uri() + "?mode=ro", uri=True)) as conn:
        available = {r[1] for r in conn.execute("PRAGMA table_info(variant)")}
        if not set(columns) <= available:
            raise ValueError(f"OpenCRAVAT variant table missing {set(columns) - available}")
        for chrom, pos, ref, alt, raw in conn.execute(
            "SELECT " + ",".join(columns) + " FROM variant"
        ):
            total += 1
            mappings = json.loads(raw) if raw else {}
            if not isinstance(mappings, dict):
                raise TypeError("Invalid OpenCRAVAT all_mappings: expected gene mapping object")
            if not mappings:
                empty += 1
            key = (chrom if chrom.startswith("chr") else "chr" + chrom, int(pos), ref, alt)
            canonical_mappings: dict[str, list] = defaultdict(list)
            for source_gene, values in mappings.items():
                if not isinstance(source_gene, str) or not isinstance(values, list):
                    raise TypeError("OpenCRAVAT gene mappings must be lists keyed by gene symbol")
                canonical_mappings[aliases.get(source_gene, source_gene)].extend(values)
            for gene in by_gene.keys() & canonical_mappings.keys():
                selected = transcripts.get(gene)
                if not selected:
                    continue
                spans = set()
                has_selected = False
                for mapping in canonical_mappings[gene]:
                    if not isinstance(mapping, list) or len(mapping) < 5:
                        raise ValueError(f"Invalid OpenCRAVAT mapping for {gene}: {mapping}")
                    observed = str(mapping[3])
                    if transcript_matches(selected, observed):
                        has_selected = True
                        used[gene].add(observed)
                        spans.add(coding_span(mapping[4] or ""))
                if not has_selected:
                    missing_transcript[gene] += 1
                    continue
                if len(spans) > 1:
                    conflicts[gene] += 1
                    continue
                span = next(iter(spans))
                if span is None:
                    unparsed[gene] += 1
                    continue
                for index in by_gene[gene]:
                    if overlaps_site(entries[index], span):
                        alleles[index].add(key)
    if total and total == empty:
        raise ValueError("OpenCRAVAT all_mappings is empty for every variant")
    for index, entry in enumerate(entries):
        gene = entry["gene"]
        entry["transcript"] = transcripts.get(gene, "")
        entry["transcript_override"] = gene == "RBM10"
        entry["transcripts_used"] = sorted(used[gene])
        entry["alleles"] = sorted(alleles[index])
        if gene not in transcripts:
            entry["issues"].append("No OncoKB GRCh38 ENST transcript")
        if missing_transcript[gene]:
            entry["issues"].append(
                f"Selected transcript absent for {missing_transcript[gene]} variants annotated to this gene"
            )
        if unparsed[gene]:
            entry["issues"].append(f"{unparsed[gene]} variants lack a usable coding HGVS interval")
        if conflicts[gene]:
            entry["issues"].append(
                f"{conflicts[gene]} variants have conflicting selected-transcript coding intervals"
            )
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "Hugo_Symbol",
                "Hotspot_Site",
                "Chromosome",
                "Start_Position",
                "Reference_Allele",
                "Variant_Allele",
            ]
        )
        for entry in entries:
            for allele in entry["alleles"]:
                writer.writerow([entry["gene"], entry["change"], *allele])
    provenance = {
        name: {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
        for name, path in (
            ("workbook", workbook),
            ("oncokb", oncokb),
            ("splice_sites", splice_path),
        )
    }
    audit.parent.mkdir(parents=True, exist_ok=True)
    audit.write_text(
        json.dumps(
            {
                "schema_version": 3,
                "matching_policy": "site_overlap",
                "entries": entries,
                "provenance": provenance,
                "oc_database": str(oc_database),
                "variants_scanned": total,
                "variants_without_mappings": empty,
            },
            indent=2,
        )
        + "\n"
    )
    return entries
