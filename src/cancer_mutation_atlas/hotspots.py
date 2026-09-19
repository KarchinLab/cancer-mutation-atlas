"""Convert Cancer Hotspots protein entries into validated hg38 DNA alleles.

Each entry includes DNA codon changes and possible hg19 genomic positions.
Select codon changes that produce the entry's stated amino-acid change,
then test their possible genomic placements on both strands. Lift each
reference sequence to hg38 and check it against the reference genome.
Accept an allele only when its placement is unambiguous.

For example, EGFR T790M selects ACG -> ATG and resolves to
chr7:55181378 C>T. Entries that cannot be resolved remain in the QC audit.
"""

from __future__ import annotations

import csv
import json
import re
import subprocess
import tempfile
from collections import defaultdict
from dataclasses import asdict, dataclass
from itertools import product
from pathlib import Path

from cancer_mutation_atlas.germline import VariantKey

_CODE = dict(
    zip(
        ("".join(c) for c in product("TCAG", repeat=3)),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
)
_COMP = str.maketrans("ACGT", "TGCA")


def _rc(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _matches_deletion(ref: str, alt: str, target: str) -> bool:
    """Verify an indel's protein identity; marginal counts alone are insufficient."""
    match = re.fullmatch(r"([A-Z*])(\d+)(?:_([A-Z*])(\d+))?del", target)
    if not match or len(ref) % 3 or len(alt) % 3:
        return False
    before = "".join(_CODE[ref[i : i + 3]] for i in range(0, len(ref), 3))
    after = "".join(_CODE[alt[i : i + 3]] for i in range(0, len(alt), 3))
    while before and after and before[0] == after[0]:
        before, after = before[1:], after[1:]
    while before and after and before[-1] == after[-1]:
        before, after = before[:-1], after[:-1]
    first, start, last, end = match.groups()
    length = int(end) - int(start) + 1 if end else 1
    return (
        not after
        and len(before) == length
        and before.startswith(first)
        and before.endswith(last or first)
    )


@dataclass
class Hotspot:
    gene: str
    position: str
    change: str
    sheet: str
    source_positions: str
    alleles: list[VariantKey]
    issues: list[str]

    @property
    def label(self) -> str:
        return f"{self.gene} {self.position} {self.change}"


@dataclass(frozen=True)
class Candidate:
    chrom: str
    start: int  # BED start of full reference context
    ref: str
    alt: str


def candidates(row: dict[str, str], sheet: str) -> tuple[dict[str, set[Candidate]], list[str]]:
    """Resolve possible genomic placements for each codon change independently."""
    changes: dict[str, set[Candidate]] = {}
    issues = []
    target, _, target_count = row["Variant_Amino_Acid"].rpartition(":")
    positions = re.findall(r"(?:chr)?([\w]+):(\d+)_\d+", row["Genomic_Position"])
    raw_changes = row["Codon_Change"].split("|")
    # Indel protein strings cannot in general be uniquely linked to codon strings
    # using this aggregate workbook. Only a unique count match is usable.
    if sheet == "INDEL-hotspots":
        raw_changes = [c for c in raw_changes if c.rpartition(":")[2] == target_count]
        if len(raw_changes) != 1:
            return {}, ["Ambiguous indel protein-to-codon association"]
    for raw in raw_changes:
        pair = raw.rpartition(":")[0].upper().split("/")
        if len(pair) != 2:
            issues.append("Unsupported codon syntax")
            continue
        ref, alt = (p.replace("-", "") for p in pair)
        if not ref or any(b not in "ACGT" for b in ref + alt):
            issues.append("Missing or non-DNA reference context")
            continue
        if sheet == "SNV-hotspots":
            if len(ref) != 3 or len(alt) != 3:
                issues.append("Complex codon change requires individual source alleles")
                continue
            if _CODE[alt] != target:
                continue
        elif not _matches_deletion(ref, alt, target):
            issues.append("Indel protein identity cannot be resolved from aggregate codon data")
            continue
        if ref == alt:
            continue
        placements: set[Candidate] = set()
        for chrom, position in positions:
            for r, a in ((ref, alt), (_rc(ref), _rc(alt))):
                prefix = 0
                while prefix < min(len(r), len(a)) and r[prefix] == a[prefix]:
                    prefix += 1
                # The source position is the first changed/deleted base; for
                # insertions it is the base preceding the insertion (MAF).
                insertion = len(a) > len(r)
                start = int(position) - 1 - prefix + int(insertion)
                if start >= 0:
                    placements.add(Candidate(f"chr{chrom}", start, r, a))
        if placements:
            changes[raw] = placements
    if not changes:
        issues.append("No reconstructable allele")
    return changes, sorted(set(issues))


def prepare_hotspots(
    workbook: Path,
    chain: Path,
    liftover: Path,
    fasta_path: Path,
    output: Path,
    audit: Path,
) -> list[Hotspot]:
    """Lift complete allele contexts with BED6, validate, normalize, and audit."""
    import pandas as pd
    import pyfaidx

    from cancer_mutation_atlas.ref_validation import left_normalize

    entries: dict[tuple[str, str, str, str], tuple[Hotspot, dict[str, set[Candidate]]]] = {}
    with pd.ExcelFile(workbook) as book:
        for sheet in ("SNV-hotspots", "INDEL-hotspots"):
            parsed = book.parse(sheet)
            if not isinstance(parsed, pd.DataFrame):
                raise TypeError(f"Expected a single worksheet: {sheet}")
            df = parsed.fillna("").astype(str)
            required = {
                "Hugo_Symbol",
                "Amino_Acid_Position",
                "Variant_Amino_Acid",
                "Codon_Change",
                "Genomic_Position",
            }
            if not required.issubset(df.columns):
                raise ValueError(f"{sheet}: missing columns {required - set(df.columns)}")
            for row in df.to_dict("records"):
                gene, position = row["Hugo_Symbol"], row["Amino_Acid_Position"]
                change = row["Variant_Amino_Acid"].rpartition(":")[0]
                key = (sheet, gene, position, change)
                groups, issues = candidates(row, sheet)
                if key not in entries:
                    entries[key] = (
                        Hotspot(gene, position, change, sheet, row["Genomic_Position"], [], issues),
                        groups,
                    )
                else:
                    entry, previous = entries[key]
                    entry.issues = sorted(set(entry.issues + issues))
                    for raw, placements in groups.items():
                        previous.setdefault(raw, set()).update(placements)
    all_candidates = sorted(
        {c for _, groups in entries.values() for cs in groups.values() for c in cs},
        key=lambda c: (c.chrom, c.start, c.ref, c.alt),
    )
    validated: dict[Candidate, VariantKey] = {}
    with tempfile.TemporaryDirectory(prefix="cma-hotspots-") as temp:
        source, mapped, unmapped = (
            Path(temp) / name for name in ("in.bed", "out.bed", "unmapped.bed")
        )
        with source.open("w") as handle:
            for i, c in enumerate(all_candidates):
                handle.write(f"{c.chrom}\t{c.start}\t{c.start + len(c.ref)}\t{i}\t0\t+\n")
        subprocess.run(
            [str(liftover), "-minMatch=1.0", str(source), str(chain), str(mapped), str(unmapped)],
            check=True,
        )
        with pyfaidx.Fasta(str(fasta_path)) as fasta:
            mapped_rows: dict[int, list[list[str]]] = defaultdict(list)
            for line in mapped.read_text().splitlines():
                fields = line.split("\t")
                mapped_rows[int(fields[3])].append(fields)
            for index, mappings in mapped_rows.items():
                if len(mappings) != 1:
                    continue
                chrom, start, end, _, _, strand = mappings[0]
                c = all_candidates[index]
                ref, alt = (c.ref, c.alt) if strand == "+" else (_rc(c.ref), _rc(c.alt))
                pos = int(start) + 1
                if int(end) - int(start) != len(ref):
                    continue
                try:
                    actual = str(fasta[chrom][int(start) : int(end)]).upper()
                except KeyError:
                    continue
                if actual != ref:
                    continue
                # Minimal VCF representation; retain an anchor for indels.
                while ref and alt and ref[-1] == alt[-1]:
                    ref, alt = ref[:-1], alt[:-1]
                while ref and alt and ref[0] == alt[0]:
                    pos, ref, alt = pos + 1, ref[1:], alt[1:]
                if not ref or not alt:
                    if pos <= 1:
                        continue
                    anchor = str(fasta[chrom][pos - 2 : pos - 1]).upper()
                    pos, ref, alt = pos - 1, anchor + ref, anchor + alt
                pos, ref, alt = left_normalize(chrom, pos, ref, alt, fasta)
                validated[c] = (chrom, pos, ref, alt)
    for entry, groups in entries.values():
        alleles = set()
        for placements in groups.values():
            matches = {validated[c] for c in placements if c in validated}
            if len(matches) == 1:
                alleles.update(matches)
            elif matches:
                entry.issues.append("Ambiguous reference-matching placements")
            else:
                entry.issues.append("Unmapped or reference context mismatch")
        entry.alleles = sorted(alleles)
        entry.issues = sorted(set(entry.issues))
    result = [e for e, _ in entries.values()]
    if not any(e.alleles for e in result):
        raise ValueError("Hotspot conversion produced zero validated GRCh38 alleles")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "Hugo_Symbol",
                "Amino_Acid_Position",
                "Variant_Amino_Acid",
                "Chromosome",
                "Start_Position",
                "Reference_Allele",
                "Variant_Allele",
            ]
        )
        for entry in result:
            for chrom, pos, ref, alt in entry.alleles:
                writer.writerow([entry.gene, entry.position, entry.change, chrom, pos, ref, alt])
    audit.write_text(json.dumps([asdict(e) for e in result], indent=2) + "\n")
    return result
