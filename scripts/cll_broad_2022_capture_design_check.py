#!/usr/bin/env python3
"""Test whether Broad ICE is really cll_broad_2022's capture design, and say
which of its samples the design may be applied to.

CMA-76 banked `broad_ice_exome` (Broad ICE `whole_exome_illumina_coding_v1`) as
cll_broad_2022's coverage design, but CMA-48 flagged it as an unconfirmed proxy:
Knisbacher et al. never name a capture kit, and the study is a six-cohort
meta-analysis (ICGC, GCLLSG, DFCI, NHLBI, MDACC, UCSD) whose sites could
plausibly have used different kits.  CMA-81 asked whether the paper's
Supplementary Table 1 carries a per-cohort kit column.  It does not -- neither
does any other supplementary table, nor the Methods, nor the CLL-map portal, nor
cBioPortal (whose `SEQUENCING_PLATFORM` column holds only WES / WGS / WES-WGS).
No document names the kit, so this script asks the calls instead.

The test is a falsification, and it only runs one way.  A capture cannot produce
a somatic call in territory it never baited, so a design that fails to contain a
cohort's calls is ruled out for that cohort; a design that does contain them is
merely *not* ruled out.  That asymmetry is enough here because the candidate
designs differ sharply in how much CDS they target (`--section cds`): the
Agilent SureSelect designs cover 81-92% of canonical CDS, so if any cohort had
been captured with one, ~8-19% of its coding calls would sit outside it.

Three passes over cBioPortal's own copy of the study MAF (which is the paper's
Supplementary Table 3a, re-annotated -- the same 40,401 coding calls):

    coverage    per cohort, the share of calls each design contains, unpadded
                and at the atlas's 15 bp `coverage_pad_bp`.
    exclusive   per cohort, calls landing in ICE-only territory (ICE minus each
                alternative).  A cohort captured with the alternative could not
                have any; the per-sample zero counts are checked against a
                Poisson expectation so a *subset* of samples on another kit
                would also show up.
    residual    every call left outside ICE + pad, listed individually.

Nothing here reads the `prepared/` tree or any controlled data: the study MAF,
the clinical files and the panel matrix come from the public cBioPortal datahub,
ICE from Broad's public reference bucket, and the comparator designs from
AstraZeneca-NGS/reference_data.  All coordinates stay on hg19/b37, which is what
the study called against -- no liftover is involved, so no liftover artifact can
be mistaken for a design mismatch.

Usage:
    uv run python scripts/cll_broad_2022_capture_design_check.py \\
        [--cache-dir DIR] [--pad 15] [--section all] [--out-json FILE]

Output is a handful of summary tables plus the residual call list, and is safe
to copy anywhere: it is aggregate counts over already-public data.
"""

from __future__ import annotations

import argparse
import bisect
import collections
import csv
import json
import math
import sys
import urllib.request
from pathlib import Path

DATAHUB = (
    "https://media.githubusercontent.com/media/cBioPortal/datahub/master/"
    "public/cll_broad_2022/{name}"
)
BROAD_ICE_HG19_URL = (
    "https://storage.googleapis.com/gcp-public-data--broad-references/hg19/v0/"
    "HybSelOligos/whole_exome_illumina_coding_v1/"
    "whole_exome_illumina_coding_v1.Homo_sapiens_assembly19.targets.interval_list"
)
AZ_BED_URL = (
    "https://raw.githubusercontent.com/AstraZeneca-NGS/reference_data/master/hg19/bed/{name}"
)

# Comparator capture designs, hg19, from AstraZeneca-NGS/reference_data.  These
# stand in for the kits the non-Broad cohorts might plausibly have used; the
# Agilent series is the one CMA-81 named as the specific worry.
COMPARATORS = {
    "Agilent_V2": "Exome-Agilent_V2.bed",
    "Agilent_V4": "Exome-Agilent_V4.bed",
    "Agilent_V5": "Exome-Agilent_V5.bed",
    "Agilent_V5_UTR": "Exome-Agilent_V5_UTR.bed",
    "Agilent_V6": "Exome-Agilent_V6.bed",
    "IDT_xGen_V1": "Exome-IDT_V1.bed",
    "NimbleGen_MedExome": "Exome-MedExome.bed",
}
CDS_BED = "CDS-canonical.bed"

# The cohort a sample belongs to is carried per *patient* in cBioPortal's
# clinical file; a few sample rows have no patient row, so the sample-id prefix
# is kept as a fallback and the two are cross-checked in `load_samples`.
PREFIX_COHORT = {
    "SCLL": "ICGC",
    "GCLL": "GCLLSG",
    "DFCI": "DFCI",
    "NHLBI": "NHLBI",
    "MDAC": "MDACC",
    "CRC": "UCSD",
    "JB": "DFCI",
}
COHORT_ORDER = ["ICGC", "GCLLSG", "DFCI", "NHLBI", "MDACC", "UCSD"]


# --- Fetching --------------------------------------------------------------


def fetch(url: str, cache_dir: Path) -> Path:
    dest = cache_dir / url.rsplit("/", 1)[-1]
    if dest.exists():
        return dest
    cache_dir.mkdir(parents=True, exist_ok=True)
    print(f"  downloading {url}", file=sys.stderr)
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(url) as r, open(tmp, "wb") as f:
        while chunk := r.read(1 << 20):
            f.write(chunk)
    tmp.rename(dest)
    return dest


# --- Interval sets ---------------------------------------------------------


def normalise_contig(contig: str) -> str:
    contig = str(contig).removeprefix("chr")
    return "MT" if contig == "M" else contig


def _merge(by_contig: dict[str, list[tuple[int, int]]]) -> dict[str, tuple[list, list]]:
    """Sort and merge overlapping/touching intervals; index as parallel lists."""
    out = {}
    for contig, intervals in by_contig.items():
        intervals.sort()
        merged: list[list[int]] = []
        for start, end in intervals:
            if merged and start <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([start, end])
        out[contig] = ([s for s, _ in merged], [e for _, e in merged])
    return out


def load_bed(path: Path) -> dict[str, tuple[list, list]]:
    """Read a 0-based half-open BED into a merged interval index."""
    by_contig: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            by_contig[normalise_contig(fields[0])].append((int(fields[1]), int(fields[2])))
    return _merge(by_contig)


def load_interval_list(path: Path) -> dict[str, tuple[list, list]]:
    """Read a Picard interval_list (1-based inclusive) into the same index."""
    by_contig: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    with open(path) as f:
        for line in f:
            if line.startswith("@"):
                continue
            fields = line.split("\t")
            by_contig[normalise_contig(fields[0])].append((int(fields[1]) - 1, int(fields[2])))
    return _merge(by_contig)


def covers(design, contig: str, start: int, end: int, pad: int) -> bool:
    """Does `design` (padded by `pad`) overlap the half-open span [start, end)?"""
    index = design.get(contig)
    if index is None:
        return False
    starts, ends = index
    i = bisect.bisect_right(starts, end - 1 + pad) - 1
    return i >= 0 and start < ends[i] + pad


def total_bp(design) -> int:
    return sum(e - s for starts, ends in design.values() for s, e in zip(starts, ends))


def overlap_bp(target, design) -> tuple[int, int]:
    """(bp of `target` overlapped by `design`, total bp of `target`)."""
    covered = total = 0
    for contig, (t_starts, t_ends) in target.items():
        index = design.get(contig)
        for start, end in zip(t_starts, t_ends):
            total += end - start
            if index is None:
                continue
            d_starts, d_ends = index
            i = max(bisect.bisect_right(d_starts, start) - 1, 0)
            while i < len(d_starts) and d_starts[i] < end:
                covered += max(0, min(end, d_ends[i]) - max(start, d_starts[i]))
                i += 1
    return covered, total


# --- Study data ------------------------------------------------------------


def _read_cbioportal_tsv(path: Path) -> list[dict]:
    """DictReader over a cBioPortal data file, skipping its `#` header block."""
    with open(path) as f:
        rows = [line for line in f if not line.startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


def load_samples(cache_dir: Path) -> dict[str, dict]:
    """Sample -> cohort / assay / mutation-profile panel, from cBioPortal."""
    sample_rows = _read_cbioportal_tsv(fetch(DATAHUB.format(name="data_clinical_sample.txt"), cache_dir))
    patient_rows = _read_cbioportal_tsv(fetch(DATAHUB.format(name="data_clinical_patient.txt"), cache_dir))
    panel_rows = _read_cbioportal_tsv(fetch(DATAHUB.format(name="data_gene_panel_matrix.txt"), cache_dir))

    cohort_of_patient = {r["PATIENT_ID"]: r["COHORT"] for r in patient_rows}
    panel_of_sample = {r["SAMPLE_ID"]: r["mutations"] for r in panel_rows}

    samples, disagreements = {}, 0
    for row in sample_rows:
        sample = row["SAMPLE_ID"]
        by_prefix = PREFIX_COHORT.get(sample.split("-")[0])
        cohort = cohort_of_patient.get(row["PATIENT_ID"], by_prefix)
        if by_prefix is not None and cohort != by_prefix:
            disagreements += 1
        samples[sample] = {
            "cohort": cohort,
            "assay": row["SEQUENCING_PLATFORM"],
            "panel": panel_of_sample.get(sample, "NA"),
        }
    if disagreements:
        print(f"  note: {disagreements} samples where id prefix and COHORT disagree", file=sys.stderr)
    return samples


def load_calls(cache_dir: Path, samples: dict) -> list[dict]:
    path = fetch(DATAHUB.format(name="data_mutations.txt"), cache_dir)
    calls = []
    with open(path) as f:
        rows = [line for line in f if not line.startswith("#")]
    for row in csv.DictReader(rows, delimiter="\t"):
        if row["NCBI_Build"] != "GRCh37":
            sys.exit(f"ERROR: unexpected NCBI_Build {row['NCBI_Build']!r}; this check assumes hg19/b37")
        sample = row["Tumor_Sample_Barcode"]
        calls.append(
            {
                "contig": normalise_contig(row["Chromosome"]),
                "start": int(row["Start_Position"]) - 1,  # MAF is 1-based inclusive
                "end": int(row["End_Position"]),
                "sample": sample,
                "cohort": samples[sample]["cohort"],
                "gene": row["Hugo_Symbol"],
                "classification": row["Variant_Classification"],
            }
        )
    return calls


# --- Report sections -------------------------------------------------------


def _row(label: str, extra: str, values: dict, totals: dict) -> str:
    cells = "  ".join(
        f"{100 * values[c] / totals[c]:6.2f}%" if totals[c] else "     --"
        for c in COHORT_ORDER + ["ALL"]
    )
    return f"{label:20s} {extra:>8s}  {cells}"


def _header(first: str, extra: str) -> str:
    cells = "  ".join(f"{c:>7s}" for c in COHORT_ORDER + ["ALL"])
    return f"{first:20s} {extra:>8s}  {cells}"


def section_samples(samples: dict, calls: list[dict], out: dict) -> None:
    print("== which samples the design may be applied to")
    print("cBioPortal marks the mutation profile of every sequenced sample with the")
    print("generic panel id `WXS`, including samples the study only ever whole-genome")
    print("sequenced.  Its own SEQUENCING_PLATFORM column separates them:")
    print()
    by_assay = collections.Counter(s["assay"] for s in samples.values())
    with_calls = collections.Counter(
        samples[s]["assay"] for s in {c["sample"] for c in calls}
    )
    panel_wxs = collections.Counter(
        s["assay"] for s in samples.values() if s["panel"] == "WXS"
    )
    print(f"{'assay':12s} {'samples':>8s} {'panel=WXS':>10s} {'in the MAF':>11s}")
    for assay in ("WES", "WES/WGS", "WGS", "NA"):
        print(f"{assay:12s} {by_assay[assay]:8d} {panel_wxs[assay]:10d} {with_calls[assay]:11d}")
    exome = by_assay["WES"] + by_assay["WES/WGS"]
    print()
    print(f"  exome-captured samples (WES or WES/WGS): {exome}")
    print(f"  WGS-only samples wrongly carrying panel=WXS: {panel_wxs['WGS']}")
    print(f"  samples with at least one call in the MAF: {len({c['sample'] for c in calls})}")
    print()
    out["samples"] = {
        "by_assay": dict(by_assay),
        "panel_wxs_by_assay": dict(panel_wxs),
        "with_calls_by_assay": dict(with_calls),
        "exome_captured": exome,
    }


def section_coverage(calls, designs, pads, out) -> None:
    for pad in pads:
        print(f"== share of cll_broad_2022 coding calls each design contains (hg19, pad {pad} bp)")
        print(_header("design", "Mb"))
        rows = {}
        for name, design in designs.items():
            inside = collections.Counter()
            totals = collections.Counter()
            for call in calls:
                totals[call["cohort"]] += 1
                totals["ALL"] += 1
                if covers(design, call["contig"], call["start"], call["end"], pad):
                    inside[call["cohort"]] += 1
                    inside["ALL"] += 1
            print(_row(name, f"{total_bp(design) / 1e6:.1f}", inside, totals))
            rows[name] = {c: {"inside": inside[c], "total": totals[c]} for c in COHORT_ORDER + ["ALL"]}
        print()
        out.setdefault("coverage", {})[f"pad{pad}"] = rows


def section_exclusive(calls, ice, comparators, pad, out) -> None:
    print(f"== calls in ICE-only territory, i.e. ICE minus each alternative (pad {pad} bp)")
    print("A cohort captured with the alternative could not have produced these.  The")
    print("Poisson column is how many samples would show zero such calls by chance")
    print("given their own call counts -- a real subset on another kit would push the")
    print("observed count well above it.")
    print()
    calls_per_sample = collections.Counter(c["sample"] for c in calls)
    results = {}
    for name, design in comparators.items():
        exclusive = collections.Counter()
        totals = collections.Counter()
        per_sample = collections.Counter()
        for call in calls:
            totals[call["cohort"]] += 1
            totals["ALL"] += 1
            if covers(ice, call["contig"], call["start"], call["end"], pad) and not covers(
                design, call["contig"], call["start"], call["end"], pad
            ):
                exclusive[call["cohort"]] += 1
                exclusive["ALL"] += 1
                per_sample[call["sample"]] += 1
        rate = exclusive["ALL"] / totals["ALL"]
        observed_zero = sum(1 for s in calls_per_sample if per_sample[s] == 0)
        expected_zero = sum(math.exp(-rate * n) for n in calls_per_sample.values())
        print(_row(name, "ICE-only", exclusive, totals))
        print(
            f"{'':20s} {'':>8s}  samples with zero: observed {observed_zero}, "
            f"Poisson expectation {expected_zero:.0f} (of {len(calls_per_sample)})"
        )
        results[name] = {
            "by_cohort": {c: exclusive[c] for c in COHORT_ORDER + ["ALL"]},
            "rate": rate,
            "samples_zero_observed": observed_zero,
            "samples_zero_poisson": expected_zero,
        }
    print()
    out["ice_exclusive"] = results


def section_residual(calls, ice, pad, out) -> None:
    residual = [
        c for c in calls if not covers(ice, c["contig"], c["start"], c["end"], pad)
    ]
    print(f"== calls left outside ICE + {pad} bp: {len(residual)} of {len(calls)}")
    for call in sorted(residual, key=lambda c: (c["cohort"], c["sample"])):
        print(
            f"  {call['cohort']:7s} {call['sample']:12s} "
            f"chr{call['contig']}:{call['start'] + 1} {call['gene']} {call['classification']}"
        )
    print()
    out["residual"] = [
        {k: call[k] for k in ("cohort", "sample", "contig", "start", "gene", "classification")}
        for call in residual
    ]


def section_cds(designs, cds, out) -> None:
    print("== how complete each design is over canonical CDS (the falsification's power)")
    print(f"{'design':20s} {'Mb':>8s} {'CDS bp covered':>16s}")
    results = {}
    for name, design in designs.items():
        covered, total = overlap_bp(cds, design)
        print(f"{name:20s} {total_bp(design) / 1e6:8.1f} {100 * covered / total:15.2f}%")
        results[name] = {"bp": total_bp(design), "cds_fraction": covered / total}
    print()
    out["cds_completeness"] = results


# --- Main ------------------------------------------------------------------


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(".cache/cll_broad_2022_design_check"),
        help="where downloads are kept between runs (default: %(default)s)",
    )
    parser.add_argument(
        "--pad",
        type=int,
        default=15,
        help="padding applied to every design, matching the atlas's coverage_pad_bp "
        "(default: %(default)s).  The unpadded case is always reported too.",
    )
    parser.add_argument(
        "--section",
        choices=("all", "samples", "coverage", "exclusive", "residual", "cds"),
        default="all",
    )
    parser.add_argument("--out-json", type=Path, help="also write the numbers as JSON")
    args = parser.parse_args()

    print("Fetching inputs (public: cBioPortal datahub, Broad references, AZ reference_data)", file=sys.stderr)
    ice = load_interval_list(fetch(BROAD_ICE_HG19_URL, args.cache_dir))
    comparators = {
        name: load_bed(fetch(AZ_BED_URL.format(name=bed), args.cache_dir))
        for name, bed in COMPARATORS.items()
    }
    designs = {"broad_ice_exome": ice, **comparators}
    samples = load_samples(args.cache_dir)
    calls = load_calls(args.cache_dir, samples)
    print(f"  {len(calls)} calls over {len({c['sample'] for c in calls})} samples\n", file=sys.stderr)

    out: dict = {"pad": args.pad, "n_calls": len(calls)}
    want = args.section
    if want in ("all", "samples"):
        section_samples(samples, calls, out)
    if want in ("all", "coverage"):
        section_coverage(calls, designs, [0, args.pad], out)
    if want in ("all", "exclusive"):
        section_exclusive(calls, ice, comparators, args.pad, out)
    if want in ("all", "residual"):
        section_residual(calls, ice, args.pad, out)
    if want in ("all", "cds"):
        section_cds(designs, load_bed(fetch(AZ_BED_URL.format(name=CDS_BED), args.cache_dir)), out)

    if args.out_json:
        args.out_json.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
        print(f"wrote {args.out_json}", file=sys.stderr)


if __name__ == "__main__":
    main()
