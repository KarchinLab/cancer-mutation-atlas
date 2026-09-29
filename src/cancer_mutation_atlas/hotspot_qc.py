"""Hotspot presence and site-specific prevalence, including absent alleles."""

from __future__ import annotations

import csv
import json
import sqlite3
from collections import Counter
from pathlib import Path

from cancer_mutation_atlas.germline import VariantKey
from cancer_mutation_atlas.oncotree import OncoTree
from cancer_mutation_atlas.opencravat import _coverage_at


def _selected_rows(path: Path, keys: set[VariantKey]) -> dict[VariantKey, dict[str, str]]:
    selected = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["contig"], int(row["start"]), row["ref"], row["alt"])
            if key in keys:
                selected[key] = row
    return selected


def evaluate_hotspots(
    audit: Path,
    atlas: Path,
    unfiltered: Path,
    coverage: Path,
    oncotree: Path,
    outcomes: Path | None = None,
) -> dict:
    payload = json.loads(audit.read_text())
    entries = payload["entries"] if isinstance(payload, dict) else payload
    if not entries:
        raise ValueError("Empty hotspot audit: cannot assess hotspot completeness")
    keys = {(a[0], int(a[1]), a[2], a[3]) for e in entries for a in e["alleles"]}
    final, before = _selected_rows(atlas, keys), _selected_rows(unfiltered, keys)
    decisions = _selected_rows(outcomes, keys) if outcomes else {}
    tree = OncoTree.from_path(oncotree)
    rows = []
    cache = {}
    # Read-only connection: a misspelled input must not create an empty database.
    with sqlite3.connect(coverage.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        for key in sorted(keys):
            chrom, pos, _ref, _alt = key
            if (chrom, pos) not in cache:
                cache[chrom, pos] = _coverage_at(conn, chrom, pos)
            direct_den = cache[chrom, pos]
            direct_num = {}
            if key in before:
                record = before[key]
                direct_num = dict(
                    zip(
                        record["oncotree_types"].split(","),
                        map(int, record["oncotree_variant_counts"].split(",")),
                    )
                )
            denominators: Counter[str] = Counter()
            numerators: Counter[str] = Counter()
            for code in direct_den.keys() | direct_num.keys():
                for ancestor in tree.ancestors(code):
                    denominators[ancestor] += direct_den.get(code, 0)
                    numerators[ancestor] += direct_num.get(code, 0)
            n, k = sum(direct_den.values()), sum(direct_num.values())
            eligible = [
                (numerators[c] / d, c, numerators[c], d) for c, d in denominators.items() if d > 50
            ]
            best = max(eligible, default=None)
            status = decisions.get(key, {}).get("status", "Unassessed")
            if key not in before:
                status = "Not found"
            if status in {"Found / retained", "Rescued"} and key not in final:
                raise ValueError(f"Hotspot outcome disagrees with final atlas: {key}")
            if status == "PoN excluded" and key in final:
                raise ValueError(f"PoN-excluded hotspot present in final atlas: {key}")
            rows.append(
                {
                    "key": list(key),
                    "status": status,
                    "carriers": k,
                    "covered": n,
                    "frequency": k / n if n else None,
                    "best_frequency": best[0] if best else None,
                    "best_node": best[1] if best else None,
                    "best_carriers": best[2] if best else None,
                    "best_covered": best[3] if best else None,
                }
            )
    lookup = {tuple(r["key"]): r for r in rows}
    for row in rows:
        row["hotspot_sites"] = []
    for entry in entries:
        for allele in entry["alleles"]:
            lookup[tuple(allele)]["hotspot_sites"].append(f"{entry['gene']} {entry['change']}")
    summary: dict[str, Counter[str]] = {}
    for entry in entries:
        matched = [lookup[tuple(a)] for a in entry["alleles"]]
        states = {r["status"] for r in matched}
        entry["carriers"] = sum(r["carriers"] for r in matched)
        entry["pon_excluded_carriers"] = sum(
            r["carriers"] for r in matched if r["status"] == "PoN excluded"
        )
        # Gene-wide annotation counts do not show that a protected site was missed.
        site_issues = [
            i
            for i in entry["issues"]
            if not (
                i.startswith("Selected transcript absent for ")
                or "variants lack a usable coding HGVS interval" in i
                or "variants have conflicting selected-transcript coding intervals" in i
            )
        ]
        # Any PoN loss wins: a surviving variant must not hide excluded carriers.
        status = next(
            (v for v in ("PoN excluded", "Rescued", "Found / retained") if v in states), None
        )
        if status is None:
            status = "Unassessed" if site_issues or "Unassessed" in states else "Not found"
        entry["status"] = status
        summary.setdefault(entry["sheet"], Counter())[status] += 1
    found_entries = sum(e["status"] in {"Rescued", "Found / retained"} for e in entries)
    unresolved = sum(e["status"] == "Unassessed" for e in entries)
    return {
        "entries": entries,
        "alleles": rows,
        "summary": summary,
        "total": len(entries),
        "found": found_entries,
        "unresolved": unresolved,
        "missing": sum(e["status"] == "Not found" for e in entries),
        "all_found": found_entries == len(entries),
    }


OUTCOMES = ("Found / retained", "Rescued", "PoN excluded", "Not found", "Unassessed")


def write_hotspot_supplements(qc: dict, directory: Path) -> None:
    """Write one row per site and one row per distinct nucleotide variant."""
    directory.mkdir(parents=True, exist_ok=True)
    for filename, records in (
        ("hotspot_sites.tsv", qc["entries"]),
        ("hotspot_variants.tsv", qc["alleles"]),
    ):
        fields = list(dict.fromkeys(k for row in records for k in row))
        with (directory / filename).open("w") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for row in records:
                writer.writerow(
                    {k: json.dumps(v) if isinstance(v, (list, dict)) else v for k, v in row.items()}
                )


def hotspot_section(qc: dict, rescued: int | None, artifact_rescued: int | None = None) -> str:
    """Render site outcomes by sheet and pre-filter variant frequencies."""
    from html import escape

    import plotly.graph_objects as go

    from cancer_mutation_atlas.report import _card, _div

    entries, alleles = qc["entries"], qc["alleles"]
    labels: dict[tuple, set[str]] = {}
    for e in entries:
        for a in e["alleles"]:
            labels.setdefault(tuple(a), set()).add(f"{e['gene']} {e['change']}")
    cards = (
        '<div class="cards">'
        + _card(f"{qc['found']:,} / {qc['total']:,}", "Hotspot sites fully retained")
        + _card(str(rescued) if rescued is not None else "N/A", "Distinct variants rescued")
        + "</div>"
    )
    verdict = (
        "PASS: every hotspot site is fully retained."
        if qc["all_found"]
        else "CHECK: some hotspot sites lost variants to a PoN, or are absent or unassessed."
    )
    body = f"<p><strong>{verdict}</strong></p>" + cards
    body += (
        '<p class="desc">This table counts <b>hotspot sites</b>, not nucleotide variants. '
        "A site is a generalized codon: one coding codon, a listed indel interval, or the "
        "protected splice positions associated with a splice-codon label. Multiple source "
        "protein changes at the same site are merged. Each site can overlap several distinct "
        "nucleotide variants with different filter outcomes.</p>"
        '<p class="desc">Each site is counted once: <b>PoN excluded</b> if any overlapping '
        "variant was excluded by a Panel of Normals, even when other variants at the site "
        "survived; otherwise <b>Rescued</b> if any variant exceeded the population-frequency "
        "threshold and was retained by hotspot rescue; otherwise <b>Found / retained</b> if "
        "every observed variant passed without rescue; otherwise <b>Not found</b> if no "
        "matching variant was identified in the input atlas. The site TSV gives each site's "
        "pre-filter carriers and those lost to PoN exclusion. "
        "<b>Unassessed</b> denotes an unresolved site definition or unavailable filter outcome. "
        "A missing annotation on another transcript elsewhere in the gene does not make a site "
        "unassessed. Not found does not prove biological absence: annotation limitations can "
        "prevent identification. Study-preparation exclusions precede this assessment.</p>"
    )
    body += (
        "<table><thead><tr><th>Sheet</th>"
        + "".join(f"<th>{escape(v)}</th>" for v in (*OUTCOMES, "Total"))
        + "</tr></thead><tbody>"
    )
    totals: Counter[str] = Counter()
    for sheet, counts in sorted(qc["summary"].items()):
        totals.update(counts)
        body += (
            "<tr><td>"
            + escape(sheet)
            + "</td>"
            + "".join(f"<td>{counts.get(v, 0):,}</td>" for v in OUTCOMES)
            + f"<td>{sum(counts.values()):,}</td></tr>"
        )
    body += "<tr><th>Total</th>" + "".join(f"<td>{totals[v]:,}</td>" for v in OUTCOMES)
    body += f"<td>{sum(totals.values()):,}</td></tr></tbody></table>"
    body += (
        '<p class="desc">Sites represented in both sheets occupy a combined sheet row, '
        "so totals do not double-count them. Download the "
        '<a href="hotspot_sites.tsv">site outcomes and annotation details (TSV)</a> or '
        '<a href="hotspot_variants.tsv">matching nucleotide variants and frequencies (TSV)</a>.</p>'
        "<h3>Hotspot variant frequencies before germline filtering</h3>"
        '<p class="desc">Each point is one nucleotide variant. The plot compares its prevalence '
        "across CMA with its highest prevalence in an OncoTree subset, showing how strongly "
        "it is concentrated in particular cancer types. Colors show the actual filter outcome. "
        "Both axes use pre-filter counts, so PoN-excluded variants retain their observed frequencies. "
        "Sites with no observed variant have no point.</p>"
    )
    fig = go.Figure()
    for status in sorted({r["status"] for r in alleles}):
        points = [
            r
            for r in alleles
            if r["status"] == status
            and r["carriers"] > 0
            and r["best_frequency"] is not None
            and r["frequency"] is not None
        ]
        if not points:
            continue
        hover = []
        for r in points:
            name = escape("; ".join(sorted(labels[tuple(r["key"])])))
            hover.append(
                f"{name}<br>{escape(str(r['key']))}<br>"
                f"CMA: {r['carriers']}/{r['covered']}<br>"
                f"{escape(r['best_node'])}: {r['best_carriers']}/{r['best_covered']}"
            )
        fig.add_trace(
            go.Scatter(
                x=[r["frequency"] for r in points],
                y=[r["best_frequency"] for r in points],
                mode="markers",
                name=status,
                text=hover,
                hovertemplate="%{text}<br>CMA %{x:.3%}<br>Peak %{y:.3%}<extra></extra>",
            )
        )
    # Limit the equality line to plotted x values so it cannot expand the
    # CMA-wide axis to the much larger peak OncoTree frequency.
    maximum = max(
        (
            r["frequency"]
            for r in alleles
            if r["frequency"] is not None and r["best_frequency"] is not None
        ),
        default=0,
    )
    fig.add_shape(
        type="line", x0=0, y0=0, x1=maximum, y1=maximum, line={"color": "#94a3b8", "dash": "dot"}
    )
    fig.update_layout(
        height=480,
        template="plotly_white",
        xaxis_title="CMA-wide frequency (covered patient units)",
        yaxis_title="Highest OncoTree frequency (>50 covered patient units)",
        xaxis_tickformat=".1%",
        yaxis_tickformat=".1%",
        legend={"orientation": "h", "y": -0.25},
    )
    body += _div(fig)
    body += (
        '<p class="desc">Each point is a unique GRCh38 allele. Both carrier and site-specific '
        "coverage counts are summed from direct OncoTree assignments into every ancestor, "
        "including the root. The axes scale independently; the dotted line marks equal global "
        "and peak frequency over the observed CMA-wide range. Linear axes "
        "use pre-filter carrier counts. Variants with no eligible node or no coverage "
        "remain in the supplemental TSV. "
        "Counts use CMA patient units, not raw samples; frequencies across overlapping ancestor "
        "nodes are never added together.</p>"
    )

    return body
