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
) -> dict:
    payload = json.loads(audit.read_text())
    entries = payload["entries"] if isinstance(payload, dict) else payload
    if not entries:
        raise ValueError("Empty hotspot audit: cannot assess hotspot completeness")
    keys = {(a[0], int(a[1]), a[2], a[3]) for e in entries for a in e["alleles"]}
    final, before = _selected_rows(atlas, keys), _selected_rows(unfiltered, keys)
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
            if key in final:
                record = final[key]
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
            status = (
                "Found"
                if k
                else "Removed by germline/PoN filter"
                if key in before
                else "Absent before germline filter"
                if n
                else "No coverage"
            )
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
    found_keys = {tuple(r["key"]) for r in rows if r["carriers"] > 0}
    found_entries = sum(any(tuple(a) in found_keys for a in e["alleles"]) for e in entries)
    unresolved = sum(bool(e["issues"]) for e in entries)
    unannotated = payload.get("variants_without_mappings", 0) if isinstance(payload, dict) else 0
    return {
        "entries": entries,
        "alleles": rows,
        "total": len(entries),
        "found": found_entries,
        "unresolved": unresolved,
        "missing": len(entries) - found_entries,
        "unannotated": unannotated,
        "all_found": found_entries == len(entries) and unresolved == 0 and unannotated == 0,
    }


def hotspot_section(qc: dict, rescued: int | None, artifact_rescued: int | None = None) -> str:
    """Render completeness first, then an allele scatter and full audit tables."""
    from html import escape

    import plotly.graph_objects as go

    from cancer_mutation_atlas.report import _card, _div

    entries, alleles = qc["entries"], qc["alleles"]
    labels: dict[tuple, set[str]] = {}
    for e in entries:
        for a in e["alleles"]:
            labels.setdefault(tuple(a), set()).add(f"{e['gene']} {e['change']}")
    cards = '<div class="cards">' + _card(f"{qc['found']:,} / {qc['total']:,}", "Hotspots found")
    cards += _card(str(qc["missing"]), "Hotspots not found")
    cards += _card(str(qc["unresolved"]), "Hotspots with annotation issues")
    cards += _card(str(qc.get("unannotated", 0)), "Input variants without transcript mappings")
    cards += _card(
        str(rescued) if rescued is not None else "N/A", "Distinct variants rescued — germline"
    )
    if artifact_rescued is not None:
        cards += _card(str(artifact_rescued), "Mutation records rescued — REBC artifacts")
    cards += "</div>"
    verdict = (
        "PASS: every hotspot found; no annotation issues detected."
        if qc["all_found"]
        else ("CHECK: missing hotspots or annotation issues. See the audit below.")
    )
    body = f"<p><strong>{verdict}</strong></p>" + cards
    body += (
        '<p class="desc">Presence is assessed per distinct gene / hotspot interval across '
        "both workbook sheets; substitutions at the same site are merged. A site is found if at least "
        "one observed variant overlaps it on the selected GRCh38 transcript and "
        "has a carrier in the final atlas, regardless of alternate protein change. All matching variants are "
        "listed below. Missing transcripts and ambiguous consequences remain visible. "
        "Splice targets include the associated essential donor/acceptor bases and the eight "
        "explicitly listed exceptional positions. RBM10 uses ENST00000345781 to preserve "
        "the source numbering of X91 and R153; other genes use OncoKB-selected transcripts. "
        "Rescues count variants that exceeded the population-frequency threshold but survived "
        "because of hotspot membership; PoN exclusions cannot be rescued. REBC rescues, when "
        "shown, count input mutation records and must not be added to distinct-variant rescues.</p>"
    )
    fig = go.Figure()
    for status in sorted({r["status"] for r in alleles}):
        points = [
            r
            for r in alleles
            if r["status"] == status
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
    maximum = max((r["best_frequency"] or 0 for r in alleles), default=0) or 1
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
        "including the root. The dotted line is equal global and peak frequency. Linear axes "
        "retain zero-frequency alleles (which overlap at the origin); counts and tables expose "
        "every missing entry. Alleles with no eligible node or no coverage remain in the table. "
        "Counts use CMA patient units, not raw samples; frequencies across overlapping ancestor "
        "nodes are never added together.</p>"
    )

    def table(headers: list[str], records: list[list[str]]) -> str:
        return (
            '<div style="overflow:auto;max-height:500px"><table><thead><tr>'
            + "".join(f"<th>{escape(h)}</th>" for h in headers)
            + "</tr></thead><tbody>"
            + "".join(
                "<tr>" + "".join(f"<td>{escape(v)}</td>" for v in row) + "</tr>" for row in records
            )
            + "</tbody></table></div>"
        )

    lookup = {tuple(r["key"]): r for r in alleles}
    audit_rows = []
    for e in entries:
        found = any(lookup[tuple(a)]["carriers"] > 0 for a in e["alleles"])
        audit_rows.append(
            [
                e["gene"],
                e["position"],
                e["change"],
                e["sheet"],
                "Found" if found else "Not found",
                str(len(e["alleles"])),
                "; ".join(e["issues"]),
                e.get("transcript", ""),
                ", ".join(e.get("transcripts_used", [])),
                ", ".join(e.get("source_genes", [e["gene"]])),
                ", ".join(e.get("source_changes", [])),
            ]
        )
    audit_rows.sort(key=lambda r: (r[4] == "Found", not bool(r[6]), r[0], r[1]))
    body += "<h3>Every source hotspot</h3>" + table(
        [
            "Gene",
            "Protein position",
            "Hotspot site",
            "Sheet",
            "Presence",
            "Matching variants",
            "Annotation issues",
            "Selected transcript",
            "OpenCRAVAT transcript versions",
            "Workbook gene names",
            "Source protein changes",
        ],
        audit_rows,
    )
    allele_rows = []
    for r in sorted(alleles, key=lambda r: (r["status"] == "Found", r["key"])):
        allele_rows.append(
            [
                "; ".join(sorted(labels[tuple(r["key"])])),
                str(r["key"]),
                r["status"],
                f"{r['carriers']}/{r['covered']}",
                f"{r['frequency']:.4%}" if r["frequency"] is not None else "N/A",
                r["best_node"] or "No eligible node",
                f"{r['best_carriers']}/{r['best_covered']}" if r["best_node"] else "N/A",
                f"{r['best_frequency']:.4%}" if r["best_frequency"] is not None else "N/A",
            ]
        )
    return (
        body
        + "<h3>Every matching nucleotide variant</h3>"
        + table(
            [
                "Hotspot",
                "GRCh38 allele",
                "Status",
                "CMA carriers/covered",
                "CMA frequency",
                "Peak node",
                "Peak carriers/covered",
                "Peak frequency",
            ],
            allele_rows,
        )
    )
