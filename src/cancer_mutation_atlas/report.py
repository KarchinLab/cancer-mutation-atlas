"""Self-contained HTML QC report for collation results."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path

import plotly.graph_objects as go

from cancer_mutation_atlas.model import CollateStats, TopVariantEntry

_Z95 = 1.96
_BLUE = "#2563eb"
_GRID = "#e5e7eb"

_CSS = """
body{font-family:system-ui,-apple-system,sans-serif;margin:0;background:#f8fafc;color:#1e293b}
header{background:#1e293b;color:#fff;padding:1.25rem 2rem}
header h1{margin:0;font-size:1.375rem;font-weight:700}
header p{margin:.25rem 0 0;font-size:.8125rem;opacity:.65}
nav{background:#fff;border-bottom:1px solid #e2e8f0;padding:.5rem 2rem;position:sticky;top:0;z-index:100;display:flex;gap:1.5rem;overflow-x:auto}
nav a{text-decoration:none;color:#475569;font-size:.875rem;white-space:nowrap}
nav a:hover{color:#2563eb}
main{max-width:1200px;margin:0 auto;padding:2rem}
section{background:#fff;border-radius:.5rem;padding:1.5rem;margin-bottom:1.5rem;box-shadow:0 1px 3px rgba(0,0,0,.06)}
h2{margin:0 0 1rem;font-size:1.0625rem;font-weight:600;color:#1e293b}
h3{margin:1.5rem 0 .5rem;font-size:.9375rem;font-weight:600;color:#334155;border-top:1px solid #f1f5f9;padding-top:1rem}
h3:first-child{margin-top:0;border-top:none;padding-top:0}
.ct-select{padding:.375rem .75rem;border:1px solid #e2e8f0;border-radius:.25rem;font-size:.875rem;color:#1e293b;background:#fff;margin-bottom:1rem;cursor:pointer}
.cards{display:flex;gap:.875rem;flex-wrap:wrap}
.card{background:#f1f5f9;border-radius:.375rem;padding:.875rem 1.25rem;flex:1;min-width:130px}
.val{font-size:1.625rem;font-weight:700;color:#2563eb;line-height:1.2}
.lbl{font-size:.6875rem;color:#64748b;margin-top:.2rem;text-transform:uppercase;letter-spacing:.04em}
.plots-row{display:flex;gap:1rem;flex-wrap:wrap}
.plots-row>div{flex:1;min-width:340px}
table{width:100%;border-collapse:collapse;font-size:.8125rem}
th{background:#f8fafc;padding:.5rem .75rem;text-align:left;font-weight:600;border-bottom:2px solid #e2e8f0;white-space:nowrap}
td{padding:.4375rem .75rem;border-bottom:1px solid #f1f5f9;white-space:nowrap}
tr:hover td{background:#f8fafc}
.na{color:#94a3b8}
"""


def _wilson_ci(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return 0.0, 0.0
    p = k / n
    z2 = _Z95 * _Z95
    center = (p + z2 / (2 * n)) / (1 + z2 / n)
    half = (_Z95 / (1 + z2 / n)) * (p * (1 - p) / n + z2 / (4 * n * n)) ** 0.5
    return max(0.0, center - half), min(1.0, center + half)


def _variant_label(e: TopVariantEntry) -> str:
    return f"{e.contig}:{e.start} {e.ref}>{e.alt}"


def _div(fig: go.Figure) -> str:
    return fig.to_html(full_html=False, include_plotlyjs=False, config={"responsive": True})


def _sec(aid: str, title: str, body: str) -> str:
    return f'<section id="{aid}"><h2>{title}</h2>{body}</section>\n'


def _card(value: str, label: str) -> str:
    return f'<div class="card"><div class="val">{value}</div><div class="lbl">{label}</div></div>'


def _base_layout(**kwargs) -> dict:
    return dict(plot_bgcolor="white", paper_bgcolor="white", **kwargs)


def _top_variants_figure(entries: list[TopVariantEntry], title: str) -> go.Figure:
    ordered = list(reversed(entries))  # best entry ends up at top of y-axis
    labels = [_variant_label(e) for e in ordered]
    xs = [e.fraction for e in ordered]
    err_minus, err_plus = [], []
    for e in ordered:
        lo, hi = _wilson_ci(e.carrier_count, e.covered_samples)
        err_minus.append(e.fraction - lo)
        err_plus.append(hi - e.fraction)

    fig = go.Figure(go.Scatter(
        x=xs,
        y=labels,
        mode="markers",
        error_x=dict(
            type="data", symmetric=False,
            array=err_plus, arrayminus=err_minus,
            thickness=1.5, width=4,
        ),
        marker=dict(size=7, color=_BLUE),
        hovertemplate=(
            "<b>%{y}</b><br>"
            "Fraction: %{x:.4f}<br>"
            "Carriers: %{customdata[0]:,} / %{customdata[1]:,}"
            "<extra></extra>"
        ),
        customdata=[[e.carrier_count, e.covered_samples] for e in ordered],
    ))
    fig.update_layout(
        **_base_layout(
            title=dict(text=title, font=dict(size=13)),
            xaxis_title="Fraction of covered samples",
            xaxis=dict(range=[0, None], showgrid=True, gridcolor=_GRID),
            yaxis=dict(showgrid=False),
            height=max(350, 20 * len(ordered) + 80),
            margin=dict(l=220, r=60, t=50, b=60),
        )
    )
    return fig


def _tmb_figure(stats: CollateStats) -> go.Figure | None:
    traces = []
    for name, s in sorted(stats.per_study.items()):
        if s.tmb_per_mb is None:
            continue
        tmb = s.tmb_per_mb
        traces.append(go.Box(
            name=name,
            q1=[tmb.p25],
            median=[tmb.median],
            q3=[tmb.p75],
            lowerfence=[tmb.min],
            upperfence=[tmb.p95],
            mean=[tmb.mean],
            boxmean=True,
            boxpoints=False,
            hovertemplate=(
                "<b>%{x}</b><br>"
                "Median: %{median:.2f}<br>"
                "IQR: %{q1:.2f}–%{q3:.2f}<br>"
                "Range: %{lowerfence:.2f}–%{upperfence:.2f}"
                "<extra></extra>"
            ),
        ))
    if not traces:
        return None
    fig = go.Figure(traces)
    fig.update_layout(
        **_base_layout(
            title="Tumor Mutational Burden by Study",
            yaxis_title="Mutations per megabase",
            height=420,
            showlegend=False,
        )
    )
    fig.update_yaxes(showgrid=True, gridcolor=_GRID)
    return fig


_NA = '<span class="na">—</span>'


def _data_quality_section(stats: CollateStats) -> str:
    """Build the Data Quality section body."""
    # Global dropout cards
    cards = (
        '<div class="cards">'
        + _card(f"{stats.unknown_mutation_records:,}", "Mutation records — unknown sample")
        + _card(f"{stats.unknown_samples_in_mutations:,}", "Unique unknown sample IDs")
        + _card(f"{stats.uncovered_unique_variants:,}", "Variants — no coverage anywhere")
        + _card(f"{stats.uncovered_carrier_mismatch:,}", "Variants — carrier/coverage mismatch")
        + "</div>"
    )

    # Per-study attrition table
    rows = ""
    for name, s in sorted(stats.per_study.items()):
        missing_onco = stats.samples_missing_oncotree.get(name, 0)
        no_mutation = s.total_samples - s.samples_with_any_mutation
        has_mut_uncovered = s.samples_with_any_mutation - s.samples_with_covered_mutation
        rows += (
            f"<tr><td>{name}</td>"
            f"<td>{s.total_samples:,}</td>"
            f"<td>{'—' if not missing_onco else f'<b style=color:#dc2626>{missing_onco:,}</b>'}</td>"
            f"<td>{no_mutation:,}</td>"
            f"<td>{has_mut_uncovered:,}</td>"
            f"<td>{s.samples_with_covered_mutation:,}</td></tr>\n"
        )
    table = (
        "<h3>Sample attrition by study</h3>"
        "<table><thead><tr>"
        "<th>Study</th><th>Registered</th><th>Missing oncotree</th>"
        "<th>No mutations</th><th>Mutations all uncovered</th><th>With covered mutation</th>"
        f"</tr></thead><tbody>{rows}</tbody></table>"
    )

    return cards + table


def _studies_table(stats: CollateStats) -> str:
    rows = ""
    for name, s in sorted(stats.per_study.items()):
        panelled = bool(s.panels)
        titv = (
            f"{s.variant_types.titv_ratio:.2f}"
            if s.variant_types.titv_ratio is not None
            else _NA
        )
        # Coverage and TMB are only meaningful per-panel for panelled studies.
        cvg_mb = _NA if panelled else f"{s.coverage_bp / 1e6:.1f}"
        pct = (
            f"{100 * s.samples_with_covered_mutation / s.total_samples:.1f}%"
            if s.total_samples
            else _NA
        )
        tmb_med = (
            _NA if panelled
            else (f"{s.tmb_per_mb.median:.2f}" if s.tmb_per_mb is not None else _NA)
        )
        rows += (
            f"<tr><td>{name}</td><td>{s.total_samples:,}</td><td>{pct}</td>"
            f"<td>{cvg_mb}</td><td>{s.covered_unique_variants:,}</td>"
            f"<td>{titv}</td><td>{tmb_med}</td></tr>\n"
        )
    return (
        "<table><thead><tr>"
        "<th>Study</th><th>Samples</th><th>% w/ covered mut.</th>"
        "<th>Coverage (Mb)</th><th>Covered variants</th><th>Ti/Tv</th><th>Median TMB</th>"
        f"</tr></thead><tbody>{rows}</tbody></table>"
    )


def _panels_table(stats: CollateStats) -> str | None:
    """Return an HTML table of per-panel stats, or None if no panelled studies."""
    rows = ""
    for study_name, s in sorted(stats.per_study.items()):
        if not s.panels:
            continue
        for panel_name, p in sorted(s.panels.items()):
            tmb_med = (
                f"{p.tmb_per_mb.median:.2f}" if p.tmb_per_mb is not None else _NA
            )
            rows += (
                f"<tr><td>{study_name}</td><td>{panel_name}</td>"
                f"<td>{p.n_samples:,}</td><td>{p.coverage_bp / 1e6:.2f}</td>"
                f"<td>{tmb_med}</td></tr>\n"
            )
    if not rows:
        return None
    return (
        "<h3>Panel breakdown</h3>"
        "<table><thead><tr>"
        "<th>Study</th><th>Panel</th><th>Samples</th>"
        "<th>Coverage (Mb)</th><th>Median TMB</th>"
        f"</tr></thead><tbody>{rows}</tbody></table>"
    )


def generate_report(stats: CollateStats, output_path: Path) -> None:
    """Write a self-contained HTML QC report to output_path."""
    total_samples = sum(s.total_samples for s in stats.per_study.values())
    total_mb = sum(s.coverage_bp for s in stats.per_study.values()) / 1e6

    # Summary cards
    cards = (
        '<div class="cards">'
        + _card(f"{total_samples:,}", "Samples")
        + _card(str(len(stats.per_study)), "Studies")
        + _card(f"{stats.covered_unique_variants:,}", "Covered variants")
        + _card(f"{stats.uncovered_unique_variants:,}", "Uncovered variants")
        + _card(f"{total_mb:,.0f}", "Coverage (Mb)")
        + "</div>"
    )

    # Variant type donut
    vt = stats.variant_types
    fig_donut = go.Figure(go.Pie(
        labels=["SNP", "Insertion", "Deletion", "MNP", "Other"],
        values=[vt.snp, vt.insertion, vt.deletion, vt.mnp, vt.other],
        hole=0.45,
        marker_colors=[_BLUE, "#16a34a", "#dc2626", "#d97706", "#6b7280"],
        textinfo="percent",
        textposition="inside",
        hovertemplate="%{label}: %{value:,} (%{percent})<extra></extra>",
    ))
    fig_donut.update_layout(**_base_layout(
        title="Global Variant Types",
        width=460,
        height=420,
        showlegend=True,
        legend=dict(orientation="h", xanchor="center", x=0.5, y=-0.08),
        margin=dict(l=20, r=20, t=60, b=70),
    ))

    # Ti/Tv by study
    titv_data = [
        (n, s.variant_types.titv_ratio)
        for n, s in sorted(stats.per_study.items())
        if s.variant_types.titv_ratio is not None
    ]
    fig_titv = go.Figure(go.Bar(
        x=[n for n, _ in titv_data],
        y=[r for _, r in titv_data],
        marker_color=_BLUE,
        hovertemplate="%{x}: %{y:.2f}<extra></extra>",
    ))
    fig_titv.update_layout(**_base_layout(title="Ti/Tv Ratio by Study", yaxis_title="Ti/Tv", height=400))
    fig_titv.update_yaxes(showgrid=True, gridcolor=_GRID)

    # Oncotree distribution
    top_onco = sorted(
        stats.oncotree_sample_counts,
        key=lambda t: stats.oncotree_sample_counts[t],
        reverse=True,
    )[:25]
    fig_onco = go.Figure(go.Bar(
        y=top_onco[::-1],
        x=[stats.oncotree_sample_counts[t] for t in top_onco[::-1]],
        orientation="h",
        marker_color=_BLUE,
        hovertemplate="%{y}: %{x:,}<extra></extra>",
    ))
    fig_onco.update_layout(
        **_base_layout(
            title="Samples by Oncotree Type (top 25)",
            xaxis_title="Samples",
            height=max(400, 22 * len(top_onco) + 100),
            margin=dict(l=130, r=40, t=50, b=60),
        )
    )
    fig_onco.update_xaxes(showgrid=True, gridcolor=_GRID)

    # Top variants — global
    fig_top_global = _top_variants_figure(
        stats.top_variants, f"Top {len(stats.top_variants)} Variants — Global"
    )

    # Top variants by oncotree — dropdown with one panel visible at a time
    oncotree_items = [
        (ct, entries)
        for ct, entries in stats.top_variants_by_oncotree.items()
        if entries
    ]
    if not oncotree_items:
        oncotree_body = "<p>No data.</p>"
    else:
        def _ct_id(ct: str) -> str:
            return "ct-" + ct.replace(" ", "_").replace("/", "_").replace("+", "_")

        options = "".join(
            f'<option value="{ct}">{ct}</option>' for ct, _ in oncotree_items
        )
        panels = ""
        for i, (ct, entries) in enumerate(oncotree_items):
            fig = _top_variants_figure(entries, f"Top {len(entries)} variants — {ct}")
            display = "block" if i == 0 else "none"
            panels += (
                f'<div id="{_ct_id(ct)}" style="display:{display}">'
                + _div(fig)
                + "</div>"
            )
        oncotree_body = (
            f'<select class="ct-select" id="ct-select"'
            f' onchange="cmaShowCt(this.value)">{options}</select>'
            + panels
            + """<script>
function cmaShowCt(val) {
  document.querySelectorAll('[id^="ct-"]').forEach(function(d) {
    if (d.id !== 'ct-select') d.style.display = 'none';
  });
  var safe = val.replace(/ /g,'_').replace(/\\//g,'_').replace(/\\+/g,'_');
  var panel = document.getElementById('ct-' + safe);
  panel.style.display = 'block';
  panel.querySelectorAll('.plotly-graph-div').forEach(function(el) {
    Plotly.Plots.resize(el);
  });
}
</script>"""
        )

    # TMB
    fig_tmb = _tmb_figure(stats)

    # Nav
    nav_items = [
        ("summary", "Summary"),
        ("data-quality", "Data Quality"),
        ("studies", "Studies"),
        ("variant-types", "Variant Types"),
        ("oncotree", "Oncotree"),
        ("top-variants", "Top Variants"),
        ("top-by-type", "By Cancer Type"),
    ]
    if fig_tmb is not None:
        nav_items.append(("tmb", "TMB"))
    nav_html = "".join(f'<a href="#{aid}">{label}</a>' for aid, label in nav_items)

    # Assemble
    vtype_body = (
        '<div class="plots-row">'
        f'<div style="flex:0 0 auto">{_div(fig_donut)}</div>'
        f"<div>{_div(fig_titv)}</div>"
        "</div>"
    )
    studies_body = _studies_table(stats)
    panels_html = _panels_table(stats)
    if panels_html:
        studies_body += panels_html

    sections = (
        _sec("summary", "Summary", cards)
        + _sec("data-quality", "Data Quality", _data_quality_section(stats))
        + _sec("studies", "Studies", studies_body)
        + _sec("variant-types", "Variant Types", vtype_body)
        + _sec("oncotree", "Oncotree Distribution", _div(fig_onco))
        + _sec("top-variants", "Top Variants (Global)", _div(fig_top_global))
        + _sec("top-by-type", "Top Variants by Cancer Type", oncotree_body)
    )
    if fig_tmb is not None:
        sections += _sec("tmb", "Tumor Mutational Burden (muts/Mb)", _div(fig_tmb))

    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>CMA QC Report</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js" charset="utf-8"></script>
<style>{_CSS}</style>
</head>
<body>
<header>
  <h1>Cancer Mutation Atlas &#8212; QC Report</h1>
  <p>Generated {timestamp}</p>
</header>
<nav>{nav_html}</nav>
<main>{sections}</main>
</body>
</html>
"""
    output_path.write_text(html, encoding="utf-8")
