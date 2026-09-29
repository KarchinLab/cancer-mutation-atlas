"""Self-contained HTML QC report for collation results."""

from __future__ import annotations

from datetime import datetime, timezone
from html import escape
from pathlib import Path

import plotly.graph_objects as go

from cancer_mutation_atlas.model import (
    AtlasStats,
    CollateDropoutStats,
    GermlineFilterStats,
    LiftoverStats,
    PanelLiftoverStats,
    RefValidationStats,
    StudyPrepStats,
    TopVariantEntry,
)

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
.attrition-stage{border:1px solid #e2e8f0;border-radius:.5rem;padding:1.25rem;margin-top:1.5rem}
.attrition-stage h3{margin:0 0 .5rem}
.attrition-scroll{overflow-x:auto}
.attrition-prep{width:100%}
.attrition-prep th:not(:first-child){min-width:8rem;white-space:normal}
.attrition-prep td{text-align:right;white-space:nowrap;font-variant-numeric:tabular-nums}
.attrition-prep tbody th{text-align:left;white-space:nowrap}
.attrition-prep th:first-child{position:sticky;left:0;background:#f8fafc;z-index:1}
.attrition-prep .attrition-total{font-weight:600;background:#f8fafc}
.attrition-prep .drop-pct{display:block;color:#64748b;font-size:.75rem}
h2{margin:0 0 .25rem;font-size:1.0625rem;font-weight:600;color:#1e293b}
h3{margin:1.5rem 0 .5rem;font-size:.9375rem;font-weight:600;color:#334155;border-top:1px solid #f1f5f9;padding-top:1rem}
h3:first-child{margin-top:0;border-top:none;padding-top:0}
.desc{margin:0 0 1rem;font-size:.8125rem;color:#64748b;line-height:1.5}
.ct-select{padding:.375rem .75rem;border:1px solid #e2e8f0;border-radius:.25rem;font-size:.875rem;color:#1e293b;background:#fff;margin-bottom:1rem;cursor:pointer}
.cards{display:flex;gap:.875rem;flex-wrap:wrap}
.card{background:#f1f5f9;border-radius:.375rem;padding:.875rem 1.25rem;flex:1;min-width:130px}
.val{font-size:1.625rem;font-weight:700;color:#2563eb;line-height:1.2}
.lbl{font-size:.6875rem;color:#64748b;margin-top:.2rem;text-transform:uppercase;letter-spacing:.04em}
.plots-row{display:flex;gap:1rem;flex-wrap:wrap}
.plots-row>div{flex:1;min-width:340px}
.plots-row-pair{display:flex;gap:1rem;overflow-x:auto}
table{width:100%;border-collapse:collapse;font-size:.8125rem}
th{background:#f8fafc;padding:.5rem .75rem;text-align:left;font-weight:600;border-bottom:2px solid #e2e8f0;white-space:nowrap}
td{padding:.4375rem .75rem;border-bottom:1px solid #f1f5f9;white-space:nowrap}
tr:hover td{background:#f8fafc}
.na{color:#94a3b8}
[title]{cursor:help}
"""

# ── Add or edit descriptions here ────────────────────────────────────────────
# Keys starting with "sec_" appear as a subtitle line below the section heading.
# Keys starting with "col_" appear as browser tooltips on table column headers.
# Other keys appear as browser tooltips on summary/data-quality cards.
_D: dict[str, str] = {
    # --- Summary cards -------------------------------------------------------
    "patients": (
        "Total patient units across all studies, after the sample \u2192 patient collapse. "
        "A unit is one patient's tumours of one OncoTree type."
    ),
    "studies": "Number of input studies.",
    "covered_variants": (
        "Unique variants where at least one carrier's panel covers that position. "
        "These appear in the final atlas."
    ),
    "uncovered_variants": (
        "Unique variants where every carrier falls outside all panel coverage "
        "regions. These are excluded from the atlas."
    ),
    "coverage_mb": (
        "Sum of all panel interval sizes in megabases "
        "(may include overlaps within or between studies)."
    ),
    # --- Data-quality cards --------------------------------------------------
    "dq_unknown_records": (
        "Rows in a mutations file whose sample ID was not found in any "
        "samples file and are therefore excluded."
    ),
    "dq_unknown_ids": (
        "Number of distinct unrecognized sample identifiers across all mutation files."
    ),
    "dq_no_coverage": (
        "Unique variants where every carrier falls outside all panel coverage regions "
        "(same count as 'Uncovered variants' in the Summary)."
    ),
    "dq_mismatch": (
        "Variants discarded because the carriers found in the mutation file did not "
        "overlap any patient with panel coverage at that position."
    ),
    "dq_low_tmb_coverage": (
        "Patients excluded from TMB statistics because their coverage is under "
        "100 kb — too small for a reliable mutations-per-Mb estimate."
    ),
    # --- Attrition table columns ---------------------------------------------
    "col_registered": (
        "Patient units retained for counting (valid OncoTree code). Excludes samples "
        "dropped for a blank/unrecognized code — see the next column."
    ),
    "col_missing_oncotree": (
        "Samples excluded from counting because their OncoTree code is blank or "
        "not in the MSK taxonomy (shown in addition to Registered, not a subset)."
    ),
    "col_no_mutations": "Registered patients that appear in no mutation file.",
    "col_all_uncovered": (
        "Patients that have mutations, but none fall within their coverage region."
    ),
    "col_covered_mutation": "Patients contributing at least one variant to the atlas.",
    "col_excl_tmb": (
        "Patients excluded from TMB calculations because their coverage is < 100 kb."
    ),
    # --- Studies table columns -----------------------------------------------
    "col_pct_covered": (
        "Fraction of patients that carry at least one variant within their "
        "coverage region."
    ),
    "col_cvg_mb": "Total panel interval size in megabases.",
    "col_covered_variants": "Unique covered variants observed in this study.",
    "col_titv": (
        "Transition/transversion ratio for SNPs. "
        "Values around 2 are typical for somatic mutations."
    ),
    "col_median_tmb": "Median tumor mutational burden across patients (mutations per megabase).",
    # --- Panel breakdown columns ---------------------------------------------
    "col_panel_cvg_mb": "Panel interval size in megabases.",
    "col_panel_tmb": "Median TMB for patients sequenced on this panel.",
    "col_panel_excl_tmb": (
        "Patients on this panel excluded from TMB due to < 100 kb coverage."
    ),
    # --- Panel details / liftover columns ------------------------------------
    "col_lo_before": "Panel size in source (hg19) coordinates before liftover, in megabases.",
    "col_lo_after": "Panel size in target (hg38) coordinates after successful liftover, in megabases.",
    "col_lo_lost": "Interval base pairs that failed to map to the target assembly, in megabases.",
    "col_lo_pct": "Percentage of panel base pairs lost during liftover; values ≥ 5% are highlighted.",
    # --- Section subtitles ---------------------------------------------------
    "sec_summary": (
        '"Covered" means the variant position falls within a patient\'s coverage. '
        "Hover over any card for details."
    ),
    "sec_data_quality": (
        "Counts of patients and mutations excluded at each stage of collation. "
        "Red values indicate non-trivial dropout worth investigating."
    ),
    "sec_studies": (
        "Per-study overview. Coverage for multi-panel studies is the patient-weighted mean panel size (marked avg). "
        "Full per-panel details including liftover statistics are in the Panels section."
    ),
    "sec_variant_types": (
        "Classification of all covered variants. "
        "SNPs are further divided into transitions (Ti) and transversions (Tv)."
    ),
    "sec_oncotree": (
        "Patient counts by OncoTree cancer type. "
        "OncoTree codes are supplied in each study's samples file."
    ),
    "sec_top_variants": (
        "Left: top variants ranked by frequency (Wilson 95% CI lower bound penalises small sample sizes; "
        "error bars show the CI). "
        "Right: independently ranked by raw carrier count."
    ),
    "sec_top_by_type": (
        "Top variants per OncoTree cancer type (> 50 patients), ordered by patient count. "
        "Left chart: ranked by frequency (Wilson score). "
        "Right chart: independently ranked by raw carrier count. "
        "Use the dropdown to switch cancer types."
    ),
    "sec_tmb": (
        "Distribution of somatic mutation rate per megabase of panel coverage. "
        "Patients with < 100 kb coverage are excluded."
    ),
    "sec_panels": (
        "Per-panel coverage, TMB, and (where available) liftover statistics. "
        "Bold red values indicate potential data quality issues. "
        "Liftover % lost ≥ 5% may indicate panels that need review."
    ),
    "sec_attrition": (
        "End-to-end count of what entered and left each pipeline stage. "
        "Prep stages count <em>mutation records</em> (one per variant × sample pair, duplicates possible). "
        "Collation and germline-filter stages count <em>unique variants</em> (one per genomic site). "
        "See the terminology note at the top for definitions."
    ),
    "sec_prep_detail": (
        "Detailed breakdown of dropped mutation records and samples at each study's prep stage."
    ),
    "sec_collapse": (
        "The sample \u2192 patient collapse, per study. Prevalence is a per-patient "
        "quantity, so a patient's samples are unioned and each variant counted once. "
        "Patients carrying more than one OncoTree code become one unit per code."
    ),
    "col_cl_samples": "Samples entering the collapse (those with a valid OncoTree code).",
    "col_cl_patients": "Distinct patients among them.",
    "col_cl_units": "Counting units emitted: patients, plus one extra per additional OncoTree code.",
    "col_cl_multi_sample": (
        "Patients contributing more than one sample \u2014 the repeat sampling this "
        "collapse removes from both numerator and denominator."
    ),
    "col_cl_multi_onco": (
        "Patients whose samples carry more than one OncoTree code, and the units they "
        "produce. These are the patients affected by the patient \u00d7 OncoTree unit "
        "choice; --exclude-multi-oncotree-patients drops them instead."
    ),
    "col_cl_multi_panel": (
        "Units whose samples span more than one panel. Their coverage is the union of "
        "those panels."
    ),
    "col_cl_collapsed": (
        "Mutation records dropped because the same patient unit already carried that "
        "variant from another sample."
    ),
    # --- Terminology ---------------------------------------------------------
    "sec_terminology": (
        "Definitions of terms used throughout this report."
    ),
}


def _wilson_ci(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return 0.0, 0.0
    p = k / n
    z2 = _Z95 * _Z95
    center = (p + z2 / (2 * n)) / (1 + z2 / n)
    half = (_Z95 / (1 + z2 / n)) * (p * (1 - p) / n + z2 / (4 * n * n)) ** 0.5
    return max(0.0, center - half), min(1.0, center + half)


def _shorten_seq(seq: str, max_bases: int = 8) -> str:
    """Trim a long ref/alt sequence to first4...last4 so labels stay readable."""
    if len(seq) <= max_bases:
        return seq
    half = max_bases // 2
    return f"{seq[:half]}...{seq[-half:]}"


def _variant_label(e: TopVariantEntry) -> str:
    coordinate = f"{e.contig}:{e.start} {_shorten_seq(e.ref)}>{_shorten_seq(e.alt)}"
    annotation = " ".join(part for part in (e.gene, e.hgvs) if part)
    return f"{annotation} · {coordinate}" if annotation else coordinate


def _div(fig: go.Figure) -> str:
    return fig.to_html(full_html=False, include_plotlyjs=False, config={"responsive": True})


def _sec(aid: str, title: str, body: str, desc_key: str = "") -> str:
    desc = f'<p class="desc">{_D[desc_key]}</p>' if desc_key and desc_key in _D else ""
    return f'<section id="{aid}"><h2>{title}</h2>{desc}{body}</section>\n'


def _card(value: str, label: str, tip_key: str = "") -> str:
    tip = f' title="{_D[tip_key]}"' if tip_key and tip_key in _D else ""
    return (
        f'<div class="card"{tip}>'
        f'<div class="val">{value}</div>'
        f'<div class="lbl">{label}</div>'
        f"</div>"
    )


def _th(label: str, tip_key: str = "") -> str:
    """Table header cell, optionally with a tooltip from _D."""
    tip = f' title="{_D[tip_key]}"' if tip_key and tip_key in _D else ""
    return f"<th{tip}>{label}</th>"


def _base_layout(**kwargs) -> dict:
    return dict(plot_bgcolor="white", paper_bgcolor="white", **kwargs)


def _top_variants_figure(entries: list[TopVariantEntry], title: str) -> go.Figure:
    ordered = list(reversed(entries))  # best entry ends up at top of y-axis
    labels = [_variant_label(e) for e in ordered]
    xs = [e.fraction for e in ordered]
    err_minus, err_plus = [], []
    for e in ordered:
        lo, hi = _wilson_ci(e.carrier_count, e.covered_patients)
        err_minus.append(e.fraction - lo)
        err_plus.append(hi - e.fraction)

    fig = go.Figure(go.Scatter(
        x=xs,
        y=labels,
        mode="markers",
        error_x={
            "type": "data", "symmetric": False,
            "array": err_plus, "arrayminus": err_minus,
            "thickness": 1.5, "width": 4,
        },
        marker={"size": 7, "color": _BLUE},
        hovertemplate=(
            "<b>%{y}</b><br>"
            "Fraction: %{x:.4f}<br>"
            "Carriers: %{customdata[0]:,} / %{customdata[1]:,} covered"
            "<extra></extra>"
        ),
        customdata=[[e.carrier_count, e.covered_patients] for e in ordered],
    ))
    fig.update_layout(
        **_base_layout(
            title={"text": title, "font": {"size": 13}},
            xaxis_title="Fraction of patients with coverage at this site",
            xaxis={"range": [0, None], "showgrid": True, "gridcolor": _GRID},
            yaxis={"showgrid": False},
            width=580,
            height=max(350, 20 * len(ordered) + 80),
            margin={"l": 220, "r": 60, "t": 50, "b": 60},
        )
    )
    return fig


def _top_variants_count_figure(entries: list[TopVariantEntry], title: str) -> go.Figure:
    """Lollipop chart ranked by raw carrier count (descending → top at y-axis top)."""
    ordered = sorted(entries, key=lambda e: e.carrier_count)  # ascending so top is at chart top
    labels = [_variant_label(e) for e in ordered]
    xs = [e.carrier_count for e in ordered]

    fig = go.Figure(go.Scatter(
        x=xs,
        y=labels,
        mode="markers",
        marker={"size": 7, "color": "#16a34a"},
        hovertemplate=(
            "<b>%{y}</b><br>"
            "Carriers: %{x:,}<br>"
            "Covered patients: %{customdata:,}"
            "<extra></extra>"
        ),
        customdata=[e.covered_patients for e in ordered],
    ))
    fig.update_layout(
        **_base_layout(
            title={"text": title, "font": {"size": 13}},
            xaxis_title="Carrier count",
            xaxis={"range": [0, None], "showgrid": True, "gridcolor": _GRID},
            yaxis={"showgrid": False},
            width=580,
            height=max(350, 20 * len(ordered) + 80),
            margin={"l": 220, "r": 60, "t": 50, "b": 60},
        )
    )
    return fig


def _tmb_figure(atlas_stats: AtlasStats) -> go.Figure | None:
    traces = []
    for name, s in sorted(atlas_stats.per_study.items()):
        if s.tmb_per_mb is None:
            continue
        tmb = s.tmb_per_mb
        traces.append(go.Box(
            name=name,
            x=[name],  # precomputed boxes need an explicit category, else all land at x=0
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
            xaxis={"type": "category", "tickangle": -30, "showgrid": False},
            width=max(480, 90 * len(traces) + 160),
            height=460,
            margin={"l": 70, "r": 40, "t": 50, "b": 130},
            showlegend=False,
        )
    )
    fig.update_yaxes(showgrid=True, gridcolor=_GRID)
    return fig


_NA = '<span class="na">—</span>'


def _ref_validation_table(ref_val: list[RefValidationStats]) -> str:
    """HTML table summarising ref-allele validation results per study."""
    rows = ""
    for s in sorted(ref_val, key=lambda x: x.study):
        total = s.kept + s.rc_fixed + s.dropped
        dropped_cell = (
            f'<b style="color:#dc2626">{s.dropped:,}</b>' if s.dropped else "—"
        )
        rows += (
            f"<tr><td>{s.study}</td>"
            f"<td>{total:,}</td>"
            f"<td>{s.kept:,}</td>"
            f"<td>{s.rc_fixed:,}</td>"
            f"<td>{s.indels_anchored:,}</td>"
            f"<td>{s.left_normalized:,}</td>"
            f"<td>{dropped_cell}</td></tr>\n"
        )
    return (
        "<h3>Ref-allele validation after liftover</h3>"
        "<table><thead><tr>"
        + _th("Study")
        + _th("Total variants", "col_rv_total")
        + _th("Kept (ref matched)", "col_rv_kept")
        + _th("RC-fixed (rev-comp matched)", "col_rv_rc_fixed")
        + _th("Indels anchored (MAF → VCF)", "col_rv_anchored")
        + _th("Left-normalized (indels shifted)", "col_rv_left_norm")
        + _th("Dropped (no match)", "col_rv_dropped")
        + f"</tr></thead><tbody>{rows}</tbody></table>"
    )


def _data_quality_section(
    dropout_stats: CollateDropoutStats,
    ref_validation_stats: list[RefValidationStats] | None = None,
) -> str:
    """Build the Data Quality section body (collation-time attrition, pre-filter)."""
    # Global dropout cards
    cards = (
        '<div class="cards">'
        + _card(f"{dropout_stats.unknown_mutation_records:,}", "Mutation records — unknown sample", "dq_unknown_records")
        + _card(f"{dropout_stats.unknown_samples_in_mutations:,}", "Unique unknown sample IDs", "dq_unknown_ids")
        + _card(f"{dropout_stats.uncovered_unique_variants:,}", "Variants — outside all panels", "dq_no_coverage")
        + _card(f"{dropout_stats.uncovered_carrier_mismatch:,}", "Variants — carrier/coverage mismatch", "dq_mismatch")
        + _card(
            f"{sum(dropout_stats.patients_below_min_tmb_coverage.values()):,}",
            "Patients excluded from TMB (low coverage)",
            "dq_low_tmb_coverage",
        )
        + "</div>"
    )

    # Per-study attrition table
    rows = ""
    for name, s in sorted(dropout_stats.per_study.items()):
        missing_onco = dropout_stats.samples_missing_oncotree.get(name, 0)
        below_tmb = dropout_stats.patients_below_min_tmb_coverage.get(name, 0)
        no_mutation = s.total_patients - s.patients_with_any_mutation
        has_mut_uncovered = s.patients_with_any_mutation - s.patients_with_covered_mutation

        def _warn(n: int) -> str:
            return "—" if not n else f'<b style="color:#dc2626">{n:,}</b>'

        rows += (
            f"<tr><td>{name}</td>"
            f"<td>{s.total_patients:,}</td>"
            f"<td>{_warn(missing_onco)}</td>"
            f"<td>{no_mutation:,}</td>"
            f"<td>{has_mut_uncovered:,}</td>"
            f"<td>{s.patients_with_covered_mutation:,}</td>"
            f"<td>{_warn(below_tmb)}</td></tr>\n"
        )
    table = (
        "<h3>Patient attrition by study</h3>"
        "<table><thead><tr>"
        + _th("Study")
        + _th("Registered", "col_registered")
        + _th("Excluded — bad oncotree", "col_missing_oncotree")
        + _th("No mutations", "col_no_mutations")
        + _th("Mutations all outside panel", "col_all_uncovered")
        + _th("With covered mutation", "col_covered_mutation")
        + _th("Excluded from TMB", "col_excl_tmb")
        + f"</tr></thead><tbody>{rows}</tbody></table>"
    )

    ref_val_html = _ref_validation_table(ref_validation_stats) if ref_validation_stats else ""
    return cards + table + ref_val_html


def _studies_table(dropout_stats: CollateDropoutStats, atlas_stats: AtlasStats) -> str:
    """Per-study table merging patient/coverage info from dropout and variant/TMB from atlas."""
    all_studies = sorted(set(dropout_stats.per_study) | set(atlas_stats.per_study))
    rows = ""
    for name in all_studies:
        ds = dropout_stats.per_study.get(name)
        as_ = atlas_stats.per_study.get(name)

        # Coverage display — from dropout (panel layout doesn't change with filtering)
        if ds is not None and ds.panels:
            total_panel_patients = sum(p.n_patients for p in ds.panels.values())
            avg_mb = (
                sum(p.coverage_bp * p.n_patients for p in ds.panels.values())
                / total_panel_patients
                / 1e6
            ) if total_panel_patients else 0.0
            cvg_mb = f'{avg_mb:.1f} <span class="na">(avg)</span>'
        elif ds is not None:
            cvg_mb = f"{ds.coverage_bp / 1e6:.1f}"
        else:
            cvg_mb = _NA

        total_patients = ds.total_patients if ds else 0
        patients_with_covered = ds.patients_with_covered_mutation if ds else 0
        pct = (
            f"{100 * patients_with_covered / total_patients:.1f}%"
            if total_patients else _NA
        )

        # Variant stats from atlas (post-filter)
        covered_variants = as_.covered_unique_variants if as_ else 0
        titv = (
            f"{as_.variant_types.titv_ratio:.2f}"
            if as_ is not None and as_.variant_types.titv_ratio is not None
            else _NA
        )
        tmb_med = (
            f"{as_.tmb_per_mb.median:.2f}"
            if as_ is not None and as_.tmb_per_mb is not None
            else _NA
        )
        bad_reads = (
            f"{ds.mutations_with_bad_read_data:,}"
            if ds is not None and ds.mutations_with_bad_read_data
            else _NA
        )
        rows += (
            f"<tr><td>{name}</td><td>{total_patients:,}</td><td>{pct}</td>"
            f"<td>{cvg_mb}</td><td>{covered_variants:,}</td>"
            f"<td>{titv}</td><td>{tmb_med}</td><td>{bad_reads}</td></tr>\n"
        )
    return (
        "<table><thead><tr>"
        + _th("Study")
        + _th("Patients", "patients")
        + _th("% w/ covered mut.", "col_pct_covered")
        + _th("Coverage (Mb)", "col_cvg_mb")
        + _th("Covered variants", "col_covered_variants")
        + _th("Ti/Tv", "col_titv")
        + _th("Median TMB", "col_median_tmb")
        + _th("Bad read data", "col_bad_reads")
        + f"</tr></thead><tbody>{rows}</tbody></table>"
    )


def _panels_liftover_table(
    dropout_stats: CollateDropoutStats,
    atlas_stats: AtlasStats,
    liftover_stats: list[LiftoverStats] | None,
) -> str | None:
    """Combined per-panel stats + liftover table.  Returns None if no panelled studies."""
    has_panels = any(s.panels for s in dropout_stats.per_study.values())
    if not has_panels:
        return None

    # Build liftover lookups keyed by study → panel
    lo_by_panel: dict[str, dict[str, PanelLiftoverStats]] = {}
    lo_totals: dict[str, LiftoverStats] = {}
    for ls in liftover_stats or []:
        lo_by_panel[ls.study] = ls.panels
        lo_totals[ls.study] = ls
    has_liftover = bool(lo_by_panel)

    rows = ""
    for study_name, s in sorted(dropout_stats.per_study.items()):
        if not s.panels:
            continue
        study_lo = lo_by_panel.get(study_name, {})
        # Post-filter TMB per panel comes from atlas_stats
        atlas_study = atlas_stats.per_study.get(study_name)
        atlas_panels = atlas_study.panels if atlas_study else {}
        for panel_name, p in sorted(s.panels.items()):
            atlas_panel = atlas_panels.get(panel_name)
            tmb_per_mb = atlas_panel.tmb_per_mb if atlas_panel is not None else None
            tmb_med = f"{tmb_per_mb.median:.2f}" if tmb_per_mb is not None else _NA
            below = (
                f'<b style="color:#dc2626">{p.patients_below_min_tmb_coverage:,}</b>'
                if p.patients_below_min_tmb_coverage
                else "—"
            )
            lo = study_lo.get(panel_name)
            if has_liftover:
                if lo:
                    warn = lo.pct_lost >= 5.0
                    pct_cell = (
                        f'<b style="color:#dc2626">{lo.pct_lost:.2f}%</b>'
                        if warn else f"{lo.pct_lost:.2f}%"
                    )
                    lo_cells = (
                        f"<td>{lo.bp_before / 1e6:.3f}</td>"
                        f"<td>{lo.bp_after / 1e6:.3f}</td>"
                        f"<td>{lo.bp_lost / 1e6:.3f}</td>"
                        f"<td>{pct_cell}</td>"
                    )
                else:
                    lo_cells = f"<td>{_NA}</td><td>{_NA}</td><td>{_NA}</td><td>{_NA}</td>"
            else:
                lo_cells = ""
            rows += (
                f"<tr><td>{study_name}</td><td>{panel_name}</td>"
                f"<td>{p.n_patients:,}</td><td>{p.coverage_bp / 1e6:.2f}</td>"
                f"<td>{tmb_med}</td><td>{below}</td>"
                + lo_cells + "</tr>\n"
            )
        # Liftover totals row for this study (across all panels)
        if study_name in lo_totals:
            ls = lo_totals[study_name]
            warn_tot = ls.total_pct_lost >= 5.0
            pct_tot = (
                f'<b style="color:#dc2626">{ls.total_pct_lost:.2f}%</b>'
                if warn_tot else f"{ls.total_pct_lost:.2f}%"
            )
            rows += (
                f'<tr style="font-weight:600;border-top:2px solid #e2e8f0">'
                f"<td>{study_name}</td><td><em>All panels</em></td>"
                f"<td>{_NA}</td><td>{_NA}</td><td>{_NA}</td><td>{_NA}</td>"
                f"<td>{ls.total_bp_before / 1e6:.3f}</td>"
                f"<td>{ls.total_bp_after / 1e6:.3f}</td>"
                f"<td>{ls.total_bp_lost / 1e6:.3f}</td>"
                f"<td>{pct_tot}</td></tr>\n"
            )

    header = (
        _th("Study") + _th("Panel")
        + _th("Patients", "patients")
        + _th("Coverage (Mb)", "col_panel_cvg_mb")
        + _th("Median TMB", "col_panel_tmb")
        + _th("Excl. from TMB", "col_panel_excl_tmb")
    )
    if has_liftover:
        header += (
            _th("Before Liftover (Mb)", "col_lo_before")
            + _th("After Liftover (Mb)", "col_lo_after")
            + _th("Liftover Lost (Mb)", "col_lo_lost")
            + _th("% Lost", "col_lo_pct")
        )

    return (
        "<table><thead><tr>" + header
        + f"</tr></thead><tbody>{rows}</tbody></table>"
    )


def _germline_filter_section(gf: GermlineFilterStats) -> str:
    """Render a summary table + cards for germline filter statistics."""
    pct_removed = 100.0 * gf.total_removed / gf.total_input if gf.total_input else 0.0
    cards = (
        '<div class="cards">'
        + _card(f"{gf.total_input:,}", "Variants input", "")
        + _card(f"{gf.total_retained:,}", "Variants retained", "")
        + _card(f"{gf.total_removed:,}", "Variants removed", "")
        + _card(f"{pct_removed:.1f}%", "Removal rate", "")
        + _card(f"{gf.rescued_hotspot:,}", "Rescued (Cancer Hotspots)", "")
        + "</div>"
    )
    rows = [
        ("gnomAD4 (population freq)", gf.removed_freq_gnomad4),
        ("ALFA (population freq)", gf.removed_freq_alfa),
        ("Regeneron BRAVO (population freq)", gf.removed_freq_regeneron),
        ("All of Us (population freq)", gf.removed_freq_aou),
        ("ESP6500 (population freq)", gf.removed_freq_esp6500),
        ("1000 Genomes (population freq)", gf.removed_freq_1000g),
        ("GDC Panel of Normals", gf.removed_pon_gdc),
        ("GATK Panel of Normals", gf.removed_pon_gatk),
    ]
    table_rows = "".join(
        f"<tr><td>{label}</td><td style='text-align:right'>{count:,}</td></tr>"
        for label, count in rows
        if count > 0
    ) or "<tr><td colspan='2'>No variants removed.</td></tr>"
    table = (
        "<table style='border-collapse:collapse;font-size:.875rem;margin-top:1rem'>"
        "<thead><tr>"
        "<th style='text-align:left;padding:.375rem .75rem;border-bottom:2px solid #e2e8f0'>Filter reason</th>"
        "<th style='text-align:right;padding:.375rem .75rem;border-bottom:2px solid #e2e8f0'>Variants removed</th>"
        "</tr></thead>"
        f"<tbody>{table_rows}</tbody>"
        "</table>"
    )
    rescued_note = (
        f"<p style='font-size:.8125rem;color:#64748b;margin-top:.75rem'>"
        f"{gf.rescued_hotspot:,} variant(s) matched a Cancer Hotspots allele and were "
        f"rescued from germline removal.</p>"
    ) if gf.rescued_hotspot else ""
    return cards + table + rescued_note


_TERMINOLOGY_HTML = """
<dl style="display:grid;grid-template-columns:max-content 1fr;gap:.375rem 1.25rem;font-size:.875rem;margin:0">
  <dt style="font-weight:600;color:#1e293b">Mutation record</dt>
  <dd style="margin:0;color:#475569">
    One row in a study's mutations file — a (variant × sample) pair.
    The same genomic site may appear as multiple records if observed in multiple samples.
    Used in prep-stage counts before the patient collapse deduplicates across a
    patient's samples.
  </dd>
  <dt style="font-weight:600;color:#1e293b">Unique variant</dt>
  <dd style="margin:0;color:#475569">
    A distinct genomic site (contig, position, ref, alt) after collation merges all
    observations across studies and samples.  Atlas counts always refer to unique variants.
  </dd>
  <dt style="font-weight:600;color:#1e293b">Sample</dt>
  <dd style="margin:0;color:#475569">
    A single tumor specimen, as delivered by a study.  Samples are what the prep stages
    count; collation collapses them onto patients before anything is counted.
  </dd>
  <dt style="font-weight:600;color:#1e293b">Patient (unit)</dt>
  <dd style="margin:0;color:#475569">
    The atlas's unit of counting: one patient's tumours of one OncoTree type.  All of a
    patient's samples are unioned, so each variant is counted once per patient, and the
    patient enters each denominator once.  A patient whose samples carry two OncoTree
    codes becomes two units \u2014 see the Patient Collapse section.
  </dd>
  <dt style="font-weight:600;color:#1e293b">Covered</dt>
  <dd style="margin:0;color:#475569">
    A variant is covered when its genomic position falls within the coverage of at least
    one carrier patient (the union of that patient's panels).  Uncovered variants are
    excluded from the atlas.
  </dd>
</dl>
"""


def _fmt_drop(label: str, count: int, total: int) -> str:
    pct = f" ({100*count/total:.1f}%)" if total else ""
    return f"<tr><td style='padding-left:1.5rem;color:#64748b'>{label}</td><td>{count:,}{pct}</td></tr>"


#: sample_warnings reasons that are not warnings at all and are dropped before
#: rendering.  A MAF with a header and no variant rows parsed fine and reports
#: no somatic calls — a real zero, nothing for a reader to act on, and already
#: visible in the "No mutations" column of the sample-attrition table.  A file
#: that is *actually* empty is a different thing and still warns: it has no
#: header to parse, so it counts as maf_read_error, not this.  The study rules stopped
#: emitting this key (CMA-68, after all 5 of ALCHEMIST's turned out to be intact
#: md5-verified MAFs); the filter is here so a prep_stats.json written before
#: that change doesn't put them back under a "no usable data" heading.
NOT_WARNINGS = frozenset({"maf_empty_no_calls"})

#: Reason -> how it reads in the report.  Anything unlisted falls back to the
#: raw key with underscores replaced.
SAMPLE_WARNING_LABELS = {
    "maf_missing_from_disk": "MAF missing from disk",
    "maf_read_error": "MAF unreadable (empty, corrupt, or truncated)",
    "vcf_parse_error": "VCF could not be parsed",
}


def _attrition_table(
    prep_stats: list[StudyPrepStats],
    dropout_stats: CollateDropoutStats,
    germline_filter_stats: GermlineFilterStats | None,
) -> str:
    # --- Per-study prep stages (mutation records) ---
    reasons = sorted({reason for ps in prep_stats for reason in ps.dropped_mutation_records})
    prep_rows = ""
    for ps in prep_stats:
        cells = ""
        for reason in reasons:
            count = ps.dropped_mutation_records.get(reason)
            if count is None:
                cells += '<td class="na">&mdash;</td>'
            else:
                pct = (
                    f'<span class="drop-pct">({100 * count / ps.input_mutation_records:.1f}%)</span>'
                    if ps.input_mutation_records else ""
                )
                cells += f"<td>{count:,}{pct}</td>"
        prep_rows += (
            f'<tr><th scope="row">{escape(ps.study)}</th>'
            f'<td class="attrition-total">{ps.input_mutation_records:,}</td>'
            f'<td class="attrition-total">{ps.output_mutation_records:,}</td>{cells}</tr>'
        )
    filter_headers = "".join(
        f'<th scope="col">{escape(reason.replace("_", " "))}</th>' for reason in reasons
    )
    prep_table = (
        '<div class="attrition-scroll" role="region" aria-labelledby="attrition-prep-title" tabindex="0">'
        '<table class="attrition-prep"><thead><tr><th scope="col">Study</th>'
        '<th scope="col" class="attrition-total">Variants In</th>'
        '<th scope="col" class="attrition-total">Variants Out</th>'
        f'{filter_headers}</tr></thead><tbody>{prep_rows}</tbody></table></div>'
    ) if prep_stats else '<p class="na">No study preparation statistics recorded.</p>'
    parts = [
        '<div class="attrition-stage"><h3 id="attrition-prep-title">1. Study preparation</h3>'
        '<p class="desc">Counts are mutation records (variant × sample), not unique variants. '
        'Filter columns show records removed, with percentages of Variants In. '
        'A dash means the filter was not reported for that study; 0 means no records were removed.</p>'
        + prep_table + '</div>'
    ]

    def stage_table(title: str, rows: str) -> str:
        return (
            f'<div class="attrition-stage"><h3>{title}</h3>'
            '<p class="desc">Counts are unique variants.</p>'
            '<table><thead><tr><th scope="col">Stage / filter</th>'
            '<th scope="col">Count</th></tr></thead>'
            f'<tbody>{rows}</tbody></table></div>'
        )

    # --- Collation (unique variants) ---
    total_in = dropout_stats.total_unique_variants
    rows = (
        f"<tr><td style='font-weight:600'>Collation — in</td><td>{total_in:,}</td></tr>"
    )
    rows += _fmt_drop("outside panel coverage", dropout_stats.uncovered_unique_variants, total_in)
    rows += _fmt_drop("carrier mismatch", dropout_stats.uncovered_carrier_mismatch, total_in)
    rows += (
        f"<tr><td style='font-weight:600'>Collation — out</td>"
        f"<td>{dropout_stats.covered_unique_variants:,}</td></tr>"
    )
    parts.append(stage_table("2. Collation", rows))
    # --- Germline filter (unique variants) ---
    if germline_filter_stats is not None:
        gf = germline_filter_stats
        rows = (
            f"<tr><td style='font-weight:600'>Germline filter — in</td><td>{gf.total_input:,}</td></tr>"
        )
        for label, count in [
            ("PoN — GDC", gf.removed_pon_gdc),
            ("PoN — GATK", gf.removed_pon_gatk),
            ("population freq — gnomAD4", gf.removed_freq_gnomad4),
            ("population freq — ALFA", gf.removed_freq_alfa),
            ("population freq — Regeneron", gf.removed_freq_regeneron),
            ("population freq — All of Us", gf.removed_freq_aou),
            ("population freq — ESP6500", gf.removed_freq_esp6500),
            ("population freq — 1000G", gf.removed_freq_1000g),
        ]:
            if count:
                rows += _fmt_drop(label, count, gf.total_input)
        if gf.rescued_hotspot:
            rows += _fmt_drop("rescued by Cancer Hotspots", -gf.rescued_hotspot, gf.total_input)
        rows += (
            f"<tr><td style='font-weight:600'>Germline filter — out</td>"
            f"<td>{gf.total_retained:,}</td></tr>"
        )
        parts.append(stage_table("3. Germline filter", rows))
    return "".join(parts)


def _patient_collapse_table(dropout_stats: CollateDropoutStats) -> str:
    """Per-study sample -> patient-unit collapse, including the multi-diagnosis flag."""
    rows = ""
    for name, c in sorted(dropout_stats.patient_collapse.items()):
        def _plain(n: int) -> str:
            return "&mdash;" if not n else f"{n:,}"

        # Repeat sampling and multi-panel patients are handled by the collapse,
        # so they are reported plainly.  A patient with two OncoTree codes is
        # the case still open to judgement, so it is highlighted.
        # The unit span is omitted rather than shown as "(0 units)" when
        # --exclude-multi-oncotree-patients dropped these patients instead of
        # splitting them; the "excluded" line below says what happened.
        units_span = (
            f' <span class="na">({c.units_from_multi_oncotree_patients:,} units)</span>'
            if c.units_from_multi_oncotree_patients
            else ""
        )
        multi_onco = (
            f'<b style="color:#dc2626">{c.multi_oncotree_patients:,}</b>{units_span}'
            if c.multi_oncotree_patients
            else "&mdash;"
        )
        excluded = (
            f'<br><b style="color:#dc2626">{c.excluded_multi_oncotree_patients:,} excluded</b>'
            if c.excluded_multi_oncotree_patients
            else ""
        )
        rows += (
            f"<tr><td>{name}</td>"
            f"<td>{c.input_samples:,}</td>"
            f"<td>{c.patients:,}</td>"
            f"<td>{c.patient_units:,}</td>"
            f"<td>{_plain(c.multi_sample_patients)}</td>"
            f"<td>{multi_onco}{excluded}</td>"
            f"<td>{_plain(c.multi_panel_units)}</td>"
            f"<td>{c.collapsed_mutation_records:,}</td></tr>\n"
        )
    if not rows:
        return "<p class='na'>No collapse statistics recorded.</p>"
    return (
        "<table><thead><tr>"
        + _th("Study")
        + _th("Samples in", "col_cl_samples")
        + _th("Patients", "col_cl_patients")
        + _th("Units out", "col_cl_units")
        + _th("Multi-sample patients", "col_cl_multi_sample")
        + _th("Multi-OncoTree patients", "col_cl_multi_onco")
        + _th("Multi-panel units", "col_cl_multi_panel")
        + _th("Records collapsed", "col_cl_collapsed")
        + f"</tr></thead><tbody>{rows}</tbody></table>"
    )


def _prep_detail_section(prep_stats: list[StudyPrepStats]) -> str:
    parts = []
    for ps in prep_stats:
        # Mutation records breakdown
        mut_rows = ""
        for reason, count in ps.dropped_mutation_records.items():
            pct = f" ({100*count/ps.input_mutation_records:.1f}%)" if ps.input_mutation_records else ""
            mut_rows += f"<tr><td>{reason.replace('_',' ')}</td><td>{count:,}{pct}</td></tr>"
        if not mut_rows:
            mut_rows = "<tr><td colspan='2' class='na'>No drops recorded.</td></tr>"

        sample_rows = ""
        for reason, count in ps.dropped_samples.items():
            pct = f" ({100*count/ps.input_samples:.1f}%)" if ps.input_samples else ""
            sample_rows += f"<tr><td>{reason.replace('_',' ')}</td><td>{count:,}{pct}</td></tr>"
        if not sample_rows:
            sample_rows = "<tr><td colspan='2' class='na'>No drops recorded.</td></tr>"

        # Samples kept in the cohort whose mutation data could not be read.
        # Rendered apart from drops: these still count in the denominator, so
        # folding them into the drop table would contradict the In/Out line.
        warn_block = ""
        warnings = [(r, c) for r, c in ps.sample_warnings.items() if r not in NOT_WARNINGS]
        if warnings:
            warn_rows = ""
            for reason, count in warnings:
                label = SAMPLE_WARNING_LABELS.get(reason, reason.replace("_", " "))
                pct = f" ({100*count/ps.input_samples:.1f}%)" if ps.input_samples else ""
                warn_rows += f"<tr><td>{label}</td><td>{count:,}{pct}</td></tr>"
            warn_block = (
                "<p style='font-size:.8125rem;font-weight:600;margin:.75rem 0 .25rem'>"
                "Kept, but no usable mutation data</p>"
                "<p style='font-size:.75rem;color:#475569;margin:0 0 .5rem'>"
                "The source file could not be read, so the mutation count for these samples is "
                "unknown rather than zero.  Still counted in the prevalence denominator, "
                "contributing nothing to the numerator.</p>"
                "<table style='min-width:260px'>"
                "<thead><tr><th>Reason</th><th>Samples</th></tr></thead>"
                f"<tbody>{warn_rows}</tbody></table>"
            )

        parts.append(
            f"<h3>{ps.study}</h3>"
            '<div style="display:flex;gap:2rem;flex-wrap:wrap">'
            "<div>"
            "<p style='font-size:.8125rem;font-weight:600;margin:.5rem 0 .25rem'>Mutation records</p>"
            f"<p style='font-size:.8125rem;color:#475569;margin:0 0 .5rem'>"
            f"In: {ps.input_mutation_records:,} &rarr; Out: {ps.output_mutation_records:,} "
            f"({ps.input_mutation_records - ps.output_mutation_records:,} dropped)</p>"
            "<table style='min-width:260px'>"
            "<thead><tr><th>Reason</th><th>Dropped</th></tr></thead>"
            f"<tbody>{mut_rows}</tbody></table>"
            "</div>"
            "<div>"
            "<p style='font-size:.8125rem;font-weight:600;margin:.5rem 0 .25rem'>Samples</p>"
            f"<p style='font-size:.8125rem;color:#475569;margin:0 0 .5rem'>"
            f"In: {ps.input_samples:,} &rarr; Out: {ps.output_samples:,} "
            f"({ps.input_samples - ps.output_samples:,} dropped)</p>"
            "<table style='min-width:260px'>"
            "<thead><tr><th>Reason</th><th>Dropped</th></tr></thead>"
            f"<tbody>{sample_rows}</tbody></table>"
            f"{warn_block}"
            "</div>"
            "</div>"
        )
    return "".join(parts)


def _hotspot_body(qc: dict, stats: GermlineFilterStats | None, artifact_rescued: int | None) -> str:
    from cancer_mutation_atlas.hotspot_qc import hotspot_section

    return hotspot_section(qc, stats.rescued_hotspot if stats else None, artifact_rescued)


def generate_report(
    dropout_stats: CollateDropoutStats,
    atlas_stats: AtlasStats,
    output_path: Path,
    liftover_stats: list[LiftoverStats] | None = None,
    ref_validation_stats: list[RefValidationStats] | None = None,
    germline_filter_stats: GermlineFilterStats | None = None,
    prep_stats: list[StudyPrepStats] | None = None,
    hotspot_qc: dict | None = None,
    hotspot_artifact_rescued: int | None = None,
) -> None:
    """Write a self-contained HTML QC report to output_path."""
    total_patients = sum(s.total_patients for s in dropout_stats.per_study.values())
    total_mb = sum(s.coverage_bp for s in dropout_stats.per_study.values()) / 1e6

    # Summary cards — sample/coverage counts from dropout, variant count from atlas
    cards = (
        '<div class="cards">'
        + _card(f"{total_patients:,}", "Patients", "patients")
        + _card(str(len(dropout_stats.per_study)), "Studies", "studies")
        + _card(f"{atlas_stats.covered_unique_variants:,}", "Covered variants", "covered_variants")
        + _card(f"{dropout_stats.uncovered_unique_variants:,}", "Variants outside panel", "uncovered_variants")
        + _card(f"{total_mb:,.0f}", "Coverage (Mb)", "coverage_mb")
        + "</div>"
    )

    # Variant type donut — from atlas (post-filter)
    vt = atlas_stats.variant_types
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
        legend={"orientation": "h", "xanchor": "center", "x": 0.5, "y": -0.08},
        margin={"l": 20, "r": 20, "t": 60, "b": 70},
    ))

    # Ti/Tv by study — from atlas (post-filter)
    titv_data = [
        (n, s.variant_types.titv_ratio)
        for n, s in sorted(atlas_stats.per_study.items())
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

    # Oncotree distribution — sample counts (same in both, use atlas for consistency)
    top_onco = sorted(
        atlas_stats.oncotree_patient_counts,
        key=lambda t: atlas_stats.oncotree_patient_counts[t],
        reverse=True,
    )[:25]
    fig_onco = go.Figure(go.Bar(
        y=top_onco[::-1],
        x=[atlas_stats.oncotree_patient_counts[t] for t in top_onco[::-1]],
        orientation="h",
        marker_color=_BLUE,
        hovertemplate="%{y}: %{x:,}<extra></extra>",
    ))
    fig_onco.update_layout(
        **_base_layout(
            title="Patients by Oncotree Type (top 25)",
            xaxis_title="Patients",
            height=max(400, 22 * len(top_onco) + 100),
            margin={"l": 130, "r": 40, "t": 50, "b": 60},
        )
    )
    fig_onco.update_xaxes(showgrid=True, gridcolor=_GRID)

    # Top variants — global (by frequency and by raw count) — from atlas (post-filter)
    fig_top_global = _top_variants_figure(
        atlas_stats.top_variants, f"Top {len(atlas_stats.top_variants)} by Frequency — Global"
    )
    fig_top_global_count = _top_variants_count_figure(
        atlas_stats.top_variants_count, f"Top {len(atlas_stats.top_variants_count)} by Count — Global"
    ) if atlas_stats.top_variants_count else None

    # Top variants by oncotree — dropdown with one panel visible at a time
    oncotree_items = [
        (ct, entries)
        for ct, entries in atlas_stats.top_variants_by_oncotree.items()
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
        # Prominent labelled dropdown wrapper
        dropdown_html = (
            '<div style="display:flex;align-items:center;gap:.75rem;margin-bottom:1.25rem;'
            'background:#eff6ff;border:1px solid #bfdbfe;border-radius:.375rem;padding:.625rem 1rem">'
            '<span style="font-size:.875rem;font-weight:600;color:#1e40af;white-space:nowrap">'
            "Cancer type:</span>"
            f'<select class="ct-select" id="ct-select" onchange="cmaShowCt(this.value)">'
            f"{options}</select>"
            "</div>"
        )
        panels = ""
        for i, (ct, entries) in enumerate(oncotree_items):
            fig_frac = _top_variants_figure(entries, f"Top {len(entries)} by frequency — {ct}")
            count_entries = atlas_stats.top_variants_by_oncotree_count.get(ct, [])
            fig_cnt = _top_variants_count_figure(
                count_entries, f"Top {len(count_entries)} by count — {ct}"
            ) if count_entries else None
            display = "block" if i == 0 else "none"
            inner = (
                '<div class="plots-row-pair">'
                + f'<div style="flex:0 0 auto">{_div(fig_frac)}</div>'
                + (f'<div style="flex:0 0 auto">{_div(fig_cnt)}</div>' if fig_cnt else "")
                + "</div>"
            )
            panels += f'<div id="{_ct_id(ct)}" style="display:{display}">{inner}</div>'

        oncotree_body = (
            dropdown_html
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

    # TMB — from atlas (post-filter)
    fig_tmb = _tmb_figure(atlas_stats)

    # Nav
    nav_items = [
        ("terminology", "Terminology"),
        ("summary", "Summary"),
        ("attrition", "Attrition"),
        ("data-quality", "Data Quality"),
        ("studies", "Studies"),
        ("variant-types", "Variant Types"),
        ("oncotree", "Oncotree"),
        ("top-variants", "Top Variants"),
        ("top-by-type", "By Cancer Type"),
    ]
    if hotspot_qc is not None:
        nav_items.insert(2, ("hotspots", "Cancer Hotspots"))
    if fig_tmb is not None:
        nav_items.append(("tmb", "TMB"))
    panels_liftover_html = _panels_liftover_table(dropout_stats, atlas_stats, liftover_stats)
    if panels_liftover_html:
        nav_items.append(("panels", "Panels"))
    if germline_filter_stats is not None:
        nav_items.append(("germline-filter", "Germline Filter"))
    if dropout_stats.patient_collapse:
        nav_items.insert(
            nav_items.index(("data-quality", "Data Quality")) + 1,
            ("patient-collapse", "Patient Collapse"),
        )
    if prep_stats:
        nav_items.append(("prep-detail", "Prep Detail"))
    nav_html = "".join(f'<a href="#{aid}">{label}</a>' for aid, label in nav_items)

    # Assemble
    vtype_body = (
        '<div class="plots-row">'
        f'<div style="flex:0 0 auto">{_div(fig_donut)}</div>'
        f"<div>{_div(fig_titv)}</div>"
        "</div>"
    )
    studies_body = _studies_table(dropout_stats, atlas_stats)

    sections = (
        _sec("terminology", "Terminology", _TERMINOLOGY_HTML, "sec_terminology")
        + _sec("summary", "Summary", cards, "sec_summary")
        + (
            _sec("hotspots", "Cancer Hotspots", _hotspot_body(
                hotspot_qc, germline_filter_stats, hotspot_artifact_rescued))
            if hotspot_qc is not None else ""
        )
        + _sec(
            "attrition",
            "Pipeline Attrition",
            _attrition_table(prep_stats or [], dropout_stats, germline_filter_stats),
            "sec_attrition",
        )
        + _sec(
            "data-quality",
            "Data Quality",
            _data_quality_section(dropout_stats, ref_validation_stats),
            "sec_data_quality",
        )
        + (
            _sec(
                "patient-collapse",
                "Patient Collapse",
                _patient_collapse_table(dropout_stats),
                "sec_collapse",
            )
            if dropout_stats.patient_collapse
            else ""
        )
        + _sec("studies", "Studies", studies_body, "sec_studies")
        + _sec("variant-types", "Variant Types", vtype_body, "sec_variant_types")
        + _sec("oncotree", "Oncotree Distribution", _div(fig_onco), "sec_oncotree")
        + _sec(
            "top-variants",
            "Top Variants (Global)",
            '<div class="plots-row-pair">'
            + f'<div style="flex:0 0 auto">{_div(fig_top_global)}</div>'
            + (f'<div style="flex:0 0 auto">{_div(fig_top_global_count)}</div>' if fig_top_global_count else "")
            + "</div>",
            "sec_top_variants",
        )
        + _sec("top-by-type", "Top Variants by Cancer Type", oncotree_body, "sec_top_by_type")
    )
    if fig_tmb is not None:
        sections += _sec("tmb", "Tumor Mutational Burden (muts/Mb)", _div(fig_tmb), "sec_tmb")
    if panels_liftover_html:
        sections += _sec("panels", "Panel Details", panels_liftover_html, "sec_panels")
    if germline_filter_stats is not None:
        sections += _sec(
            "germline-filter",
            "Germline Filter",
            _germline_filter_section(germline_filter_stats),
            "",
        )
    if prep_stats:
        sections += _sec(
            "prep-detail",
            "Study Prep Detail",
            _prep_detail_section(prep_stats),
            "sec_prep_detail",
        )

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
