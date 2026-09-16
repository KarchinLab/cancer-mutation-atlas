"""Export and assemble a local web release; tagging and upload remain manual."""

import re

WEB_ROOT = Path(workflow.basedir).parent / "web"
WEB_SITE = config.get("web_site_dir", f"{OUT}/website")
WEB_STAGE = f"{OUT}/webstage"


def _web_release_input(wildcards):
    version = str(config.get("web_version", ""))
    if not re.fullmatch(r"\d{4}\.\d{2}\.\d{2}(?:-[2-9]\d*|-1\d+)?", version):
        raise ValueError("web_release requires --config web_version=YYYY.MM.DD (optional -2, -3, ...)")
    return f"{WEB_SITE}/version/{version}/provenance.json"


rule web_release:
    """Assemble a release ready for manual rclone copy; requires web_version."""
    input:
        _web_release_input,


rule web_export:
    input:
        database=f"{OUT}/cma.sqlite",
        exporter=str(SCRIPTS / "export_web_loci.py"),
    output:
        data=directory(f"{WEB_STAGE}/{{web_version}}/web_data"),
    params:
        top=config.get("web_top", 500),
        chunk_size=config.get("web_chunk_size", 1000),
    shell:
        "uv run python {input.exporter:q} {input.database:q}"
        " --out {output.data:q} --top {params.top} --chunk-size {params.chunk_size}"


rule web_assemble:
    input:
        data=f"{WEB_STAGE}/{{web_version}}/web_data",
        database=f"{OUT}/cma.sqlite",
        page=str(WEB_ROOT / "locus_browser.html"),
        publisher=str(WEB_ROOT / "scripts/publish_pages.py"),
        landing=str(WEB_ROOT / "index.html"),
        fonts=sorted(str(p) for p in (WEB_ROOT / "fonts").rglob("*") if p.is_file()),
        report=f"{OUT}/qc_report.html",
        atlas=f"{OUT}/atlas.tsv",
        oncotree=f"{OUT}/atlas.oncotree.parquet",
        study=f"{OUT}/atlas.study.parquet",
    output:
        provenance=f"{WEB_SITE}/version/{{web_version}}/provenance.json",
    params:
        bundle=lambda w: f"{WEB_STAGE}/{w.web_version}",
        site=WEB_SITE,
    shell:
        "cp {input.page:q} {input.report:q} {input.atlas:q}"
        " {input.oncotree:q} {input.study:q} {params.bundle:q}/ && "
        "uv run python {input.publisher:q} --version {wildcards.web_version:q}"
        " --bundle {params.bundle:q} --pages-dir {params.site:q}"
        " --source-db {input.database:q}"
