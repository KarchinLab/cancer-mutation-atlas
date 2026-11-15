# Publishing CMA web versions

Tag the code, build the site with Snakemake, then upload it to R2.
Use `YYYY.MM.DD` for release IDs, adding `-2`, `-3`, etc. for same-day releases.
Never overwrite a published version.

## Prerequisites

- R2 bucket and routing Worker configured (see [Hosting](#hosting)).
- Cluster tools: `git`, `uv`, and `rclone` with an R2 remote such as `r2:cma-web`.

## 1. Tag the code

On your workstation, at the commit to release:

```sh
git tag -a cma-web/2026.09.09 -m "CMA web 2026.09.09"
git push origin cma-web/2026.09.09
```

Optionally add a short release summary to the tag message.

## 2. Build (cluster)

```sh
cd <repo>
git fetch origin --tags
git switch --detach cma-web/2026.09.09
cd workflow
ID=2026.09.09
uv run --extra workflow snakemake web_release --cores 1 \
    --config web_version="$ID"
```

Output: `prepared/website/`, ready to upload. This includes the browser,
QC report, downloads, and database checksum. Missing workflow inputs are built
automatically. Keep this directory between releases to preserve old versions
and the manifest.

Optional `--config` settings: `web_site_dir` (default `prepared/website`),
`web_top` (500), `web_chunk_size` (1000). Paths are relative to `workflow/`.

## 3. Upload

From `workflow/`:

```sh
rclone copy prepared/website r2:cma-web --transfers 32
```

Upload raw files, not `.gz`. If you set `web_site_dir`, use that path instead.

## 4. Verify

```sh
curl -fsS https://<domain>/versions.json | jq .latest
curl -fI "https://<domain>/version/$ID/data/meta.json"
curl -fI "https://<domain>/version/$ID/qc_report.html"
```

Open the site and check the release links, version switcher, and gene search.
The manifest caches for 300 seconds; purge `/versions.json` to update immediately.

To roll back, set `latest` in `prepared/website/versions.json` to the previous
release, repeat the upload, and purge the manifest cache.

## Pages-only update

To ship changes to the site-root files (`index.html`, `studies.html`, images,
fonts, `sitemap.xml`, `robots.txt`) without a new data version, run from the
repo root, where `prepared/website/` holds the current `versions.json`:

```sh
uv run python web/scripts/publish_pages.py --pages-only \
    --pages-dir workflow/prepared/website
rclone copy workflow/prepared/website r2:cma-web --transfers 32
```

This needs no `cma.sqlite` and never touches `version/`, so `locus_browser.html`
changes only reach users with the next full release.

## Published layout

```text
/index.html
/fonts/
/versions.json                 # release list and latest version
/sitemap.xml                   # homepage, version browsers, and QC reports
/robots.txt                    # advertises the sitemap to crawlers
/version/2026.09.09/
├── locus_browser.html
├── qc_report.html
├── atlas.tsv
├── atlas.oncotree.parquet
├── atlas.study.parquet
├── provenance.json             # code commit and full database SHA-256
└── data/
    ├── meta.json
    ├── top_variants.json
    ├── search/<p1><p2>.json
    └── chunks/<chr>/<n>.json
```

## Manual build alternative

Instead of Snakemake, run these from the tagged repo. Use the database, QC
report, and downloads from the same workflow run.

```sh
ID=2026.09.09
uv run python scripts/export_web_loci.py workflow/prepared/cma.sqlite \
    --out "/export/site/version/$ID/data" --top 500 --chunk-size 1000
uv run python web/scripts/publish_pages.py \
    --version "$ID" --prepared-dir workflow/prepared --pages-dir /export/site \
    --source-db workflow/prepared/cma.sqlite
rclone copy /export/site r2:cma-web --transfers 32
```

Keep `/export/site/` between releases.

## Google Search Console

Release assembly regenerates `sitemap.xml` from the complete release manifest,
using the production hostname `https://cancermutationatlas.org`. It includes the
homepage and each release's browser and QC report, excluding data downloads and
query-string variations. `robots.txt` advertises its URL.

Deploy the updated Worker as well as uploading the assembled site when first
enabling the sitemap. Verify `/sitemap.xml` returns XML and `/robots.txt` returns
plain text with HTTP 200, then submit
`https://cancermutationatlas.org/sitemap.xml` in the property's **Sitemaps** report
in Google Search Console. Later releases refresh it through the normal upload.
Both files cache for 300 seconds.

## Hosting

Once, from `web/worker/`, authenticated to Cloudflare:

```sh
wrangler r2 bucket create cma-web
wrangler deploy
```

Bind your hostname to the Worker via `wrangler.toml` routes or a Custom Domain.
The Worker serves the whole site from R2. Root pages and the manifest cache for
300 seconds, fonts for one day, and versioned files for one year (immutable).
