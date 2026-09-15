# Publishing CMA web versions

How a bundle of locus-browser artifacts gets tagged, built, published, and
made addressable. The cluster run is **manual**; every step is a command you
run, in order. The only mutable state in the whole system is one file:
`/versions.json` at the site root.

## Layout

A published version is an immutable directory under `/version/<id>/`:

```
/version/2026.09.09/
├── locus_browser.html          # page code at the tagged commit
├── qc_report.html              # release QC report (workflow output)
├── atlas.tsv                   # release downloads (workflow output)
├── atlas.oncotree.parquet
├── atlas.study.parquet
├── provenance.json             # code ↔ data ↔ config bindings
└── data/                       # exporter output, format 2
    ├── meta.json
    ├── top_variants.json
    ├── search/<p1><p2>.json
    └── chunks/<chr>/<n>.json
```

The site root is the mutable landing page (copied from `web/` on every
publish):

```
/index.html                    # landing page; resolves release links via the manifest
/fonts/                        # landing-page fonts
/versions.json                 # the manifest; single source of truth for "latest"
```

All `/version/*` assets are immutable and cached with
`Cache-Control: public, max-age=31536000, immutable`. Old versions stay
published forever. The landing page discovers the manifest by trying
`versions.json`, `../versions.json`, then `../../versions.json` (same pattern
as the locus browser) and rewrites its release links — QC report, downloads,
locus browser — to the manifest's `latest` entry at boot, so it never needs
re-publishing when a new version lands (though it is re-copied on each deploy
anyway). Locally, with no manifest reachable, those links fall back to their
repo-relative `href`s.

## Version ID

Calendar-based: `YYYY.MM.DD`, suffixed `-2`, `-3`, … for same-day rebuilds.
The ID names a point-in-time bundle of (code, source data, artifacts) — not a
semantic release.

## Runbook

### 0. Prerequisites (once)

- Hosting: an R2 bucket (e.g. `cma-web`) with a custom domain, fronted by the
  routing Worker (see "Hosting" below). Cloudflare compresses JSON at the
  edge; upload raw files, never `.gz` (double-compression corrupts fetches).
- Tools on the cluster machine: `git`, `uv`, `rclone` (configured with an R2
  remote, e.g. `r2:cma-web`) or `wrangler`.

### 1. Tag the code

On your workstation, from the repo at the commit that built the bundle:

```sh
git tag -a cma-web/2026.09.09 -m "CMA web 2026.09.09 (source cma.sqlite 282108df04424828)"
git push origin cma-web/2026.09.09
```

Record the commit hash; the cluster build must use exactly it.

### 2. Build the artifacts (cluster, manual)

Check out the tagged commit on the cluster, then:

```sh
cd <repo>
uv run python scripts/export_web_loci.py /path/to/cma.sqlite \
    --out /export/staging/web_data --top 500 --chunk-size 1000

cp workflow/prepared/qc_report.html workflow/prepared/atlas.tsv \
   workflow/prepared/atlas.oncotree.parquet workflow/prepared/atlas.study.parquet \
   /export/staging/
```

The exporter stamps `built`, `exporter_commit` (or `CMA_EXPORT_COMMIT` env
override), and the source-DB fingerprint into `data/meta.json`. The QC report
and download files come from the same workflow run that produced `cma.sqlite`,
so copy them from that run's `workflow/prepared/`.

### 3. Write provenance.json

In `/export/staging/` (next to `web_data/`, later uploaded as
`version/<id>/provenance.json`):

```json
{
  "version": "2026.09.09",
  "code": {
    "tag": "cma-web/2026.09.09",
    "commit": "<git rev-parse HEAD>",
    "chunk_format": 2
  },
  "source_db": {
    "path": "<cluster path for the record>",
    "sha256": "<shasum -a 256 cma.sqlite>",
    "schema_version": 8,
    "allele_count": 3918034
  },
  "built": "<ISO timestamp>",
  "config": "<digest or copy of workflow config.yaml used>"
}
```

`sha256` of the full DB is the authoritative identity; the short fingerprint
in the page UI is a fast prefix hash, not a substitute.

### 4. Upload (idempotent)

```sh
ID=2026.09.09
rclone copy /export/staging/web_data  r2:cma-web/version/$ID/data
rclone copy /export/staging/locus_browser.html r2:cma-web/version/$ID/
rclone copy /export/staging/provenance.json    r2:cma-web/version/$ID/
# release files linked from the landing page (from the workflow's OUT dir)
rclone copy /export/staging/qc_report.html          r2:cma-web/version/$ID/
rclone copy /export/staging/atlas.tsv               r2:cma-web/version/$ID/
rclone copy /export/staging/atlas.oncotree.parquet  r2:cma-web/version/$ID/
rclone copy /export/staging/atlas.study.parquet     r2:cma-web/version/$ID/
# landing page + fonts at the site root (re-uploaded every publish)
rclone copy <repo>/web/index.html        r2:cma-web/index.html
rclone copy <repo>/web/fonts             r2:cma-web/fonts
```

Re-running is safe; objects are content-addressed by path and unchanged files
are skipped. A botched build is fixed by deleting the prefix and re-uploading
— *before* step 5. Once the manifest names a version, treat it as immutable.

### 5. Publish: update versions.json

Append the version and set `latest`:

```json
{
  "latest": "2026.09.09",
  "versions": [
    {
      "id": "2026.09.09",
      "url": "/version/2026.09.09/",
      "built": "2026-09-09T20:28:39+00:00",
      "code_commit": "<git hash>",
      "source_sha": "282108df04424828",
      "allele_count": 3918034
    }
  ]
}
```

Single-object PUT (atomic). Root "latest" resolves through this file, so
publishing, rolling back, and deprecating are all the same operation: edit the
manifest. Upload:

```sh
rclone copyto versions.json r2:cma-web/versions.json \
    --header-upload "Cache-Control: max-age=300"
```

### 6. Verify

```sh
curl -s https://<domain>/versions.json | jq .latest
curl -s https://<domain>/ | grep -c 'data-versioned'   # landing page served at /
curl -sI https://<domain>/fonts/inter-latin-400-normal.woff2 | grep -i 'cache-control\|content-type'
curl -sI https://<domain>/version/$ID/data/meta.json | grep -i 'cache-control\|content-encoding'
curl -sI "https://<domain>/version/$ID/data/chunks/chr7/00000.json" | grep -i 'cache-control'
curl -sI https://<domain>/version/$ID/qc_report.html
```

Then open `https://<domain>/` : the landing page should render, and its "Open
the locus browser", QC-report, and download links should resolve into
`/version/<latest>/` (they are stamped `data-versioned` and resolved against
`versions.json` at boot). Also check the version switcher on the locus browser
and one coordinate + one gene search.

## Hosting (R2 + Worker)

The site runs on R2 + a routing Worker — there is no Pages (or other static
host) fallback in use. Provision once (from `web/worker/`, authenticated to
Cloudflare):

```sh
wrangler r2 bucket create cma-web
wrangler deploy            # uses wrangler.toml; binds BUCKET → cma-web
```

Then bind your hostname to the Worker (`wrangler.toml` `routes`, or a
Custom Domain in the dashboard). The Worker must own the whole hostname — it
routes `/`, `/index.html`, `/fonts/*`, `/versions.json`, and `/version/*`
itself (see `web/worker/index.js`). `/` and `/index.html` serve the landing
page (300 s cache); `/fonts/*` gets a day cache; everything else under
`/version/*` is immutable. Publish the landing page with the version bundle:

```sh
rclone copy <repo>/web/index.html r2:cma-web/index.html
rclone copy <repo>/web/fonts      r2:cma-web/fonts
```

- The CDN, not R2, serves users: responses cache at the edge after first
  fetch (`Cache-Control` set by the Worker); R2 is touched only on miss, and
  R2 egress is free.
- The **Worker runs on every request** — it is the component that performs the
  cache lookup, so it is invoked even on edge cache hits (and is billed per
  invocation). Only the R2 fetch, not the invocation, is what a cache hit
  avoids. Requests served from the *browser's* own cache never reach
  Cloudflare at all.
- Query strings (`?locus=…` state) don't fragment the edge cache: the Worker
  caches under the bare path.
- `/versions.json` is cached 300 s, so a newly published version becomes
  visible at `/` within ~5 minutes. To flip immediately, purge the URL in the
  dashboard (Caching → Purge) or via the API.
- Retention: keep every version forever (~1.25 GB raw per version;
  ~$0.02/version/month at R2 rates).

## Page behavior on older versions

The landing page is copied to the site root on every deploy and resolves its
release links (locus browser, QC report, downloads) client-side against the
manifest at boot, so a newly published version's links go live without
touching the page. Versioned pages are immutable, but their *manifest view* —
and the landing page's view of it — is live.
