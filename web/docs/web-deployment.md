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
├── provenance.json             # code ↔ data ↔ config bindings
└── data/                       # exporter output, format 2
    ├── meta.json
    ├── top_variants.json
    ├── search/<p1><p2>.json
    └── chunks/<chr>/<n>.json
```

The site root carries only:

```
/versions.json                  # the manifest; single source of truth for "latest"
/                               # rewrites to /version/<latest>/
```

All `/version/*` assets are immutable and cached with
`Cache-Control: public, max-age=31536000, immutable`. Old versions stay
published forever. The page discovers the manifest by trying `versions.json`,
`../versions.json`, then `../../versions.json`, so it works at any depth; the
version switcher renders whenever a manifest is reachable and lists every
published version — including ones published *after* the page itself shipped.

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
cd <repo>/workflow   # or wherever the pipeline runs
# ... produce/refresh cma.sqlite as usual (snakemake cma_opencravat_database) ...

cd <repo>
uv run python scripts/export_web_loci.py /path/to/cma.sqlite \
    --out /export/staging/web_data --top 500 --chunk-size 1000
```

The exporter stamps `built`, `exporter_commit` (or `CMA_EXPORT_COMMIT` env
override), and the source-DB fingerprint into `data/meta.json`.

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
curl -sI https://<domain>/version/$ID/data/meta.json | grep -i 'cache-control\|content-encoding'
curl -sI "https://<domain>/version/$ID/data/chunks/chr7/00000.json" | grep -i 'cache-control'
```

Then open `https://<domain>/version/$ID/locus_browser.html` in a browser:
the version switcher should list all versions, and searching a coordinate and
a gene should each resolve to a real widget.

## Hosting (R2 + Worker)

> **Interim path:** if only Pages permissions are available, see "Option A:
> Cloudflare Pages (interim)" below — the layout, manifest, and runbook steps
> are identical; migrate to R2+Worker before the project nears 20,000 files
> (~4 versions of this bundle).

Provision once (from `web/worker/`, authenticated to Cloudflare):

```sh
wrangler r2 bucket create cma-web
wrangler deploy            # uses wrangler.toml; binds BUCKET → cma-web
```

Then bind your hostname to the Worker (`wrangler.toml` `routes`, or a
Custom Domain in the dashboard). The Worker must own the whole hostname — it
routes `/`, `/versions.json`, and `/version/*` itself (see `web/worker/index.js`).

- The CDN, not R2, serves users: responses cache at the edge after first
  fetch (`Cache-Control` set by the Worker); R2 is touched only on miss, and
  R2 egress is free.
- `/versions.json` is cached 300 s, so a newly published version becomes
  visible at `/` within ~5 minutes. To flip immediately, purge the URL in the
  dashboard (Caching → Purge) or via the API.
- Retention: keep every version forever (~1.25 GB raw per version;
  ~$0.02/version/month at R2 rates).

## Option A: Cloudflare Pages (interim, no Worker permission needed)

Layout, manifest, and runbook steps 1–3 are unchanged. Steps 4–5 become:

### 4–5. Assemble + deploy

From `web/` (after steps 1–3, bundle at e.g. `/export/staging`):

```sh
uv run python scripts/publish_pages.py \
    --version 2026.09.09 --bundle /export/staging --pages-dir dist
npx wrangler pages deploy dist --project-name cma-web   # first run creates the project
```

The assembler (`scripts/publish_pages.py`) hardlinks the artifact tree,
merges the new version into `dist/versions.json`, and rewrites
`dist/_redirects` so `/` serves the new latest via 200-rewrite. Previous
versions' files are untouched, so their URLs stay immutable.

Pages specifics:

- **File budget:** ~20,000 files per project; our bundle is ~4,660, so ~4
  versions. When the fourth version is imminent, migrate: `wrangler r2 bucket
  create cma-web && wrangler deploy` from `web/worker/`, then `rclone copy
  dist/ r2:cma-web/ --transfers 32` — identical URL structure, no page
  changes.
- **Caching:** Pages applies `dist/_headers` (version assets immutable;
  `versions.json` 300 s). JSON is edge-compressed automatically; never upload
  `.gz` files.
- **Rollback:** edit `versions.json`'s `latest`, put the old `_redirects` line
  back, redeploy.
- **Verification:** `curl -sI https://<project>.pages.dev/version/<id>/data/meta.json`
  (expect `immutable` cache-control), then open the page and check the
  version switcher and one coordinate + one gene search.
- A Cloudflare Pages alternative exists (`_headers` file for cache rules) but
  is capped at ~20,000 files per project (~4 versions of this bundle); R2 has
  no file-count ceiling.

## Page behavior on older versions

The page never needs re-publishing when a new version appears: the switcher
manifest fetch happens at boot, so every published version lists every other
version from the moment its `versions.json` entry lands. Versioned pages are
immutable, but their *manifest view* is live.
