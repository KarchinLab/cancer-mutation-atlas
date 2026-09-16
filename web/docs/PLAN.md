# CMA web — remaining work

Status as of 2026-09-15. The locus browser (page type 2 of 4) and the landing
page are live against real artifacts; formats and publishing are settled.
This lists what the plan (`notes/2026-08-07-web-browser-architecture.md`, plus
decisions taken since) still holds that isn't yet built or documented
elsewhere.

Shipped and documented elsewhere:

- Landing page: `web/index.html` (+ `web/fonts/`) — served at `/` by the
  routing Worker; release links resolve against `versions.json` at boot
- Locus view: `web/locus_browser.html` (coordinate + gene search, top-variants
  dropdown, version switcher, OncoTree tree with real denominators,
  shareable `?locus=…&v=…&…` deep links, amber notice when viewing a
  non-latest version)
- Format 2 chunk artifacts: `scripts/export_web_loci.py` (dictionary-encoded
  codes/maps, tested runs, tiling chunk index, gene prefix files,
  exporter_commit stamping)
- Publishing: R2 + routing Worker only (`web/worker/`), per
  `web/docs/web-deployment.md`. `web/scripts/publish_pages.py` assembles the
  site tree (auto-`provenance.json`, manifest merge) for the single
  `rclone copy` publish and for local preview — no Cloudflare Pages.

## 1. Gene view (page type 3)

Decided: **no per-gene count artifacts** — gene view aggregates client-side
from the locus chunks (measured: 83.6% of genes need 1 chunk fetch, 98.5%
≤2; worst case KMT2D = 17 fetches ≈ <1 MB gzipped).

Remaining work:

- Gene page UI: fetch the gene's chunk range (span already in
  `search/<p1><p2>.json`), rank variants, per-OncoTree gene totals.
- **Per-gene meta files (~20k)**: transcript(s), exon structure, protein
  length, aliases. Blocked on transcript/exon data — not in `cma.sqlite`;
  needs the pipeline to export it (GENCODE/RefSeq via OpenCRAVAT's transcript
  data). Schema is settled (genomic position stays the primary variant key;
  transcript list is additive).
- Search aliases: prefix files currently hold canonical symbols only. Add
  aliases with a `syn: true` flag (gene-view pointer identical).

## 2. Cancer-type view (page type 4)

Still needs its own artifacts (~150 per-OncoTree files): top variants, top
genes, contributing studies, sample counts. Reuse
`AtlasStats.top_variants_by_oncotree` (Wilson-ranked) rather than recomputing.
OncoTree parent rollup is an open question (browser-side from
`oncotree.json` vs. pipeline-side) — same open question as in the
architecture note.

## 3. Protein diagram / lollipop (gene-view centerpiece)

- **Data gap:** protein domains are not in `cma.sqlite` (only OpenCRAVAT's
  `hugo` + `protein_change` survived annotation). Need UniProt/Pfam features
  (`start, stop, shrt_desc, aa_len, cravat_transcript`) from the annotation
  run. Schema template: OpenCRAVAT `wglollipop`'s `protein` table
  (`~/W/JHU-OpenCravat/src/open-cravat-modules-karchinlab/webviewerwidgets/
  wglollipop/`); we may reuse/vendor its code freely per project policy.
- **Our renderer, not wglollipop's:** exon boxes with intronic gaps housing
  intron-variant lollipops; CDS/UTR shading; domain bars; scale toggle
  (exon-weighted vs genomic-linear — panel data makes intronic density
  lumpy). Genomic position as x-primary makes **alternate transcripts**
  (MANE/Ensembl switcher) mostly a rendering concern later.
- Consequence classes (silent vs non-silent) on variant records, needed for
  the reportability mask below.

## 4. Denominators — Stage 2 (the remaining gap)

Format 2 carries real denominators at *allele* positions. Still missing:
positions with **zero variants but nonzero coverage** ("0 carriers in N
tested") resolve only inside chunks that have alleles nearby; the dense
region-index/profile-table factorization from the architecture note
(dictionary-encoded denominator matrix) is not built. Gate on the Stage 0
measurements — most are now answered empirically (19,227 genes, 3.9M alleles,
~68k distinct coverage maps genome-wide, 58 distinct maps in a typical
1M bp span), but distinct-profile count and total breakpoint count across the
built `CoverageIndex` are still unmeasured.

Related pipeline work: per-panel silent/reportability flags (CMA-43) —
`sample_count` is inflated for silent variants on filtering panels; the
reportability mask mechanism in the architecture note consumes those flags.

## 5. Correctness / CI

- **Denominator equivalence (full):** we spot-checked BRAF/KRAS/BRCA2 by
  hand; the architecture note requires the exhaustive check — every
  `atlas.oncotree.parquet` row's `sample_count` reproduced exactly by the
  factorized `denominator(pos, type, class)`.
- **Chunk integrity test:** every allele reachable through exactly one chunk;
  no position split across chunks; index resolves every observed position.
- **Redistribution guard (CI):** assert no per-sample rows, sample IDs, or
  VAFs in any published artifact (per-sample parquet sits beside the inputs).

## 6. Ops leftovers

- OncoTree rollup location (browser vs pipeline) — decide when the
  cancer-type view is designed.
- Per-URL access logging: the Worker dashboard shows aggregate invocations
  only; if "most searched loci" analytics are ever wanted, add sampled
  request records from `web/worker/index.js` to a dedicated R2 prefix.
- Astro/prerendered HTML: locus browser is a single client-rendered page;
  crawlable prerendered gene/cancer-type pages are deferred until those page
  types exist.
