# CMA web browser architecture (2026-08-07)

## Question

Can a public web browser over the atlas be served as immutable files from a CDN, or does
it need a database? The atlas parquet is ~50 MB today and expected to reach 100–150 MB.

Four page types are in scope:

1. **Search** — free text (HGVS, "head and neck squamous cell cancer", `PIK3CA`, `14-3-3`)
   routed to the right entity page.
2. **Locus / mutation view** — studies and cancer types with coverage at a genomic
   position, with a section per variant call at that locus.
3. **Gene view** — all variants in a gene ranked by prevalence and cancer type, with a
   COSMIC-style lollipop.
4. **Cancer type view** — top variants and top genes in an OncoTree type, and which
   studies contribute samples.

## Answer

**A static CDN is sufficient** — no database, no server, no edge functions — provided the
data is reshaped at build time to match the pages' access patterns. Serving the atlas
parquet directly to the browser is not the design; four families of precomputed immutable
artifacts are.

Two gaps in the current pipeline block this, and both are pipeline work rather than
frontend work. Sizing for one of them is unmeasured, so scope is gated behind a
measurement step (Stage 0).

## Data access patterns by page

| Page        | Query                                                      | Shards by         | Artifact                 |
| ----------- | ---------------------------------------------------------- | ----------------- | ------------------------ |
| Search      | free text → entity                                         | n/a, loads once   | single client-side index |
| Locus view  | `(contig, pos)` → variants + coverage there                | genome coordinate | genomic chunk            |
| Gene view   | gene → its variants ranked; protein positions for lollipop | gene              | per-gene file            |
| Cancer type | OncoTree code → top genes/variants, contributing studies   | OncoTree code     | per-type file            |

Locus view is the only page that shards by coordinate. Gene view and cancer-type view are
aggregations _across_ positions — cancer-type view across the whole genome — so they
cannot be served from a coordinate-sharded structure and need their own artifacts. This is
the core reason the answer is "reshape at build time" rather than "query the atlas parquet".

## Gap 1 — no gene or protein annotation

`atlas.oncotree.parquet` is purely positional: `contig, start, ref, alt, oncotree_type,
variant_count, sample_count, frequency` (`src/cancer_mutation_atlas/io.py:395`).
`Hugo_Symbol` is discarded at prep time — `mutations.tsv` carries only
`contig, start, ref, alt, sample[, depths]`.

Gene view, lollipops, and gene/HGVS search cannot be built from current outputs. `README.md`
already lists this as a future improvement ("Variant annotation columns (e.g. variant
classification, gene/transcript, HGVS notation)").

Resolution: a new annotation stage in the workflow (see Stage 1).

## Gap 2 — denominators exist only where the numerator is nonzero

### Why this is a problem at all

**The prevalence denominator varies by genomic position.** Coverage is stored as per-assay
intervals (`read_coverage`, `io.py:38`) and each sample inherits its assay's intervals. A
GENIE panel may target 300 genes and nothing else. So the number of LUAD samples tested at
_BRAF_ V600E (most panels target BRAF) differs from the number tested at a _TP53_ intronic
base (few do) by potentially thousands. Both are "how many LUAD samples were tested"; they
are not the same number.

If the denominator were one number per OncoTree type, or per (type, study), it would be
~150 or ~900 numbers and there would be no problem. It is one number per
(**position**, type).

The atlas emits a row only where `variant_count > 0` (`collate.py:405`), and that row
carries its own `sample_count`. So denominators exist exactly where they matter least — a
nonzero numerator already tells the story. To render "_BRAF_ V600E: 0 carriers in 412 LUAD
tested" you need LUAD's denominator _at chr7:140753336_, and no row exists there.

An absent cell is ambiguous between "0 carriers out of 412 tested" and "0 carriers out of
0 tested — not covered by any assay here". Those are opposite claims. Sparsity is lossless
for the numerator (absent means zero carriers, unambiguously) and lossy for the denominator.

Storing it densely is not viable:

| dense table                          | cells        | raw         |
| ------------------------------------ | ------------ | ----------- |
| position × OncoTree × study          | 3M × 150 × 6 | ~11 GB      |
| position × OncoTree (study-marginal) | 3M × 150     | **~1.8 GB** |
| position × study (OncoTree-marginal) | 3M × 6       | ~72 MB      |

Only the marginals are needed, matching the two tables already produced. Dropping the cross
product takes 11 GB to 1.8 GB, but position is the expensive axis, so the OncoTree marginal
is still the problem. The study marginal is small enough to store densely if convenient.

### Related: `sample_count` is already biased for silent variants

`notes/2026-07-12-genie-silent-variant-evaluation.md` found 26 of 84 GENIE panels report
<0.1% silent variants while carrying 46.6% of all coding-SNV mass. Samples on a filtering
panel can never report a silent call yet still count in its denominator. That inflation is
currently baked into every `sample_count` value. Filtering is a per-assay reporting policy,
so the unit is the panel (`SEQ_ASSAY_ID`), not the study or the institution. Setting the
per-panel flags is CMA-43.

### Resolution: dictionary-encode the denominator matrix

Lay out the dense denominator with variants as rows in position order and OncoTree types as
columns. Because coverage is intervals, each column is a **step function** — it changes only
where some assay's interval begins or ends — so long runs of adjacent positions share a
byte-identical row. Deduplicate the rows.

| structure     | keyed by         | content                                                                                                      |
| ------------- | ---------------- | ------------------------------------------------------------------------------------------------------------ |
| region index  | genomic interval | breakpoints → `profile_id`; many-to-one, since two exons hit by the identical assay set share a `profile_id` |
| profile table | `profile_id`     | bitmap over ~200 coverage groups                                                                             |
| group table   | group            | `n_samples(group, OncoTree)` plus a reportability mask                                                       |

A **coverage group** is one (study, panel) pair — a GENIE `SEQ_ASSAY_ID`, a TCGA capture
kit, FM's panel, WGS-for-REBC. Roughly 200 total. A **coverage profile** is just a distinct
row of the dense matrix.

```
denominator(pos, type, class) = Σ n(g, type)  for g ∈ profile(pos) where reports(g, class)
```

where `class` is the variant's consequence class — minimally silent vs. non-silent, though
the mechanism is indifferent to how many values it takes (some assays also omit
intronic/UTR calls).

**The pipeline already computes this and discards it.** `_CoverageIndex` (`model.py:333`)
is a breakpoint-compressed sweep-line index whose `query()` (`model.py:358`) returns
`(oncotree_counts, study_counts, active_group_ids)` per maximal region. `active_group_ids`
_is_ the profile. Groups exist as `_sample_group` / `_group_labels` (`model.py:431`),
surfaced by `panel_group_info()` (`model.py:565`). The work is serialization, not new
computation.

Storing group-set bitmaps rather than materialized denominator vectors is what makes the
silent mask cheap: masking changes the summation, so **one dictionary serves every
consequence class**. Materialized vectors would need a separate dictionary per class.

Consequences:

- Zero cells become renderable with real denominators.
- Arbitrary genomic coordinates resolve, not only observed variants — a locus with no
  variants can still report "covered in 12,400 samples across 14 assays, 0 variants observed".
- `sample_count` becomes derivable and can be dropped from the parquet.
- The silent-variant denominator bias is fixed rather than baked in.

Two known wrinkles:

- The per-panel silent flag is **not cleanly binary**. Filtered panels leak occasional
  calls through transcript disagreement, and 21 panels sit in an ambiguous 0.1–1% band.
  The browser needs the flag to exist and to be honest about that band.
- GENIE's **site-level blacklist** (variants recurring >5% within one panel) is a
  per-(panel, site) exclusion, so at those sites a group covers the position but cannot
  report. This breaks the factorization. It is sparse — carry it as an override list, not
  a new profile dimension.

## Artifact families

All immutable, built by the pipeline, served with far-future cache headers.

### A. Genomic chunks (locus view)

Walk the genome in coordinate order accumulating **combined payload** (variant rows +
coverage breakpoints); cut at a target size (~150 KB), snapping the cut to a gene boundary
so no gene straddles a chunk. Each chunk holds both structures for its span, so a locus
page is **one fetch**.

Binning on combined payload — not genomic width, not variant count alone — matters because
the two are not co-dense: panels concentrate on a few hundred genes, while REBC is WGS so
_every_ position has nonzero coverage. Fixed-width bins would make a bin over _EGFR_
enormous and most bins nearly empty; binning on variants alone would lump vast
coverage-only stretches into single huge chunks.

At ~5M variant×OncoTree rows and a ~150 KB target this lands near 1,000–2,000 objects.
Plus a small top-level index: `(contig, pos) → chunk` and `gene → chunk range`.

### B. Per-gene files

~20k objects: variants in the gene with total carriers, per-OncoTree breakdown, and protein
position + consequence for the lollipop. Hot genes (_TP53_, _KRAS_) will be far larger than
the median — likely needs a summary/detail split above a size threshold. Stage 0 measures
the tail.

### C. Per-cancer-type files

~150 OncoTree codes in use of 897 possible: top genes, top variants, contributing studies,
sample counts. `AtlasStats` already precomputes `top_variants_by_oncotree` ranked by Wilson
95% CI lower bound (`collate.py:525+`) — reuse rather than recompute.

OncoTree parent rollup (LUAD → NSCLC → Lung) is **not** precomputed and is an open question
in `README.md`. The browser must roll up itself from `workflow/resources/oncotree.json`
(897 nodes with `parent`/`children`).

### D. Search index

Client-side over ~20k gene symbols plus aliases and ~900 OncoTree names and synonyms — a
few MB, loaded once, no server. HGVS and coordinate inputs are _parsed_, not text-searched,
then resolved through the chunk index.

## Frontend: Astro

Static output by default with islands architecture, so pages ship near-zero JS except where
interactivity is needed. `getStaticPaths` prerenders the ~20k gene pages and ~150
cancer-type pages to real HTML for crawlers; lollipops and sortable tables hydrate as
islands; locus pages stay client-rendered from chunks. Deploys to any static host.

Chosen over Next static export (heavier for a content site), a plain SPA (no crawlable HTML,
which matters for a public reference), and extending `report.py` (locus pages need
client-side chunk fetching regardless, so it would be a hybrid anyway — though `report.py`'s
visual style is worth carrying over).

## Considered and deferred

Shipping one sorted parquet and using HTTP Range requests against its row-group statistics
(hyparquet, or DuckDB-WASM with httpfs). Same effect with no chunking decisions, and it
gives an ad-hoc query escape hatch — but 2–3 round trips per page, a WASM payload, and
nothing prerenderable for crawlers. A good **later** addition for a power-user query page,
reading the same artifacts.

## Stage 0 — measure before building (blocking)

Every size above is reasoned, not counted. Production runs live on a cluster; no parquet
exists in any local worktree (`prepared/` is gitignored). **Input needed: path to a
populated `prepared/` directory.**

1. Row counts and file sizes of `atlas.oncotree.parquet`, `atlas.study.parquet`.
2. **Distinct profile count** — distinct `active_group_ids` frozensets across the built
   `CoverageIndex`. Estimated 10⁴–10⁵; ceiling is the breakpoint count, plausibly ~10⁶.
   Decides whether the profile table is ~1 MB or tens of MB.
3. **Total breakpoint count** across all contigs. Decides region index size (estimated
   10–25 MB delta-encoded).
4. Variant-row distribution across genes — how heavy is the _TP53_ tail? Decides whether
   per-gene files need a summary/detail split.
5. Distinct OncoTree codes actually present (estimated ~150 of 897).

A short read-only script against `CoverageIndex` + pyarrow answers all five.

**Decision gate.** If the region index lands near the low estimate, build Stages 1 and 2
together and ship a browser that is correct from day one. If it lands high, ship Stage 1
with observed-only denominators and defer Stage 2.

## Stages 1–4 (scoped at the gate)

1. **Annotation stage** — Snakemake rule running OpenCravat (already a dependency for
   germline filtering, `src/cancer_mutation_atlas/germline.py`) or VEP over the atlas,
   emitting gene symbol, transcript, HGVSc/HGVSp, consequence class, protein position.
   Consequence class is also what selects the reportability mask in Stage 2.
2. **Coverage export** — serialize region index, profile table, group×OncoTree matrix, and
   reportability mask from the existing `CoverageIndex`. New writer alongside
   `write_parquet_oncotree` (`io.py:419`); new `cma` subcommand in `cli.py`.
3. **Artifact build** — genomic chunker, per-gene and per-cancer-type emitters, search index
   builder. New Snakemake rules; outputs to `prepared/web/`.
4. **Astro site** — the four page types against those artifacts.

## Verification plan

- **Denominator equivalence** (primary test for Stage 2): for variants that _do_ appear in
  `atlas.oncotree.parquet`, the factorized `denominator(pos, type, class)` must reproduce
  the existing `sample_count` exactly when the reportability mask is disabled. A strong
  equivalence check over millions of rows.
- **Silent-variant check**: with the mask enabled, silent-variant denominators must _drop_
  relative to `sample_count`, by an amount consistent with the per-panel figures in
  `notes/2026-07-12-genie-silent-variant-evaluation.md`.
- **Chunk integrity**: every atlas variant reachable through exactly one chunk; no gene
  straddles a boundary; the top-level index resolves every observed position.
- **Rollup**: OncoTree rollup from `oncotree.json` reproduces hand-computed NSCLC totals
  from LUAD + LUSC + others.
- **End-to-end**: build the site, serve `dist/` over plain HTTP with no server logic, and
  confirm all four page types — including a locus with zero variants but nonzero coverage,
  and a variant showing a genuine zero cell with a real denominator.
- **Redistribution**: assert no per-sample rows, sample IDs, or VAFs appear in any published
  artifact. Worth a CI check, since `atlas.per_sample.parquet` sits beside the files being
  consumed.

## Decisions taken

- Gene/protein annotation added as a **new pipeline stage**, not a browser-side build step.
- Only **aggregate counts** are publishable — no per-sample rows, no VAFs, on the CDN.
- Target is a **public web resource**, so crawlable HTML matters.
- **Static CDN**, no database. Hosting target not yet chosen; any static host works.
- V1 scope decided **after Stage 0**, not up front.

## Open questions

- Which host (S3+CloudFront, Cloudflare, Netlify, GitHub Pages). No architectural
  dependency; all satisfy the requirements.
- Per-panel silent flags — blocked on CMA-43.
- Whether OncoTree rollup should move into the pipeline rather than the browser, since it
  is already an open question in `README.md` and other consumers would want it too.
