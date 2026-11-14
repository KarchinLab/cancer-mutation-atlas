<p align="center">
  <img src="web/images/cma-logo-v1.png" alt="Cancer Mutation Atlas logo" width="180">
</p>

# Cancer Mutation Atlas

The Cancer Mutation Atlas collects somatic cancer sequencing mutations
from several studies and aggregates prevalence of individual
mutations. It tracks prevalence according to the
[OncoTree](https://oncotree.mskcc.org) [^1] cancer ontology.

The studies currently included are AACR Project GENIE, TCGA, REBC, FM-AD,
CPTAC, ALCHEMIST and six cBioPortal studies; the live list is
`cancer_mutation_atlas.studies.ALL_STUDIES`, and
[Data Sources](workflow/README.md#data-sources) describes each one.

## Repository layout

| Path | Contents |
| --- | --- |
| `src/cancer_mutation_atlas/` | Python package and `cma` CLI: study definitions, collation, coverage index |
| `workflow/` | Snakemake workflow that turns downloaded study data into the atlas ([workflow/README.md](workflow/README.md)) |
| `scripts/` | Download and preparation scripts run outside or by the workflow |
| `notes/` | Dated investigation write-ups behind data decisions |
| `web/` | Website and its deployment docs |
| `opencravat_module/` | OpenCRAVAT annotator and widget for the atlas |

## How the atlas is computed

The workflow runs in five stages:

1. **Study prep.** Each study has its own rules in `workflow/rules/<STUDY>.smk`.
   They read the study's source format, apply its QC, lift coordinates to hg38
   where needed, and write three files: `mutations.tsv`, `samples.tsv` and
   `coverage.bed`. See [Study Data Documentation](workflow/README.md#study-data-documentation)
   for each study's sources and filters.

2. **Patient collapse.** Every study's samples are collapsed onto patients
   before anything is counted, so prevalence is per patient however a study
   delivers its data (see [Counting unit: the patient](#counting-unit-the-patient)).

3. **Collation.** All study outputs are merged into
   `prepared/atlas.germline_unfiltered.tsv`, with per-variant prevalence
   across OncoTree types and studies (see [Collation and the coverage index](#collation-and-the-coverage-index)).

4. **Germline filtering.** Variants are annotated with population allele
   frequencies via OpenCRAVAT, and Panel of Normals filters are applied.
   Variants above the population-frequency threshold are kept if they overlap
   a Cancer Hotspots v3 codon, indel interval or approved splice position; the
   alternate amino acid need not match. Panel of Normals exclusions are never
   rescued. See [hotspot rescue](workflow/README.md#hotspot-rescue-and-qc) for
   matching rules and transcript exceptions. Output: `prepared/atlas.tsv`.

5. **Reporting.** `prepared/qc_report.html` (attrition and QC statistics) and
   `prepared/exploration.html` (interactive variant explorer).

All intermediate and final outputs land in `prepared/` inside the base
directory.

### Counting unit: the patient

Prevalence is a per-patient quantity, but studies deliver *samples*, and a
patient may contribute several — GENIE re-biopsies (~12% of its patients), GDC
cases with several aliquot files. Counting samples would let a repeatedly
sampled patient contribute several times to both the numerator and the
denominator, which biases rare variants and small OncoTree leaves most.

Collation therefore collapses samples onto patients before counting anything,
uniformly for every study:

- **Variants are unioned across a patient's samples.** Every variant any of
  their samples carries is attributed to the patient, once. Where several
  samples report the same variant, the best-supported observation (deepest
  supporting call) is the one whose depth and VAF are kept.
- **Coverage is the union of their panels.** A patient assayed on two designs
  is covered wherever either covers, so a variant seen on one panel is not
  discarded because another of their samples used a narrower one. They are
  still counted once in the denominator over that union.
- **The unit is patient × OncoTree code.** A patient with two distinct
  diagnoses belongs in both cancer types' denominators; merging them would file
  one tumour's variants under the other's cancer type. Such patients are
  reported per study in the QC report's Patient Collapse section (and in
  `collate_dropout.json` → `patient_collapse`); `cma collate
  --exclude-multi-oncotree-patients` drops them from the atlas instead.

Because the collapse happens at collation, the study prep stages stay simple:
each study emits one row per sample in `samples.tsv` with a `patient` column
saying who that sample belongs to, and merges everything a case has rather than
choosing among its files. The column is required — a study that omitted it
would have each of its samples counted as a separate patient — and the choice
is recorded per study as `patient_id_source` in
[`studies/_spec.py`](src/cancer_mutation_atlas/studies/_spec.py).

### Collation and the coverage index

```mermaid
flowchart LR
  M[Mutation Files] --> PC{Patient Collapse}
  S[Sample Files] --> PC
  PC --> P{Collation}
  C[Coverage Files] --> I[Coverage Index]
  PC --> I
  I --> P
  P --> O[atlas.germline_unfiltered.tsv]
  P --> Q3[atlas.germline_unfiltered.per_patient.parquet]
  O --> GF{Germline Filter}
  GF --> O2[atlas.tsv]
  GF --> Q1[atlas.oncotree.parquet]
  GF --> Q2[atlas.study.parquet]
```

Each study's samples are first collapsed onto patient units (above), which is
what the mutation records and the Coverage Index then refer to. Collation walks
all mutation files in a single pass: variants are keyed by
`(contig, start, ref, alt)`, and for each variant the carrier set is intersected
with the **Coverage Index** to produce per-OncoTree and per-study
`(variant_count, patient_count)` pairs. The patient count is the number of
patients whose coverage overlaps the variant position — the denominator for
prevalence.

The Coverage Index ([`model.CoverageIndex`](src/cancer_mutation_atlas/model.py)) is
a breakpoint-compressed per-contig index built from each study's coverage BED
plus its patient units. It supports two queries:

- **position → covered patients**: which patients have coverage at this contig/position?
- **patient → metadata**: patient identifier, OncoTree leaf, and study for a unit.

A patient assayed on several panels belongs to all of them and is counted once
wherever any covers, so the index aggregates by *patient class* — the set of
panels a unit sits on — rather than summing per-panel tallies.

Patient identifiers must be globally unique across studies; the loader halts on
duplicates.

## Outputs

### Atlas TSV (`atlas.tsv`)

The primary output is a germline-filtered TSV with one row per variant, ordered
by `(contig, start)`. Columns:

1. `contig`
2. `start` — 1-based VCF position
3. `ref` — reference sequence
4. `alt` — mutant sequence
5. OncoTree cancer types — leaf nodes only
6. OncoTree variant counts — patients carrying the variant per OncoTree type
7. OncoTree patient counts — patients with coverage at this position per OncoTree type
8. Study names
9. Per-study variant counts
10. Per-study patient counts

Columns 5–7 and 8–10 are parallel comma-separated lists, sorted lexicographically
by the label (OncoTree type or study name).

The pre-filter atlas is retained as `atlas.germline_unfiltered.tsv` with the
same schema.

### Parquet outputs

Parquet files are produced alongside the TSV for downstream analysis in
Python, R, or SQL (e.g. DuckDB). All use snappy compression.

**`atlas.oncotree.parquet`** — germline-filtered, one row per variant × OncoTree type:

| column | type | description |
|---|---|---|
| contig | string | |
| start | int32 | 1-based VCF position |
| ref | string | |
| alt | string | |
| oncotree_type | string | OncoTree leaf code |
| variant_count | int32 | patients carrying the variant |
| patient_count | int32 | patients covered at this position |
| frequency | float32 | variant_count / patient_count |

**`atlas.study.parquet`** — germline-filtered, one row per variant × study, same columns as
above with `study` in place of `oncotree_type`.

**`atlas.per_patient.parquet`** — germline-filtered, one row per variant × patient unit:

| column | type | description |
|---|---|---|
| contig | string | |
| start | int32 | 1-based VCF position |
| ref | string | |
| alt | string | |
| patient | string | patient identifier |
| oncotree | string | OncoTree leaf code |
| study | string | study name |
| alt_depth | int32 (nullable) | reads supporting the alternate allele |
| total_depth | int32 (nullable) | total read depth |
| vaf | float32 (nullable) | alt_depth / total_depth |

`(patient, oncotree)` is the unit key: a patient with two OncoTree codes appears
once per code, while several samples of one patient carrying a variant produce a
single row. Depth and VAF come from the sample observation the collapse kept,
and are null when the source study does not provide read-level data.

**`atlas.germline_unfiltered.per_patient.parquet`** — the same columns, before
germline filtering.

## Running the workflow

Production runs need study data and reference tools in a base directory. The
details (data layout, GDC downloads, manual prerequisites, config) are in
[workflow/README.md](workflow/README.md). Quick start:

```bash
bash workflow/bootstrap_tools.sh                       # one-time: reference tools
# place study data under <base_dir>/data/ (see workflow/README.md)
cd workflow
uv run --extra workflow snakemake -n -p --config base_dir=<base_dir>   # dry run
uv run --extra workflow snakemake -j 8 --config base_dir=<base_dir>    # full run
```

The workflow reads `workflow/config.yaml`, so run it from `workflow/`;
`base_dir` can also be set there instead of on the command line.

## Study inclusion

To be included in the CMA, a study must provide:

- Definitive somatic detection — Panel of Normals screening or another rigorous
  method for separating somatic calls from germline / artifact noise.
- QC for sample contamination, sample swaps, GC bias, etc.

Germline variants are removed from the final atlas by the germline-filtering
stage (stage 4 above). RNA expression and variant effect prediction are out of
scope for version 1.

Still open: what the standards for inclusion should be, in terms of data
quality (e.g. somatic only, coverage depth) and data redistribution.

To add a study, see [Adding a new study](workflow/README.md#adding-a-new-study)
for the per-study file formats and coverage/sample conventions.

## Future improvements

- OncoTree parent-node rollup: aggregate variant and patient counts up
  the OncoTree hierarchy so that, for example, a LUAD variant also
  contributes to NSCLC and Lung counts. This would allow consumers to
  query prevalence at any level of the ontology without needing the
  tree themselves.
- Per-sample coverage dropout tracking (see
  [Coverage file](workflow/README.md#coverage-file-bed3)).
- Variant annotation columns (e.g. variant classification, gene/transcript,
  HGVS notation).

## Development

See [CONTRIBUTING.md](CONTRIBUTING.md) for setup instructions, coding conventions, and the PR workflow.

## Citations

[^1]: Kundra et al 2021 [OncoTree: A Cancer Classification System for Precision Oncology](https://ascopubs.org/doi/10.1200/CCI.20.00108) JCO Clin Cancer Inform.
