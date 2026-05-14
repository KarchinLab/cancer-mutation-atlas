# Cancer Mutation Atlas

The Cancer Mutation Atlas collects somatic cancer sequencing mutations
from several studies and aggregates prevalence of individual
mutations. It tracks prevalence according to the
[OncoTree](https://oncotree.mskcc.org) [^1] cancer ontology.

## Generating the Atlas

Production runs require study data and reference tools in a base directory,
then run Snakemake. The details (data layout, GDC downloads, tool bootstrap,
config knobs, per-study quirks) live in [workflow/README.md](workflow/README.md).
Quick start:

```bash
bash workflow/bootstrap_tools.sh                                     # one-time: reference tools
# place study data under <base_dir>/data/ (see workflow/README.md)
snakemake --snakefile workflow/Snakefile --directory <base_dir> -n   # dry run
snakemake --snakefile workflow/Snakefile --directory <base_dir> -j8  # full run
```

The workflow proceeds in the following stages:

1. **GENIE prep** — applies AACR-GENIE artifact filters (whole-panel dropout
   for panels failing per-panel QC, site-level blacklist for variants
   recurring at >5% in any one panel; see
   [workflow/README.md](workflow/README.md#aacr-genie-artifact-filtering)),
   then lifts mutation and coverage coordinates from hg19 to hg38, validates
   reference alleles against hg38.fa, and writes normalised
   `mutations.tsv`, `samples.tsv`, and `coverage.bed` files.

2. **REBC prep** — parses MuTect2 VCFs, applies VCF-level filters (FILTER
   field, normal-genotype check, minimum alt read depth), validates reference
   alleles, and writes the same normalised outputs.

3. **Collation** — merges all study outputs into
   `prepared/atlas.germline_unfiltered.tsv`, computing per-variant prevalence
   across OncoTree types and studies.

4. **Germline filtering** — annotates variants with population allele
   frequencies (via OpenCravat / 1000 Genomes), removes common germline
   variants, rescues known cancer hotspots, and applies Panel of Normals
   filters to produce the final `prepared/atlas.tsv`.

5. **Reporting** — generates `prepared/qc_report.html` (attrition and QC
   statistics) and `prepared/exploration.html` (interactive variant explorer).

All intermediate and final outputs land in `prepared/` inside the base
directory.

## Quality requirements for study inclusion

To be included in the CMA, a study must provide:

- Definitive somatic detection — Panel of Normals screening or another rigorous
  method for separating somatic calls from germline / artifact noise.
- QC for sample contamination, sample swaps, GC bias, etc.

Germline variants are removed from the final atlas by the germline-filtering
stage (population allele frequencies with Cancer Hotspots rescue and Panel of
Normals — see [workflow/README.md](workflow/README.md#germline-filtering)).
RNA expression and variant effect prediction are out of scope for version 1.

Operators integrating a new study should read
[Adding a new study](workflow/README.md#adding-a-new-study) for the per-study
file formats and coverage/sample conventions.

## Output Formats

### Atlas TSV (`atlas.tsv`)

The primary output is a germline-filtered TSV with one row per variant, ordered
by `(contig, start)`. Columns:

1. `contig`
2. `start` — 1-based VCF position
3. `ref` — reference sequence
4. `alt` — mutant sequence
5. OncoTree cancer types — leaf nodes only
6. OncoTree variant counts — samples carrying the variant per OncoTree type
7. OncoTree sample counts — samples with coverage at this position per OncoTree type
8. Study names
9. Per-study variant counts
10. Per-study sample counts

Columns 5–7 and 8–10 are parallel comma-separated lists, sorted lexicographically
by the label (OncoTree type or study name).

The pre-filter atlas is retained as `atlas.germline_unfiltered.tsv` with the
same schema.

### Parquet outputs

Three parquet files are produced alongside the TSV for downstream analysis
in Python, R, or SQL (e.g. DuckDB). All use snappy compression.

**`atlas.oncotree.parquet`** — germline-filtered, one row per variant × OncoTree type:

| column | type | description |
|---|---|---|
| contig | string | |
| start | int32 | 1-based VCF position |
| ref | string | |
| alt | string | |
| oncotree_type | string | OncoTree leaf code |
| variant_count | int32 | samples carrying the variant |
| sample_count | int32 | samples covered at this position |
| frequency | float32 | variant_count / sample_count |

**`atlas.study.parquet`** — germline-filtered, one row per variant × study, same columns as
above with `study` in place of `oncotree_type`.

**`atlas.per_sample.parquet`** — germline-filtered, one row per variant × sample observation:

**`atlas.germline_unfiltered.per_sample.parquet`** — pre-filter equivalent of the above.

| column | type | description |
|---|---|---|
| contig | string | |
| start | int32 | 1-based VCF position |
| ref | string | |
| alt | string | |
| sample | string | sample identifier |
| oncotree | string | OncoTree leaf code |
| study | string | study name |
| alt_depth | int32 (nullable) | reads supporting the alternate allele |
| total_depth | int32 (nullable) | total read depth |
| vaf | float32 (nullable) | alt_depth / total_depth |

Depth and VAF fields are null when the source study does not provide
read-level data.

## Data File Generation

```mermaid
flowchart LR
  M[Mutation Files] --> P{Collation}
  C[Coverage Files] --> I[Coverage Index]
  S[Sample Files] --> I
  I --> P
  P --> O[atlas.germline_unfiltered.tsv]
  P --> Q3[atlas.germline_unfiltered.per_sample.parquet]
  O --> GF{Germline Filter}
  GF --> O2[atlas.tsv]
  GF --> Q1[atlas.oncotree.parquet]
  GF --> Q2[atlas.study.parquet]
```

Collation walks all mutation files in a single pass: variants are keyed by
`(contig, start, ref, alt)`, and for each variant the carrier set is intersected
with the **Coverage Index** to produce per-OncoTree and per-study `(variant_count, sample_count)`
pairs. The sample count is the number of samples whose coverage overlaps the variant
position — the denominator for prevalence.

The Coverage Index ([`model.CoverageIndex`](src/cancer_mutation_atlas/model.py)) is
a breakpoint-compressed per-contig index built incrementally as each study's
coverage BED + samples TSV is loaded. It supports two queries:

- **position → covered samples**: which samples have coverage at this contig/position?
- **sample → metadata**: OncoTree leaf and study for a sample.

Sample identifiers must be globally unique across studies; the loader halts on duplicates.

## Open Questions and Future Improvements

Open questions:

- What are the standards for study inclusion? In terms of data quality
  (e.g. somatic only, coverage depth, etc.) and data redistribution?

Future improvements:

- OncoTree parent-node rollup: aggregate variant and sample counts up
  the OncoTree hierarchy so that, for example, a LUAD variant also
  contributes to NSCLC and Lung counts. This would allow consumers to
  query prevalence at any level of the ontology without needing the
  tree themselves.
- Per-sample coverage dropout tracking (see Study Coverage File).
- Variant annotation columns (e.g. variant classification, gene/transcript,
  HGVS notation).

## Development

See [CONTRIBUTING.md](CONTRIBUTING.md) for setup instructions, coding conventions, and the PR workflow.

## Citations

[^1]: Kundra et al 2021 [OncoTree: A Cancer Classification System for Precision Oncology](https://ascopubs.org/doi/10.1200/CCI.20.00108) JCO Clin Cancer Inform.
