# Cancer Mutation Atlas

The Cancer Mutation Atlas collects somatic cancer sequencing mutations
from several studies and aggregates prevalence of individual
mutations. It tracks prevalence according to the
[OncoTree](https://oncotree.mskcc.org) [^1] cancer ontology.

## Generating the Atlas

Production runs happen in two phases: a semi-manual data download step,
followed by the automated Snakemake workflow.

### Phase 1 — Downloading study data

Raw input data must be placed in a `data/` directory under a chosen base
directory before the workflow can run.  Each study has its own subdirectory:

```
<base_dir>/
  data/
    AACR_genie/                  # AACR GENIE release (download from Synapse)
      data_mutations_extended.txt
      data_clinical_sample.txt
      genomic_information.txt
    REBC/                        # Renal Cell Carcinoma cohort (downloaded from GDC)
      <uuid>/
        <case>.mutect2.vcf.gz    # one VCF per case, fetched via GDC API
  Manifests/
    gdc_manifest.REBC.txt        # GDC file manifest, used to drive the VCF downloads
  tools/
    liftOver                     # UCSC liftOver binary
    hg19ToHg38.over.chain.gz     # hg19 → hg38 chain file
    hg38.fa  (+.fai)             # GRCh38 reference FASTA (indexed)
    hotspots_v2.xls              # Cancer Hotspots v2 (cancerhotspots.org)
```

**AACR GENIE** — download a GENIE public release from
[Synapse](https://www.synapse.org/#!Synapse:syn7222066) and extract the three
files above into `data/AACR_genie/`.

**REBC** — obtain a GDC manifest for the cohort (saved as
`Manifests/gdc_manifest.REBC.txt`).  The workflow's `rebc_metadata` rule then
calls the GDC API to resolve case metadata, and `rebc_mutect2_list` + the
subsequent download rules fetch the individual MuTect2 VCFs into `data/REBC/`.

**Reference tools** — `workflow/bootstrap_tools.sh` automates downloading
liftOver, the chain file, and hg38.fa.  The Cancer Hotspots XLS must be
downloaded manually from [cancerhotspots.org](https://www.cancerhotspots.org).

### Phase 2 — Running the Snakemake workflow

Once the data is in place, copy `workflow/config.yaml` to `<base_dir>/` and
edit it to set `base_dir` and any other paths, then run:

```bash
# Dry run — show what would execute without running anything
snakemake --snakefile workflow/Snakefile --directory <base_dir> -n

# Full run with 8 cores
snakemake --snakefile workflow/Snakefile --directory <base_dir> -j8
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

## Data Type Definition

The final data format is a TSV (tab-separated values) file with a
header row and the following columns:

1. contig
2. start
3. reference sequence
4. mutant sequence
5. OncoTree cancer types (leaf nodes only)
6. OncoTree variant counts (samples carrying the variant per OncoTree type)
7. OncoTree sample counts (samples with coverage at this position per OncoTree type)
8. Study names
9. Per-study variant counts
10. Per-study sample counts (samples with coverage at this position per study)

Columns 5-7 and 8-10 are parallel comma-separated lists, sorted
lexicographically by the label (OncoTree type or study name).

Output rows are ordered by genomic coordinate (contig, start).

## Manifest File

The pipeline is driven by a `manifest.json` file that lists the
studies to include. All file paths are relative to the manifest's
directory.

```json
{
  "name": "example",
  "description": "Short description of this dataset",
  "studies": [
    {
      "name": "StudyA",
      "coverage": "studyA/coverage.bed",
      "mutations": "studyA/mutations.tsv",
      "samples": "studyA/samples.tsv"
    }
  ]
}
```

Fields:

- `name` — identifier for this dataset.
- `description` — brief description.
- `studies` — array of study entries, each with:
  - `name` — study name (must match the study column in the samples file).
  - `coverage` — path to the study's BED3 coverage file.
  - `mutations` — path to the study's mutation TSV file.
  - `samples` — path to the study's sample TSV file.

## Per-study Data Formats

Every study included in the atlas needs the following information to be included in the pipeline:

1. Coverage file - a genomic regions file specifying the parts of the
   genome where a mutation would be confidently called if present,
   such that if a sample does not have a mutation present, the data
   supports that the tumor sequence matches the sample's germline
   sequence.
2. Mutation file - a file similar to MAF format where each row
   identifies a somatic mutation and the sample in which it was found,
   which covers all samples in the study.
3. Sample file - a tabular file where each row corresponds to a sample
   whose mutations appear in the mutation file, along with relevant
   clinical information including both the OncoTree type and the study
   name. The study name is an alphanumeric string identifying the
   study, such as `TCGA`, `Genie`, etc.

### Study Coverage File

The study coverage file is a BED3 file, which is the following columns:

1. contig
2. start
3. stop

The genomic coordinates must use assembly GRCh38. Coordinates are
half-open, 0-based indexing.

Out of scope for version 1:

- some studies may report coverage drop-out for individual samples at
  individual locations. This format does not accommodate tracking that
  information, but additional columns would allow more precise
  counting. If we encounter a study with enough coverage dropout of
  samples to significantly impact coverage denominators, we should
  revisit this definition.
  
If a publication has multiple types of sequencing, such as panel sequencing
and exome sequencing, the following guidelines should be followed:

- The publication should be split into multiple CMA studies, one per
  coverage panel. If a sample was sequenced with multiple coverage
  types, the sample should appear in only a *single* CMA study.

### Study Mutation File

The mutation file is a TSV file with a header row and the following
columns:

1. contig
2. start
3. reference sequence
4. mutation sequence
5. sample identifier
6. alt_depth — reads supporting the alternate allele (optional)
7. total_depth — total read depth at the position (optional)

The genomic coordinates must use assembly GRCh38. Coordinates and
sequences follow VCF v4 conventions: positions are 1-based, and
indels should be left-shifted with an anchor base. A sample is
considered covered at a variant if any BED interval in the sample's
study overlaps the variant position.

The sample identifier must be present in the Sample File for the study.

Columns 6 and 7 are optional. When present, they are carried through
to the per-sample parquet output and used to compute VAF. Rows with
missing values should use an empty field rather than omitting the
columns entirely.

For inclusion into CMA, a publication must have sufficient sequence
data to meet the following quality requirements:

- Coverage of X in tumor and Y in normal sample
- Definitive somatic detection and use of best practices such as
  screening against a Panel of Normals or other methods for removing
  false somatic artifacts
- Quality control to detect sample contamination, sample swaps, GC
  bias, etc.
- Any more?

Out of scope for version 1:

- germline variants will not be included
- RNA expression of variants will not be included
- variant effect prediction will not be included

### Study Sample File

The sample file includes a definitive list of all samples used in the
study, which provides information about the sample counts, the
denominator for mutation prevalence.

The Study Sample File is a TSV file with a header row and the
following columns:

1. Sample Identifier - matches the Mutation File
2. OncoTree cancer type - the closest match in the OncoTree
   classification of cancer types
3. Study name - the study that the sample belongs to

The OncoTree cancer type should be the short code for the node
(e.g. "LUAD") the deepest and most specific node in the tree that's
known. For example, a sample known to be "Lung Adenocarcinoma" should
use the more specific category "LUAD" rather than the more general
"NSCLC".

Sample identifiers must be completely unique across studies, and may
not appear in two different studies.

## Output Formats

### Atlas TSV (`atlas.tsv`)

The primary output is a germline-filtered TSV file with one row per variant and the columns
described in [Data Type Definition](#data-type-definition). The pre-filter atlas is also
retained as `atlas.germline_unfiltered.tsv`.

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

Dataflow for the final outputs is as follows:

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

Mutation files are concatenated together, grouped by genomic
coordinate and ref/variant sequence, resulting in a set of sample
identifiers per variant. For each variant, the following steps are
performed to generate the output row:

1. Query the Interval Tree Counts with the sample set and genomic
   coordinates for OncoTree information:
   - Use the interval tree to find all samples whose coverage
     overlaps the variant position.
   - Look up the OncoTree leaf node for each covered sample and
     aggregate counts by label.
   - The variant count is the number of samples carrying the variant
     for each OncoTree label. The sample count is the total number
     of covered samples for each OncoTree label (the denominator
     for prevalence).
2. Query the Interval Tree Counts with the sample set and genomic
   coordinates for per-study information, using the same approach
   as for OncoTree aggregation.

### Construction of the Interval Tree Counts

The interval tree counts consists of two primary data structures:

- a mapping from sample identifier OncoTree and study information
- an Interval Tree counting which regions have been covered by which
  samples.
  
The Interval Tree Counts is constructed by adding each study
incrementally, using the pair of Sample File and Coverage File. For
each study insertion:

1. The sample mapping is updated with all the samples from the sample
   file.
2. For each BED entry in the Coverage File, a new entry is added to
   the Interval Tree with the list of samples.

The per-study uniqueness of samples is enforced during construction of
the Interval Tree Counts: if a sample identifier is encountered twice
when creating the sample mapping, it should halt the program.

The Interval Tree Counts structure supports the following query operations:

- Coordinate lookup: given a genomic coordinate position, this will
  return the list of all samples that have coverage in that area
- Sample metadata lookup: given a sample identifier, return the
  associated metadata (e.g. OncoTree node and study name)

This will be implemented with the Python package `intervaltree` or
similar.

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
