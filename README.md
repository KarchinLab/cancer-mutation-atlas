# Cancer Mutation Atlas

The Cancer Mutation Atlas collects somatic cancer sequencing mutations
from several studies and aggregates prevalence of individual
mutations. It tracks prevalence according to the
[OncoTree](https://oncotree.mskcc.org) [^1] cancer ontology.

## Data Type Definition

The final data format is a tabluar file with the following columns:

1. contig
2. start
3. reference sequence
4. mutant sequence
5. variant classification (according to [Ensembl](http://grch37.ensembl.org/info/genome/variation/prediction/classification.html).)
6. Gene (MANE transcript)
7. HGVS notation
8. OncoTree cancer types
9. OncoTree variant counts
10. OncoTree sample counts
11. Study names
12. Per-study variant counts
13. Per-study sample counts

## Per-study Data Formats

Every study included in the atlas needs the following information to be included in the pipeline:

1. Study name - an alphanumeric string identifying the study, such as
   `TCGA`, `Genie` etc.
2. Coverage file - a genomic regions file specifying the parts of the
   genome where a mutation would be confidentily called if present,
   such that if a sample does not have a mutation present, the data
   supports that the tumor sequence matches the sampl's germline
   sequence.
3. Mutation file - a file similar to MAF format where each row
   identifies a somatic mutation and the sample in which it was found,
   which covers all samples in the study.
4. Sample file - a tabular file where each row corresponds to a sample
   whose mutations appear in the mutation file, along with relevant
   clinical information including both the OncoTree type and the study
   name.
   
   
### Study Coverage File

The study coverage file is a BED3 file, which is the following columns:

1. contig
2. start
3. stop

The genomic coordinates must use assembly GRCh38. Coordinates are
half-open, 0-based indexing.

Out of scope for version 1:
- some studies may report coverage drop-out for individual samples at
  individual locations. This format does not accomodate tracking that
  informatinn, but additional columns would allow more precise
  counting. If we encounter a study with enough coverage dropout of
  samples to significantly impact coverage denominators, we should
  revisit this definition.
  
If a publication has multiple types of sequencing, such as panel sequencing
and exome sequencing, the following guidelines should be followed:

- The publication should be split into multiple CMA studies, one per
  coverage panel. If a sample was sequenced with multiple coverage
  types, the sample should appear in only a *single* CMA study.

### Study Mutation File

1. contig
2. start
3. reference sequence
4. mutation sequence
5. sample identifier

The genomic coordinates must use assembly GRCh38. Reference and
mutation sequence should follow the conventions of VCF v4, and indels
should be left-shifted.

The sample identifier must be present inthe Sample File for the study.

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

The Study Sample File is a tabular file with the following columns:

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

## Data File Generation

Dataflow for the final data file is as follows:

```mermaid
flowchart LR
  M[Mutation Files] --> P{Collation}
  C[Coverage Files] --> I[Interval Tree Counts]
  S[Sample Files] --> I
  I --> P
  P --> O[Cancer Mutation Atlas]
```

Mutation files are concatenated together, grouped by genomic
coordinate and ref/variant sequence, resulting in a set of sample
identifiers per variant. For each variant, the following steps are
performed to generate the output row:

1. Calculate variant class (SNP, insertion, deletion, etc.)
2. Identify the gene and MANE transcript
3. Calculate HGVS notation for the variant
4. Query the Interval Tree Counts with the sample set and genomic
   coordinates for OncoTree information:
   - Find OncoTree identifiers for each sample, and aggregate along
     the labels.
   - Add OncoTree labels and counts for the OncoTree node of the
     sample, but also for all nodes of more general cancer types
   - Use the interval tree to look up the samples covered by a region,
     and add up the counts of the OncoTree nodes of the samples, and
     all their parent nodes.
 5. Query the IntervalTree Counts with the sample set and genomic
    coordinates for per-study information, as for the OncoTree
    information
	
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
the Interval Tree Counts: if a sample identifer is encountered twice
when creating the sample mapping, it should halt the program.

The Interval Tree Counts structure supports the following query operations:

- Coordinate lookup: given a genomic coordinate position, this will
  return the list of all samples that have coverage in that area
- Sample metadata lookup: given a sample identifier, return the
  associated metadata (e.g. OncoTree node and study name)

This will be implemented with the Python package `intervaltree` or
simtilar.

## To be decided:

- How do we perform gene/MANE transcript lookup given coordinates?
- How do we take coordinates, transcript, and variant information to
  calculate HGVS notation for the variant?
- Are there packages to do Ensemble variant classification already?
- What are the standards for study inclusion? In terms of data quality
  (e.g. somatic only, coverage depth, etc.) and data redistribution?

## Citations

[^1]: Kundra et al 2021 [OncoTree: A Cancer Classification System for Precision Oncology](https://ascopubs.org/doi/10.1200/CCI.20.00108) JCO Clin Cancer Inform.
