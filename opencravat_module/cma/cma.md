# Cancer Mutation Atlas

Reports direct or dynamically rolled-up patient-level somatic mutation counts
and position-specific coverage denominators by OncoTree code.

Output follows the COSMIC-style fields `variant_count`, `variant_count_tissue`,
and `match`. The tissue field is a JSON table of OncoTree code, carrier occurrence
count, and tested-patient denominator; zero-numerator nodes are omitted.
The hidden `direct_counts` field supplies the CMA WebViewer widget with every
direct OncoTree count, including covered nodes with no carriers.

Matching prefers the same biological allele (including repeat-shifted indels),
then the primary mapper's gene/protein change among nearby alleles, then overlapping
genomic location. Protein matching uses only OpenCRAVAT's selected primary transcript;
it does not search the entire gene or alternate-transcript consequences.

For a protein-change match, the numerator sums variant counts from every matched
CMA allele that results in the same protein change (or synonymous protein sequence). 
The sequenced-patient denominator is calculated once from assay
coverage at the submitted genomic locus; it is not summed or maximized across
the matched alleles' loci. Counts and coverage are first calculated separately
by OncoTree code, then summed when reporting a total across tissues.

The default query is `depth=1`: all tissue nodes (`BREAST`, `BOWEL`, `BONE`,
and so on) are returned separately. The root depth of `TISSUE` is `0`.
To retrieve the raw counts at each node, without adding up the sum children nodes, 
use `depth=-1`. Named descendant rollups and exact nodes can be combined:

```text
--module-option cma.depth=1
--module-option cma.direct=BRCANOS,IDC
```

Set `depth=none` and `nodes=BREAST,BOWEL` to request only named descendant
rollups. `direct` never includes descendants of the named nodes.

The module data directory must contain:

- `cma.sqlite`, produced by `cma build-opencravat-db`.
- `oncotree.json`, the same taxonomy snapshot used to build the atlas.

Counts preserve CMA's patient-by-diagnosis counting unit. A biological patient
assigned two separate diagnoses contributes one unit to each diagnosis, and
both units contribute if those diagnoses roll up to the same ancestor.
