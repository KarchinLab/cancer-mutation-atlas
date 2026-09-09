# Cancer Mutation Atlas Gene

Reports mutation-positive cases and integer counts of cases tested for each gene,
both in total and by direct OncoTree cancer type. A cancer type's tested count is
the maximum case count at any mapped atlas locus in the gene.
This intentionally treats hotspot-only panels as covering the gene.

The module data directory must contain `cma.sqlite`, produced by
`cma build-opencravat-db --oc-annotations ...`. This is the same database used by the
variant-level `cma` annotator.
