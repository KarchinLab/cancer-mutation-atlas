# Cancer Mutation Atlas Gene

Reports patient-level somatic mutation occurrences for each gene, both in total
and by direct OncoTree cancer type. The cancer-type counts are sorted from most
to least frequent.

The module data directory must contain `cma.sqlite`, produced by
`cma build-opencravat-db --oc-annotations ...`. This is the same database used by the
variant-level `cma` annotator.
