# Cancer Mutation Atlas Gene

Reports mutation-positive cases and integer counts of cases tested for each gene,
both in total and by direct OncoTree cancer type. A cancer type's tested count is
the maximum case count at any mapped atlas locus in the gene.
This intentionally treats hotspot-only panels as covering the gene.

This module depends on the variant-level `cma` annotator and reads its database
from `cma/data/cma.sqlite`. The database is produced by
`cma build-opencravat-db --oc-annotations ...` and is distributed only with the
`cma` module; `cma_gene` does not carry a duplicate copy.
