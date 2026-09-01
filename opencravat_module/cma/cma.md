# Cancer Mutation Atlas

Reports direct or dynamically rolled-up patient-level somatic mutation counts
and position-specific coverage denominators by OncoTree code.

Output uses three aligned comma-separated columns: `oncotree_codes`,
`variant_counts`, and `covered_patient_counts`. Only nodes with a nonzero variant
count are emitted, avoiding hundreds of zero-numerator tissue entries. For
example, codes `SKIN,UTERUS` with counts `1,1` and covered counts `260,241`
represent frequencies of 1/260 and 1/241.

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
