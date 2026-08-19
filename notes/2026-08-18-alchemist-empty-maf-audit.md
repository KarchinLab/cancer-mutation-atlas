# ALCHEMIST "unreadable maf" drop — resolved (CMA-68, 2026-08-18)

The 5 ALCHEMIST files that produced no rows are **intact MAFs with zero
variant rows**. Nothing was lost, and there is nothing to re-download or
include.

Audited with `scripts/alchemist_maf_audit.py`, run against the full study
(1,188 files / 1,148 cases):

| state | files | cases | verdict |
|---|---:|---:|---|
| `ok` | 1,183 | 1,143 | has calls — already included |
| `empty_no_calls` | 5 | 5 | intact MAF, no variant rows — a real result |

| file_id | case | bytes | md5 | rows |
|---|---|---:|---|---:|
| 63157afb-7081-4b9f-8623-5d1bc6c224e0 | ALCH-AE1X | 1,140 | matches manifest | 0 |
| 74254fe3-29a6-43c2-829e-4cf9fc87e595 | ALCH-AE2G | 1,141 | matches manifest | 0 |
| a655ae92-96cc-4608-8084-75294893b46a | ALCH-AE6F | 1,142 | matches manifest | 0 |
| cb55d41f-2cad-4f33-ab73-beb4aa10297f | ALCH-B36E | 1,140 | matches manifest | 0 |
| 6b7db291-211d-4170-b2c6-fbd46a13bb70 | ALCH-ABC2 | 1,142 | matches manifest | 0 |

Zero files were missing from disk, and zero failed to parse — so the
`files_missing` / `files_error` buckets are empty for this study and the whole
count sits in `files_no_variant_rows`. The md5 check is what makes this conclusive: a
1,140-byte header-only MAF is exactly what a download truncated to its header
would also look like, and every one of the five matches the checksum GDC
publishes in `Manifests/gdc_manifest.ALCHEMIST_open.txt`.

`ALCH-B36E` is the same case the 2026-08-01 ALCHEMIST QC note already
spot-checked by hand ("zero variant rows in the ensemble-masked MAF at all") —
the audit generalizes that check to all five.

## Consequences

- **Pipeline**: unchanged. `alchemist_samples` builds `samples.tsv` from
  metadata, so these 5 cases are in the cohort already, correctly contributing
  a zero to both numerator and denominator.
- **Report**: `qc_report.html` used to file all `sample_warnings` under "Kept,
  but no usable mutation data", which is wrong for a genuine zero. Empty MAFs
  now produce **no warning at all**: the four MAF studies stopped emitting
  `maf_empty_no_calls`, and `report.py` filters the key out (`NOT_WARNINGS`) so
  a `prep_stats.json` written earlier doesn't resurrect it. Nothing is lost —
  the count stays in `<study>/mutations_drop_counts.json`, and the samples
  are already counted in the sample-attrition table's "No mutations" column,
  which carries no implication of a fault. The warning block that remains is
  only for files that could not be read, now worded as such: their mutation
  count is *unknown* rather than zero.
- **A truly empty file still warns.** The two are different things and the
  pipeline already separated them, though only by accident of where pandas
  raises. Now explicit: 0 bytes, an empty gzip stream, or comments with no
  header all raise `EmptyDataError` and count as `files_error` →
  `maf_read_error` ("MAF unreadable (empty, corrupt, or truncated)"). Only
  *header present, zero variant rows* counts as `files_no_variant_rows` and
  goes unreported. The old `files_empty` key was renamed to say which of the
  two it means; `scripts/alchemist_maf_audit.py` makes the same split
  (`truncated` vs `empty_no_calls`), with tests for the 0-byte and
  header-missing cases.

## Re-running the audit

```
cd <base>/src/cancer-mutation-atlas/workflow
uv run --extra workflow python ../scripts/alchemist_maf_audit.py \
    --metadata prepared/metadata/metadata.ALCHEMIST.txt \
    --data-dir ../../../data/ALCHEMIST \
    --manifest ../../../Manifests/gdc_manifest.ALCHEMIST_open.txt
```

`--manifest` is what enables the md5/size checks; without it an intact empty
MAF and a truncated one are indistinguishable. TCGA and CPTAC_open read the
same six MAF columns, so pointing the script at their metadata, data dir, and
manifest audits them as-is; FM also requires `GDC_FILTER`, which the script's
`MAF_COLS` would have to gain before its `schema_mismatch` check means the
same thing there.
