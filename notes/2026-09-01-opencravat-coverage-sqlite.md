# OpenCRAVAT coverage SQLite representation (CMA-74)

How should the variant and coverage data structure be stored for an OpenCravat 
annotator? The variant counts are compact and concise in SQLite, ~200MB, but
the coverage representation was multiple GB.

**Decision: partition chromosomes into non-overlapping intervals and dictionary-encode
the direct OncoTree count maps.** Keep readable JSON in the dictionary; do not keep
the normalized or numeric-sparse experiments.

The selected schema stores `(chromosome, start, end, counts_id)` in `coverage` and
stores each distinct `{oncotree_code: count}` JSON value once in `coverage_counts`.
OncoTree roll-up remains an annotation-time operation.

## Variants tested

1. **Repeated JSON:** one row per non-overlapping genomic interval, with the
   complete direct-count JSON stored in every row. It required only 2.48 million
   rows but repeated large, mostly identical strings throughout the database.
2. **Normalized direct counts:** one row per `(interval, OncoTree code, count)`.
   This removed JSON but expanded 2.48 million intervals into 91.54 million
   SQLite records, including repeated interval coordinates and B-tree keys.
3. **Partition + JSON dictionary:** one row per interval containing a small
   `counts_id`; `coverage_counts` stores each distinct direct-count JSON once.
   This retains the simple JSON representation without repeating it per interval.

## Measurements

Production atlas, warm benchmark, 100,000 annotations per query:

| coverage representation | database | coverage rows | `depth=1`/s | named nodes/s |
| --- | ---: | ---: | ---: | ---: |
| JSON repeated in every interval | 5,195,739,136 B | 2,481,805 | 1,363.8 | 934.6 |
| normalized row per direct code | 3,241,132,032 B | 91,538,336 | 1,093.0 | 819.8 |
| **partition + JSON dictionary** | **759,283,712 B** | **2,481,805** | **1,367.6** | **978.4** |

The selected database has 67,981 unique count maps. Its `coverage` table is
60,825,600 B and `coverage_counts` is 560,140,288 B; the unchanged `variant`
table is 138,309,632 B. Compared with repeated JSON, dictionary encoding reduces
the whole database by 85% without slowing the common queries.

Two further conversions were rejected. Fully relational `(counts_id,
oncotree_id, count)` storage was larger because it expanded each map into many
SQLite rows. Numeric sparse JSON was only 7% smaller than readable JSON, not
enough to justify an extra OncoTree ID table and a less transparent file format.
