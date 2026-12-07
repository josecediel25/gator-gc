# Deduplication

## When there are too many distinct windows (`--max-unique`)

Deduplication compares every distinct window with the others, so its time and the score table grow with the
**square** of the number of distinct windows (windows with different protein sets). Every window carries the query
genes, so almost every pair gets a focal score above 0 and a row in the table.

A measured example: an integrase search over 1.9 million genomes gave 878,000 windows and 222,727 distinct protein sets.
In a random sample of 500 of them:

* 99% of pairs scored above 0;
* 52% shared a gene other than the query;
* 7.5% scored 0.7 or more, yet almost none reached 1.0, so deduplication removed almost nothing.

Extrapolated to all 222,727 windows, that is about 3.7 billion pairs at 0.7 or more and 49 billion in total. The first
focal windows ran at about 6 min per 64, about 300 hours in all, and wrote 15 MB of scores each.

So before deduplicating, `gator-gc` counts the distinct windows (`Distinct windows (protein sets): N of M` in the log).

From 20,000 distinct windows it also **estimates the score table**:

* It aligns 500 random distinct windows against each other with the deduplication's DIAMOND thresholds (seconds).
* The share of window pairs that share a protein, scaled to all windows, gives the rows and size. For example:
  `99% of pairs share a protein (from 500 sampled windows): score table up to 4.9e+10 rows, about 4 TB`.
* "Up to": it assumes every distinct window becomes a focal window. Deduplication that removes many windows gives
  fewer rows.
* The time is not estimated before starting. It depends on the DIAMOND database and on how many windows each focal
  window removes. It shows in the Deduplication bar's ETA after the first minutes.
* Below 20,000 distinct windows even the worst case is about 30 GB, so no estimate is made.

Between 20,000 and the limit, the estimate is logged as a warning and the run goes on. Above `--max-unique` (default
100,000) it is part of the stop message, and the run stops. The search, the windows (`windows_genbanks/gator_hits.tsv`,
`windows.tsv`) and, with `--resume`, the checkpoints are kept. Then:

* **Narrow the search:** a second required gene in `-rule`, or a smaller `-rd`.
* **Split the genomes,** e.g. by taxon, and run each part. Runs of tens of thousands of distinct windows give families
  and figures you can read.
* **Keep only the window catalogue:** `--stop-after windows`.
* **Go on anyway:** add `--max-unique 0` to the same command with `--resume`. The searches and windows are reused.

The limit is a judgment call, not a measured break point: sparse data (windows that share little beyond the query) can
go further. Raise it if you know your windows are mostly unrelated.

## Deduplication speed options

Deduplication still follows the same logic (largest window first as focal, windows with GFS = 1.0 are removed), but:

* **Identical proteins searched once (always on):** window proteins repeat a lot. In a run over 1.9 million genomes,
  878,000 windows held 20 million proteins but only 467,488 distinct sequences (42.8x). Every deduplication search runs
  DIAMOND on the distinct sequences only, with `--dbsize` set to the residues of the full database (so E-values are
  those of searching every copy). A hit between two distinct sequences stands for every pair of their copies, and is
  expanded to windows in memory, without writing a row per copy. Identical sequences align identically, so presence,
  scores, duplicates and the neighborhood-figure links are exactly those of searching every copy (tested against a full
  search, with and without links). The log reports `Window proteins: N, distinct sequences: M (Nx)`. Grouping
  costs about 5 s and 0.3 GB per 2 million proteins (measured).
* **With fewer, cheaper DIAMOND calls, raise `--dedup-batch`** on big runs (for example 64 or 256). Each call is now
  small, and the results are the same for any batch size.

* **Batches (default `--dedup-batch 8`):** several focal windows share one DIAMOND call. A focal that an earlier one in
  the batch already removed is skipped, and hits to removed windows are ignored, so the results (unique windows,
  `unq_comp.tsv`, every score table) are identical to `--dedup-batch 1`.
* **Fewer database rebuilds:** the DIAMOND database is rebuilt only after 25 % of its windows have been removed; hits to
  removed windows are masked in between. Same results.
* **`--dedup-exact` (optional):** windows with identical protein sequences are collapsed before any alignment. Same unique
  windows and the same `unq_comp.tsv` mapping; the per-focal score tables and `deduplication_gfs.csv` no longer list the
  collapsed windows,. Cheap, and worth it when your data has many identical windows.
* **`--dedup-method all-vs-all` (optional):** a single DIAMOND run over all windows; the greedy rounds then run in memory
  from the distinct alignment pairs (read in chunks with a plain line loop). Same unique windows and tables. With neighborhood
  figures on, a second, small run over the unique windows only provides the figure links. It needs memory proportional
  to the number of distinct pairs and can produce a very large alignment table when many windows are near-identical, so
  combine it with `--dedup-exact` in that case.

One caveat for the batch, rebuild and all-vs-all modes: DIAMOND e-values depend on database size, so a hit exactly at the
e-value threshold could differ from a run against a freshly shrunk database. Windows are compared by identity/coverage
thresholds, so this is rare; `--dedup-batch 1` is the closest to the old behaviour.
