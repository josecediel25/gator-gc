# Deduplication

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
