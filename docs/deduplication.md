# Deduplication

## Deduplication speed options

Deduplication still follows the same logic (largest window first as focal, windows with GFS = 1.0 are removed), but:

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
