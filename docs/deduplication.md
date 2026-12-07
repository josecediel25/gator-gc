# Deduplication

## Grouping cutoff (`--dedup-cutoff`)

**What 1.0 means (the default, as in 1.x).**
- Each round takes the largest remaining window (by length) as the focal window and scores every window against it.
- A window scores **1.0** when **every gene of the focal window** has a DIAMOND hit (≥ `-idt`, ≥ `-qc`) in it. Every
  gene counts: the positional weights are never zero.
- The window may hold extra genes. Since the focal window is the largest one left, a window at 1.0 is essentially the
  same cluster.
- Such windows are grouped under the focal window (`deduplication_data/unq_comp.tsv`) and leave the next rounds.

**`--dedup-cutoff 0.95` (or any value below 1.0)** also groups near-identical windows:
- the window must score ≥ the cutoff with the focal window as focal;
- **and** the focal window must score ≥ the cutoff with that window as focal (checked with a small DIAMOND search of
  those windows only).

This two-way check keeps a small window from being grouped under a large one just because the large one contains it.
Each focal window then groups more windows, so fewer rounds run and the network has fewer nodes. The network page
shows the cutoff on every node: `Grouped (GFS ≥ 0.95)`.

## Scores above the query baseline (`--gfs-baseline subtract`)

With `--gfs-baseline subtract` every focal score is rescaled above what the focal window's query genes alone give,
so window length no longer inflates the scores of small windows ([details](network.md#scores-above-the-query-baseline---gfs-baseline-subtract)).
The deduplication uses the rescaled scores. A score of 1.0 stays 1.0, so at the default `--dedup-cutoff 1.0` the same
windows are grouped. Below 1.0 both directions are rescaled, each with its own focal window's baseline.

## Too many windows: protein-family scoring (`--diamond-cluster-above`, `--scoring`)

The deduplication compares every distinct window with the others, so its time and the score table grow with the
**square** of the number of windows with distinct protein content (counted before deduplication). Every window carries the query
genes, so almost every pair gets a score and a row in the table.

A measured example: an integrase search over 1.9 million genomes gave 878,000 windows and 222,727 distinct protein sets.
In a random sample of 500 of them:

* 99% of pairs scored above 0;
* 52% shared a gene other than the query;
* 7.5% scored 0.7 or more, yet almost none reached 1.0.

Extrapolated, that is about 49 billion scored pairs. The first focal windows ran at about 6 min per 64, about 300 hours
in all, and wrote 15 MB of scores each.

So before deduplicating, `gator-gc` counts the windows of distinct protein content (`Windows with distinct protein content: N of M` in the log):

* **Up to `--diamond-cluster-above` (default 100,000):** the 1.x scoring above. From 20,000 windows of distinct protein content, the size of the score
  table is estimated from 500 sampled windows aligned against each other (seconds) and logged, for example
  `99% of pairs share a protein (from 500 sampled windows): score table up to 4.9e+10 rows, about 4 TB`. The time
  shows in the Deduplication bar's ETA after its first minutes.
* **Above it:** protein-family scoring, whose memory and output grow with the number of windows instead
  ([how it works and how it differs from 1.x](scaling.md)).

`--scoring exact` keeps 1.x scoring at any size, and `--scoring families` uses families at any size.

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
