# Deduplication

Each round takes the largest remaining window as the focal window and scores every window against it. Windows that
reach the cutoff are grouped under it (`deduplication_data/unq_comp.tsv`) and leave the next rounds. The windows left
are the **unique windows**: the nodes of the network and the focal windows of the figures.

## Grouping cutoff (`--dedup-cutoff`)

- **1.0 (default, as in 1.x):** a window is grouped when every gene of the focal window has a DIAMOND hit
  (≥ `-idt`, ≥ `-qc`) in it. Since the focal window is the largest left, that is essentially the same cluster.
- **Below 1.0 (e.g. 0.95):** near-identical windows are grouped too, if both directions reach the cutoff: the window
  with the focal window as focal, and the focal window with that window as focal. The second check keeps a small
  window from being grouped just because a large one contains it.

With `--gfs-baseline subtract`, the rescaled scores are used ([network](network.md#scores-above-the-query-baseline---gfs-baseline-subtract)).

## Speed options

All give the same unique windows.

| Option | What it does |
|---|---|
| `--dedup-batch N` (default 8) | N focal windows per DIAMOND call; raise it (64, 256) on big runs |
| `--dedup-method all-vs-all` | one DIAMOND run over all windows, then the rounds in memory; needs memory for every aligned pair |

Windows with identical proteins are grouped before any alignment: same results, much faster when many windows are
alike. Their rows in the score tables are those of the window they are grouped with. The DIAMOND searches run on
distinct protein sequences only, with `--dbsize` of all window proteins, so the results are those of searching every
copy.

## Very large runs

The work grows with the square of the number of windows of distinct protein content. Before deduplicating, the log
reports that number, and from 20,000 (exact scoring) it estimates the size of the score table. Above
`--diamond-cluster-above` (100,000) the run switches to protein-family scoring: [scaling](scaling.md).
