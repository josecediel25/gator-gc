# Very large runs: protein-family scoring

The 1.x scoring aligns every focal window against every window with DIAMOND, so its time and its score table grow with
the **square** of the number of windows of distinct protein content. That's fine for tens of thousands of windows, but not for hundreds of
thousands. An integrase search over 1.9 million genomes gave 222,727 windows of distinct protein content: about 300 h of DIAMOND, and a
score table of about 4 TB, because every window carries the query gene and almost every pair gets a score.

Above `--diamond-cluster-above` windows of distinct protein content (default 100,000), `gator-gc` therefore switches to **protein-family scoring**. Its
memory and output grow with the number of windows, not with their square. The log says which scoring was used
(`Scoring: protein families ...`), and so does `run_parameters.txt`.

| Option | Effect |
|---|---|
| `--scoring auto` (default) | exact (1.x) up to `--diamond-cluster-above` windows of distinct protein content, families above |
| `--scoring exact` | always 1.x, however many windows (logs an estimate of the score table from 20,000 windows of distinct protein content) |
| `--scoring families` | always families, e.g. to compare both on a run small enough for both |
| `--diamond-cluster-above N` | where `auto` switches (default 100,000) |
| `--dedup-cutoff C` | group windows scoring ≥ C (default 1.0); applies to both scorings |
| `--network-neighbors K` | families: best neighbours kept per window (default 30) |
| `--gfs-floor F` | families: lowest pair score kept (default: the lowest `--network-cutoffs`) |
| `--gfs-baseline subtract` | scores above each focal window's query-only score, for the grouping and the neighbour ranking too ([network](network.md#scores-above-the-query-baseline---gfs-baseline-subtract)) |

## Example: an integrase across 1.9 million genomes

One required protein (an integrase, `int|WP_011999282.1`) searched with default settings and `--scoring families`:

| | |
|---|---|
| Database | 1,935,448 genomes (AllTheBacteria + MIBiG 4), 7,587,958,836 CDS; built in 22.3 h ([details](database.md#example-allthebacteria--mibig-4-19-million-genomes)) |
| Database proteins hit by the query | 889,523 |
| Windows found | 877,902, in 621,207 genomes |
| Windows of distinct protein content | 222,727 |
| Unique windows after grouping (cutoff 1.0) | 59,718 |
| 1.x scoring of the same windows (estimated) | about 300 h of DIAMOND and a 4 TB score table |

Every window is kept (`windows.tsv`, `gator_hits.tsv`), every unique window gets its network neighbours, family and
figures, and any window can be drawn or written out afterwards ([follow-up commands](follow-up.md)).

## How it works

1. **Protein families, once.** The distinct window proteins are clustered with `diamond cluster` (DIAMOND 2.1 or later),
   with `-idt` as `--approx-id` and `-qc` as `--member-cover`. Each window becomes the list of its genes' families.
   DIAMOND picks the representative proteins. Which protein represents a family doesn't matter: only the family label is
   used.
2. **Same score formula.** A gene of window A counts as present in window B when B has a gene of the same family. The
   Gator focal score keeps its 1.x formula: positional weights around the query genes, divided by the focal window's
   total.
3. **Deduplication, largest window first (as in 1.x).**
   - Windows with identical weighted family profiles are grouped at once.
   - Then each focal window groups the windows that score ≥ `--dedup-cutoff` in **both** directions.
   - Candidates come from an index of the windows holding each family. A window that has none of the focal's rarest
     families carrying more than (1 − cutoff) of its weight cannot reach the cutoff. So the candidates are the windows
     sharing one of those rare families, and no window that can reach the cutoff is missed (a "prefix filter").
   - A family present in almost every window (the query) never chooses candidates.
4. **Network neighbours.**
   - Each unique window is scored against at most 500 windows that share its rarest families.
   - It keeps its best `--network-neighbors` above `--gfs-floor` (similarity = mean of the two directions).
   - The pairs go to `concatenated_scores/neighbor_pairs.npz`: two window numbers and both scores, 16 bytes a pair.
   - `gator-gc-network` reads them the same way as `concatenated_gfs.csv`.
5. **Conservation:**
   - one table for all unique windows, `gator_conservation_tables/conservation_all_unique_windows.csv`;
   - share of the unique windows, and of all windows (weighted), holding a gene of the same family;
   - query genes also count windows hit by the same query, as in 1.x.

## What differs from 1.x

- **Presence by family.** A gene counts as present when the other window has a gene of the same family, not when there
  is a direct DIAMOND hit. Members of a family are similar to its representative, not necessarily to each other. So
  scores can be higher (two members linked only through the representative) or lower (two similar proteins assigned to
  different representatives) than 1.x.
- **DIAMOND's cluster thresholds aren't identical to blastp's.** `--approx-id` is an identity estimated from the bit
  score, and `--member-cover` is the cover of the member by the representative.
- **Only each window's best neighbours are kept.**
  - The network keeps its strongest links, but families come from that neighbour graph. A family's average similarity
    is taken over the kept pairs, with missing pairs counted as 0, as in 1.x.
  - The candidate search is capped: a window that shares only very common families with another can be missed as a
    neighbour.
  - Deduplication is not capped.
- **Figures and the full score table only for runs small enough to draw.**
  - Up to `--max-heatmap` unique windows (default 4,000), family scoring writes everything exact scoring does:
    - every unique window's score against every other, in `concatenated_gfs.csv`, so the network uses all pairs
      instead of only the best neighbours;
    - conservation tables;
    - the heatmap, conservation figures and neighborhood figures. Their links come from one DIAMOND search of the
      unique windows' proteins against each other.
  - Above it, one figure per unique window would mean hundreds of thousands of files, so the run writes only
    `neighbor_pairs.npz` and one conservation table. Draw the windows you choose with
    `gator-gc-neighborhoods <results> -w ...`.
- **Grouping in both directions.** At `--dedup-cutoff 1.0`, family scoring requires a score of 1.0 in both
  directions. 1.x requires it from the focal window to the other window only: the focal window is the largest, and
  every one of its genes must have a hit in the other window.

## Cost

Measured on synthetic data (about 22 genes per window, family frequencies skewed like real genomes, the query family in
every window), one thread, family clustering excluded:

| Windows | Data | `--dedup-cutoff` | Unique windows | Time | Peak memory | `neighbor_pairs.npz` |
|---|---|---|---|---|---|---|
| 20,000 | windows from 300 shared gene clusters, varied | 0.95 | 5,238 | 14 s | 0.13 GB | 0.9 MB |
| 200,000 | the same | 0.95 | 29,199 | 85 s | 0.67 GB | 4.7 MB |
| 200,000 | almost all different | 1.0 | 199,086 | 8.3 min | 1.45 GB | 45 MB |

Most of the time goes to the neighbour search, about 1.6 ms per unique window. `diamond cluster` adds its own time,
about linear in the number of distinct proteins.

For comparison, 1.x on the 222,727-window integrase run was running at about 6 minutes per 64 focal windows (about
300 h projected), writing 15 MB of scores per focal window.
