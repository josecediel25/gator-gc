# Very large runs: protein-family scoring

1.x scoring aligns every focal window against every window, so time and output grow with the **square** of the
number of windows of distinct protein content. Above `--diamond-cluster-above` such windows (default 100,000),
`gator-gc` switches to **protein-family scoring**, which grows with the number of windows. The log and
`run_parameters.txt` say which scoring was used.

| Option | Effect |
|---|---|
| `--scoring auto` (default) | exact (1.x) up to `--diamond-cluster-above`, families above |
| `--scoring exact` / `families` | always one or the other |
| `--diamond-cluster-above N` | where `auto` switches (default 100,000) |
| `--network-neighbors K` | best neighbours kept per window (default 30) |
| `--gfs-floor F` | lowest pair score kept (default: the lowest `--network-cutoffs`) |

## Example: an integrase across 1.9 million genomes

One required protein (`int|WP_011999282.1`), `--scoring families`, on the AllTheBacteria + MIBiG 4
[database](database.md#example-allthebacteria--mibig-4-19-million-genomes):

| | |
|---|---|
| Database proteins hit by the query | 889,523 |
| Windows | 877,902, in 621,207 genomes |
| Windows of distinct protein content | 222,727 |
| Unique windows | 59,718 |
| 1.x scoring of the same windows | about 300 h of DIAMOND and a 4 TB score table (from its first focal windows) |

## How it works

1. **Protein families:** the distinct window proteins are clustered once with `diamond cluster` (`-idt` as
   `--approx-id`, `-qc` as `--member-cover`). Each window becomes the list of its genes' families.
2. **Same score formula:** a gene of window A is present in B when B has a gene of the same family; the focal score
   keeps its 1.x weights.
3. **Deduplication**, largest window first. Windows with identical weighted family profiles are grouped at once; then
   windows scoring ≥ `--dedup-cutoff` in both directions. Candidates come from the windows sharing the focal window's
   rarest families, so no window that can reach the cutoff is missed.
4. **Network neighbours:** each unique window keeps its best `--network-neighbors` above `--gfs-floor`
   (`concatenated_scores/neighbor_pairs.npz`), read by the network like `concatenated_gfs.csv`.

## What differs from exact scoring

- **Presence by family, not by a direct hit.** Family members resemble their representative, not necessarily each
  other, so a score can be higher or lower than with exact scoring.
- **Only each window's best neighbours are kept**, and families come from those pairs.
- **Grouping needs both directions**, also at `--dedup-cutoff 1.0` (exact scoring checks the focal direction only).
- **Figures:** up to `--max-heatmap` unique windows (4,000), the run writes everything exact scoring does (all scores,
  heatmap, figures). Above it, it writes `neighbor_pairs.npz` and one conservation table
  (`conservation_all_unique_windows.csv`), and no figures: draw chosen windows with `gator-gc-neighborhoods -w`
  ([after a run](follow-up.md)).
