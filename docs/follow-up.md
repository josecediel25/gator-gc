# After a run

These commands work on a finished results folder, without searching again. They need the run's database (and, for
GenBank files, the genome files).

| Command | Makes |
|---|---|
| `gator-gc-network <results>` | the network and families, e.g. with other cutoffs or metadata ([network](network.md)) |
| `gator-gc-genbanks <results> unique\|all` | window GenBank files |
| `gator-gc-neighborhoods <results> -w ...` | a neighborhood figure of the windows you choose, in your order |

## Window GenBank files

None are written by default: each needs its contig read from the genome file (5 h for 878,000 windows). Ask for them
with `-wgbff unique|all` in the run, or later:

```bash
gator-gc-genbanks results unique                   # one per unique window
gator-gc-genbanks results all                      # every window
gator-gc-genbanks results -w window_12 7 40        # these windows
gator-gc-genbanks results unique -g /new/genomes   # genome files moved
```

## Neighborhood figures in your order

```bash
gator-gc-neighborhoods results -w window_12 3 40 -n figure2
gator-gc-neighborhoods results -w my_order.txt -n figure2     # one window per line
gator-gc-neighborhoods results -w F1 -c 0.5                   # a network family
gator-gc-neighborhoods results -w F1 -c 0.5 --with-grouped    # with the windows grouped under each member
```

- Windows: `window_12`, `12` or the full name, including grouped windows. The first is the reference orientation.
- A family (`F1` at cutoff `-c`) gives its representative, then its members by focal score; `--network DIR` reads
  another network folder.
- Links come from one small DIAMOND run at the run's settings, so DIAMOND must be installed.
- Output: `results/gator_neighborhoods_custom/<name>.html`.

## The run's neighborhood figures (`--focal`)

Runs with more than 1,000 unique windows skip these figures. `--focal` draws them for the windows you choose, as the
run would: each window with its best-scoring unique windows (`--max-neighbors`), in `gator_neighborhoods_plots/`.

```bash
gator-gc-neighborhoods results --focal -w window_12 window_40     # these windows
gator-gc-neighborhoods results --focal -w F1 F2 -c 0.5            # every member of these families
gator-gc-neighborhoods results --focal -w all                     # every unique window
```

Each figure needs its own small DIAMOND run, and the figures are made one after another.
Clicking a node in `network.html` opens its figure once it exists; for a figure not made yet, the panel shows the
command.

A run with `--stop-after windows` works with `gator-gc-genbanks all` and `gator-gc-neighborhoods` (without scores).
