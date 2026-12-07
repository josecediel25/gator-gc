# After a run: networks, GenBank files and custom figures

Three commands work on the output folder of a **finished** `gator-gc` run, without searching or deduplicating again.
They need the run's database (and, for GenBank files, the genome files), not its checkpoints, so they work for any
finished run, with or without `--resume`, and after upgrading GATOR-GC.

| Command | What it makes |
|---|---|
| `gator-gc-network <results>` | the similarity network and gene cluster families ([network.md](network.md)) |
| `gator-gc-genbanks <results> unique\|all` | window GenBank files |
| `gator-gc-neighborhoods <results> -w ...` | a neighborhood figure of the windows you choose, in your order |

Each run saves what they need: `gator_gc_settings.json` (the run's options, machine-readable) and
`windows_genbanks/windows.tsv` (every window's genome, contig, start, end and number of CDS), next to
`windows_genbanks/gator_hits.tsv`.

A run with `--stop-after windows` (no deduplication) works too, for `gator-gc-genbanks <results> all` and
`gator-gc-neighborhoods` (the figure then has no conservation or scores). `unique` and `gator-gc-network` need the
deduplication.

## Window GenBank files

`gator-gc` writes **no** window GenBank files by default: each one needs its contig read and parsed from the genome
file, which can take hours on big runs (5 h for 878,000 windows), and nothing else in the results needs them. Ask for
them in the run with `-wgbff unique` or `-wgbff all` (written as the last step), or later:

```bash
gator-gc-genbanks results unique                  # one file per unique window (the deduplication representatives)
gator-gc-genbanks results all                     # every window
gator-gc-genbanks results -w window_12 7 40       # just these (names or numbers), or -w list.txt
gator-gc-genbanks results unique -g /new/genomes  # if the genome files moved since the run
```

The files are identical to the ones the run writes (`windows_genbanks/window_N--<genome>.gbff`). Switching between
`unique` and `all` replaces the earlier set; `-w` adds files without removing others. The old `-ng` flag still works (it is the default) but is no
longer listed in `gator-gc -h`.

## Neighborhood figures in your own order

The run's neighborhood figures show each unique window with its neighbours ranked by focal score. For a paper you may
want a specific set and order:

```bash
gator-gc-neighborhoods results -w window_12 window_3 window_40 -n figure2
gator-gc-neighborhoods results -w my_order.txt -n figure2      # one window per line ('#' comments; TSV: first column)
gator-gc-neighborhoods results -w F1 -c 0.5                    # a whole network family
gator-gc-neighborhoods results -w F1 -c 0.5 --with-grouped     # ... and the windows grouped under each member
```

* **A network family** (`F1`, as in the network page and `gator_network/families_<cutoff>.tsv`) becomes its
  representative, then its other members, best focal score from the representative first (the members file's order
  where the run has no score for a pair). `-c` chooses the cutoff (default 0.5 if the network has it); `--network DIR`
  reads another network folder, e.g. one made with `gator-gc-network -o`. `--with-grouped` adds, after each member, the
  windows grouped under it in the deduplication. Families and windows can be mixed: `-w F1 window_40`. The figure is
  named `F1_0.5.html` unless `-n` is given. Family labels you edited in the browser are not read; the family numbers
  are the run's.

* Windows can be given as `window_12`, `12` or the full name; any windows of the run, including those removed as
  duplicates.
* The **first window is the reference**: the others are flipped to its orientation, as in the run's figures.
* Homology links between neighbouring tracks are computed for these windows only: one small DIAMOND run at the run's
  `-idt`/`-qc`, with `--dbsize` set to all window proteins of the run so E-values are those of the run's searches
  (about 1.5 s). DIAMOND must be installed.
* Colours, labels and tooltips are those of the run's figures: required/optional genes, hit statistics from
  `gator_hits.tsv`, conservation from `gator_conservation_tables/` and, when the first window was a focal window, the
  focal scores of the others.
* Output: `results/gator_neighborhoods_custom/<name>.html` (`-o` for another folder), interactive HTML with hover,
  zoom, the features table and SVG export.
