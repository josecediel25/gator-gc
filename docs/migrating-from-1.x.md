# Migrating from GATOR-GC 1.x

Version 2.0 keeps the method (windows from required genes, deduplication, Gator focal scores, conservation and
neighborhood figures) and changes how it is computed. It also adds gene cluster networks and families, commands that
work on finished results, and a scoring for runs too large for 1.x. This page lists what is different for users, which
settings give 1.x results, what is new, what is faster, and the bugs that were fixed. The paper describes 1.0.0; to
reproduce its results exactly, use the `v1.0.0` tag.

## What you must do differently

| 1.x | 2.0 |
|---|---|
| `pre-gator-gc` wrote `.faa`, `.dmnd` and `.domtblout` | writes `<name>.dmnd` and `<name>.gatordb` (SQLite index). **Rebuild old databases**: 1.x databases are rejected with a clear message |
| `gator-gc -g genomes/` was required | `-g` is optional (paths are stored in the index); pass it only if the files moved |
| `-rq FASTA` required, `-op FASTA` optional | `-rq/-op` accept protein FASTA **and HMM files**; new rule mode `-q files -rule "A and (B or C)"` with `-ro` for optional queries |
| NRPS/PKS classification used `hmmsearch` and `.domtblout` | in-process `pyhmmer`; HMMER does not need to be installed |
| conservation and neighborhood figures and the heatmap as SVG | interactive HTML (pan/zoom, tooltips, features table); export SVG or PNG from each page |
| the heatmap was always drawn | interactive `clustermap_gfs.html`, skipped above `--max-heatmap` unique windows (default 4,000; the static SVG ran out of memory at about 600). Its colours span the lowest to the highest score, as in 1.x |
| no network | a similarity network with gene cluster families is made at the end of every run, in `gator_network/` (`--no-network` to skip it) - [network](network.md) |
| `gator_scores/` and `presence_absence/` (with `-v`) were always written | only with `--score-tables`; all scores are in `concatenated_scores/concatenated_gfs.csv`. The tables have locus tag only headers (not `locus_tag\|_\|genome`), and the focal-window column is dropped from `*_GFS.csv` |
| every window got a `.gbff` file | none by default (`-wgbff unique\|all`, or later `gator-gc-genbanks`) |
| a skipped output needed a new run | `gator-gc-network`, `gator-gc-genbanks` and `gator-gc-neighborhoods` make it from the results folder - [after a run](follow-up.md) |
| install: `conda env create` + `pip install .` (setup.py + `bin/` scripts) | same still works, and `pip install gator-gc` works without conda (DIAMOND still needs to be on PATH; see [installation](installation.md)) |
| spliced (`join`) CDS with a `/translation` were missing from the database | included; use `pre-gator-gc --skip-compound` for the old behaviour |

## Do I get the same results as 1.x?

The defaults give 1.x scores, with two exceptions: the bugs listed at the end (they can change which proteins and windows
exist), and runs with more than 100,000 windows of distinct protein content (see `--scoring` below).

| Setting | 1.x behaviour | 2.0 default |
|---|---|---|
| `--scoring` | DIAMOND for every focal window | `auto`: as 1.x up to `--diamond-cluster-above` (100,000) windows of distinct protein content, protein families above - [scaling](scaling.md). `--scoring exact` always scores as 1.x |
| `--gfs-baseline` | the Gator focal score | `v1`, the same score. `subtract` is an option - [network](network.md#scores-above-the-query-baseline---gfs-baseline-subtract) |
| `--dedup-cutoff` | a window is a duplicate when it scores 1.0 against a larger focal window | `1.0`, the same rule. Below 1.0 both directions must reach the cutoff - [deduplication](deduplication.md) |
| `-k` | `int(1e50)` (all targets) | unchanged |

Window numbers can differ: 2.0 numbers windows by genome, contig and position, while 1.x numbering depended on Python's
set order. Compare windows by genome and coordinates (`windows_genbanks/windows.tsv`), not by number.

## New features

* **Gene cluster networks and families**: the unique windows linked by their focal scores, grouped into families at
  several cutoffs (`--network-cutoffs`, default 0.3 0.5 0.7), with average, complete or single linkage
  (`--network-linkage`). Families are labelled by their core queries and your metadata (`--network-metadata`). Outputs:
  an offline `network.html` (families arranged by similarity or by size, colours and labels you can edit, node shapes,
  MIBiG references as triangles, search, PNG/SVG/CSV export), node/edge/family tables, Cytoscape `.cyjs` with a style
  file, and GraphML for Gephi. `gator-gc-network --truth` scores the families against curated labels (ARI, V-measure,
  purity). Memory follows the pairs kept, not the square of the number of windows - [network](network.md)
* **Heatmap linked to the network**: a strip with each window's network family, rows ordered by the clustering of
  either score type or by network family, and family colours and labels shared with `network.html` - [network](network.md#the-heatmaps-family-strip)
* **Commands on finished results**: `gator-gc-network` (other cutoffs, linkage, metadata or score type),
  `gator-gc-genbanks unique|all`, and `gator-gc-neighborhoods -w ...` (windows in your order, or a whole family with
  `-w F1`) - [after a run](follow-up.md)
* **Very large runs**: protein-family scoring (`diamond cluster`, best neighbours per window) where exact scoring would
  need hundreds of hours and terabytes; used on an integrase found in 621,207 of 1.9 million genomes - [scaling](scaling.md)
* **Gator focal score above the query baseline** (`--gfs-baseline subtract`): a window sharing only the query genes
  scores 0 at any window length - [network](network.md#scores-above-the-query-baseline---gfs-baseline-subtract)
* **Deduplication cutoff** (`--dedup-cutoff`): group near-identical windows, not only identical ones - [deduplication](deduplication.md)
* **Identical proteins searched once**: grouped while indexing; searches read one copy and share its hits (same results;
  36% fewer proteins searched on 1,000 genomes, 96.7% fewer on 1.9 million; `--no-protein-dedup` to turn off) - [database](database.md#identical-proteins-are-searched-once)
* **Rule language and HMM queries** (`-q`, `-rule`, `-ro`, `cds(...)` for the same gene, Pfam-size libraries) - [usage](usage.md)
* **Genome prefilter**: only hits in genomes that could hold a window under the rule are located; the windows are the
  same - [usage](usage.md#how-windows-are-found-quickly-the-genome-prefilter)
* **Resume** long runs and builds, re-run with a different rule/options without searching again, `--force` - [resume](resume.md)
* **`--stop-after windows`**: hits and windows only, e.g. to count windows before scoring them
* **Incremental databases**: `pre-gator-gc --update` and `--merge-shards` - [database](database.md)
* **Compressed genomes** (`.gz`, `.xz`) read on the fly - [database](database.md)
* **Query overlap check** before the genome search (`-qo`) - [query overlap](query-overlap.md)
* **Faster deduplication** (`--dedup-batch`, `--dedup-exact`, `--dedup-method all-vs-all`) - [deduplication](deduplication.md)
* **Two conservation measures** (unique and weighted) in `gator_conservation_tables/` - [outputs](outputs.md)
* **Hit statistics** (identity, coverage, E-value) in `gator_hits.tsv` and in the figures, for every query hitting a
  gene - [outputs](outputs.md)
* **Run reports**: `gator_gc.log` always at DEBUG level and `run_parameters.txt` with versions, inputs, settings and results
* **Progress bars** with ETA for every long step (also on resume); the log always records why a run ended
* `--doctor` (installation check), `--version`, `-n/--dry-run`

## Efficiency changes (1.x to 2.0)
- Identical proteins are grouped once at indexing (parallel, hash-split fingerprint files) and searched once: smaller DIAMOND
  database, faster NRPS/PKS, DIAMOND and HMM searches, identical results - [database](database.md#identical-proteins-are-searched-once).
- Each genome GenBank is parsed **once** (was: once per window), and parsing stops when all needed contigs are found.
- Hits are placed on their contigs only in genomes that could hold a window (genome prefilter); each genome's block of
  protein ids is saved next to the database after the first run.
- Deduplication no longer re-reads the whole protein FASTA every round: `FastaDB` keeps a byte-offset index
  (extract/subset = seek + copy). The subset DB + `makedb` are rebuilt only when a round actually removed windows.
- Dropped the unused "deduplicated all-vs-all" FASTA and its `diamond makedb` (never read afterwards).
- Scoring is vectorised (numpy matrix per focal window instead of dicts of arrays; closed-form Gaussian weights
  instead of `norm.pdf/max`; no scan over all hits per window). Verified equal to the old formula in `tests/`.
- Hit lookup by `(contig, locus)` dict instead of a linear scan per CDS; conservation lookup in figures is O(1).
- Neighborhood/conservation figures render in parallel (`-t` workers, Linux/fork); matplotlib uses the Agg backend.
  Figures load only the windows' rows of `gator_hits.tsv`.
- Lower memory: homology records trimmed to the fields the plots use; `all_hits` stores sets, not unused identities.
- The network reads the scores as a stream (disk partitions for big files) and computes the linkage from the pairs
  kept, without an n x n matrix: 300,000 windows (77 M scores) in 4.9 min and 3.45 GB.

## Bugs fixed and behaviour changes
1. **Minus-strand translation**: CDS without `/translation` were reverse-complemented twice. Fixed.
2. `gator_hit` figure labels showed Python list reprs (`['hypothetical protein']`); now plain text.
3. Genome-window parsing used to mutate shared qualifier lists; each window now owns its qualifiers.
4. `gather_focal_hits` could return `None` and crash on unpacking; neighborhoods now just skip flipping.
5. Empty DIAMOND result raised only with `-v`; now always a warning.
6. Neighborhood plots hard-coded `verbose=True`; now follows `-v`.
7. Window numbering is now deterministic (sorted by genome, contig, position); before it depended on set-hash order.
8. `-g some_dir` (no trailing slash) now works as a directory.
9. Temp files live in `<out>/tmp` and are deleted on exit (before: random `tmp*` files left in `<out>`).
10. Removed the unused `multiprocessing.set_start_method` side effect at import (kept in `cli.main`), unused imports, `np.random.seed`.
11. Contigs with CDS lacking both `locus_tag` and `protein_id` are skipped (before: an empty-string locus).
12. The static heatmap SVG ran out of memory at about 600 unique windows, which could fail a run at the figures stage;
    the interactive page replaces it.
