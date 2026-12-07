# Changelog

## 2.0.0

Faster, smaller and easier to run; same method. **Databases built with 1.x must be rebuilt** with `pre-gator-gc`.
See [docs/migrating-from-1.x.md](docs/migrating-from-1.x.md) for the full list.

### Changed
- Genome prefilter: before locating hits, each hit's genome is read from its protein id, and genomes that cannot hold a window under the rule (a relaxed form: `not` dropped, `cds()` across the genome) are skipped. On a lanthipeptide rule over 1.9M genomes, 37M hits were located (1.16 h) for 292 windows; now only the hits of genomes that could hold a window are located. Same windows. `gator_hits.tsv` lists only the hits in those genomes. Costs two index scans, about 2 min on a 254M-protein database (measured 9.8 s per 20M).
- The stop message counted contigs as 'queries with hits'; it now reports hits located and contigs.
- Smaller logs on big runs: messages that repeated once per item are now one summary line each.
  - Hit runs that do not match the rule: one line with the count and the five commonest feature sets. One debug line per run made a 3.6 GB log.
  - HMM profiles beyond the first 20.
  - Queries not used by the rule.
  - Alignments with unknown ids.
  - Windows without proteins.
  - Genes a figure could not draw: one line per track.
  - Genome files `pre-gator-gc` could not read: the first 20 are logged, and all are listed in `skipped_genomes.tsv`.
- New `--max-unique` (default 100,000): before deduplication the run counts the distinct windows (distinct protein sets). Above the limit it stops with the windows written and says how to go on: narrow the rule, split the genomes, `--stop-after windows`, or `--max-unique 0` with `--resume`. Measured on an integrase run, 222,727 distinct windows: the 1.0 deduplication would have taken about 300 h, and the score table about 4 TB.
- From 20,000 distinct windows, the size of the score table is estimated before deduplicating, from 500 sampled windows aligned against each other (seconds). It is logged as a warning and written to `run_parameters.txt`, and above `--max-unique` it is part of the stop message.
- New `--stop-after windows`: finish after building the windows (`gator_hits.tsv`, `windows.tsv`, and `-wgbff all` if asked); `--resume` without it continues later from the saved windows.
- The deduplication ETA no longer counts exact duplicates (`--dedup-exact`) as alignment speed; it was 6 min instead of about 300 h on the integrase run.
- `gator-gc -h` is shorter: one line per option, grouped as Input, DIAMOND, HMM, Windows, Deduplication, Output, Network and Run control; each skip option names the command that makes it later. `-ng` still works but is no longer listed (no GenBank files is the default).
- Window GenBank files are no longer written by default (parsing every window's contig took 5 h on a 878,000-window run, and nothing else needs them): `-wgbff unique|all` writes them as the run's last step, and the new `gator-gc-genbanks <results> unique|all` writes them later from any finished run. `-ng` is still accepted (now the default). Window building with them off: 14 min instead of 5.7 h on that run.
- New `gator-gc-neighborhoods <results> -w ...`: a neighborhood figure of chosen windows in the order given (for papers), with links computed by a small DIAMOND run at the run's settings. Every run now saves `gator_gc_settings.json` and `windows_genbanks/windows.tsv`, which the follow-up commands read (no checkpoints needed).
- Window deduplication searches identical proteins once: every DIAMOND search runs on distinct window proteins (with `--dbsize` of the full database) and the hits are expanded to windows in memory. Same presence, scores, duplicates and figure links (tested against a full search). A run over 1.9 million genomes had 20M window proteins but 467k distinct (42.8x): its first deduplication call took 53 min before.
- Smaller results folder by default: the per-focal tables `gator_scores/` and `presence_absence/` (and `deduplication_data/deduplication_gfs.csv`) are written only with the new `--score-tables`; `concatenated_scores/concatenated_gfs.csv` and `deduplication_data/unq_comp.tsv` are always written. `presence_absence/` no longer depends on `-v`.
- The clustered heatmap is only the interactive `clustermap_gfs.html` (its SVG button exports an SVG); the static `clustermap_gfs.svg` is gone, and with it the seaborn dependency.
- Conservation of required/optional genes counts a window as containing the gene when it has a hit for the same query or HMM (the definition that found the windows); neighbour genes still count by DIAMOND all-vs-all. Before, HMM-found genes too divergent for DIAMOND showed near 0% although every window had them. Tables have a `Matched by` column, and figure tooltips say "(by query hit)" or "(by DIAMOND)". Focal scores, deduplication, network and heatmap are unchanged (DIAMOND for every gene, as in 1.x).
- Identical proteins are grouped from fingerprints written to 1,024 hash-split files while indexing; each file is sorted in memory on `-t` processes and the result is loaded in id order. Same groups as one SQLite GROUP BY, about 15x faster (measured on 100M and 300M synthetic proteins), and recording the fingerprints costs the indexing writer about a third as much. `--resume` keeps exactly the fingerprints of committed proteins.
- Fixed: a run could occasionally hang at exit after a failure or Ctrl-C (a stopped worker process could not exit). Workers now die at once when stopped and no longer inherit the parent's pool bookkeeping.
- New `.gatordb` files use 64 KB SQLite pages (measured on 1,000 genomes: storing 33% faster, grouping and final indexes about 20% faster, file 6% smaller). Existing databases are unchanged.
- `pre-gator-gc` builds the DIAMOND database in the background while the NRPS/PKS search runs (normal builds with `-t` > 1); a `--resume` keeps a finished `.dmnd`.
- Identical proteins are searched once: `pre-gator-gc` groups identical sequences while indexing; the NRPS/PKS search, custom HMM searches and the DIAMOND database use one protein per group and copy the hits (same results; `--no-protein-dedup` to search everything). Big sorts now spill to files next to the database instead of memory.
- pyhmmer searches (NRPS/PKS in `pre-gator-gc`, custom HMMs in `gator-gc`): every thread reads and parses its own range of proteins from the database, instead of one reader feeding all threads; blocks are 16 M residues. `diamond makedb` receives FASTA text built by SQLite in large chunks instead of one write per protein.

### Added
- Gene cluster networks (`gator_network/`, last stage of `gator-gc`, or `gator-gc-network` on a results folder): a similarity network of the unique windows from their focal scores, with families at several cutoffs (average linkage; `--network-cutoffs`). Families are labelled by core queries and metadata (`--network-metadata`, `--label-by`). Output: an interactive offline `network.html` (force-directed layout, colour by family, copies, metadata or query; search; PNG/SVG/CSV export), node/edge/family tables, Cytoscape `.cyjs` with a style file, and GraphML. `--truth` scores the families against curated labels (ARI, V-measure, purity). `--no-network` skips it. Sparse throughout: scores are streamed (disk partitions for big files), the average linkage is exact without an n x n matrix, and memory follows the pairs kept (`--network-max-pairs`); measured 300,000 windows (77M scores) in 4.9 min at 3.45 GB. Above 20,000 windows the page and Cytoscape/Gephi files show one node per family.
- Interactive clustered heatmap `clustermap_gfs.html` (hover values in both directions, zoom, search, PNG/SVG/CSV export). `--max-heatmap` now defaults to 4,000 windows (was: never skip); the static `clustermap_gfs.svg` is no longer written (it ran out of memory at 600 windows, which could fail a run at the figures stage).
- `.gatordb` SQLite genome index replaces `.domtblout` + FASTA: GenBank files are parsed once.
- Rule mode: `-q FILES -rule "A and (B or C)"`, optional queries with `-ro`, antiSMASH-style `cds(...)` same-gene scope; HMM profiles (pyhmmer) as queries, Pfam-size libraries.
- `--resume` for `gator-gc` (stage checkpoints, change rule/options without searching again, `--force`) and `pre-gator-gc` (including the NRPS/PKS search, which saves its progress every 5 minutes).
- `pre-gator-gc --update` / `--merge-shards`: add genomes without rebuilding the DIAMOND database.
- Compressed genomes (`.gz`, `.xz`) read on the fly.
- Query overlap check (`-qo`), `-n/--dry-run`, `--doctor`, `--version`.
- Deduplication options `--dedup-batch`, `--dedup-exact`, `--dedup-method all-vs-all`.
- Interactive HTML conservation/neighborhood figures; unique and weighted conservation tables; hit statistics in `gator_hits.tsv`.
- Progress bars with ETA (also on resume), mirrored in the log file (start, every 10% / 5 min, completion; follow a run with `tail -f`), start/finish lines for every stage; the log file always records why a run ended; `run_parameters.txt` reports.
- Install with `pip` only (DIAMOND found via `PATH` or `GATOR_GC_DIAMOND`).

### Changed
- Package split into `core/`, `data/`, `search/`, `analysis/`, `output/`, `workflow/`; `pyproject.toml` replaces `setup.py` and `bin/`.
- Scoring vectorised; deduplication far fewer DIAMOND calls; compact integer protein ids; trimmed DIAMOND output columns.
- Spliced (`join`) CDS with a translation are now in the protein database (`--skip-compound` restores the old behaviour).

### Fixed
- Minus-strand translation reverse-complemented twice; list reprs in figure labels; non-deterministic window numbering;
  `gather_focal_hits` returning `None`; temp files left in the output directory (full list in the migration page).

## 1.0.0
Initial release (NAR 2025).
