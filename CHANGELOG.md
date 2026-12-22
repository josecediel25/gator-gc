# Changelog

## 2.0.0

Same method, faster and able to handle far larger searches. **Databases built with 1.x must be rebuilt** with
`pre-gator-gc`. What to do differently, and the bugs fixed: [docs/migrating-from-1.x.md](docs/migrating-from-1.x.md).

### Added
- Gene cluster networks and families (`gator_network/`): several cutoffs, average, complete or single linkage, an
  offline `network.html`, tables, Cytoscape and GraphML files, `--truth` benchmarks ([network](docs/network.md)).
- Interactive heatmap `clustermap_gfs.html` with a network-family strip.
- Commands on finished results: `gator-gc-network`, `gator-gc-genbanks`, `gator-gc-neighborhoods`
  ([after a run](docs/follow-up.md)).
- Protein-family scoring for very large runs (`--scoring`, `--diamond-cluster-above`, `--network-neighbors`,
  `--gfs-floor`) ([scaling](docs/scaling.md)).
- `--gfs-baseline subtract`: the Gator focal score above what the query genes alone give.
- `--dedup-cutoff` below 1.0 to group near-identical windows; `--dedup-batch`, `--dedup-method all-vs-all`; windows
  with identical proteins grouped before any alignment.
- Rule mode (`-q`, `-rule`, `-ro`, `cds(...)`, `minimum(...)`), HMM profiles as queries, and antiSMASH 8 detection
  rules (`@deazapurine`) with their profiles bundled (`--antismash-rules` for another version).
- Genome prefilter: only hits in genomes that could hold a window are located.
- `--resume` for `gator-gc` and `pre-gator-gc`; `--force`; `--stop-after windows`.
- `pre-gator-gc --update` / `--merge-shards`; compressed genomes (`.gz`, `.xz`) read directly.
- Query overlap check (`-qo`), `-n/--dry-run`, `--doctor`, `--version`.
- Interactive conservation and neighborhood figures (`--max-neighbors`), unique and weighted conservation, hit
  statistics in `gator_hits.tsv` and the figures.
- Progress bars with ETA, `gator_gc.log` at DEBUG level, `run_parameters.txt`.
- Install with `pip` (DIAMOND from `PATH` or `GATOR_GC_DIAMOND`).

### Changed
- Database: `<name>.gatordb` (SQLite index) and `<name>.dmnd`; GenBank files are parsed once. Each distinct protein
  sequence and product name is stored once, and each distinct protein is searched once.
- Conservation of required and optional genes counts the query or HMM hit that found them.
- Figures are reproducible: the same run writes the same files (apart from the date shown on each page).
- Faster throughout: vectorised scoring, fewer DIAMOND calls, parallel figures and HMM searches (worker processes that
  read, parse and search their own blocks of proteins, so even a one-profile search uses every core).
- Package layout (`core/`, `data/`, `search/`, `analysis/`, `output/`, `workflow/`); `pyproject.toml` replaces `setup.py`.
- Output and option changes (window GenBank files, score tables, figures, spliced CDS):
  [migrating from 1.x](docs/migrating-from-1.x.md#what-you-must-do-differently).

## 1.0.0
Initial release (NAR 2025).
