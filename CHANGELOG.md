# Changelog

## 2.0.0

Same method, faster and able to handle far larger searches. **Databases built with 1.x must be rebuilt** with
`pre-gator-gc`. Details: [docs/migrating-from-1.x.md](docs/migrating-from-1.x.md).

### Added
- Gene cluster networks and families (`gator_network/`): families at several cutoffs (`--network-cutoffs`) with average, complete or single linkage (`--network-linkage`); an offline `network.html` with editable family colours and labels; tables, Cytoscape and GraphML files; `--truth` to score families against curated labels.
- Interactive heatmap `clustermap_gfs.html`: network-family strip, rows ordered by clustering or by family, colours and labels shared with the network page.
- Commands on finished results: `gator-gc-network`, `gator-gc-genbanks`, `gator-gc-neighborhoods` (windows in your order, or a whole family with `-w F1`).
- Protein-family scoring for very large runs (`--scoring`, `--diamond-cluster-above`, `--network-neighbors`, `--gfs-floor`); see [docs/scaling.md](docs/scaling.md).
- `--gfs-baseline subtract`: the Gator focal score above what the query genes alone give.
- `--dedup-cutoff` to group near-identical windows.
- Rule mode (`-q`, `-rule`, `-ro`, `cds(...)`, `minimum(...)`) and HMM profiles as queries.
- antiSMASH 8 detection rules in `-rule` (`@deazapurine`), with their profiles and cutoffs bundled (`--antismash-rules` for another version).
- Genome prefilter: only hits in genomes that could hold a window are located.
- `--resume` for `gator-gc` and `pre-gator-gc`; `--force`; `--stop-after windows`.
- `pre-gator-gc --update` / `--merge-shards`; compressed genomes (`.gz`, `.xz`) read directly.
- Query overlap check (`-qo`), `-n/--dry-run`, `--doctor`, `--version`.
- Deduplication options `--dedup-batch`, `--dedup-exact`, `--dedup-method all-vs-all`.
- Interactive conservation and neighborhood figures (up to 300 neighbours drawn, `--max-neighbors`; they open on the best 5, with 10, 20 or all from a menu; above 1,000 unique windows they are made on request with `gator-gc-neighborhoods --focal`); unique and weighted conservation; hit statistics in `gator_hits.tsv` and the figures.
- Progress bars with ETA, `gator_gc.log` at DEBUG level, `run_parameters.txt`.
- Install with `pip` (DIAMOND from `PATH` or `GATOR_GC_DIAMOND`).

### Changed
- Database: `<name>.gatordb` (SQLite index) and `<name>.dmnd` replace the FASTA and `.domtblout`; GenBank files are parsed once.
- Identical proteins are grouped while indexing and searched once, in the database build and in the deduplication.
- Window GenBank files are written only with `-wgbff unique|all` (or later with `gator-gc-genbanks`).
- Per-focal tables (`gator_scores/`, `presence_absence/`) are written only with `--score-tables`; all scores are in `concatenated_gfs.csv`.
- The static heatmap SVG is replaced by the interactive page; `--max-heatmap` defaults to 4,000 windows.
- Conservation of required and optional genes counts the query or HMM hit that found them.
- Spliced (`join`) CDS with a translation are included (`--skip-compound` for the 1.x behaviour).
- Faster throughout: vectorised scoring, fewer DIAMOND calls, parallel figures and HMM searches, `diamond makedb` alongside the NRPS/PKS search.
- Package layout (`core/`, `data/`, `search/`, `analysis/`, `output/`, `workflow/`); `pyproject.toml` replaces `setup.py`.

### Fixed
- Minus-strand CDS without `/translation` were reverse-complemented twice.
- Figure labels showed Python list syntax.
- Window numbering depended on set order.
- `gather_focal_hits` could return `None`.
- Temporary files were left in the output folder.
- The static heatmap SVG ran out of memory at about 600 windows.

## 1.0.0
Initial release (NAR 2025).
