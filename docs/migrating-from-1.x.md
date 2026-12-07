# Migrating from GATOR-GC 1.x

Version 2.0 keeps the method (windows from required genes, deduplication, GATOR focal scores, conservation and
neighborhood figures) and changes how it is computed. This page lists what is different for users, what is faster, and the
bugs that were fixed. The paper describes 1.0.0; to reproduce its results exactly, use the `v1.0.0` tag.

## What you must do differently

| 1.x | 2.0 |
|---|---|
| `pre-gator-gc` wrote `.faa`, `.dmnd` and `.domtblout` | writes `<name>.dmnd` and `<name>.gatordb` (SQLite index). **Rebuild old databases**: 1.x databases are rejected with a clear message |
| `gator-gc -g genomes/` was required | `-g` is optional (paths are stored in the index); pass it only if the files moved |
| `-rq FASTA` required, `-op FASTA` optional | `-rq/-op` accept protein FASTA **and HMM files**; new rule mode `-q files -rule "A and (B or C)"` with `-ro` for optional queries |
| NRPS/PKS classification used `hmmsearch` and `.domtblout` | in-process `pyhmmer`; HMMER does not need to be installed |
| conservation and neighborhood figures and the heatmap as SVG | interactive HTML (pan/zoom, tooltips, features table); export SVG from each page |
| `gator_scores/` and `presence_absence/` (with `-v`) were always written | only with `--score-tables`; all scores are in `concatenated_scores/concatenated_gfs.csv`. The tables have locus tag only headers (not `locus_tag\|_\|genome`), and the focal-window column is dropped from `*_GFS.csv` |
| install: `conda env create` + `pip install .` (setup.py + `bin/` scripts) | same still works, and `pip install gator-gc` works without conda (DIAMOND still needs to be on PATH; see [installation](installation.md)) |
| every window got a `.gbff` file | none by default (`-wgbff unique\|all`, or later `gator-gc-genbanks`) |
| spliced (`join`) CDS with a `/translation` were missing from the database | included; use `pre-gator-gc --skip-compound` for the old behaviour |

## New features

* **Identical proteins searched once**: grouped while indexing; searches read one copy and share its hits (same results,
  36% fewer proteins searched on 1,000 genomes; `--no-protein-dedup` to turn off) - [database](database.md#identical-proteins-are-searched-once)
* **Rule language and HMM queries** (`-q`, `-rule`, `-ro`, Pfam-size libraries) - [usage](usage.md)
* **Resume** long runs and builds, re-run with a different rule/options without searching again, `--force` - [resume](resume.md)
* **Incremental databases**: `pre-gator-gc --update` and `--merge-shards` - [database](database.md)
* **Compressed genomes** (`.gz`, `.xz`) read on the fly - [database](database.md)
* **Query overlap check** before the genome search (`-qo`) - [query overlap](query-overlap.md)
* **Faster deduplication** (`--dedup-batch`, `--dedup-exact`, `--dedup-method all-vs-all`) - [deduplication](deduplication.md)
* **Two conservation measures** (unique and weighted) in `gator_conservation_tables/` - [outputs](outputs.md)
* **Hit statistics** (identity, coverage, E-value) in `gator_hits.tsv` - [outputs](outputs.md)
* **Run reports**: `gator_gc.log` always at DEBUG level and `run_parameters.txt` with versions, inputs, settings and results
* **Progress bars** with ETA for every long step (also on resume); the log always records why a run ended
* `--doctor` (installation check), `--version`, `-n/--dry-run`

## Efficiency changes (1.x to 2.0)
- Identical proteins are grouped once at indexing (parallel, hash-split fingerprint files) and searched once: smaller DIAMOND
  database, faster NRPS/PKS, DIAMOND and HMM searches, identical results - [database](database.md#identical-proteins-are-searched-once).
- Each genome GenBank is parsed **once** (was: once per window), and parsing stops when all needed contigs are found.
- Deduplication no longer re-reads the whole protein FASTA every round: `FastaDB` keeps a byte-offset index
  (extract/subset = seek + copy). The subset DB + `makedb` are rebuilt only when a round actually removed windows.
- Dropped the unused "deduplicated all-vs-all" FASTA and its `diamond makedb` (never read afterwards).
- Scoring is vectorised (numpy matrix per focal window instead of dicts of arrays; closed-form Gaussian weights
  instead of `norm.pdf/max`; no scan over all hits per window). Verified equal to the old formula in `tests/`.
- Hit lookup by `(contig, locus)` dict instead of a linear scan per CDS; conservation lookup in figures is O(1).
- Neighborhood/conservation figures render in parallel (`-t` workers, Linux/fork); matplotlib uses the Agg backend.
- Lower memory: homology records trimmed to the fields the plots use; `all_hits` stores sets, not unused identities.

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

Unchanged on purpose: `-k` still defaults to `int(1e50)` (DIAMOND treats it as "all").
