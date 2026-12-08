# Migrating from GATOR-GC 1.x

Version 2.0 keeps the method and changes how it is computed. What's new is in the [CHANGELOG](../CHANGELOG.md). To
reproduce the paper exactly, use the `v1.0.0` tag.

## What you must do differently

| 1.x | 2.0 |
|---|---|
| `pre-gator-gc` wrote `.faa`, `.dmnd` and `.domtblout` | writes `.dmnd` and `.gatordb`. **Rebuild 1.x databases** (they are rejected) |
| `gator-gc -g genomes/` was required | `-g` only if the genome files moved |
| `-rq` / `-op` protein FASTA | also HMM files, and rule mode (`-q`, `-rule`, `-ro`, antiSMASH `@rules`) |
| HMMER installed for NRPS/PKS | pyhmmer, built in |
| static SVG figures and heatmap | interactive HTML, with PNG/SVG export |
| `gator_scores/`, `presence_absence/` always written | only with `--score-tables`; all scores are in `concatenated_gfs.csv` |
| a GenBank file per window | none by default (`-wgbff`, or `gator-gc-genbanks` later) |
| no network | `gator_network/` at the end of every run |
| spliced (`join`) CDS left out | included (`--skip-compound` for 1.x) |

## Same results as 1.x?

The defaults give 1.x scores: `--scoring` stays exact up to 100,000 windows of distinct protein content,
`--gfs-baseline v1`, `--dedup-cutoff 1.0`, all DIAMOND targets. Differences come from the bug fixes below and, above
100,000 such windows, from [protein-family scoring](scaling.md) (`--scoring exact` keeps 1.x).

Window numbers differ (2.0 numbers them by genome, contig and position): compare windows by coordinates in
`windows.tsv`.

## Bugs fixed

1. Minus-strand CDS without `/translation` were reverse-complemented twice.
2. Figure labels showed Python lists (`['hypothetical protein']`).
3. Windows shared qualifier lists and could change each other's.
4. `gather_focal_hits` could return `None` and crash.
5. An empty DIAMOND result warned only with `-v`.
6. Neighborhood plots ignored `-v`.
7. Window numbering depended on set order.
8. `-g some_dir` without a trailing slash failed.
9. Temporary files were left in the output folder.
10. CDS without `locus_tag` or `protein_id` gave an empty locus.
11. The heatmap SVG ran out of memory at about 600 windows.
