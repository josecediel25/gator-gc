# GATOR-GC documentation

| Page | Contents |
|---|---|
| [Installation](installation.md) | conda, pip, DIAMOND, `--doctor` |
| [Queries and rules](usage.md) | `-rq/-op`, `-q/-rule/-ro`, the rule language, antiSMASH rules, the genome prefilter, HMM searches |
| [The genome database](database.md) | `pre-gator-gc`, identical proteins, `--update`, `--merge-shards`, `--resume` |
| [Outputs](outputs.md) | results folder, hit statistics, figures, conservation, heatmap, run reports |
| [Networks and families](network.md) | families, `network.html`, Cytoscape/Gephi, `--gfs-baseline`, `--truth` |
| [Deduplication](deduplication.md) | `--dedup-cutoff`, `--dedup-batch`, `--dedup-method` |
| [Very large runs](scaling.md) | protein-family scoring, the integrase example |
| [After a run](follow-up.md) | `gator-gc-network`, `gator-gc-genbanks`, `gator-gc-neighborhoods` |
| [Resuming and re-running](resume.md) | `--resume`, what each change redoes, the log |
| [Query overlap](query-overlap.md) | queries that hit the same genes |
| [Migrating from 1.x](migrating-from-1.x.md) | what to do differently, bugs fixed |
| [Development](development.md) | setup, layout, tests, tools |
