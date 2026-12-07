# GATOR-GC documentation

| Page | What is in it |
|---|---|
| [Installation](installation.md) | pip-only, conda, DIAMOND, `--doctor` |
| [Queries and rules](usage.md) | `-rq/-op`, `-q/-rule/-ro`, HMM libraries, the rule language |
| [The genome database](database.md) | `pre-gator-gc`, `.gatordb`, compressed genomes, `--update`, resuming a build |
| [Outputs](outputs.md) | tables, figures, conservation, run reports |
| [After a run](follow-up.md) | `gator-gc-genbanks`, `gator-gc-neighborhoods` (custom order), `gator-gc-network` on finished results |
| [Networks and families](network.md) | GCF families, `network.html`, Cytoscape/Gephi files, `--truth` benchmark |
| [Deduplication](deduplication.md) | speed options and what they change |
| [Very large runs](scaling.md) | protein-family scoring above `--diamond-cluster-above`: how it works, what differs from 1.x, measured cost |
| [HMM searches](hmm-search.md) | performance, reproducible E-values |
| [Query overlap check](query-overlap.md) | queries that hit the same genes |
| [Resuming and re-running](resume.md) | `--resume`, trying other rules without searching again, reading the log |
| [Migrating from 1.x](migrating-from-1.x.md) | what changed, what is faster, bugs fixed |
| [Development](development.md) | code layout, tests, releasing |
