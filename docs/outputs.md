# Outputs

## The results folder

| Folder / file | Content |
|---|---|
| `windows_genbanks/` | `windows.tsv` (each window's genome, contig, coordinates), `gator_hits.tsv` (every hit) and, with `-wgbff unique\|all` or `gator-gc-genbanks`, one GenBank file per window |
| `concatenated_scores/` | `concatenated_gfs.csv` (focal scores between unique windows), `clustermap_gfs.html` (heatmap), `query_baseline.tsv`; `neighbor_pairs.npz` instead of the CSV in [protein-family runs](scaling.md) |
| `deduplication_data/` | `unq_comp.tsv` (the unique window each window is grouped under); with `--score-tables`, `deduplication_gfs.csv` (every focal score) |
| `gator_conservation_plots/`, `gator_conservation_tables/` | per unique window: gene conservation, as a figure and as numbers |
| `gator_neighborhoods_plots/` | per unique window: its best-scoring windows, flipped to its orientation, with homology links |
| `gator_network/` | network and families ([network](network.md)) |
| `gator_neighborhoods_custom/` | figures made with `gator-gc-neighborhoods` ([after a run](follow-up.md)) |
| `presence_absence/`, `gator_scores/` | per-focal tables, only with `--score-tables` |
| `gator_gc.log`, `run_parameters.txt`, `gator_gc_settings.json` | the log, the record of the run ([run reports](#run-reports)), its options for the follow-up commands |
| `query_overlaps.tsv` | queries likely to hit the same genes ([query overlap](query-overlap.md)) |
| `checkpoint/`, `tmp/` | with `--resume`, the saved state and the window proteins for re-runs ([resuming](resume.md)); otherwise `tmp/` is removed unless `--keep-tmp` |

Genes are coloured by role: required (purple), optional (orange), other (green); red outlines mark contig edges.

## `gator_hits.tsv`

One row per query hit on a gene (a gene hit by two queries has two rows), in genomes that could hold a window
([genome prefilter](usage.md#the-genome-prefilter)).

| Column | Protein (DIAMOND) hits | HMM hits | NRPS/PKS hits |
|---|---|---|---|
| `identity_pct` | % identity | NA | NA |
| `query_cover_pct` | % of the query covered | % of the profile covered | NA |
| `evalue` | E-value | full-sequence E-value | NA |

## Neighborhood and conservation figures

Interactive HTML: hover a gene for its annotation, role, hit statistics and conservation; hover a link for the two
genes and their identity; zoom, and export PNG or SVG.

<img src="../images/hover_demo.gif" alt="Hovering genes in an interactive GATOR-GC neighborhood figure">

- **Windows shown:** a neighborhood figure opens on the focal window and its 5 best neighbours; the menu shows 10, 20
  or all. `--max-neighbors N` (default 300, 0 = all) sets how many are drawn.
- **Above 1,000 unique windows** the run draws no neighborhood figures (the log says so); make them for the windows
  you want with `gator-gc-neighborhoods --focal` ([after a run](follow-up.md)).
- **Features table** below the figure, one group per window (with its focal score): role, query, location, product,
  identity, cover, E-value, NRPS/PKS domains, conservation, contig edge. Columns sort and filter; click a row to copy
  the protein as FASTA.

## Conservation

Each gene of a unique window gets two values (`gator_conservation_tables/*_percentages.csv`):

- **unique windows:** the share of unique windows that contain it;
- **all windows, weighted:** the same with each unique window counted once per window grouped under it.

A window contains a query gene when it has a gene hit by the same query or HMM; it contains a neighbour gene when
DIAMOND matches it at `-idt`/`-qc`. The `Matched by` column says which. The figures show the weighted value (`-cp
unique` for the other). Focal scores use DIAMOND for every gene, so a query gene can be 100% conserved while two
windows score low: they share the gene, not a similar protein.

## Heatmap (`clustermap_gfs.html`)

Written up to `--max-heatmap` unique windows (default 4,000); above that, use the network.

- Hover a cell for the score in both directions; zoom; find a window; export PNG, SVG or the matrix (CSV).
- **Values:** GFS v1 or GFS subtract; each has its own clustering tree, so switching re-orders the rows.
- **Order rows by** the clustering, or by network family (largest first, boxed).
- A strip beside the rows shows each window's network family at the chosen cutoff; **Families…** edits their colours
  and names, shared with `network.html`.
- **Colours** span the lowest to the highest score, as in 1.x; "0 to 1" fixes the scale.

## Run reports

- `gator_gc.log` is always at DEBUG level and ends with why the run ended ([following a run](resume.md#following-a-run)).
- `run_parameters.txt`: the command, versions, the rule as evaluated, every query with its role and database hits,
  input file checksums, settings, and the results with a timing table.
