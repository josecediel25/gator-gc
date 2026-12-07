# Outputs, figures and run reports

What a run writes, how to read it, and how to keep figures manageable on big data.

## The results folder

| Folder / file | Content |
|---|---|
| `windows_genbanks/` | `gator_hits.tsv` (every hit with window, coordinates, identity, coverage, E-value), `windows.tsv` (each window's genome, contig and coordinates) and, with `-wgbff unique\|all` or later `gator-gc-genbanks`, one GenBank file per window ([follow-up commands](follow-up.md)) |
| `gator_gc_settings.json` | the run's options, machine-readable (read by the follow-up commands) |
| `gator_neighborhoods_custom/` | figures made later with `gator-gc-neighborhoods` (your windows, your order) |
| `concatenated_scores/` | `concatenated_gfs.csv`: every focal score between unique windows (the input of the network and the heatmap); `clustermap_gfs.html`, the interactive clustered heatmap (PNG/SVG/CSV export) |
| `deduplication_data/` | `unq_comp.tsv`: which window each window was collapsed into |
| `presence_absence/` (only with `--score-tables`) | per focal window: a window x gene table of presence (1) and absence (0), columns are locus tags of the focal window |
| `gator_scores/` (only with `--score-tables`) | the same tables with each gene weighted by a normal distribution (highest 1) and summed per window, normalized by the focal window: how each gene adds up to the **GATOR focal scores**. `--score-tables` also keeps `deduplication_data/deduplication_gfs.csv`, every score including those with windows later collapsed as duplicates |
| `gator_conservation_plots/`, `gator_conservation_tables/` | for each focal window, gene organization with transparency = conservation across windows (interactive HTML) and the numbers behind it |
| `gator_neighborhoods_plots/` | for each focal window, all windows ordered by score (most similar first), flipped to the focal orientation, with homology links (interactive HTML) |
| `gator_network/` | similarity network and gene cluster families: `network.html`, node/edge/family tables, Cytoscape (`.cyjs` + style) and GraphML files; one node per family above 20,000 windows; see [network.md](network.md) |
| `gator_gc.log`, `run_parameters.txt` | the full process log and the record of the run |
| `concatenated_scores/query_baseline.tsv` | each unique window's query baseline: the score any window gets from its query genes alone ([network](network.md#scores-above-the-query-baseline---gfs-baseline-subtract-gator-gc-network--b-subtract)). With `--gfs-baseline subtract`, the run's scores are the rescaled ones and `concatenated_gfs.csv` keeps the v1 score in a 4th column |
| `concatenated_scores/neighbor_pairs.npz` | protein-family scoring only (very large runs, [scaling](scaling.md)), instead of `concatenated_gfs.csv`: each unique window's best neighbours, two window numbers and both scores per pair |
| `gator_conservation_tables/conservation_all_unique_windows.csv` | protein-family scoring only: the conservation of every unique window in one table |

A run with `--stop-after windows` has only `windows_genbanks/`, the settings,
the log and `run_parameters.txt` (and the window GenBank files with `-wgbff all`).

<img src="../images/clustermap_gfs.svg">

Heatmap of the focal scores of the example (exported with the SVG button of `concatenated_scores/clustermap_gfs.html`). Genes in the figures are coloured by role: required (purple), optional (orange), other (green); red edges mark contig edges; transparency shows conservation among windows.

## Hit statistics in `gator_hits.tsv`

`gator_hits.tsv` has one row per query hit on a gene. A gene hit by several queries (e.g. one matching
`cds(DUF4135 and LANC_like)`) has one row each. The figures' tooltips and feature table list every query's identity,
cover and E-value, `;`-separated in the order of the `query` column. `-` marks values that don't exist: HMM hits have
no % identity (only protein-vs-protein alignments do), and NRPS/PKS domain hits have neither.

`gator_hits.tsv` lists the hits in genomes that could hold a window under the rule. With a rule that has a rare
required part, hits in the other genomes are never located, so they are not listed (see the
[genome prefilter](usage.md#how-windows-are-found-quickly-the-genome-prefilter)). Each query's total number of hits
is still in the log and `run_parameters.txt`.

Every hit row now carries three more columns (before `window`):

| column | protein (DIAMOND) hits | HMM hits | NRPS/PKS-class hits |
|---|---|---|---|
| `identity_pct` | % identity of the best alignment | NA | NA |
| `query_cover_pct` | % of the query covered by that alignment | % of the profile covered by the best reported domain | NA |
| `evalue` | DIAMOND E-value of that alignment | full-sequence E-value (pyhmmer) | NA |

When a query aligns to the same protein in several pieces, the alignment with the highest bit score is reported. HMM hits are
cached with their statistics (cache format v2: caches from earlier versions are ignored and rebuilt automatically).

## Figures at scale

- **Windows shown** (menu above each neighborhood figure): the focal window and its 5 best neighbours when it opens;
  10, 20 or all from the menu. The hidden tracks' links go too, the colour bar and scale bar move up, the features
  table shows the same windows, and Download PNG/SVG save what is shown. Figures made with `gator-gc-neighborhoods`
  open on every window you chose.
- `--max-neighbors N` (default 0 = all): a neighborhood figure is drawn with the focal window plus its N best-scoring
  neighbors only (smaller files for very large runs); the score tables still list every window.
  Every unique window gets its own neighborhood figure containing ALL unique windows: best GFS first, windows that
  share no alignable gene with the focal (GFS 0) last.
- `--max-heatmap N` (default 4000): the clustered heatmap is skipped above N unique windows. Measured: 2,000 windows give a 11 MB page that opens in about 1 s; 4,000 give 43 MB, about 4 s, and ~0.8 GB of
  browser memory, and their clustering takes about 50 s. For bigger runs use the network (`gator_network/`).
- `concatenated_scores/clustermap_gfs.html`: the interactive heatmap (complete linkage on the score profiles): hover a cell for the
  score in both directions, scroll to zoom, find a window, export PNG, SVG or the matrix as CSV. The SVG export draws
  every cell as a vector rectangle up to 400 windows, and above that embeds the cells as one sharp pixel image (the
  dendrogram, labels and colour bar stay vector).
- There is no separate static heatmap file: use the page's **SVG** button (the static `clustermap_gfs.svg` of 1.x ran
  out of memory at 600 windows).
- Per-focal tables (`gator_scores/`, `presence_absence/`) are written only with `--score-tables`: one file per unique
  window each, which adds up on big runs, and nothing in GATOR-GC reads them. All scores are in `concatenated_gfs.csv`.
- Conservation and neighborhood figures are written only as interactive HTML (`*.html`: pan/zoom, tooltips, features
  table, copy FASTA); there is no SVG for them (export from the HTML).

### Inside an HTML figure

<img src="../images/hover_demo.gif" alt="Hovering genes in an interactive GATOR-GC neighborhood figure">

- **Hover a gene** for its location, length, locus tag (`protein_id`), product, role, query, hit statistics, NRPS/PKS
  domains, conservation and contig edge. **Hover a homology link** for the two genes it joins and their identity.
- **Features table** (below the figure), one group per window; in neighborhood figures each group header shows the window's
  Gator focal score (`focal window`, `GFS 0.72`, ...), in the same order as the figure. Columns:

  | column | content |
  |---|---|
  | track | the window |
  | query | the query (or queries) that hit the gene |
  | role | `required`, `optional` (a query hit) or `neighbor` (any other gene of the window) |
  | location, length | position in the window (bp, strand) and length |
  | protein_id, product | locus tag and annotation from the GenBank file |
  | identity %, query cover %, E-value | the best hit (lowest E-value) from `gator_hits.tsv`; HMM hits have no identity |
  | NRPS/PKS | modular domains found by the NRPS/PKS screen |
  | conservation % | how conserved the gene is among windows (weighted or unique, as set by `--conservation-plot`) |
  | contig edge | the gene is within 500 bp of a contig end and may be truncated |

- Every column sorts; `track`, `query`, `role` and `NRPS/PKS` have a filter: for example, role = `required` lines up the
  required hits of all windows with their identity and E-value. **Click a row** to copy that protein as FASTA.
  *Download Features Table* saves the table.

## Log and run-parameter files

Each run writes two files into its output directory.

| tool | process log | parameters + results |
|---|---|---|
| `gator-gc` | `gator_gc.log` | `run_parameters.txt` |
| `pre-gator-gc` | `pre_gator_gc.log` | `pre_gator_gc_parameters.txt` |

**Log** - the full process, always at DEBUG level regardless of `-v` (the console still shows INFO, or DEBUG with `-v`).
Messages logged before the output directory exists (genome discovery, startup) are buffered and replayed first, in order.
Errors that stop a run are in the log too.

**Parameters file** - written as soon as the window rule is resolved (so it exists even if no window matches), and
completed at the end (or on failure) with a results section:
* exact command line, start/finish time, working directory, versions (gator-gc, python, DIAMOND, pyhmmer, Biopython, numpy, ...)
* window definition: rule as given and as evaluated (with precedence), `-rd`, `-we`, and the number of database hits per rule term
* every query feature: protein or HMM, role given, whether it is used in the rule, length, NRPS/PKS class, database hits
* input files with a SHA-256 prefix (queries, HMM files), HMM profile names and accessions, threshold type and E-value, hit cache location
* DIAMOND settings (`-qc -idt -us -bs -k`), modular-domain E-value, threads
* database: paths, sizes and the build metadata stored in the index (genome count, CDS count, build date, settings)
* output switches (`-nc -nn -wgbff --keep-tmp -v`)
* results: status (`completed` or `FAILED - reason`), windows found, genomes with windows, unique windows after deduplication,
  per-stage timing table

`pre-gator-gc` records its inputs and settings, the number of genomes indexed, any genomes skipped (with names), CDS and
NRPS/PKS protein counts, output file sizes and stage timings.

Report writing never stops a run: if a report cannot be written, you get a warning.

## How conservation is calculated
For every unique window, each of its loci gets two conservation values (both in `gator_conservation_tables/*_percentages.csv`,
with the number of windows they are based on):

**When a window counts as containing a gene:**

* **Required/optional genes (your queries):** the window has a gene hit by the same query or HMM (or, for NRPS/PKS genes
  found by domains, a gene of the same class), or DIAMOND all-vs-all matches the gene at `-idt`/`-qc`. This is the same
  definition that found the windows. HMMs in particular find family members too divergent for DIAMOND to link, and those
  genes would otherwise show near 0% although the rule put them in every window.
* **Neighbour genes:** DIAMOND all-vs-all at `-idt`/`-qc` (a protein of the window matches the gene).

The tables have a `Matched by` column (`query/HMM hit` or `DIAMOND`), and the figure tooltips and features table say
"(by query hit)" or "(by DIAMOND)" next to the value.

**Conservation and focal scores can disagree for query genes, by design.** The Gator focal scores, deduplication, the
network and the heatmap use DIAMOND for every gene, as in GATOR-GC 1.x. So a required gene can be 100% conserved while
the score between two windows is low, because their versions of that gene are too different for DIAMOND: the windows
share the gene, not the protein.

The two values:

* **unique windows:** the share of the *unique* windows that contain the locus (each distinct window counts once);
* **all windows, weighted:** the same, but each unique window counts once for every window it represents (the groups in
  `unq_comp.tsv`), i.e. the share of *all* windows, assuming windows removed as duplicates have their representative's content.

Only windows that share at least one locus with the window are compared. The values do not depend on the order of the
deduplication rounds, and are identical with every `--dedup-*` option. The figures show the weighted value by default
(`-cp unique` switches to the other; one setting for both the conservation and the neighborhood figures); the colour bar says which one is shown.
Neither measure corrects for how closely related the genomes are: the deduplication groups windows by gene content, not by taxonomy.

