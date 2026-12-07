# Gene cluster networks and families

GATOR-GC turns its Gator focal scores (GFS) into a similarity network of the unique windows, groups the windows into
gene cluster families at several cutoffs, labels and colours them, and writes an interactive page plus files for
Cytoscape and Gephi. It runs at the end of every `gator-gc` run (skip it with `--no-network`). You can also run it on
an existing results folder with `gator-gc-network`, which lets you try other cutoffs or metadata without searching again.

```bash
gator-gc ... -o results                                   # network made at the end, in results/gator_network/
gator-gc ... -o results --no-network                      # no network
gator-gc ... --network-cutoffs 0.4 0.6 --network-metadata meta.tsv

gator-gc-network results                                  # (re)make it from a finished run
gator-gc-network results -c 0.3 0.4 0.5 0.6 -m meta.tsv --label-by genus
gator-gc-network results -m meta.tsv --truth curated_family          # how well do the families match your labels?
```

## How it works

Two separate settings turn the focal scores into families. Both default to the same thing in `gator-gc` and in
`gator-gc-network`:

1. **Pair similarity** (`gator-gc-network -s`): each pair of windows has two focal scores, one with each window as
   focal. They are combined into one value: `mean` (default), `min` (both windows must explain each other; stricter) or
   `max`.
2. **Linkage** (`gator-gc-network -l`, `gator-gc --network-linkage`): how those pair similarities become families at a
   cutoff *c*. Families are numbered by size (F1 is the largest). A window that joins nothing at a cutoff is a singleton.

| Linkage | What a family at cutoff *c* guarantees | Families |
|---|---|---|
| `average` (default) | the **average** similarity over all pairs of members is ≥ *c*; single pairs can be lower, even 0 | balanced; a window can sit in a family without its single closest window |
| `complete` | **every** pair of members is ≥ *c* | tight; more, smaller families and more singletons |
| `single` | every member is linked to the family by a chain of pairs ≥ *c* | each window stays with its closest one; chains can join unrelated windows into large families |

A higher cutoff gives more, tighter families with any linkage. The page's subtitle shows the linkage used.
- **Sparse and exact:** only pairs that score above 0 are read, and the clustering never builds the full n × n
  matrix. It keeps every pair at or above the lowest cutoff, plus the weaker pairs inside each group of windows linked
  by such pairs (the averages need them). Pairs between two such groups are dropped: their average stays below every
  cutoff, so they can never join. The clustering merges, in rounds, every two groups that are each other's best match,
  which gives exactly the same families as merging one pair at a time. It was checked against scipy's average linkage
  on the full matrix (3,000 random cases and a 1,500-window set in all three similarity modes: same families,
  representatives and labels). Complete linkage uses the same rounds (a missing pair counts as 0, so a family never
  contains a pair below the cutoff), and single linkage is the groups linked by pairs ≥ the cutoff; both give the same
  families as scipy's complete and single linkage on random tests with missing pairs.
- **Labels:** `F1: pigC+pigG [Serratia 93%]`. The queries are those found in every window of the family (its *core*;
  the others are *variable*). The part in brackets is the most common value of `--label-by` and its share. Each family also has a
  **representative**: the window most similar to the rest of its family, drawn with a thick ring.
- **Grouped windows** (grouped under a unique window by the deduplication, at `--dedup-cutoff`) are one node, sized by how many windows it groups. Grouped windows still
  count in `nodes.tsv` and in the benchmark.
- **Layout:** force-directed. Each family is laid out on its own (force-directed up to 1,500 windows; bigger ones as a
  sunflower spiral with the most central windows in the middle). Then the families are placed by a force-directed
  layout in which they attract each other by their mean similarity. Related families end up side by side, and no two
  families overlap. The 1,000 largest related families take part in that step, and the empty space between them is
  then shrunk (keeping their arrangement) so the whole map is readable without zooming. Families with no links to
  other families, and singletons, go in a compact block beside them.
- **Two ways to arrange the families (the families themselves don't change):**
  - **Arrange families: by similarity** (force-directed): distance between families means something: related families (linked by pairs below their
    cutoff) are placed close together. Use it to see how families relate.
  - **Arrange families: by size** (in rows): each family on its own, largest first, singletons at the bottom. Use it to look inside
    families and compare their sizes. Positions between families carry no meaning.

## The interactive page (`network.html`)

The page is a single file that works offline. You can open it from the results folder or send it to someone.

- **Cutoff buttons:** switch between cutoffs. With `--truth`, the best cutoff is marked ★.
- **Colour by:** family, number of grouped windows, any metadata column, or presence of a query.
- **Search:** find a window, genome or metadata value; press Enter to zoom to it.
- **Families:** click a family in the legend to highlight it, double-click to zoom. Hovering a node shows its window,
  family, grouped windows (`Grouped (GFS ≥ cutoff)`), queries and metadata. Clicking a node lists its neighbours and links to its neighborhood figure.
- **Switches:** edges, edges between families (with how many there are at the chosen cutoff), family labels, window
  names, singletons.
- **Node size:** a slider to make every node bigger or smaller, and nodes sized by the number of grouped windows or all the same.
- **Node shape:** circle, square, diamond or triangle for all nodes, and a separate shape for **MIBiG reference
  clusters**: windows whose genome is named `BGC…` (e.g. `window_12--BGC0000042`), as when MIBiG GenBank files are
  added to the genomes for comparison. They are triangles by default, the legend counts them, and the tooltip marks them
  `(MIBiG reference)`. `nodes.tsv` has a `mibig` column (yes/no). The Cytoscape files have `mibig` and `shape`
  attributes, and `gator_gc_style.xml` draws them as triangles.
- **Style:** node outline width and colour, the representative's ring, edge width, opacity and colour (by family, one
  colour, by similarity, or grey). Edge width and opacity each follow the similarity by default (stronger pairs wider,
  more opaque); set either to **all same** to draw every edge alike, then set it with the slider. **Reset style** restores the defaults.
- **Your own family colours and names:** click a family's colour dot in the legend to recolour it, or ✎ to rename it
  (e.g. "Serratia prodigiosin-like"). Changes apply per cutoff, show everywhere (network, labels, details, PNG/SVG, CSV)
  and are kept in your browser for this page. **Export colours/labels** saves them as a small JSON file that
  **Import** applies again, for example after re-running `gator-gc-network` with the same cutoffs or to share with
  colleagues; families are matched by their number (F1, F2, ...), so use it on the same families. **Reset families**
  restores the originals.
- **Export:** **PNG** (as on screen), **SVG** (vector, editable in Illustrator or Inkscape, exactly the current view)
  and **Table (CSV)** of the nodes with their family at the current cutoff.

## Files (`gator_network/`)

| File | Content |
|---|---|
| `network.html` | the interactive network |
| `nodes.tsv` | one row per unique window: genome, grouped (number), grouped_windows, queries, family and label at every cutoff, metadata, layout x/y |
| `edges.tsv` | every pair with similarity ≥ the lowest cutoff: similarity and both directed GFS (`edges.tsv.gz`, compressed, above 5 million pairs) |
| `families_<cutoff>.tsv` | one row per family: label, size (unique windows and all windows), mean similarity, representative, core and variable queries, members |
| `network_<cutoff>.cyjs` | **Cytoscape**, fully annotated and already laid out (edges ≥ cutoff) |
| `gator_gc_style.xml` | Cytoscape style: family colours, node size by grouped windows, thick border and label on representatives, edge width by similarity |
| `network_<cutoff>.graphml` | **Gephi** (or Cytoscape): the same annotations, with layout coordinates `x`, `y` |
| `benchmark.tsv` | with `--truth`: agreement with your labels at every cutoff |

### Opening it in Cytoscape

1. **File → Import → Network from File…** and choose `network_0.5.cyjs`. The network opens in the GATOR-GC layout.
2. **File → Import → Styles from File…** and choose `gator_gc_style.xml`.
3. In the **Style** panel, select **GATOR-GC**.

Every node carries `family`, `family_label`, `family_size`, `representative`, `grouped`, `queries`, `core_queries`,
`color` and your metadata (`meta_<column>`). Every edge carries `similarity`, `gfs_a_focal`, `gfs_b_focal` and
`within_family`. These attributes can be used for your own mappings and filters, for example to colour by `meta_genus`
or to hide edges with `within_family = false`.

In Gephi, open `network_<cutoff>.graphml`. The positions are in the `x`/`y` attributes, and the colours are in `color`.

## Scores above the query baseline (`--gfs-baseline subtract`)

Every window holds the query genes, so every pair already gets a focal score from them alone. That **query baseline**
depends on the focal window's length: with one query gene in the middle, it is 0.48 for a 10-gene window, 0.25 for 20,
0.09 for 60 and 0.05 for 100. With v1 scores, small windows look similar to each other just for sharing the query.

`--gfs-baseline` has two values:

| Value | Score |
|---|---|
| `v1` (default) | the Gator focal score as in GATOR-GC 1.x |
| `subtract` | each directed score above the query genes the two windows share: (GFS − *b*) / (1 − *b*), where *b* is the weight of the focal window's query genes that the other window also has. 0 means "shares only the query genes", 1 means "shares everything", at any window length |

**With `subtract`, the whole run uses the rescaled score:**
- deduplication, including `--dedup-cutoff` and its two-way check;
- the per-focal tables and `concatenated_gfs.csv`;
- the neighbours drawn in figures;
- the network and the heatmap.

`concatenated_gfs.csv` and `deduplication_gfs.csv` keep the v1 score in a 4th column, `Gator Focal Score (v1)`. A score
of 1.0 stays 1.0, so at the default `--dedup-cutoff 1.0` the same windows are grouped. Gene conservation doesn't use
focal scores, so it doesn't change.

**The baseline is pairwise: the query genes both windows have.**
- With a single required query, every window has it, so *b* is simply the focal window's query weight.
- With optional queries (`-op`, `-ro`) or alternatives in a rule (`PF04055 or p450`), windows can differ in their query
  genes. A query gene the other window lacks is not part of *b*, so its absence **lowers** the score (it stays in
  1 − *b*). Similarity in the neighbouring genes still counts, and a score is never pushed below 0.

**Each direction uses its own focal window.** For windows A and B, the score with A as focal is rescaled with A's
query genes that B has, and the score with B as focal with B's query genes that A has. The two change by different
amounts. The pair's similarity (`-s mean|min|max`) is then taken from the two rescaled scores.
- Example: A has 20 genes (b = 0.25) and scores B at 0.70, so 0.70 becomes 0.60. B has 60 genes (b = 0.09) and scores A
  at 0.40, so 0.40 becomes 0.34. Mean similarity 0.47 instead of 0.55.

**Seeing both:**
- The network page lists each window's most similar windows with both values, e.g. `0.47 (v1: 0.55)`.
- The heatmap has a switch, **values: GFS v1 / GFS subtract** (the 1.x score / the score above the query
  baseline), starting on the run's setting. Its
  tooltip shows both values in both directions, with the focal window's baseline.
- `concatenated_scores/query_baseline.tsv` has every unique window's baseline, written at the end of every run.

**Trying the other setting on a finished run:** `gator-gc-network results -b subtract -o results/gator_network_subtract`
(or `-b v1` on a `subtract` run) builds a second network next to the first, in seconds to minutes. On a v1 run, the
tables don't say which query genes each pair shares, so `-b subtract` uses each window's own query weight as *b* (exact
when every window has the same query genes) and says so in the log. Only the network
changes this way: the deduplication and tables stay as the run made them. To use `subtract` for the whole run, give
`--gfs-baseline subtract` to gator-gc. With `--resume`, the searches and windows are reused and the deduplication is
redone.

**Cost:**
- With exact (1.x) scoring, rescaling reuses the presence table already in memory, so the time per focal window
  doesn't change measurably.
- With protein-family scoring, each pair needs the shared query weight too. Measured on 50,000 mostly-distinct
  windows: 162 s instead of 88 s (1.8×), the same peak memory (0.47 GB), and an 18 MB pair file instead of 11 MB (the v1
  scores are kept as well).
Below `--dedup-cutoff 1.0` the grouping is stricter, so fewer windows may be grouped: then more focal windows remain,
and the deduplication and the network take longer in proportion.

The cutoffs then mean something different: 0.3 is "30% of the way from sharing only the query to sharing everything".
Families at a given cutoff are usually stricter than with v1 scores, so compare a few cutoffs.

## Metadata (`-m` / `--network-metadata`)

A TSV or CSV file with a header. The first column holds a genome file name (with or without extension, and `.gz`/`.xz`
are ignored) or a window name. The other columns can be anything: genus, source, compound, curated family, and so on.

```
genome	genus	source	compound
GCF_000001.gbff	Serratia	soil	prodigiosin
GCF_000002	Hahella	marine	prodigiosin
```

## Checking the families against curated labels (`--truth`)

The labels are a column of the metadata table (`-m`): one row per genome file (or window), the curated family in a
column, for example:

```
genome	genus	curated_family
GCF_000001.gbff	Serratia	prodigiosin
GCF_000002.gbff	Hahella	prodigiosin
GCF_000009.gbff	Streptomyces	undecylprodigiosin
```

```bash
gator-gc-network results -m labels.tsv --truth curated_family                       # default settings
gator-gc-network results -m labels.tsv --truth curated_family -b subtract -o results/net_baseline
gator-gc-network results -m labels.tsv --truth curated_family -l complete -o results/net_complete
```

Each run writes its own `benchmark.tsv`. The settings with the higher ARI and V-measure agree better with your labels.
A genome with several windows gives all of them its label: label windows (first column = window name) when one genome
holds clusters of different families.


`--truth <column>` compares the families at every cutoff with a column of curated family labels. It writes
`benchmark.tsv` and shows the table in the page:

| Column | Meaning |
|---|---|
| `ARI` | adjusted Rand index: 1 = same partition as your labels, about 0 = random |
| `homogeneity` | each family holds one label |
| `completeness` | each label is in one family |
| `V_measure` | harmonic mean of the two |
| `purity` | share of windows whose family's most common label is their own |

Windows without a label are left out. Grouped windows count too. The cutoff with the best ARI is
marked ★ in the page and reported in the log. Use it to choose a cutoff for your gene cluster, and to compare with
other tools on the same windows. For example, BiG-SCAPE 2 publishes curated family sets for its benchmark. Run
GATOR-GC on the same genomes, give the curated labels with `--truth`, and compare the ARI and V-measure with the ones
BiG-SCAPE reports. The scores are standard (checked against scikit-learn), so they can be compared directly.

## Scale

Memory grows with the **pairs kept**, not with the number of windows. Measured on a 2-core, 7 GB machine with synthetic
results:

| Run | Scores read | Pairs kept | Time | Peak memory |
|---|---|---|---|---|
| 1,500 windows | 1.8 million | 1.1 million | 11 s | under 1 GB |
| 300,000 windows in ~9,400 families | 77 million | 35 million | 4.9 min | 3.45 GB |
| 8,000 windows, **every pair scored** (single-query worst case: one giant linked group) | 64 million | 32 million | 2.8 min | 4.76 GB |

That is about 100–150 bytes per pair kept at the peak. The 300,000-window time was measured before a faster writer for
`edges.tsv.gz`, so it should now be shorter.

- **Big files:** a `concatenated_gfs.csv` over 1.5 GB is read in hash partitions on disk (in
  `gator_network/.pairs_tmp`, removed afterwards), so reading needs memory for one partition, not the whole file.
- **Memory limit:** `--max-pairs` (`gator-gc-network`) or `--network-max-pairs` (`gator-gc`), default 50 million pairs
  (about 5–8 GB). If more pairs are needed, the weak pairs of the largest groups are left out first, and if the pairs
  at or above the lowest cutoff alone are too many, only the strongest are used. The run does not fail: the log names
  how many windows have approximate families and from which cutoff the families are exact (`exact_from` in the
  summary). Approximate families can differ from the exact ones in either direction. Raise the limit if memory allows.
- **Clustering** runs one batch of linked groups at a time, so its working memory is set by the biggest group.
- **More than 20,000 windows:** `network.html` and the Cytoscape/Gephi files show **one node per family**, at the
  strictest cutoff with at most 20,000 families (families at lower cutoffs are unions of them, so every cutoff still
  works in the page). Node size = its windows; edges = mean similarity between two families. If even the lowest
  cutoff has more than 20,000 families, the largest 20,000 are drawn and the page says how many windows are left out.
  `nodes.tsv` and `families_<cutoff>.tsv` always list every window.
- **Cytoscape/Gephi files** with more than 5 million edges at a cutoff are not written (they would not open); the log
  says so. Use a higher cutoff or `edges.tsv`.
- **The page** draws up to 300,000 edges; above that, every node keeps its 10 strongest, and the page says how many
  are drawn.
- If the network still fails (for example out of memory), `gator-gc` logs a warning and the other results are
  complete; fix it and run `gator-gc-network` on the results folder.

**Limits that are not the network's:** GATOR-GC scores every unique window against every other, so with one query
over a million unique windows, `concatenated_gfs.csv` itself would hold about 10^12 scores, and every window gets a
neighborhood figure containing every other window. Those steps hit the wall before the network does.

## Networks of protein-family runs

Runs scored with protein families (above `--diamond-cluster-above` windows of distinct protein content, [scaling](scaling.md)) write
`concatenated_scores/neighbor_pairs.npz` instead of `concatenated_gfs.csv`: each unique window's best
`--network-neighbors` windows above `--gfs-floor`. The network and `gator-gc-network` read it the same way; families come
from that neighbour graph, and the page says `protein-family scoring: each window's best neighbours only`.

## The heatmap's family strip

`concatenated_scores/clustermap_gfs.html` (1.x scoring, up to `--max-heatmap` windows) has a strip left of the rows: each
window's network family at the cutoff chosen in the page, in the network's colours, computed exactly as `gator_network`
does (mean of the two directions, the run's `--network-linkage`). The heatmap's own tree is different: complete linkage on each
window's whole row of scores. So a yellow block usually is one family, and the strip shows where the two disagree.

**Colours** run from the lowest to the highest score in the matrix, as in GATOR-GC 1.x (seaborn's default), so a
heatmap looks like a 1.x one; the colour bar shows the range. **Colours: 0 to 1** fixes the scale instead, to compare
runs or the two score types by colour.

The heatmap has one tree per score type: switching **values** between the focal score (v1) and the score above the query
baseline also re-orders the rows by that score's tree. **Order rows by: network family** groups the rows by the family
at the chosen cutoff instead (largest family first, singletons last, the tree's order inside a family) and draws a box
around each family, so changing the family cutoff changes the grouping.

**Families…** opens a list of the families at the chosen cutoff where you can change their colour and label. The
heatmap and `gator_network/network.html` of the same results folder share these edits: they are saved in the browser
under one key per run, network linkage and score type, so an edit on one page shows on the other (straight away if both
are open, else when the other page is opened). Both pages export and import the same `gator_gc_network_families.json`,
which is the way to move edits to another browser or computer. Some browsers keep separate storage for each local
file (Firefox does, by default); there, use Export and Import.
