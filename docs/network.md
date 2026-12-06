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

- **Similarity:** each pair of windows has two focal scores, one with each window as focal. They are combined into one
  value: `-s mean` (default), `min` (both windows must explain each other; stricter) or `max`.
- **Families:** average-linkage clustering on 1 − similarity. At a cutoff *c*, windows stay in one family while their
  **average** similarity is at least *c*. A higher cutoff gives more, tighter families. Families are numbered by size
  (F1 is the largest). A window that joins nothing at a cutoff is a singleton.
- **Sparse and exact:** only pairs that score above 0 are read, and the clustering never builds the full n × n
  matrix. It keeps every pair at or above the lowest cutoff, plus the weaker pairs inside each group of windows linked
  by such pairs (the averages need them). Pairs between two such groups are dropped: their average stays below every
  cutoff, so they can never join. The clustering merges, in rounds, every two groups that are each other's best match,
  which gives exactly the same families as merging one pair at a time. It was checked against scipy's average linkage
  on the full matrix (3,000 random cases and a 1,500-window set in all three similarity modes: same families,
  representatives and labels).
- **Labels:** `F1: pigC+pigG [Serratia 93%]`. The queries are those found in every window of the family (its *core*;
  the others are *variable*). The part in brackets is the most common value of `--label-by` and its share. Each family also has a
  **representative**: the window most similar to the rest of its family, drawn with a thick ring.
- **Identical windows** (removed by GATOR-GC's deduplication) are one node, sized by the number of copies. Copies still
  count in `nodes.tsv` and in the benchmark.
- **Layout:** force-directed. Each family is laid out on its own (force-directed up to 1,500 windows; bigger ones as a
  sunflower spiral with the most central windows in the middle). Then the families are placed by a force-directed
  layout in which they attract each other by their mean similarity. Related families end up side by side, and no two
  families overlap. The 1,000 largest linked families take part in that step; the rest go on rings around them. The
  page can also switch to "families in rows", which puts the largest family first.

## The interactive page (`network.html`)

The page is a single file that works offline. You can open it from the results folder or send it to someone.

- **Cutoff buttons:** switch between cutoffs. With `--truth`, the best cutoff is marked ★.
- **Colour by:** family, number of copies, any metadata column, or presence of a query.
- **Search:** find a window, genome or metadata value; press Enter to zoom to it.
- **Families:** click a family in the legend to highlight it, double-click to zoom. Hovering a node shows its window,
  family, copies, queries and metadata. Clicking a node lists its neighbours and links to its neighborhood figure.
- **Switches:** edges, edges between families, family labels, window names, singletons, size by copies.
- **Style:** node outline width and colour, the representative's ring, edge width, opacity and colour (by family, one
  colour, by similarity, or grey). **Reset style** restores the defaults.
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
| `nodes.tsv` | one row per unique window: genome, copies, identical windows, queries, family and label at every cutoff, metadata, layout x/y |
| `edges.tsv` | every pair with similarity ≥ the lowest cutoff: similarity and both directed GFS (`edges.tsv.gz`, compressed, above 5 million pairs) |
| `families_<cutoff>.tsv` | one row per family: label, size (windows and with copies), mean similarity, representative, core and variable queries, members |
| `network_<cutoff>.cyjs` | **Cytoscape**, fully annotated and already laid out (edges ≥ cutoff) |
| `gator_gc_style.xml` | Cytoscape style: family colours, node size by copies, thick border and label on representatives, edge width by similarity |
| `network_<cutoff>.graphml` | **Gephi** (or Cytoscape): the same annotations, with layout coordinates `x`, `y` |
| `benchmark.tsv` | with `--truth`: agreement with your labels at every cutoff |

### Opening it in Cytoscape

1. **File → Import → Network from File…** and choose `network_0.5.cyjs`. The network opens in the GATOR-GC layout.
2. **File → Import → Styles from File…** and choose `gator_gc_style.xml`.
3. In the **Style** panel, select **GATOR-GC**.

Every node carries `family`, `family_label`, `family_size`, `representative`, `copies`, `queries`, `core_queries`,
`color` and your metadata (`meta_<column>`). Every edge carries `similarity`, `gfs_a_focal`, `gfs_b_focal` and
`within_family`. These attributes can be used for your own mappings and filters, for example to colour by `meta_genus`
or to hide edges with `within_family = false`.

In Gephi, open `network_<cutoff>.graphml`. The positions are in the `x`/`y` attributes, and the colours are in `color`.

## Metadata (`-m` / `--network-metadata`)

A TSV or CSV file with a header. The first column holds a genome file name (with or without extension, and `.gz`/`.xz`
are ignored) or a window name. The other columns can be anything: genus, source, compound, curated family, and so on.

```
genome	genus	source	compound
GCF_000001.gbff	Serratia	soil	prodigiosin
GCF_000002	Hahella	marine	prodigiosin
```

## Checking the families against curated labels (`--truth`)

`--truth <column>` compares the families at every cutoff with a column of curated family labels. It writes
`benchmark.tsv` and shows the table in the page:

| Column | Meaning |
|---|---|
| `ARI` | adjusted Rand index: 1 = same partition as your labels, about 0 = random |
| `homogeneity` | each family holds one label |
| `completeness` | each label is in one family |
| `V_measure` | harmonic mean of the two |
| `purity` | share of windows whose family's most common label is their own |

Windows without a label are left out. Identical windows count with their copies. The cutoff with the best ARI is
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
