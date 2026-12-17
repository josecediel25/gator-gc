# Gene cluster networks and families

At the end of every run, GATOR-GC links the unique windows by their Gator focal scores (GFS), groups them into gene
cluster families at several cutoffs, and writes an interactive page plus files for Cytoscape and Gephi
(`gator_network/`). `--no-network` skips it; `gator-gc-network` remakes it from a finished run.

```bash
gator-gc ... --network-cutoffs 0.4 0.6 --network-metadata meta.tsv
gator-gc-network results -c 0.3 0.4 0.5 0.6 -m meta.tsv --label-by genus
gator-gc-network results -m meta.tsv --truth curated_family
```

## How families are made

1. **Pair similarity** (`gator-gc-network -s`): the two focal scores of a pair (each window as focal) become one value:
   `mean` (default), `min` (stricter) or `max`.
2. **Linkage** (`--network-linkage`, `gator-gc-network -l`) turns the pair similarities into families at a cutoff *c*:

| Linkage | A family at cutoff *c* | Families |
|---|---|---|
| `average` (default) | the average similarity over all pairs of members is ≥ *c* | balanced |
| `complete` | every pair of members is ≥ *c* | tight; more singletons |
| `single` | members are joined by a chain of pairs ≥ *c* | chains can join unrelated windows |

- Families are numbered by size in unique windows (F1 is the largest). The label lists the required queries in every
  window, @rules met by only some windows with their share (up to 3), optional queries in every window in
  parentheses, MIBiG clusters (`· BGC…`) and the most common `--label-by` value with its share:
  `F1: pigC + pigG (pigH) [Serratia 93%]`, `F4: @lanthipeptide-class-i 61% / @lanthipeptide-class-ii 39% + Phage_integrase`.
- The **representative** is the window most similar to the rest of its family (thick ring).
- A node is one unique window; its size is the number of windows grouped under it by the [deduplication](deduplication.md).
- The clustering is exact and sparse: it never builds an n × n matrix.

## The page (`network.html`)

A single offline file.

- **Cutoff buttons** switch families; with `--truth`, the best cutoff is marked ★.
- **Colour by** family, grouped windows, a metadata column or a query. Coloured by a metadata column, the legend
  lists its values with their share and counts, as the family list does. **Count** switches both lists between unique
  windows (one per node) and all windows (the grouped ones included, each counted with its own row of the table).
  Click a family or search, and the metadata counts follow that selection with the whole network's share beside them;
  windows the table does not cover are listed as *no value* and left out of the percentages.
- **Arrange families:** by similarity (related families close together) or by size (in rows, largest first). The
  families are the same either way.
- **Hover** a node for its family, grouped windows, queries and metadata; **click** it for its most similar windows
  and a link to its neighborhood figure.
- **Search** a window, genome or metadata value (Enter zooms to it).
- **Style:** node size (by grouped windows, with a size legend, or all the same), shape (MIBiG reference clusters, genomes named `BGC…`, are triangles), outline, edge width,
  opacity and colour (each by similarity or all the same), edges between families on or off.
- **Colours and names:** click a legend dot to recolour a family or a metadata value, ✎ to rename a family. Edits are
  kept in the browser, shared with the heatmap of the same run, and can be exported and imported as a JSON file. The
  default colours are the Okabe-Ito colour-blind-safe set, extended with colours chosen for the same separation.
- **Export:** PNG, SVG and the node table (CSV).

## Files (`gator_network/`)

| File | Content |
|---|---|
| `nodes.tsv` | one row per unique window: genome, grouped windows, queries, family and label at every cutoff, metadata, `mibig`, layout x/y |
| `edges.tsv` | every pair ≥ the lowest cutoff, with both directed scores (`.gz` above 5 million pairs) |
| `families_<cutoff>.tsv` | one row per family: label, sizes, mean similarity, representative, core and variable queries, members |
| `network_<cutoff>.cyjs`, `gator_gc_style.xml` | Cytoscape network (laid out) and style |
| `network_<cutoff>.graphml` | Gephi |
| `benchmark.tsv` | with `--truth` |

**Cytoscape:** File → Import → Network from File (`network_0.5.cyjs`), then File → Import → Styles from File
(`gator_gc_style.xml`) and choose the **GATOR-GC** style. Nodes carry `family`, `family_label`, `representative`,
`grouped`, `queries` and `meta_<column>`; edges carry `similarity` and `within_family`.

## Scores above the query baseline (`--gfs-baseline subtract`)

Every window holds the query genes, so every pair scores something from them alone. That **query baseline** *b*
depends on window length: with one query gene in the middle it is 0.48 for a 10-gene window and 0.05 for 100. With
v1 scores, small windows look alike just for sharing the query.

| `--gfs-baseline` | Score |
|---|---|
| `v1` (default) | the Gator focal score of GATOR-GC 1.x |
| `subtract` | (GFS − *b*) / (1 − *b*): 0 = shares only the query genes, 1 = shares everything |

- *b* is the weight of the focal window's query genes that the other window also has, so each direction has its own
  *b*. A query gene missing from the other window lowers the score.
- With `subtract`, the whole run uses it: deduplication, score tables, figures, network and heatmap.
  `concatenated_gfs.csv` keeps the v1 score in a 4th column; `query_baseline.tsv` has every window's *b*.
- A score of 1.0 stays 1.0, so the default `--dedup-cutoff 1.0` groups the same windows. Below 1.0, `subtract` groups
  fewer windows than `v1` (e.g. with *b* = 0.6, 0.96 becomes 0.90).
- Network cutoffs mean something else: 0.3 is 30% of the way from sharing only the query to sharing everything.
- Try it on a finished run without redoing it: `gator-gc-network results -b subtract -o results/gator_network_subtract`.

## Metadata and curated labels (`--network-metadata`, `--truth`)

`gator-gc --network-metadata` or `gator-gc-network -m`: a TSV or CSV with a header; the first column is a genome file
name (extension optional, `.gbff.xz` and the like stripped whole) or a window name. Give a row for every genome, not
only the ones that end up as unique windows: the grouped windows are other genomes, and the page counts each with its
own row.

```
genome	genus	curated_family
GCF_000001.gbff	Serratia	prodigiosin
GCF_000009.gbff	Streptomyces	undecylprodigiosin
```

`gator-gc-network --truth <column>` compares the families at every cutoff with that column and writes `benchmark.tsv`: `ARI`,
`homogeneity`, `completeness`, `V_measure` (scikit-learn's definitions) and `purity`. Windows without a label are left
out. Compare settings by running `gator-gc-network` with each and comparing their `benchmark.tsv`.

## Large runs

- **Memory** grows with the pairs kept, not the windows. `--network-max-pairs` (default 50 million, about 5–8 GB) caps
  it: above it the weakest pairs are left out, and the log says from which cutoff the families are exact.
- **More than 20,000 unique windows:** the page and Cytoscape/Gephi files show one node per family (at the strictest
  cutoff with at most 20,000 families). `nodes.tsv` and `families_<cutoff>.tsv` always list every window.
- **Protein-family runs** ([scaling](scaling.md)) keep each window's best `--network-neighbors` above `--gfs-floor`
  (`neighbor_pairs.npz`), and families come from those pairs.
- The page draws up to 300,000 edges (above that, each node's 10 strongest); Cytoscape/Gephi files above 5 million
  edges are not written.
- If the network fails, the rest of the run is complete: fix the cause and run `gator-gc-network`.
