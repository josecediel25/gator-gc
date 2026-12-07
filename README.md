# GATOR-GC
[![tests](https://github.com/josecediel25/gator-gc/actions/workflows/tests.yml/badge.svg?branch=v2)](https://github.com/josecediel25/gator-gc/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12%20%7C%203.13-blue)](https://www.python.org)
[![Paper](https://img.shields.io/badge/paper-NAR%202025-blue)](https://doi.org/10.1093/nar/gkaf606)
[![License: AGPL v3](https://img.shields.io/badge/license-AGPL--3.0-blue)](license.txt)

<img src="images/gator_gc_logo.jpg">

**Give it the genes of a cluster; it finds every matching region in your genomes and scores how similar the regions are.**
Built for gene clusters of any kind (biosynthetic, defence, metabolic) across thousands of genomes.

<img src="images/network_demo.gif" alt="The interactive GATOR-GC network: hovering a window, changing the family cutoff, node shape and a family's colour, then opening a window's neighborhood figure and hovering its genes">

*Interactive results: the gene cluster network (families at several cutoffs, colours and labels you can edit); click a
window to open its neighborhood figure, then hover a gene for its annotation and follow homology links.*

Paper: [Targeted genome mining with GATOR-GC maps the evolutionary landscape of biosynthetic diversity](https://doi.org/10.1093/nar/gkaf606) (Nucleic Acids Research, 2025). Originally developed by José Cediel-Becerra in the Chevrette Lab, University of Florida. Refactored and maintained by José Cediel-Becerra.

<details><summary>How it works</summary>

<img src="images/gator_gc_alogorithm.png">

</details>

## What's new in 2.0

- **Identical proteins are searched once.** Genome collections repeat the same proteins over and over (strains of one
  species, re-sequenced genomes, reference copies). `pre-gator-gc` groups them while indexing, and every later search reads
  each sequence once and gives its hits to all the copies: **same hits, same E-values, same windows, less work**. In 1,000
  Actinobacteria genomes, 36% of the proteins were copies: NRPS/PKS search 1.5x faster, DIAMOND database 36% smaller. The more
  redundant the collection, the bigger the saving ([why and how](docs/database.md#identical-proteins-are-searched-once)).
- **Index once:** genomes are indexed once (SQLite + DIAMOND); searches and deduplication make far fewer passes over the data.
- **Boolean window rules:** mix proteins and HMM profiles, e.g. `PF00668 and (pigC or pigG) and not(PF00109)`, with `cds(...)` for same-gene hits.
- **Resumable:** `--resume` continues long runs where they stopped; re-run with another rule without searching again.
- **Growing databases:** add genomes with `--update`, read `.gz`/`.xz` directly.
- **Gene cluster families and networks:** the focal scores become a similarity network with families at several
  cutoffs, labelled by shared genes and your metadata (e.g. `F1: pigC+pigG [Serratia 93%]`). You get an interactive,
  offline `network.html` (PNG/SVG export) and annotated files for Cytoscape and Gephi. Check the families against
  curated labels with `--truth`. Sparse and exact, tested to 300,000 windows. Re-run alone with `gator-gc-network`;
  skip with `--no-network`.
- **Interactive heatmap** of the focal scores with hover values and PNG/SVG export.
- **After a run, without re-running:** `gator-gc-genbanks` writes window GenBank files (unique or all; the run writes
  none unless `-wgbff` is given), and `gator-gc-neighborhoods` draws the windows you choose in your order, for papers
  ([follow-up commands](docs/follow-up.md)).
- **Interactive figures:** hover, zoom and filter in HTML instead of static SVG.
- **Easier to trust:** full log, `run_parameters.txt`, `--dry-run`, `--doctor`.

Databases built with 1.x must be rebuilt ([what changed](docs/migrating-from-1.x.md)). To reproduce the paper exactly, use the `v1.0.0` tag.

## Installation

**With conda / mamba:**
```bash
git clone -b v2 https://github.com/josecediel25/gator-gc.git && cd gator-gc/
conda env create -f gator-gc_env.yml        # or: mamba env create -f gator-gc_env.yml
conda activate gator-gc
pip install .
```

## Quick start

GATOR-GC runs in two steps. **1. Index your genomes once** (GenBank files, plain or `.gz`/`.xz`):

```bash
pre-gator-gc -g genomes/ -o my_database -t 16          # writes my_database/my_database.dmnd and .gatordb
```

Identical proteins are grouped on the way, so each distinct sequence is searched only once, now and in every later
`gator-gc` run ([how and why](docs/database.md#identical-proteins-are-searched-once)).

**2. Search for windows.** Simple mode: every `-rq` query must be present, `-op` queries are shown and scored:

```bash
gator-gc -rq req.faa -op opt.faa -d my_database/ -o results -t 16
```

Rule mode: put every query file under `-q` and say what a window must contain (proteins and HMM profiles can be mixed);
`-ro` lists optional queries that never define a window:

```bash
gator-gc -q queries.faa pfam_subset.hmm -rule "PF00668 and (pigC or pigG) and not(PF00109)" -ro pigH -d my_database/ -o results
```

Rules use antiSMASH-style syntax (`and`, `or`, `xor`, `not`, parentheses) plus `cds(...)`, a same-gene scope:
`cds(LANC_like and not Pkinase)` needs one gene that has a LanC-like hit and no kinase hit
(see [docs/usage.md](docs/usage.md)).

- `-n` (dry run) checks a rule and its roles in seconds before a long run.
- `--resume`: if a long run stops, repeat the same command and it continues; you can later try another rule or option on the saved search without searching again.

## Options

`gator-gc -h` lists every option, one line each. The main ones:

| Group | Options |
|---|---|
| Input | `-rq` / `-op` (simple mode), `-q` with `-rule` / `-ro` (rule mode), `-d` database, `-g` moved genome files |
| DIAMOND | `-t` threads, `-qc` cover, `-idt` identity, `-us` ultra-sensitive, `-bs` block size, `-k` max targets |
| HMM | `-e` NRPS/PKS E-value, `-he` custom HMM E-value |
| Windows | `-rd` max distance between required genes, `-we` extension, `-qo` query-overlap check |
| Deduplication | `--dedup-cutoff`, `--gfs-baseline`, `--dedup-exact`, `--dedup-batch`, `--dedup-method`, `--scoring`, `--diamond-cluster-above` ([details](docs/deduplication.md)) |
| Output | `-o`, `-cp`, `-nc`, `-nn`, `--max-neighbors`, `--max-heatmap`, `--score-tables`, `-wgbff unique\|all`, `--keep-tmp` |
| Network | `--no-network`, `--network-cutoffs`, `--network-max-pairs`, `--network-metadata`, `--network-linkage`, `--network-neighbors`, `--gfs-floor` ([details](docs/network.md)) |
| Run control | `-n` dry run, `--stop-after windows`, `--resume`, `--force`, `-v` ([resuming](docs/resume.md)) |

Anything skipped in the run can be made later from the results folder, without searching again
([follow-up commands](docs/follow-up.md)):

```bash
gator-gc-genbanks results unique                       # window GenBank files (-wgbff)
gator-gc-network results -c 0.4 0.6                    # network with other cutoffs (--no-network)
gator-gc-neighborhoods results -w 12 3 40 -n figure2   # chosen windows, in your order
gator-gc-neighborhoods results -w F1 -c 0.5            # a network family: representative, then members
```

Very large searches (a gene found in most genomes, such as an integrase) can give hundreds of thousands of distinct
windows. Above `--diamond-cluster-above` (100,000 windows of distinct protein content) the run scores windows by protein families instead of
aligning each against all, so memory and output grow with the number of windows, not its square
([how, and how it differs from 1.x](docs/scaling.md)). `--dedup-cutoff 0.95` also groups near-identical windows.

## Example

An example with the prodigiosin enzymes and ten genomes from *Streptomyces*, *Serratia*, *Pseudoalteromonas* and *Hahella* (a few minutes):

```bash
bash example/run_example.sh
# which is:
pre-gator-gc -g example/genomes/ -o output_name_gator_databases
gator-gc -rq example/proteins/req.faa -op example/proteins/opt.faa -d output_name_gator_databases/ -o results
```

## Documentation

[Installation](docs/installation.md) · [Queries and rules](docs/usage.md) · [Genome database](docs/database.md) · [Outputs](docs/outputs.md) ·
[Networks and families](docs/network.md) · [Deduplication](docs/deduplication.md) · [HMM searches](docs/hmm-search.md) · [Query overlap](docs/query-overlap.md) ·
[Resuming and re-running](docs/resume.md) · [Very large runs](docs/scaling.md) · [After a run](docs/follow-up.md) · [Migrating from 1.x](docs/migrating-from-1.x.md) · [Development](docs/development.md)

## Troubleshooting

* `gator-gc --doctor` lists missing packages and DIAMOND.
* Every run writes `gator_gc.log` (always at DEBUG level) and `run_parameters.txt`; the last line of the log says why the run ended.
* "database ... rebuild with pre-gator-gc": databases from version 1.x are not compatible; rebuild them.
* Two queries hit the same gene and windows are missing: see the query overlap warning ([docs](docs/query-overlap.md)).

## Citation

If you use GATOR-GC, please cite: Cediel-Becerra JDD, Cumsille A, Guerra S, Ding Y, de Crécy-Lagard V, Chevrette MG.
*Targeted genome mining with GATOR-GC maps the evolutionary landscape of biosynthetic diversity.* Nucleic Acids Research (2025).
[doi:10.1093/nar/gkaf606](https://doi.org/10.1093/nar/gkaf606). GitHub's "Cite this repository" button uses `CITATION.cff`.

## Authors and contact

José Cediel-Becerra and Marc Chevrette. Please open an issue for problems, or write to José at jcedielbecerra@gmail.com.
