# GATOR-GC: Genomic Assessment Tool for Orthologous Regions and Gene Clusters
<img src="images/gator_gc_logo.jpg">

[![tests](https://github.com/josecediel25/gator-gc/actions/workflows/tests.yml/badge.svg?branch=v2)](https://github.com/josecediel25/gator-gc/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12%20%7C%203.13-blue)](pyproject.toml)
[![Paper](https://img.shields.io/badge/paper-NAR%202025-blue)](https://doi.org/10.1093/nar/gkaf606)
[![DOI](https://img.shields.io/badge/doi-10.1093%2Fnar%2Fgkaf606-blue)](https://doi.org/10.1093/nar/gkaf606)
[![License: AGPL v3](https://img.shields.io/badge/license-AGPL--3.0-blue)](license.txt)

## Overview
<img src="images/gator_gc_alogorithm.png">

GATOR-GC is a user-friendly algorithm designed for targeted exploration of BGC and genomic islands diversity. It focuses on key biosynthetic enzymes and offers flexibility in defining the taxonomic scope of the analysis. Unlike methods relying on arbitrary cutoffs, GATOR-GC establishes BGC boundaries based on evolutionary principles and implements an enzyme-aware scoring system for assessing BGC-BGC distances, moving beyond a binary presence-absence framework. This approach enhances the tool's capability to identify and prioritize novelty, effectively mapping biosynthetic diversity into distinct groups.

Paper: [Targeted genome mining with GATOR-GC maps the evolutionary landscape of biosynthetic diversity](https://doi.org/10.1093/nar/gkaf606) (Nucleic Acids Research, 2025). Originally developed in the Chevrette Lab, University of Florida.

> **Version 2.0** keeps the method and rebuilds the engine: genomes are indexed once, searches and deduplication make far fewer
> passes over the data, long runs can be resumed, and window rules can combine proteins and HMM profiles with
> `and / or / not`. Databases built with 1.x must be rebuilt. See [what changed](docs/migrating-from-1.x.md).
> To reproduce the paper exactly, use the `v1.0.0` tag.

## Features

- **Targeted search:** find required and optional proteins in any kind of gene cluster.
- **Protein and HMM queries:** FASTA proteins and HMM profiles (for example Pfam) can be mixed; windows can be defined by a Boolean rule such as `PF00668 and (pigC or pigG) and not(PF00109)`.
- **Modular domain screening:** NRPS and PKS proteins are classified with antiSMASH HMM profiles (pyhmmer, in-process).
- **Evolution-based windows:** a window is the region spanned by the required genes (maximum distance `-rd`), extended by `-we`.
- **Dereplication:** identical windows are removed, with a record of which windows they represent. Several speed options for very large collections.
- **GATOR focal scores:** a protein-aware score compares every window with every focal window.
- **GATOR conservation and neighborhoods:** interactive figures (pan/zoom, tooltips, features table) with required/optional/other genes colour-coded and homology links between windows.
- **Built for scale:** the genome index (SQLite) is built once; add genomes later without rebuilding; read `.gz`/`.xz` genomes directly; resume interrupted builds and runs; progress bars with ETA.
- **Easy to troubleshoot:** a full log and a `run_parameters.txt` (versions, inputs, settings, results) for every run, `--dry-run`, and `--doctor` to check the installation.

## Installation

You need Python >= 3.10 and [DIAMOND](https://github.com/bbuchfink/diamond). Everything else installs with pip.

**With pip (no conda):**
```bash
pip install "git+https://github.com/chevrettelab/gator-gc.git"     # or: git clone ... && pip install .
sudo apt install diamond-aligner                                    # or download DIAMOND and put it on PATH
gator-gc --doctor                                                   # checks everything and tells you what is missing
```

**With conda / mamba:**
```bash
git clone https://github.com/chevrettelab/gator-gc.git && cd gator-gc/
conda env create -f gator-gc_env.yml        # or: mamba env create -f gator-gc_env.yml
conda activate gator-gc
pip install .
```
More options (pipx, DIAMOND outside `PATH`, development install): [docs/installation.md](docs/installation.md).

## Quick start

GATOR-GC runs in two steps. **1. Index your genomes once** (GenBank files, plain or `.gz`/`.xz`):

```bash
pre-gator-gc -g genomes/ -o my_database -t 16          # writes my_database/my_database.dmnd and .gatordb
```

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

`-n` checks a rule and its roles in seconds before you commit to a long run. Add `--resume` to long runs: if they stop, repeat
the same command and they continue; later you can try another rule or option on the saved search without searching again.

## Example

An example with the prodigiosin enzymes (required and optional proteins) and ten genomes from *Streptomyces*, *Serratia*, *Pseudoalteromonas* and *Hahella* is in `example/`:

```bash
bash example/run_example.sh
# which is:
pre-gator-gc -g example/genomes/ -o output_name_gator_databases
gator-gc -rq example/proteins/req.faa -op example/proteins/opt.faa -d output_name_gator_databases/ -o results
```

Six putative regions containing the required genes (pigC, pigG and pigI) are found, within the default maximum distance of 86 kb between them (`-rd`) and extended by 10 kb (`-we`).
The output folder `results/` contains:

| Folder / file | Content |
|---|---|
| `windows_genbanks/` | one GenBank file per window and `gator_hits.tsv` (every hit with window, coordinates, identity, coverage, E-value) |
| `presence_absence/` | per focal window: a window x gene table of presence (1) and absence (0), columns are locus tags of the focal window |
| `gator_scores/` | the same tables with each gene weighted by a normal distribution (highest 1) and summed per window, normalized by the focal window: the **GATOR focal scores** |
| `concatenated_scores/` | `concatenated_gfs.csv` with all focal scores and `clustermap_gfs.svg`, a heatmap with dendrogram |
| `deduplication_data/` | which windows are identical (`unq_comp.tsv`) and the scores used to decide |
| `gator_conservation_plots/`, `gator_conservation_tables/` | for each focal window, gene organization with transparency = conservation across windows (interactive HTML) and the numbers behind it |
| `gator_neighborhoods_plots/` | for each focal window, all windows ordered by score (most similar first), flipped to the focal orientation, with homology links (interactive HTML) |
| `gator_gc.log`, `run_parameters.txt` | the full process log and the record of the run |

<img src="example/results/concatenated_scores/clustermap_gfs.svg">

Genes in the conservation figures are coloured by role: required (purple), optional (orange), other (green); red edges mark contig edges, and transparency shows how conserved the gene is among windows. Neighborhood figures:


Version 2 writes the conservation and neighborhood figures as interactive HTML (hover a gene for its annotation, zoom, filter the table, click a link for its identity):

<img src="images/hover_demo.gif" alt="Hovering genes in an interactive GATOR-GC neighborhood figure">

Open the real files from `example/results/gator_conservation_plots/` and `example/results/gator_neighborhoods_plots/` in a browser.

## Main options

Full help: `gator-gc -h`, `pre-gator-gc -h`.

| Option | Meaning |
|---|---|
| `-rq`, `-op` | simple mode: required / optional queries (FASTA and/or HMM files) |
| `-q`, `-rule`, `-ro` | rule mode: all query files, the Boolean rule, optional queries |
| `-d`, `-o` | database directory from `pre-gator-gc`; results directory |
| `-rd`, `-we` | maximum distance between required genes (kb); window extension (kb, default 10) |
| `-qc`, `-idt`, `-us` | DIAMOND query cover (70), identity (35), ultra-sensitive search |
| `-he` | E-value for custom HMM profiles |
| `-t` | threads (default: all) |
| `--dedup-batch`, `--dedup-exact`, `--dedup-method` | deduplication speed options |
| `-cp unique\|weighted` | conservation shown in the figures |
| `-nc`, `-nn`, `-ng` | skip conservation figures / neighborhood figures / window GenBank files |
| `--max-neighbors`, `--max-heatmap` | keep figures readable on large datasets |
| `-n` | dry run: check queries, rule and roles, then stop |
| `--resume`, `--force` | continue a stopped run; redo outputs of a finished one |
| `pre-gator-gc --update`, `--merge-shards` | add genomes without rebuilding; fold the extra DIAMOND databases back |
| `--doctor`, `--version` | installation check; version |

## Documentation

[Installation](docs/installation.md) · [Queries and rules](docs/usage.md) · [Genome database](docs/database.md) · [Outputs](docs/outputs.md) ·
[Deduplication](docs/deduplication.md) · [HMM searches](docs/hmm-search.md) · [Query overlap](docs/query-overlap.md) ·
[Resuming and re-running](docs/resume.md) · [Migrating from 1.x](docs/migrating-from-1.x.md) · [Development](docs/development.md)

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

## License

[GNU AGPL-3.0](license.txt)
