# GATOR-GC
[![tests](https://github.com/josecediel25/gator-gc/actions/workflows/tests.yml/badge.svg?branch=v2)](https://github.com/josecediel25/gator-gc/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12%20%7C%203.13-blue)](https://www.python.org)
[![Paper](https://img.shields.io/badge/paper-NAR%202025-blue)](https://doi.org/10.1093/nar/gkaf606)
[![License: AGPL v3](https://img.shields.io/badge/license-AGPL--3.0-blue)](license.txt)

<img src="images/gator_gc_logo.jpg">

**Give it the genes of a cluster; it finds every matching region in your genomes and scores how similar the regions are.**
Built for gene clusters of any kind (biosynthetic, defence, metabolic) across thousands to millions of genomes.

<img src="images/network_demo.gif" alt="The interactive GATOR-GC network: hovering a window, changing the family cutoff, node shape and a family's colour, then opening a window's neighborhood figure and hovering its genes">

Paper: [Targeted genome mining with GATOR-GC maps the evolutionary landscape of biosynthetic diversity](https://doi.org/10.1093/nar/gkaf606) (Nucleic Acids Research, 2025). Originally developed by José Cediel-Becerra in the Chevrette Lab, University of Florida. Refactored and maintained by José Cediel-Becerra.

<details><summary>How it works</summary>

<img src="images/gator_gc_alogorithm.png">

</details>

## What's new in 2.0

- **Gene cluster networks and families** with an interactive page and Cytoscape/Gephi files ([network](docs/network.md)).
- **Identical proteins searched once:** 96.7% of the 7.6 billion proteins of AllTheBacteria are copies ([database](docs/database.md)).
- **Rules** mixing proteins, HMM profiles and antiSMASH 8 rules: `PF00589 and @lanthipeptide-class-ii` ([queries](docs/usage.md)).
- **Very large searches:** an integrase in 621,207 of 1.9 million genomes ([scaling](docs/scaling.md)).
- **Resumable runs**, and new rules on a saved search without searching again ([resume](docs/resume.md)).
- **Interactive figures and heatmap**, and commands to make outputs after a run ([after a run](docs/follow-up.md)).

1.x databases must be rebuilt ([migrating from 1.x](docs/migrating-from-1.x.md)).

## Installation

```bash
git clone -b v2 https://github.com/josecediel25/gator-gc.git && cd gator-gc/
conda env create -f gator-gc_env.yml && conda activate gator-gc
pip install .
gator-gc --doctor
```

Without conda: [installation](docs/installation.md).

## Quick start

**1. Index your genomes once** (GenBank, plain or `.gz`/`.xz`):

```bash
pre-gator-gc -g genomes/ -o my_database -t 16
```

**2. Search.** Simple mode: every `-rq` query is required, `-op` queries are shown and scored:

```bash
gator-gc -rq req.faa -op opt.faa -d my_database/ -o results -t 16
```

Rule mode: all query files under `-q`, the logic in `-rule`, optional queries in `-ro`:

```bash
gator-gc -q queries.faa Pfam-A.hmm -rule "PF00668 and (pigC or pigG) and not PF00109" -ro pigH -d my_database/ -o results
```

`-n` checks a rule in seconds; `--resume` continues a stopped run.

## Options

`gator-gc -h` lists every option. The main ones:

| Group | Options |
|---|---|
| Input | `-rq`/`-op`, `-q` with `-rule`/`-ro`, `-d`, `-g` |
| DIAMOND | `-t`, `-qc`, `-idt`, `-us`, `-bs`, `-k` |
| HMM | `-e`, `-he` |
| Windows | `-rd`, `-we`, `-qo`, `--antismash-rules` |
| Deduplication | `--dedup-cutoff`, `--gfs-baseline`, `--dedup-exact`, `--dedup-batch`, `--dedup-method`, `--scoring`, `--diamond-cluster-above` |
| Output | `-o`, `-cp`, `-nc`, `-nn`, `--max-neighbors`, `--max-heatmap`, `--score-tables`, `-wgbff`, `--keep-tmp` |
| Network | `--no-network`, `--network-cutoffs`, `--network-metadata`, `--network-linkage`, `--network-max-pairs`, `--network-neighbors`, `--gfs-floor` |
| Run control | `-n`, `--stop-after windows`, `--resume`, `--force`, `-v` |

## Example

The prodigiosin enzymes and ten genomes from *Streptomyces*, *Serratia*, *Pseudoalteromonas* and *Hahella* (a few minutes):

```bash
bash example/run_example.sh
```

## Documentation

[Installation](docs/installation.md) · [Queries and rules](docs/usage.md) · [Genome database](docs/database.md) ·
[Outputs](docs/outputs.md) · [Networks and families](docs/network.md) · [Deduplication](docs/deduplication.md) ·
[Very large runs](docs/scaling.md) · [After a run](docs/follow-up.md) · [Resuming](docs/resume.md) ·
[Query overlap](docs/query-overlap.md) · [Migrating from 1.x](docs/migrating-from-1.x.md) · [Development](docs/development.md)

## Troubleshooting

- `gator-gc --doctor` lists what is missing.
- `gator_gc.log` ends with why the run stopped; `run_parameters.txt` records the run.
- Windows missing when two queries hit the same gene: [query overlap](docs/query-overlap.md).

## Citation

If you use GATOR-GC, please cite: Cediel-Becerra JDD, Cumsille A, Guerra S, Ding Y, de Crécy-Lagard V, Chevrette MG.
*Targeted genome mining with GATOR-GC maps the evolutionary landscape of biosynthetic diversity.* Nucleic Acids Research (2025).
[doi:10.1093/nar/gkaf606](https://doi.org/10.1093/nar/gkaf606)

## Contact

José Cediel-Becerra and Marc Chevrette. Open an issue, or write to José at jcedielbecerra@gmail.com.
