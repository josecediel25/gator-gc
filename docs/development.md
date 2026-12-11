# Development

## Layout

```
gator_gc/
├── cli.py, pre_cli.py, *_cli.py   command-line front ends
├── core/       config, models, logging and progress bars, worker pools, --doctor
├── data/       SQLite index, genome parsing, FASTA files, figure-link store
├── search/     queries, rule language, pyhmmer, NRPS/PKS, DIAMOND, hits and windows, homology
├── analysis/   windows, focal scores, network
├── output/     tables, figures, heatmap and network pages, run report
├── workflow/   pipelines, deduplication, family scoring, checkpoints
└── flat/       bundled profiles: NRPS/PKS, antiSMASH rules (flat/antismash)
tests/          pytest suite (external programs replaced by fakes)
tools/          GIF recorders, antiSMASH data builder, benchmarks (bench_*.py)
```

`core` imports nothing else from the package; `data` and `search` import only `core`/`data`; `workflow` ties them
together; the CLIs parse arguments and call a pipeline.

## Tests

```bash
pip install -e ".[dev]"
pytest                    # needs neither DIAMOND nor genomes
ruff check gator_gc
gator-gc --doctor         # what the real pipeline still needs
```

`bash example/run_example.sh` runs the whole pipeline on real data.
GitHub Actions: `tests.yml` (Linux) on every push and pull request; `macos.yml` weekly, on `v*` tags and by hand.

## Running the pipeline step by step

```python
from gator_gc.core.config import GatorConfig
from gator_gc.workflow.pipeline import GatorPipeline

p = GatorPipeline(GatorConfig(db_dir="db/", output_dir="out/", required_faa=["queries.faa"], threads=4))
p.prepare(); p.classify_queries(); p.search_genome_database(); p.find_windows()
```

`--keep-tmp` keeps `<out>/tmp`; `-n/--dry-run` stops before the search.

## antiSMASH rules

```bash
python tools/build_antismash_data.py /path/to/antismash      # rebuilds gator_gc/flat/antismash
```

## GIFs

```bash
python tools/record_network_gif.py <results> -o images/network_demo.gif       # README
python tools/record_hover_gif.py <figure>.html -o images/hover_demo.gif       # docs/outputs.md
```

Both need `playwright` and `pillow`.
