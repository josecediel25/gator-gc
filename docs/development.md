# Development guide

## Layout

```
gator_gc/
├── cli.py, pre_cli.py, __main__.py   command-line front ends (gator-gc, pre-gator-gc, python -m gator_gc)
├── core/        config.py (GatorConfig + derived paths) · models.py (dataclasses) · exceptions.py · log.py (logging,
│                progress bars, "how the run ended") · procs.py (worker pools that survive Ctrl-C) · doctor.py (--doctor, DIAMOND lookup)
├── data/        gatordb.py (SQLite index) · indexing.py (parse a genome once) · genomefile.py (read/decompress GenBank)
│                · fileio.py (FASTA with byte-offset index, safe writes)
├── search/      queries.py (QuerySet) · rules.py (rule language) · hmm_search.py (pyhmmer + cache) · modular.py (NRPS/PKS)
│                · tools.py (DIAMOND wrapper + progress) · hits.py (group hits, find windows) · overlaps.py · homology.py
├── analysis/    windows.py (build windows, write GenBank in parallel) · scoring.py (GATOR focal scores)
├── output/      tables.py · plotting.py (HTML figures, heatmap) · report.py (run_parameters.txt)
├── workflow/    pipeline.py (GatorPipeline) · pre_pipeline.py (PreGatorPipeline) · dedup.py · checkpoint.py (--resume)
└── flat/        bundled modular_domains.hmmdb (antiSMASH NRPS/PKS profiles)
tests/           pytest suite (no external programs needed): test_rules, test_windows, test_scoring_dedup, test_database, test_hmm_search,
                 test_resume, test_logging, test_figures; shared builders in helpers.py, importable fakes in fakes.py
docs/            user documentation
example/         small inputs for a first run
```

Rule of thumb: `core` imports nothing else from the package; `data` and `search` import only `core`/`data`; `analysis` and
`output` build on those; `workflow` ties everything together; the CLIs only parse arguments and call a pipeline.

## Troubleshooting a run from Python

Every stage stores its result on the pipeline object, so you can run the pipeline step by step and inspect it:

```python
from gator_gc.core.config import GatorConfig
from gator_gc.workflow.pipeline import GatorPipeline

cfg = GatorConfig(db_dir="db/", output_dir="out/", required_faa=["queries.faa"], threads=4)
p = GatorPipeline(cfg)
p.prepare(); p.classify_queries(); p.search_genome_database(); p.find_windows()
p.queries, p.final_windows        # inspect
```

`-v` shows DEBUG messages on the console (the log file always has them); `--keep-tmp` keeps `<out>/tmp` (merged queries,
DIAMOND tables, all-vs-all FASTA); `-n/--dry-run` stops before the genome search.

## Tests

```bash
pip install -e ".[dev]"
pytest
```

The suite needs neither DIAMOND, Biopython nor pyhmmer: external calls are replaced by fakes (a fake `diamond` script,
patched search functions). It covers the rule language, window finding, scoring (against the original scipy formula),
deduplication loops, the SQLite index, resume/checkpoints, progress bars, logging, packaging and the CLI.

What the unit tests **cannot** prove, and should be checked on a small real dataset before a release:

* Biopython parsing of real GenBank files (`index_genome`, `translate_cds`, the window `.gbff` writer),
* pyhmmer E-values and `hit.reported` semantics, DIAMOND `--outfmt 6 <columns>` / `--dbsize` / stdin `makedb`,
* the real HTML written by `pygenomeviz`.

The `example/` folder is the integration test: run it with `example/run_example.sh` and compare `gator_hits.tsv`,
`concatenated_gfs.csv` (and, with `--score-tables`, `deduplication_gfs.csv`) with the previous release.

## Releasing

1. Update `gator_gc/__version__` and `CHANGELOG.md`.
2. `pytest && ruff check gator_gc && python -m build`.
3. Tag `vX.Y.Z`, push the tag, publish to PyPI (`twine upload dist/*`).

Checkpoints pickle internal objects and are keyed to a hash of the package's source, so a new release never resumes a run
started by an older one (it starts over and says so).

## README GIF and macOS CI

`tools/record_hover_gif.py` records the hover GIF of a result figure (`python tools/record_hover_gif.py <figure>.html -o images/hover_demo.gif`, used in `docs/outputs.md`), and `tools/record_network_gif.py` the README's network GIF (`python tools/record_network_gif.py <results> -o images/network_demo.gif`: hover, cutoff, node shape, a family's colour, then a node's neighborhood figure). Both need `playwright` and `pillow`.
`tests.yml` (Linux, the badge) runs on every push; `macos.yml` runs on tags, weekly and by hand, because GitHub's macOS runners are often unavailable.
