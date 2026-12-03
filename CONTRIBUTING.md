# Contributing

Bug reports and pull requests are welcome. Please open an issue first for larger changes.

```bash
git clone https://github.com/chevrettelab/gator-gc.git && cd gator-gc
pip install -e ".[dev]"
pytest                    # no DIAMOND, genomes or network needed
ruff check gator_gc
gator-gc --doctor         # shows what the real pipeline still needs (DIAMOND, ...)
```

* Code layout and where to start: [docs/development.md](docs/development.md).
* Keep the unit tests free of external programs: DIAMOND and pyhmmer calls are replaced by fakes in `tests/`.
* Behaviour that changes results needs a line in `CHANGELOG.md`; user-visible options need a line in the matching `docs/` page.
* The version lives only in `gator_gc/__init__.py`.
