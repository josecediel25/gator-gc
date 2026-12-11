# Contributing

Bug reports and pull requests are welcome. Please open an issue first for larger changes.

Setup, tests and code layout: [docs/development.md](docs/development.md).

* Keep the unit tests free of external programs: DIAMOND and pyhmmer calls are replaced by fakes in `tests/`.
* Behaviour that changes results needs a line in `CHANGELOG.md`; user-visible options need a line in the matching `docs/` page.
* The version lives only in `gator_gc/__init__.py`.
