# Installation

GATOR-GC needs Python >= 3.10, a handful of Python packages, and the **DIAMOND** aligner. Everything except DIAMOND installs
with pip; DIAMOND is a separate program (it is not on PyPI). Run `gator-gc --doctor` after installing: it checks every piece
and tells you what is missing.

## Option 1 - pip only (no conda)

```bash
python -m venv gator-env && source gator-env/bin/activate     # optional but recommended
pip install gator-gc                                          # from PyPI, once published
# or straight from GitHub:
pip install "git+https://github.com/chevrettelab/gator-gc.git"
# or from a clone:
git clone https://github.com/chevrettelab/gator-gc.git && cd gator-gc && pip install .

# DIAMOND (pick one)
sudo apt install diamond-aligner                              # Debian/Ubuntu
# or download the static binary from https://github.com/bbuchfink/diamond/releases and put it on PATH
# or: export GATOR_GC_DIAMOND=/path/to/diamond                # when it is not on PATH

gator-gc --doctor
```

`pipx install gator-gc` also works and keeps the commands available without activating an environment.
Optional: `pip install "gator-gc[fast-gzip]"` makes reading `.gz` genomes several times faster.

## Option 2 - conda / mamba (as before)

```bash
git clone https://github.com/chevrettelab/gator-gc.git
cd gator-gc/
conda env create -f gator-gc_env.yml        # or: mamba env create -f gator-gc_env.yml
conda activate gator-gc
pip install .
gator-gc --doctor
```

The environment file installs Python, the scientific stack and DIAMOND (from bioconda); `pip install .` adds GATOR-GC.

## Developing

```bash
pip install -e ".[dev]"      # editable install + pytest + ruff
pytest                       # unit tests (no DIAMOND or genomes needed)
ruff check gator_gc
```

## Where DIAMOND is looked up

1. the `GATOR_GC_DIAMOND` environment variable (path to the executable), then
2. `diamond` on `PATH`.

`gator-gc --doctor` prints the one it found and its version.

## Platforms

Linux and macOS. Parallel steps use `fork` on Linux and `spawn` on macOS. Windows is not tested (DIAMOND and `fork`-based
parallelism are the obstacles); WSL2 works.
