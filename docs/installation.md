# Installation

GATOR-GC needs Python ≥ 3.10 and **DIAMOND** (not on PyPI). Run `gator-gc --doctor` afterwards: it checks everything
and says what is missing.

## conda / mamba

```bash
git clone -b v2 https://github.com/josecediel25/gator-gc.git && cd gator-gc/
conda env create -f gator-gc_env.yml        # includes DIAMOND and isal (faster .gz reading)
conda activate gator-gc
pip install .
gator-gc --doctor
```

## pip

```bash
pip install "git+https://github.com/josecediel25/gator-gc.git@v2"
```

Then install DIAMOND: `sudo apt install diamond-aligner`, or the binary from
[DIAMOND's releases](https://github.com/bbuchfink/diamond/releases) on your `PATH`, or set `GATOR_GC_DIAMOND` to its
path. The `fast-gzip` extra reads `.gz` genomes faster:
`pip install "gator-gc[fast-gzip] @ git+https://github.com/josecediel25/gator-gc.git@v2"`.

## Platforms

Linux and macOS. On Windows, use WSL2.
