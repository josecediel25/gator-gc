"""gator-gc-network: build (or rebuild) the similarity network of a gator-gc results folder."""
from __future__ import annotations

import argparse
import logging
import sys
from typing import List, Optional


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="gator-gc-network", formatter_class=argparse.RawTextHelpFormatter,
        description="Build (or redo) the similarity network of a finished gator-gc run.")
    ap.add_argument("results", help="output folder of a finished gator-gc run")
    ap.add_argument("-c", "--cutoffs", type=float, nargs="+", default=[0.3, 0.5, 0.7],
                    help="family cutoffs on the average focal score (default: 0.3 0.5 0.7)")
    ap.add_argument("-s", "--similarity", choices=["mean", "min", "max"], default="mean",
                    help="pair similarity from the two focal scores: mean (default), min (stricter) or max")
    ap.add_argument("-m", "--metadata", help="TSV/CSV to annotate and colour the network (first column: genome file or window)")
    ap.add_argument("--label-by", help="metadata column added to family labels, e.g. genus")
    ap.add_argument("--truth", help="metadata column with curated families: writes benchmark.tsv (ARI, V-measure, purity)")
    ap.add_argument("--max-pairs", type=int, default=50_000_000, metavar="N",
                    help="window pairs kept in memory (default: 50M, about 5-8 GB)")
    ap.add_argument("-o", "--output", help="output folder (default: <results>/gator_network)")
    return ap


def main(argv: Optional[List[str]] = None) -> int:
    a = _parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s | %(levelname)-7s | %(message)s")
    from .workflow.network import run_network
    try:
        summary = run_network(a.results, a.cutoffs, a.similarity, a.metadata, a.label_by, a.truth, a.output,
                              max_pairs=a.max_pairs)
    except (ValueError, FileNotFoundError) as e:
        logging.getLogger("gator_gc").error("%s", e)
        return 1
    return 0 if summary is not None else 1


if __name__ == "__main__":
    sys.exit(main())
