"""gator-gc-network: build (or rebuild) the similarity network of a gator-gc results folder."""
from __future__ import annotations

import argparse
import logging
import sys
from typing import List, Optional


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="gator-gc-network", formatter_class=argparse.RawTextHelpFormatter,
        description="Similarity network of the unique windows of a gator-gc run, from their Gator focal scores: gene cluster\n"
                    "families at several cutoffs, labels, colours, files for Cytoscape/Gephi and an interactive network.html.\n"
                    "Runs on an existing results folder, so settings can be changed without running gator-gc again.")
    ap.add_argument("results", help="a gator-gc results folder (-o of gator-gc)")
    ap.add_argument("-c", "--cutoffs", type=float, nargs="+", default=[0.3, 0.5, 0.7],
                    help="family cutoffs: windows group while their average similarity is at least the cutoff (default: 0.3 0.5 0.7)")
    ap.add_argument("-s", "--similarity", choices=["mean", "min", "max"], default="mean",
                    help="one similarity per pair from the two Gator focal scores (each window as focal): mean (default),\n"
                         "min (both must explain each other: stricter) or max")
    ap.add_argument("-m", "--metadata", help="table to annotate and colour the network: TSV/CSV with a header, first column = genome\n"
                                             "file or window name (e.g. genome, genus, source, compound)")
    ap.add_argument("--label-by", help="metadata column added to family labels (its most common value), e.g. genus")
    ap.add_argument("--truth", help="metadata column with curated family labels: reports how well the families match them at\n"
                                    "each cutoff (adjusted Rand index, V-measure, purity) in benchmark.tsv")
    ap.add_argument("--max-pairs", type=int, default=50_000_000, metavar="N",
                    help="pairs of windows kept in memory (default 50,000,000; 100-150 bytes each at the peak, about\n"
                         "5-8 GB); beyond it the\n"
                         "weakest pairs of the largest groups are left out and the log says which families are approximate")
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
