"""gator-gc-neighborhoods: a neighborhood figure of the windows YOU choose, in YOUR order, from a finished run.

    gator-gc-neighborhoods results -w window_12 window_3 window_40 -n fig2
    gator-gc-neighborhoods results -w my_order.txt                      # one window per line, in order

The first window is the reference: the others are flipped to its orientation. Homology links between neighbouring
tracks are computed for these windows only (one small DIAMOND run, same identity/coverage as the run). Interactive HTML
like the run's neighborhood figures (hover, zoom, features table, SVG export).
"""
from __future__ import annotations

import argparse
import logging
import os
import sys
import tempfile
from typing import List, Optional

log = logging.getLogger("gator_gc")


def main(argv: Optional[List[str]] = None) -> int:
    from .core.exceptions import GatorError
    from .core.log import setup_logging

    ap = argparse.ArgumentParser(prog="gator-gc-neighborhoods", formatter_class=argparse.RawTextHelpFormatter,
                                 description="A neighborhood figure (interactive HTML) of chosen windows, in the order given,\n"
                                             "from a finished gator-gc run. The first window is the reference orientation.")
    ap.add_argument("results", help="output folder of a finished gator-gc run")
    ap.add_argument("-w", "--windows", nargs="+", required=True, metavar="W",
                    help="windows in figure order: names or numbers (window_12, 12), or a text/TSV file with one per line")
    ap.add_argument("-n", "--name", default=None, help="figure name (default: the first window's name)")
    ap.add_argument("-o", "--output", default=None,
                    help="folder for the figure (default: <results>/gator_neighborhoods_custom)")
    ap.add_argument("-t", "--threads", type=int, default=None, help="DIAMOND threads (default: the run's)")
    ap.add_argument("-v", action="store_true", help="verbose (DEBUG) output")
    a = ap.parse_args(argv)
    setup_logging(a.v)
    try:
        path = make_figure(a.results, a.windows, a.name, a.output, a.threads)
        log.info("Neighborhood figure written to %s", path)
    except (GatorError, FileNotFoundError, OSError) as e:
        log.error("%s", e)
        return 1
    return 0


def make_figure(results: str, windows: List[str], name: Optional[str] = None, out_dir: Optional[str] = None,
                threads: Optional[int] = None) -> str:
    from .core.config import WINDOW_EXT
    from .core.exceptions import GatorError
    from .data.fileio import remove_files
    from .output.plotting import FigureMaker
    from .search.homology import AllVsAllParser
    from .search.tools import Diamond
    from .workflow.from_results import FinishedRun

    run = FinishedRun(results, threads=threads)
    order = run.resolve(windows)
    if len(set(order)) != len(order):
        raise GatorError("A window is listed twice: " + ", ".join(sorted({w for w in order if order.count(w) > 1})))
    if not order:
        raise GatorError("No windows given")
    cfg = run.cfg
    cfg.max_neighbors = 0                                   # draw every window given
    out_dir = out_dir or os.path.join(cfg.output_dir, "gator_neighborhoods_custom")
    os.makedirs(out_dir, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out_dir) as tmp:
        faa = os.path.join(tmp, "windows.faa")
        ws, proteome = run.rebuild(order, faa)
        links, hits = {}, {}
        if len(order) > 1:                                  # homology links: these windows against each other only
            parser = AllVsAllParser(ws, collect_links=True)
            diamond = Diamond(cfg.threads, cfg.block_size, 0)          # 0 = report every target
            dmnd = diamond.makedb(proteome.path, os.path.join(tmp, "windows.dmnd"))
            table = os.path.join(tmp, "links.tsv")
            diamond.blastp(proteome.path, dmnd, table, cfg.query_cover, cfg.identity, columns=parser.columns,
                           dbsize=run.window_protein_residues or None)       # E-values as in the run's searches
            hom = parser.parse(table)
            links, hits = hom.links, hom.hits
            remove_files([dmnd, table])
        full = [w + WINDOW_EXT for w in order]
        scores = {full[0]: run.scores_from(order[0], set(order))}
        fm = FigureMaker(cfg, ws, run.conservation(order), links, hits, {full[0]: full}, scores, db_path=run.db.path)
        out = os.path.join(out_dir, f"{name or order[0]}.html")
        fm._render_neighborhood(full[0], out)
    return out


if __name__ == "__main__":
    sys.exit(main())
