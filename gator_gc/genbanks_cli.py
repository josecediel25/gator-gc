"""gator-gc-genbanks: window GenBank files from a FINISHED gator-gc run, without running it again.

    gator-gc-genbanks results unique            # one file per unique window (after deduplication)
    gator-gc-genbanks results all               # every window
    gator-gc-genbanks results -w window_3 window_7    # just these (or -w my_windows.txt)
"""
from __future__ import annotations

import argparse
import logging
import sys
from typing import List, Optional

log = logging.getLogger("gator_gc")


def main(argv: Optional[List[str]] = None) -> int:
    from .core.exceptions import GatorError
    from .core.log import setup_logging

    ap = argparse.ArgumentParser(prog="gator-gc-genbanks", formatter_class=argparse.RawTextHelpFormatter,
                                 description="Write window GenBank files (windows_genbanks/window_N--<genome>.gbff) from a\n"
                                             "finished gator-gc run. Reads the run's database and genome files; the\n"
                                             "files are identical to gator-gc -wgbff.")
    ap.add_argument("results", help="output folder of a finished gator-gc run")
    ap.add_argument("which", nargs="?", choices=["unique", "all"], help="unique windows (after deduplication) or all")
    ap.add_argument("-w", "--windows", nargs="+", metavar="W",
                    help="only these windows: names or numbers (window_12, 12), or a text/TSV file with one per line")
    ap.add_argument("-g", nargs="+", metavar="FILE", help="genome files or folders, if they moved since the run")
    ap.add_argument("-t", "--threads", type=int, default=None, help="processes writing files (default: the run's)")
    ap.add_argument("-v", action="store_true", help="verbose (DEBUG) output")
    a = ap.parse_args(argv)
    setup_logging(a.v)
    if bool(a.which) == bool(a.windows):
        ap.error("give either 'unique' / 'all' or -w windows")
    try:
        from .analysis.windows import write_genbanks
        from .workflow.from_results import FinishedRun
        from .workflow.pipeline import remove_old_genbanks
        run = FinishedRun(a.results, genomes=a.g, threads=a.threads)
        names = run.resolve(a.windows) if a.windows else run.unique() if a.which == "unique" else run.all()
        log.info("Rebuilding %d windows from %s", len(names), run.cfg.windows_tsv)
        windows, _ = run.rebuild(names)
        if a.which:
            remove_old_genbanks(run.cfg.genbanks_dir)
        n = write_genbanks(run.cfg, run.db, windows, [w + ".gbff" for w in names])
        log.info("%d window GenBank files written to %s", n, run.cfg.genbanks_dir)
    except (GatorError, FileNotFoundError, OSError) as e:
        log.error("%s", e)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
