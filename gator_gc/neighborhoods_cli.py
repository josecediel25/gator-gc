"""gator-gc-neighborhoods: a neighborhood figure of the windows YOU choose, in YOUR order, from a finished run.

    gator-gc-neighborhoods results -w window_12 window_3 window_40 -n fig2
    gator-gc-neighborhoods results -w my_order.txt                      # one window per line, in order
    gator-gc-neighborhoods results -w F1 -c 0.5                         # a network family: representative, then members
    gator-gc-neighborhoods results -w F1 --with-grouped                 # ... and the windows grouped under each member

The first window is the reference: the others are flipped to its orientation. Homology links between neighbouring
tracks are computed for these windows only (one small DIAMOND run, same identity/coverage as the run). Interactive HTML
like the run's neighborhood figures (hover, zoom, features table, SVG export).
"""
from __future__ import annotations

import argparse
import csv
import logging
import os
import re
import sys
import tempfile
from typing import Dict, List, Optional, Tuple

log = logging.getLogger("gator_gc")


def main(argv: Optional[List[str]] = None) -> int:
    from .core.exceptions import GatorError
    from .core.log import setup_logging

    ap = argparse.ArgumentParser(prog="gator-gc-neighborhoods", formatter_class=argparse.RawTextHelpFormatter,
                                 description="A neighborhood figure (interactive HTML) of chosen windows, in the order given,\n"
                                             "from a finished gator-gc run. The first window is the reference orientation.")
    ap.add_argument("results", help="output folder of a finished gator-gc run")
    ap.add_argument("-w", "--windows", nargs="+", required=True, metavar="W",
                    help="windows in figure order: names or numbers (window_12, 12), a text/TSV file with one per line,\n"
                         "or a network family (F1): its representative, then its members by focal score")
    ap.add_argument("-c", "--cutoff", type=float, default=None,
                    help="network cutoff of the families in -w (default: 0.5 if the network has it)")
    ap.add_argument("--with-grouped", action="store_true",
                    help="with a family: also draw the windows grouped under each member, after it")
    ap.add_argument("--network", default=None, metavar="DIR",
                    help="network folder the families come from (default: <results>/gator_network)")
    ap.add_argument("-n", "--name", default=None, help="figure name (default: the first window's name)")
    ap.add_argument("-o", "--output", default=None,
                    help="folder for the figure (default: <results>/gator_neighborhoods_custom)")
    ap.add_argument("-t", "--threads", type=int, default=None, help="DIAMOND threads (default: the run's)")
    ap.add_argument("-v", action="store_true", help="verbose (DEBUG) output")
    a = ap.parse_args(argv)
    setup_logging(a.v)
    try:
        path = make_figure(a.results, a.windows, a.name, a.output, a.threads, a.cutoff, a.with_grouped, a.network)
        log.info("Neighborhood figure written to %s", path)
    except (GatorError, FileNotFoundError, OSError) as e:
        log.error("%s", e)
        return 1
    return 0


FAMILY = re.compile(r"^F(\d+)$", re.I)


def _families_file(results: str, network: Optional[str], cutoff: Optional[float]) -> Tuple[str, float]:
    """families_<cutoff>.tsv of the network: the cutoff given, else 0.5, else the only one."""
    from .core.exceptions import GatorError
    folder = network or os.path.join(results, "gator_network")
    have = {}
    for f in (os.listdir(folder) if os.path.isdir(folder) else []):
        m = re.match(r"^families_([0-9.]+)\.tsv$", f)
        if m:
            have[round(float(m.group(1)), 4)] = os.path.join(folder, f)
    if not have:
        raise GatorError(f"No families_<cutoff>.tsv in {folder}: run gator-gc-network {results} first, or give --network")
    listed = ", ".join(f"{c:g}" for c in sorted(have))
    if cutoff is not None:
        if round(cutoff, 4) not in have:
            raise GatorError(f"The network in {folder} has no families at cutoff {cutoff:g} (it has {listed})")
        return have[round(cutoff, 4)], cutoff
    c = 0.5 if 0.5 in have else min(have) if len(have) == 1 else None
    if c is None:
        raise GatorError(f"Which network cutoff? Give -c ({listed})")
    if len(have) > 1:
        log.info("Families at cutoff %g (-c to choose: %s)", c, listed)
    return have[c], c


def expand_families(run, items: List[str], cutoff: Optional[float] = None, with_grouped: bool = False,
                    network: Optional[str] = None) -> Tuple[List[str], Optional[str]]:
    """Replace each family id (F1) in ``items`` by its representative and then its members, ordered by their focal score
    from the representative (best first; the members file's order where there is no score); with ``with_grouped``,
    each member is followed by the windows grouped under it. Returns (items, a default figure name or None)."""
    from .core.exceptions import GatorError
    if not any(FAMILY.match(i) for i in items):
        return items, None
    path, c = _families_file(run.results, network, cutoff)
    fams = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            fams[r["family"].upper()] = r
    grouped: Dict[str, List[str]] = {}
    if with_grouped:
        comp = os.path.join(run.cfg.dedup_dir, "unq_comp.tsv")
        if os.path.exists(comp):
            with open(comp) as fh:
                stem = lambda s: s[:-len(".gbff")] if s.endswith(".gbff") else s      # noqa: E731
                for line in fh:                             # one row per window, its own unique ones included (w = rep)
                    w, _, rep = line.rstrip("\n").partition("\t")
                    w, rep = stem(w), stem(rep)
                    if rep and w != rep:
                        grouped.setdefault(rep, []).append(w)
    out, names = [], []
    for item in items:
        if not FAMILY.match(item):
            out.append(item)
            continue
        r = fams.get(item.upper())
        if r is None:
            raise GatorError(f"No family {item} at cutoff {c:g} (the network has F1 to F{len(fams)})")
        rep, members = r["representative"], [m for m in r["members"].split(",") if m]
        score = run.scores_from(rep, set(members))
        rest = sorted((m for m in members if m != rep), key=lambda m: (-score.get(m + ".gbff", -1.0), members.index(m)))
        for w in [rep] + rest:
            out.append(w)
            out += sorted(grouped.get(w, []), key=run.number)
        names.append(f"{r['family']}_{c:g}")
        log.info("Family %s at cutoff %g (%s): %d unique windows%s, representative %s", r["family"], c, r["label"],
                 len(members), f" + {sum(len(grouped.get(w, [])) for w in members)} grouped" if with_grouped else "", rep)
    return out, "_".join(names) if len(names) == 1 and len(items) == 1 else None


def make_figure(results: str, windows: List[str], name: Optional[str] = None, out_dir: Optional[str] = None,
                threads: Optional[int] = None, cutoff: Optional[float] = None, with_grouped: bool = False,
                network: Optional[str] = None) -> str:
    from .core.config import WINDOW_EXT
    from .core.exceptions import GatorError
    from .data.fileio import remove_files
    from .output.plotting import FigureMaker
    from .search.homology import AllVsAllParser
    from .search.tools import Diamond
    from .workflow.from_results import FinishedRun

    run = FinishedRun(results, threads=threads)
    windows, fam_name = expand_families(run, windows, cutoff, with_grouped, network)
    name = name or fam_name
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
