"""gator-gc-neighborhoods: neighborhood figures of chosen windows (or the run's own, --focal) from a finished
run."""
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
    ap.add_argument("--focal", action="store_true",
                    help="one figure per window given (a family: per member; 'all': every unique window), as the run\n"
                         "draws them: the window and its best-scoring windows, in gator_neighborhoods_plots/")
    ap.add_argument("--max-neighbors", type=int, default=None, metavar="N",
                    help="with --focal: windows drawn under each focal window (0 = all; default: the run's, 300)")
    ap.add_argument("-n", "--name", default=None, help="figure name (default: the first window's name)")
    ap.add_argument("-o", "--output", default=None,
                    help="folder for the figure (default: <results>/gator_neighborhoods_custom)")
    ap.add_argument("-t", "--threads", type=int, default=None, help="DIAMOND threads and, with --focal, figures drawn at once (default: the run's)")
    ap.add_argument("-v", action="store_true", help="verbose (DEBUG) output")
    a = ap.parse_args(argv)
    setup_logging(a.v)
    try:
        if a.focal:
            paths = focal_figures(a.results, a.windows, a.output, a.threads, a.cutoff, a.network, a.max_neighbors)
            log.info("%d neighborhood figure(s) written to %s", len(paths), os.path.dirname(paths[0]) if paths else "-")
        else:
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
            stem = lambda s: s[:-len(".gbff")] if s.endswith(".gbff") else s      # noqa: E731
            with open(comp) as fh:                          # one row per window, its own unique ones included (w = rep)
                rows = [(stem(w), stem(rep)) for w, _, rep in (line.rstrip("\n").partition("\t") for line in fh)]
            uniq = {rep for _, rep in rows if rep}
            seen = set()                                    # each window once, under its first focal window
            for w, rep in rows:
                if rep and w != rep and w not in uniq and w not in seen:
                    seen.add(w)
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


def _rankings(run, focals: List[str], unique: List[str], keep: int) -> Tuple[Dict[str, List[str]], Dict[str, Dict[str, float]]]:
    """For each focal window: the unique windows by its focal score, best first (``keep`` of them), as the run ranks
    them; windows without a score follow in window order. One pass over concatenated_gfs.csv, keeping only the best
    ``keep`` scores of each focal (with -w all the table holds a score for most pairs of unique windows)."""
    import heapq
    from itertools import islice
    from .core.config import WINDOW_EXT
    from .core.exceptions import GatorError
    path = run.cfg.concatenated_gfs
    if not os.path.exists(path):
        raise GatorError(f"{path} not found: --focal needs the run's focal scores (protein-family runs: use -w with "
                         "the windows to draw)")
    want = {f + WINDOW_EXT: f for f in focals}
    best: Dict[str, list] = {f: [] for f in focals}              # min-heaps of (score, -window number, window)
    cut = len(WINDOW_EXT)
    with open(path, newline="") as fh:
        for r in csv.reader(fh):
            f = want.get(r[0]) if r else None
            if f is not None and r[1] != r[0]:
                score, heap = float(r[2]), best[f]
                if len(heap) >= keep and score < heap[0][0]:            # most rows: below the best ``keep``
                    continue
                w = r[1][:-cut]
                item = (score, -run.number(w), w)
                if len(heap) < keep:
                    heapq.heappush(heap, item)
                elif item > heap[0]:
                    heapq.heapreplace(heap, item)
    out, scores = {}, {}
    for f in focals:
        top = list(dict.fromkeys(w for _, _, w in sorted(best[f], reverse=True)))   # by score, then window number
        scores[f] = {w: s for s, _, w in sorted(best[f])}
        seen = set(top) | {f}
        out[f] = top + list(islice((w for w in unique if w not in seen), max(0, keep - len(top))))
    return out, scores


def focal_figures(results: str, items: List[str], out_dir: Optional[str] = None, threads: Optional[int] = None,
                  cutoff: Optional[float] = None, network: Optional[str] = None,
                  max_neighbors: Optional[int] = None) -> List[str]:
    """The run's neighborhood figure for each window in ``items`` ('all' = every unique window; a family = each
    member): the window, then its best-scoring unique windows (``max_neighbors``, default the run's --max-neighbors)."""
    from .core.config import WINDOW_EXT
    from .workflow.from_results import FinishedRun

    run = FinishedRun(results, threads=threads)
    unique = run.unique()
    if any(i.lower() == "all" for i in items):
        focals = unique
    else:
        expanded, _ = expand_families(run, items, cutoff, False, network)
        focals = list(dict.fromkeys(run.resolve(expanded)))
    if max_neighbors is not None:
        run.cfg.max_neighbors = max_neighbors
    keep = run.cfg.max_neighbors if run.cfg.max_neighbors > 0 else len(unique)
    ranks, scores = _rankings(run, focals, unique, keep)
    out_dir = out_dir or run.cfg.neighborhood_plots_dir
    if len(focals) == 1:
        f = focals[0]
        return [make_figure(results, [f] + ranks[f], out_dir=out_dir, threads=threads, run=run,
                            focal={w + WINDOW_EXT: s for w, s in scores[f].items()})]
    # many figures: the windows they show are rebuilt and aligned ONCE (one DIAMOND run over all of them, E-values as in
    # the run's searches), then the figures are drawn in parallel, as the run draws them
    from .output.plotting import FigureMaker
    needed = list(dict.fromkeys(w for f in focals for w in [f] + ranks[f]))
    cfg = run.cfg
    cfg.max_neighbors = 0                                   # the lists are already cut to the run's --max-neighbors
    os.makedirs(out_dir, exist_ok=True)
    log.info("Neighborhood figures: %d figures showing %d windows; aligning their proteins once", len(focals), len(needed))
    with tempfile.TemporaryDirectory(dir=out_dir) as tmp:
        ws, links, hits = _aligned(run, needed, tmp)
        ranked = {f + WINDOW_EXT: [w + WINDOW_EXT for w in [f] + ranks[f]] for f in focals}
        own = {f + WINDOW_EXT: {w + WINDOW_EXT: s for w, s in scores[f].items()} for f in focals}
        fm = FigureMaker(cfg, ws, run.conservation(needed), links, hits, ranked, own, db_path=run.db.path)
        fm.neighborhood_dir = out_dir
        fm._run_tasks([("neigh", f) for f in ranked])                              # biggest first
    return [os.path.join(out_dir, f"{ws.info[f + WINDOW_EXT].track_name}_neighborhoods.html") for f in focals]


def _aligned(run, order: List[str], tmp: str):
    """The windows ``order`` rebuilt as in the run, and the homology links between their proteins (one DIAMOND run,
    every target reported, E-values as in the run's searches)."""
    from .data.fileio import remove_files
    from .search.homology import AllVsAllParser
    from .search.tools import Diamond
    cfg = run.cfg
    faa = os.path.join(tmp, "windows.faa")
    ws, proteome = run.rebuild(order, faa)
    links, hits = {}, {}
    if len(order) > 1:
        parser = AllVsAllParser(ws, collect_links=True)
        diamond = Diamond(cfg.threads, cfg.block_size, 0)          # 0 = report every target
        dmnd = diamond.makedb(proteome.path, os.path.join(tmp, "windows.dmnd"))
        table = os.path.join(tmp, "links.tsv")
        diamond.blastp(proteome.path, dmnd, table, cfg.query_cover, cfg.identity, columns=parser.columns,
                       dbsize=run.window_protein_residues or None)
        hom = parser.parse(table, presence=False)               # links only: no windows x windows matrices
        links, hits = hom.links, hom.hits
        remove_files([dmnd, table])
    return ws, links, hits


def make_figure(results: str, windows: List[str], name: Optional[str] = None, out_dir: Optional[str] = None,
                threads: Optional[int] = None, cutoff: Optional[float] = None, with_grouped: bool = False,
                network: Optional[str] = None, run=None, focal: Optional[Dict[str, float]] = None) -> str:
    """One figure of ``windows`` in that order. ``focal`` (the first window's focal scores): drawn as the run draws a
    unique window's figure (named after it, opening on its best neighbours)."""
    from .core.config import WINDOW_EXT
    from .core.exceptions import GatorError
    from .output.plotting import FigureMaker
    from .workflow.from_results import FinishedRun

    run = run or FinishedRun(results, threads=threads)
    windows, fam_name = expand_families(run, windows, cutoff, with_grouped, network) if focal is None else (windows, None)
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
        ws, links, hits = _aligned(run, order, tmp)          # homology links: these windows against each other only
        full = [w + WINDOW_EXT for w in order]
        scores = {full[0]: run.scores_from(order[0], set(order)) if focal is None else focal}
        fm = FigureMaker(cfg, ws, run.conservation(order), links, hits, {full[0]: full}, scores, db_path=run.db.path)
        if focal is not None:
            out = os.path.join(out_dir, f"{ws.info[full[0]].track_name}_neighborhoods.html")
            fm._render_neighborhood(full[0], out, shown=FigureMaker.SHOWN_NEIGHBORS)
        else:
            out = os.path.join(out_dir, f"{name or order[0]}.html")
            fm._render_neighborhood(full[0], out)
    return out


if __name__ == "__main__":
    sys.exit(main())
