"""Builds the network outputs of a gator-gc results folder (used at the end of a run and by gator-gc-network)."""
from __future__ import annotations

import logging
import os
from typing import Dict, List, Optional, Sequence

from ..analysis.network import (MAX_PAIRS, benchmark, cluster, describe, families_at, load_metadata, load_results,
                                reduced_view)
from ..analysis.network_layout import layouts
from ..output.network_files import write_benchmark, write_cyjs, write_cytoscape_style, write_graphml, write_tables
from ..output.network_html import family_colors, write_html

log = logging.getLogger(__name__)
DEFAULT_CUTOFFS = (0.3, 0.5, 0.7)
PAGE_NODES = 20_000             # above this many unique windows, the page and the Cytoscape/Gephi files show families
FILE_EDGES = 5_000_000          # Cytoscape/Gephi files with more edges than this are not written (they would not open)


def run_network(results_dir: str, cutoffs: Sequence[float] = DEFAULT_CUTOFFS, similarity: str = "mean",
                metadata: Optional[str] = None, label_by: Optional[str] = None, truth: Optional[str] = None,
                out_dir: Optional[str] = None, max_pairs: int = MAX_PAIRS, page_nodes: int = PAGE_NODES,
                linkage: str = "average", baseline: Optional[str] = None) -> Optional[Dict]:
    """Network files and the interactive page in ``out_dir`` (default ``<results>/gator_network``). Returns a summary, or
    None when there are fewer than two unique windows."""
    cutoffs = sorted({round(float(c), 4) for c in cutoffs})
    if not cutoffs or any(not 0 < c <= 1 for c in cutoffs):
        raise ValueError("network cutoffs must be between 0 (excluded) and 1")
    out_dir = out_dir or os.path.join(results_dir, "gator_network")
    os.makedirs(out_dir, exist_ok=True)
    low = cutoffs[0]
    net = load_results(results_dir, similarity, low, max_pairs, tmp_dir=os.path.join(out_dir, ".pairs_tmp"),
                       baseline=baseline)
    if net.n < 2:
        log.info("Network: fewer than two unique windows, nothing to draw")
        return None
    meta_cols = load_metadata(net, metadata) if metadata else []
    for col, what in ((label_by, "--label-by"), (truth, "--truth")):
        if col and col not in meta_cols:
            raise ValueError(f"{what} {col!r} is not a column of the metadata table ({', '.join(meta_cols) or 'no metadata given'})")

    merges = cluster(net, low, method=linkage)
    net.linkage = linkage
    labels = {c: families_at(merges, net.n, c) for c in cutoffs}
    fams = {c: describe(net, labels[c], label_by) for c in cutoffs}
    colors = {c: family_colors(fams[c]) for c in cutoffs}
    big = net.n > page_nodes
    pos, packed = layouts(net, labels[low], low, fast=big)

    bench_rows: List[Dict] = []
    best = None
    if truth:
        for c in cutoffs:
            pred, gold = [], []
            for i, w in enumerate(net.windows):
                for name in [w] + net.copies.get(w, []):            # every window counts, copies included
                    pred.append(int(labels[c][i]))
                    gold.append(net.meta_all.get(name, net.meta.get(w, {})).get(truth, ""))
            bench_rows.append({"cutoff": c, **benchmark(pred, gold)})
        best = write_benchmark(bench_rows, os.path.join(out_dir, "benchmark.tsv"))
        for r in bench_rows:
            r["best"] = r["cutoff"] == best
            log.info("Network benchmark at %g: ARI %s, V-measure %s, purity %s (%s windows, %s families, %s labels)", r["cutoff"],
                     r.get("ARI"), r.get("V_measure"), r.get("purity"), r.get("windows"), r.get("families"), r.get("labels"))
        if best is not None:
            log.info("Network: best agreement with %r at cutoff %g", truth, best)

    write_tables(net, cutoffs, labels, fams, pos, meta_cols, out_dir)
    view_note = None
    if big:                                       # too many windows to draw one by one: one node per family
        d_net, d_labels, d_fams, level, hidden = reduced_view(net, cutoffs, labels, fams, page_nodes)
        d_pos, d_packed = layouts(d_net, d_labels[low], low)
        view_note = {"level": level, "groups": d_net.n, "windows": net.n, "hidden": hidden}
    else:
        d_net, d_labels, d_fams, d_pos, d_packed = net, labels, fams, pos, packed
    for c in cutoffs:
        n_edges = len(d_net.strong(c))
        if n_edges > FILE_EDGES:
            log.warning("Network: %d edges at cutoff %g: network_%g.cyjs/.graphml not written (too big for Cytoscape or "
                        "Gephi); use a higher cutoff or edges.tsv", n_edges, c, c)
            continue
        write_graphml(d_net, c, d_labels[c], d_fams[c], colors[c], d_pos, meta_cols,
                      os.path.join(out_dir, f"network_{c:g}.graphml"))
        write_cyjs(d_net, c, d_labels[c], d_fams[c], colors[c], d_pos, meta_cols, os.path.join(out_dir, f"network_{c:g}.cyjs"))
    write_cytoscape_style(os.path.join(out_dir, "gator_gc_style.xml"))
    # every window links to where its neighborhood figure is (or will be: -nn, or more than 1,000 unique windows, and
    # gator-gc-neighborhoods --focal later), so figures made after the run open without rebuilding the page
    figures = os.path.join(results_dir, "gator_neighborhoods_plots")
    have = set(os.listdir(figures)) if os.path.isdir(figures) else set()
    links = {} if view_note else {
        w: (os.path.relpath(os.path.join(figures, f"{w}_neighborhoods.html"), out_dir), f"{w}_neighborhoods.html" in have)
        for w in d_net.windows}
    title = f"GATOR-GC network: {os.path.basename(os.path.abspath(results_dir))}"
    write_html(d_net, cutoffs, d_labels, d_fams, colors, d_pos, meta_cols, os.path.join(out_dir, "network.html"), title,
               links, bench_rows, best, d_packed, view_note, results_dir=results_dir)
    summary = {"windows": net.n, "out_dir": out_dir, "best": best, "pairs": len(net.sim), "exact_from": net.exact_from,
               "approx_windows": net.approx_windows, "view": view_note,
               "families": {c: sum(1 for f in fams[c] if len(f.members) > 1) for c in cutoffs},
               "singletons": {c: sum(1 for f in fams[c] if len(f.members) == 1) for c in cutoffs}}
    log.info("Network (%s linkage): %d unique windows; families (singletons) at %s; open %s", linkage, net.n,
             ", ".join(f"{c:g}: {summary['families'][c]} ({summary['singletons'][c]})" for c in cutoffs),
             os.path.join(out_dir, "network.html"))
    return summary
