"""Similarity network of the unique windows from their Gator focal scores: gene cluster families at several cutoffs
(average linkage), their labels, a reduced view for very big runs, and agreement with curated labels.

Everything is sparse: only pairs that score above 0 are read, memory grows with the pairs kept (``max_pairs``), and
the families are exact average linkage at every cutoff >= the lowest one (see :func:`average_linkage`). Details and
file formats: docs/network.md.
"""
from __future__ import annotations

import csv
import logging
import os
from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .network_pairs import PAIR, PART_BYTES, PairStore, stem, window_number

log = logging.getLogger(__name__)

MAX_PAIRS = 50_000_000         # pairs held in memory; measured 100-150 bytes each at the peak (~5-8 GB); see load_results
SIMILARITY = ("mean", "min", "max")
_stem, _window_number = stem, window_number


def genome_of(window: str) -> str:
    """'window_3--GCF_0001.1_genomic' -> 'GCF_0001.1_genomic' (the genome file the window comes from)."""
    return _stem(window).split("--", 1)[1] if "--" in window else _stem(window)


@dataclass
class Network:
    windows: List[str]                                  # the nodes: unique windows (no .gbff)
    a: np.ndarray                                       # pairs (a < b, sorted): node indexes
    b: np.ndarray
    sim: np.ndarray                                     # similarity of the pair in [0, 1]
    gab: np.ndarray                                     # GFS of b with a as focal
    gba: np.ndarray                                     # GFS of a with b as focal
    copies: Dict[str, List[str]] = field(default_factory=dict)       # unique window -> the identical windows it stands for
    queries: Dict[str, Dict[str, str]] = field(default_factory=dict)  # window -> {query: 'req'|'opt'}
    meta: Dict[str, Dict[str, str]] = field(default_factory=dict)     # unique window -> metadata columns
    meta_all: Dict[str, Dict[str, str]] = field(default_factory=dict)  # every window (copies included) -> metadata columns
    exact_from: float = 0.0             # families are exact at cutoffs >= this (weaker pairs may have been left out)
    approx_windows: int = 0             # windows in groups whose weak pairs were left out to fit max_pairs
    group_of: Optional[List[List[str]]] = None          # reduced view only: every window behind each node

    @property
    def n(self) -> int:
        return len(self.windows)

    def strong(self, cutoff: float) -> np.ndarray:
        """Indexes of the pairs with similarity >= cutoff."""
        return np.flatnonzero(self.sim >= cutoff - 1e-9)

    def size(self, i: int) -> int:
        """Windows behind node i, identical copies included."""
        if self.group_of is not None:
            return len(self.group_of[i])
        return 1 + len(self.copies.get(self.windows[i], []))


def load_results(results_dir: str, similarity: str = "mean", min_cutoff: float = 0.3, max_pairs: int = MAX_PAIRS,
                 tmp_dir: Optional[str] = None, part_bytes: int = PART_BYTES) -> Network:
    """Read a gator-gc results folder: concatenated_scores/concatenated_gfs.csv (the scores), deduplication_data/unq_comp.tsv
    (identical windows) and windows_genbanks/gator_hits.tsv (which queries each window holds). ``similarity`` turns the two
    directed scores of a pair into one: their mean (default), min (both windows must explain each other) or max.

    Kept pairs: every pair >= ``min_cutoff`` and, inside each group of windows linked by such pairs, every weaker pair
    (needed for exact averages). Pairs between groups are never needed: their average stays below every cutoff. If that
    is more than ``max_pairs``, the weak pairs of the largest groups are left out (their families become approximate), and if the strong pairs alone are too many, the lowest pair kept is raised; both are
    logged and recorded in ``exact_from`` / ``approx_windows``."""
    if similarity not in SIMILARITY:
        raise ValueError(f"similarity must be one of {SIMILARITY}")
    gfs_csv = os.path.join(results_dir, "concatenated_scores", "concatenated_gfs.csv")
    if not os.path.exists(gfs_csv):
        raise FileNotFoundError(f"{gfs_csv} not found: run gator-gc first (the network needs at least two unique windows)")
    store = PairStore(gfs_csv, similarity, tmp_dir or os.path.join(results_dir, "gator_network", ".pairs_tmp"), part_bytes)
    try:
        windows = store.read()
        pairs, exact_from, approx = _select_pairs(store, len(windows), min_cutoff, max_pairs)
    finally:
        store.close()
    log.info("Network: %d unique windows, %d scores read, %d pairs kept", len(windows), store.rows, len(pairs))
    net = Network(windows, pairs["a"].astype(np.int32), pairs["b"].astype(np.int32), pairs["sim"].astype(np.float32),
                  pairs["gab"].astype(np.float32), pairs["gba"].astype(np.float32), exact_from=exact_from,
                  approx_windows=approx)
    del pairs
    index = {w: i for i, w in enumerate(windows)}
    unq = os.path.join(results_dir, "deduplication_data", "unq_comp.tsv")
    if os.path.exists(unq):
        with open(unq) as fh:
            for row in csv.reader(fh, delimiter="\t"):
                if len(row) >= 2:
                    w, rep = _stem(row[0]), _stem(row[1])
                    if w != rep and rep in index:
                        net.copies.setdefault(rep, []).append(w)
    hits = os.path.join(results_dir, "windows_genbanks", "gator_hits.tsv")
    if os.path.exists(hits):
        by_number = {w.split("--", 1)[0]: w for w in windows}
        by_number.update({c.split("--", 1)[0]: c for cs in net.copies.values() for c in cs})
        with open(hits, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                w = by_number.get(f"window_{row.get('window')}")
                if w and row.get("query_protein"):
                    net.queries.setdefault(w, {})[row["query_protein"]] = row.get("query_type", "")
    return net


def _select_pairs(store: PairStore, n: int, min_cutoff: float, max_pairs: int) -> Tuple[np.ndarray, float, int]:
    """The pairs to keep (see load_results), the lowest exact cutoff and the number of windows with approximate families."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    bins = 1000
    hist = np.zeros(bins + 1, dtype=np.int64)
    for part in store.parts():
        hist += np.bincount(np.minimum((part["sim"] * bins).astype(np.int64), bins), minlength=bins + 1)
    above = np.cumsum(hist[::-1])[::-1]                                  # above[k] ~ pairs with sim >= k / bins
    keep_from = min_cutoff
    k0 = min(int(np.floor(min_cutoff * bins + 1e-9)), bins)
    if above[k0] > max_pairs:
        k = next((k for k in range(k0 + 1, bins + 1) if above[k] <= max_pairs), bins)
        keep_from = k / bins
        log.warning("Network: about %d pairs reach %.2f, more than --max-pairs %d: only pairs >= %.3f are used, so "
                    "families at cutoffs below %.3f are approximate (raise --max-pairs if memory allows)", int(above[k0]),
                    min_cutoff, max_pairs, keep_from, keep_from)
    tol = keep_from - 1e-9
    strong = np.concatenate([p[p["sim"] >= tol] for p in store.parts()] or [np.empty(0, PAIR)])
    if n == 0:
        return strong, keep_from, 0
    graph = coo_matrix((np.ones(len(strong), np.int8), (strong["a"], strong["b"])), shape=(n, n))
    n_comp, comp = connected_components(graph, directed=False)
    weak_count = np.zeros(n_comp, dtype=np.int64)
    for p in store.parts():
        ca = comp[p["a"]]
        same = (p["sim"] < tol) & (ca == comp[p["b"]])
        weak_count += np.bincount(ca[same], minlength=n_comp)
    budget = max(0, max_pairs - len(strong))
    order = np.argsort(weak_count, kind="stable")
    fits = np.zeros(n_comp, dtype=bool)
    fits[order] = np.cumsum(weak_count[order]) <= budget
    left_out = (~fits) & (weak_count > 0)
    approx = int(left_out[comp].sum())
    if approx:
        log.warning("Network: %d windows in %d large groups have too many weak pairs for --max-pairs %d: their pairs "
                    "below %.3f are left out, so their families are approximate", approx,
                    int(left_out.sum()), max_pairs, keep_from)
    weak = []
    for p in store.parts():
        ca = comp[p["a"]]
        weak.append(p[(p["sim"] < tol) & (ca == comp[p["b"]]) & fits[ca]])
    pairs = np.concatenate([strong] + weak)
    del strong, weak
    return pairs[np.lexsort((pairs["b"], pairs["a"]))], keep_from, approx


def load_metadata(net: Network, path: str) -> List[str]:
    """Attach a metadata table (TSV or CSV with a header; first column = window name or genome file name, with or without
    extension). Every unique window and its identical copies are matched; returns the metadata column names."""
    delim = "," if path.endswith(".csv") else "\t"
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter=delim))
    if not rows:
        return []
    header, body = rows[0], rows[1:]
    cols = header[1:]

    def key(x: str) -> str:
        for ext in (".gbff", ".gbk", ".gb", ".genbank", ".gz", ".xz"):
            if x.endswith(ext):
                x = x[: -len(ext)]
        return x
    table = {key(r[0]): dict(zip(cols, r[1:])) for r in body if r}
    matched = 0
    for w in net.windows:
        for name in [w] + net.copies.get(w, []):
            hit = table.get(key(name)) or table.get(key(genome_of(name)))
            if hit is not None:
                net.meta_all[name] = hit
        own = net.meta_all.get(w) or next((net.meta_all[c] for c in net.copies.get(w, []) if c in net.meta_all), None)
        if own is not None:
            net.meta[w] = own
            matched += 1
    log.info("Metadata: %d of %d windows matched in %s", matched, net.n, os.path.basename(path))
    return cols


# ------------------------------------------------------------------------------------------------ families
MERGE = np.dtype([("u", "<i8"), ("v", "<i8"), ("avg", "<f8")])


def average_linkage(n: int, a: np.ndarray, b: np.ndarray, sim: np.ndarray, stop: float) -> np.ndarray:
    """Average-linkage merges on a sparse similarity (missing pairs = 0), down to average similarity ``stop``.

    Rounds of reciprocal nearest neighbours: every group picks the group with the highest average similarity (ties: the
    lowest id), and every two groups that pick each other merge. With average linkage such a pair stays mutual whatever
    else merges, so this is the same tree as merging one pair at a time (as scipy does), in memory proportional to the
    pairs. A group whose best average is below ``stop`` can never merge again (an average of averages below ``stop``
    stays below it), so its pairs are dropped on the way. Returns the merges (u, v, avg): windows u and v were in the two
    groups that merged. For big inputs use :func:`cluster`, which runs this per connected group."""
    ca, cb = a.astype(np.int64), b.astype(np.int64)
    w = sim.astype(np.float64)
    size = np.ones(n, dtype=np.float64)
    to = np.arange(n, dtype=np.int64)
    flag = np.zeros(n, dtype=bool)
    bv = np.full(n, -1.0)
    nb = np.full(n, n, dtype=np.int64)
    out = []
    while len(ca):
        avg = w / (size[ca] * size[cb])
        cand = avg >= stop - 1e-9
        if not cand.any():
            break
        flag[ca[cand]] = True                                           # groups that can still merge
        flag[cb[cand]] = True
        keep = flag[ca] & flag[cb]
        flag[:] = False
        if not keep.all():
            ca, cb, w, avg, cand = ca[keep], cb[keep], w[keep], avg[keep], cand[keep]
        xa, xb, xv = ca[cand], cb[cand], avg[cand]
        np.maximum.at(bv, xa, xv)                                       # best average of every group
        np.maximum.at(bv, xb, xv)
        top = xv >= bv[xa]
        np.minimum.at(nb, xa[top], xb[top])                             # ... and the lowest id reaching it
        top = xv >= bv[xb]
        np.minimum.at(nb, xb[top], xa[top])
        ids = np.unique(np.concatenate([xa, xb]))
        pick = nb[ids]
        mutual = (nb[pick] == ids) & (ids < pick)
        pu, pv = ids[mutual], pick[mutual]
        rec = np.empty(len(pu), dtype=MERGE)
        rec["u"], rec["v"], rec["avg"] = pu, pv, bv[pu]
        out.append(rec)
        bv[ids] = -1.0
        nb[ids] = n
        del xa, xb, xv, top, avg, cand
        to[pv] = pu
        size[pu] += size[pv]
        flag[pu] = True
        flag[pv] = True
        t = flag[ca] | flag[cb]
        flag[:] = False
        na, nb2, nw = to[ca[t]], to[cb[t]], w[t]
        to[pv] = pv
        diff = na != nb2
        key = np.minimum(na[diff], nb2[diff]) * n + np.maximum(na[diff], nb2[diff])
        nw = nw[diff]
        del na, nb2, diff
        uk, inv = np.unique(key, return_inverse=True)
        sums = np.bincount(inv, weights=nw, minlength=len(uk))
        del key, inv, nw
        keep = ~t
        ca = np.concatenate([ca[keep], uk // n])
        cb = np.concatenate([cb[keep], uk % n])
        w = np.concatenate([w[keep], sums])
    return np.concatenate(out) if out else np.empty(0, dtype=MERGE)


def cluster(net: "Network", stop: float, batch_pairs: int = 5_000_000) -> np.ndarray:
    """:func:`average_linkage` of the whole network, run on batches of connected groups (groups linked by pairs >=
    ``stop``), since two such groups never merge: same merges, memory set by the biggest batch, not by the network."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    n = net.n
    strong = net.strong(stop)
    graph = coo_matrix((np.ones(len(strong), np.int8), (net.a[strong], net.b[strong])), shape=(n, n))
    del strong
    k, comp = connected_components(graph, directed=False)
    del graph
    pc = comp[net.a]
    inside = pc == comp[net.b]                                           # pairs between groups never count
    order = np.flatnonzero(inside)[np.argsort(pc[inside], kind="stable")]
    counts = np.bincount(pc[inside], minlength=k)
    del pc, inside
    out = []
    start = 0
    edge = np.cumsum(counts)
    while start < len(order):
        first_comp = int(np.searchsorted(edge, start, side="right"))
        stop_at = int(np.searchsorted(edge, edge[first_comp - 1] + batch_pairs if first_comp else batch_pairs, side="right"))
        end = int(edge[max(stop_at - 1, first_comp)])
        idx = order[start:end]
        nodes, local = np.unique(np.concatenate([net.a[idx], net.b[idx]]), return_inverse=True)
        m = len(idx)
        merges = average_linkage(len(nodes), local[:m], local[m:], net.sim[idx], stop)
        merges["u"], merges["v"] = nodes[merges["u"]], nodes[merges["v"]]
        out.append(merges)
        start = end
    return np.concatenate(out) if out else np.empty(0, dtype=MERGE)


def families_at(merges: np.ndarray, n: int, cutoff: float) -> np.ndarray:
    """Family of every window at ``cutoff``: windows join while the AVERAGE similarity between two groups is >= cutoff.
    Families are numbered 0, 1, ... by size (largest first; ties by their first window)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    m = merges[merges["avg"] >= cutoff - 1e-9]
    graph = coo_matrix((np.ones(len(m), np.int8), (m["u"], m["v"])), shape=(n, n))
    k, raw = connected_components(graph, directed=False)
    sizes = np.bincount(raw, minlength=k)
    first = np.full(k, n, dtype=np.int64)
    np.minimum.at(first, raw, np.arange(n))
    order = np.lexsort((first, -sizes))
    remap = np.empty(k, dtype=np.int64)
    remap[order] = np.arange(k)
    return remap[raw]


@dataclass
class Family:
    id: int
    members: np.ndarray                 # node indexes
    representative: int                 # the medoid: highest mean similarity to the other members
    core: List[str]                     # queries in every member
    variable: List[str]                 # queries in some members
    label: str
    mean_similarity: float
    windows_with_copies: int
    unique_windows: int = 0             # unique windows (a node of the reduced view stands for several)


def describe(net: Network, labels: np.ndarray, label_by: Optional[str] = None) -> List[Family]:
    """Representative, core/variable queries and a readable label for every family."""
    n = net.n
    G = int(labels.max()) + 1 if n else 0
    la, lb = labels[net.a], labels[net.b]
    same = la == lb
    s = net.sim[same].astype(np.float64)
    row = np.bincount(net.a[same], weights=s, minlength=n) + np.bincount(net.b[same], weights=s, minlength=n)
    fam_sum = np.bincount(la[same], weights=s, minlength=G)
    order = np.lexsort((np.arange(n), -row, labels))                    # per family: most central first
    starts = np.searchsorted(labels[order], np.arange(G))
    ends = np.append(starts[1:], n)
    out: List[Family] = []
    for fid in range(G):
        idx = order[starts[fid]:ends[fid]]
        k = len(idx)
        rep = int(idx[0])
        idx = np.sort(idx)
        names = [net.windows[i] for i in idx]
        counts = Counter(q for w in names for q in net.queries.get(w, {}))
        core = sorted(q for q, c in counts.items() if c == k)
        variable = sorted(q for q, c in counts.items() if c < k)
        label = f"F{fid + 1}"
        if core:
            label += ": " + "+".join(core)
        if label_by:
            values = Counter(v for v in (net.meta.get(w, {}).get(label_by, "") for w in names) if v)
            if values:
                top, cnt = values.most_common(1)[0]
                share = cnt / k
                label += f" [{top}" + ("" if cnt == k else f" {share:.0%}") + "]"
        n_all = k + sum(len(net.copies.get(w, [])) for w in names)
        mean_sim = float(2 * fam_sum[fid] / (k * (k - 1))) if k > 1 else 1.0
        out.append(Family(fid, idx, rep, core, variable, label, round(mean_sim, 4), n_all, k))
    return out


# ------------------------------------------------------------------------------------------------ reduced view
def reduced_view(net: Network, cutoffs: Sequence[float], labels: Dict[float, np.ndarray], fams: Dict[float, List[Family]],
                 max_nodes: int) -> Tuple[Network, Dict[float, np.ndarray], Dict[float, List[Family]], float, int]:
    """For runs too big to draw window by window: one node per family at the strictest cutoff that has at most
    ``max_nodes`` families (families at lower cutoffs are unions of them, so every cutoff still works). If even the lowest
    cutoff has too many, the largest ``max_nodes`` families are kept. Node size = its windows; edges = mean similarity
    between two nodes, kept when >= the lowest cutoff. Returns the view, its labels and families per cutoff, the cutoff
    used and the number of unique windows left out."""
    low = min(cutoffs)
    level = next((c for c in sorted(cutoffs, reverse=True) if len(fams[c]) <= max_nodes), low)
    groups = fams[level][:max_nodes]
    G = len(groups)
    grp = np.full(net.n, -1, dtype=np.int64)
    for g, f in enumerate(groups):
        grp[f.members] = g
    hidden = int((grp < 0).sum())
    reps = [int(f.representative) for f in groups]
    names = [net.windows[r] for r in reps]
    group_of: List[List[str]] = []
    copies: Dict[str, List[str]] = {}
    queries: Dict[str, Dict[str, str]] = {}
    meta: Dict[str, Dict[str, str]] = {}
    for g, f in enumerate(groups):
        everyone = [w for i in f.members for w in [net.windows[i]] + net.copies.get(net.windows[i], [])]
        group_of.append(everyone)
        copies[names[g]] = [w for w in everyone if w != names[g]][:200]
        rep_q = net.queries.get(names[g], {})
        queries[names[g]] = {q: rep_q.get(q, "") for q in f.core}
        cols: Dict[str, Counter] = {}
        for i in f.members:
            w = net.windows[i]
            for k, v in net.meta.get(w, {}).items():
                if v:
                    cols.setdefault(k, Counter())[v] += 1 + len(net.copies.get(w, []))
        meta[names[g]] = {k: c.most_common(1)[0][0] for k, c in cols.items()}
    ga, gb = grp[net.a], grp[net.b]
    cross = (ga >= 0) & (gb >= 0) & (ga != gb)
    lo, hi = np.minimum(ga[cross], gb[cross]), np.maximum(ga[cross], gb[cross])
    uk, inv = np.unique(lo * max(G, 1) + hi, return_inverse=True)
    sums = np.bincount(inv, weights=net.sim[cross], minlength=len(uk))
    ua = np.array([f.unique_windows or len(f.members) for f in groups], dtype=np.float64)
    va, vb = uk // max(G, 1), uk % max(G, 1)
    mean = (sums / (ua[va] * ua[vb])).astype(np.float32) if len(uk) else np.zeros(0, np.float32)
    ok = mean >= low - 1e-9
    view = Network(names, va[ok].astype(np.int32), vb[ok].astype(np.int32), mean[ok], mean[ok], mean[ok], copies, queries,
                   meta, {}, net.exact_from, net.approx_windows, group_of)
    vlabels: Dict[float, np.ndarray] = {c: labels[c][np.array(reps, dtype=np.int64)] if G else np.zeros(0, np.int64)
                                        for c in cutoffs}
    vfams: Dict[float, List[Family]] = {}
    pos_of = {r: g for g, r in enumerate(reps)}
    for c in cutoffs:
        members: List[List[int]] = [[] for _ in fams[c]]
        for g, fid in enumerate(vlabels[c]):
            members[int(fid)].append(g)
        vfams[c] = []
        for f in fams[c]:
            m = np.array(members[f.id], dtype=np.int64)
            rep = pos_of.get(int(f.representative), int(m[0]) if len(m) else -1)
            vfams[c].append(Family(f.id, m, rep, f.core, f.variable, f.label, f.mean_similarity, f.windows_with_copies,
                                   f.unique_windows or len(f.members)))
    log.info("Network: %d unique windows are too many to draw one by one: the page and the Cytoscape/Gephi files show "
             "the %d families at cutoff %g as nodes%s", net.n, G, level,
             f" ({hidden} windows in smaller families left out of the drawing; every window is in the tables)" if hidden else "")
    return view, vlabels, vfams, level, hidden


# ------------------------------------------------------------------------------------------------ benchmark
def benchmark(pred: Sequence, truth: Sequence) -> Dict[str, float]:
    """Agreement of predicted families with curated labels (windows without a label are left out): adjusted Rand index,
    homogeneity (each family holds one label), completeness (each label sits in one family), V-measure, purity.
    Sparse contingency table, so millions of windows and families are fine."""
    truth = np.asarray(["" if t is None else str(t) for t in truth], dtype=object)
    pred = np.asarray([str(p) for p in pred], dtype=object)
    keep = truth != ""
    if keep.sum() < 2:
        return {"windows": int(keep.sum())}
    _, p = np.unique(pred[keep], return_inverse=True)
    _, t = np.unique(truth[keep], return_inverse=True)
    n = float(len(p))
    cells, nij = np.unique(p.astype(np.int64) * (t.max() + 1) + t, return_counts=True)
    ci, cj = cells // (t.max() + 1), cells % (t.max() + 1)
    a, b = np.bincount(p).astype(np.float64), np.bincount(t).astype(np.float64)
    nij = nij.astype(np.float64)
    comb = lambda x: x * (x - 1) / 2                                     # noqa: E731
    sum_ij, sum_a, sum_b = comb(nij).sum(), comb(a).sum(), comb(b).sum()
    expected = sum_a * sum_b / comb(n)
    top = (sum_a + sum_b) / 2
    ari = 1.0 if top == expected else (sum_ij - expected) / (top - expected)

    def entropy(counts):
        q = counts[counts > 0] / counts.sum()
        return float(-(q * np.log(q)).sum())
    h_t, h_p = entropy(b), entropy(a)
    h_t_given_p = float(-(nij / n * np.log(nij / a[ci])).sum())
    h_p_given_t = float(-(nij / n * np.log(nij / b[cj])).sum())
    hom = 1.0 if h_t == 0 else 1 - h_t_given_p / h_t
    com = 1.0 if h_p == 0 else 1 - h_p_given_t / h_p
    v = 0.0 if hom + com == 0 else 2 * hom * com / (hom + com)
    top_cell = np.zeros(len(a))
    np.maximum.at(top_cell, ci, nij)
    purity = float(top_cell.sum() / n)
    return {"windows": int(n), "families": len(a), "labels": len(b), "ARI": round(float(ari), 4),
            "homogeneity": round(hom, 4), "completeness": round(com, 4), "V_measure": round(v, 4), "purity": round(purity, 4)}
