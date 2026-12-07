"""2D layout of the network, sparse and bounded so it stays fast at any size.

Every family (at the lowest cutoff) is laid out on its own: force-directed when it has up to ``FR_MAX`` members, else a
sunflower spiral with the most central windows in the middle. Then the families are arranged either force-directed (the
``CORE_FAMILIES`` largest attract each other by their mean similarity; the rest go on rings around them) or in rows,
largest first. No two families overlap in either arrangement.
"""
from __future__ import annotations

from typing import Tuple

import numpy as np

FR_MAX = 1500
CORE_FAMILIES = 1000
GOLDEN = np.pi * (3 - np.sqrt(5))


def layouts(net, labels: np.ndarray, cutoff: float, seed: int = 7, iterations: int = 300,
            fast: bool = False) -> Tuple[np.ndarray, np.ndarray]:
    """(force-directed positions, positions in rows) of every node. ``labels``: the families at the lowest cutoff;
    ``fast``: spirals only (for runs too big to draw window by window, where only the tables use the positions)."""
    local, radius = local_layouts(net, labels, cutoff, seed, iterations, fast)
    return arrange_force(net, labels, local, radius, cutoff, seed, iterations), arrange_rows(labels, local, radius)


def _members(labels: np.ndarray):
    order = np.argsort(labels, kind="stable")
    G = int(labels.max()) + 1 if len(labels) else 0
    starts = np.searchsorted(labels[order], np.arange(G + 1))
    return order, starts, G


def local_layouts(net, labels: np.ndarray, cutoff: float, seed: int = 7, iterations: int = 300,
                  fast: bool = False) -> Tuple[np.ndarray, np.ndarray]:
    """Positions of every node relative to its family's centre (area ~ family size) and the radius of every family."""
    n = net.n
    local = np.zeros((n, 2))
    order, starts, G = _members(labels)
    radius = np.full(G, 0.6)
    e = net.strong(cutoff)
    e = e[labels[net.a[e]] == labels[net.b[e]]]
    ef = labels[net.a[e]]
    e = e[np.argsort(ef, kind="stable")]
    estart = np.searchsorted(labels[net.a[e]], np.arange(G + 1))
    centrality = np.bincount(net.a[e], weights=net.sim[e], minlength=n) + np.bincount(net.b[e], weights=net.sim[e], minlength=n)
    loc = np.zeros(n, dtype=np.int64)
    rng = np.random.default_rng(seed)
    sizes = np.diff(starts)
    for f in np.flatnonzero(sizes > 1):
        m = order[starts[f]:starts[f + 1]]
        k = len(m)
        if k <= FR_MAX and not fast:
            loc[m] = np.arange(k)
            ee = e[estart[f]:estart[f + 1]]
            w = np.zeros((k, k))
            w[loc[net.a[ee]], loc[net.b[ee]]] = net.sim[ee]
            w += w.T
            steps = iterations if k <= 300 else max(60, int(iterations * 300 / k))   # big families: fewer, costlier steps
            p = _force(w, rng, steps)
        else:
            p = np.zeros((k, 2))
            rank = np.argsort(-centrality[m], kind="stable")                         # most central in the middle
            t = np.arange(k) + 0.5
            p[rank, 0] = np.sqrt(t) * np.cos(t * GOLDEN)
            p[rank, 1] = np.sqrt(t) * np.sin(t * GOLDEN)
        p -= p.mean(axis=0)
        r = float(np.sqrt((p ** 2).sum(axis=1)).max()) or 1.0
        p *= np.sqrt(k) / r                                                            # area proportional to the size
        local[m] = p
        radius[f] = max(np.sqrt(k), 0.6)
    return local, radius


def arrange_rows(labels: np.ndarray, local: np.ndarray, radius: np.ndarray) -> np.ndarray:
    """Families in rows (shelf packing), largest first (families are numbered by size), singletons last."""
    total = float((4 * radius ** 2).sum())
    row_width = max(2 * float(radius.max(initial=0.6)), np.sqrt(total) * 1.6, 8.0)
    return local + _shelf(radius, row_width)[labels]


def _shelf(radius: np.ndarray, row_width: float, gap: float = 1.5) -> np.ndarray:
    """Centres of discs (in the given order) packed in rows of at most ``row_width``, from (0, 0) right and down."""
    centre = np.zeros((len(radius), 2))
    x = y = row_h = 0.0
    for f in range(len(radius)):
        size = 2 * radius[f]
        if x > 0 and x + size > row_width:
            x, y, row_h = 0.0, y + row_h + gap, 0.0
        centre[f] = (x + size / 2, y + size / 2)
        x += size + gap
        row_h = max(row_h, size)
    return centre


def _bbox(c: np.ndarray, radius: np.ndarray):
    return (c[:, 0] - radius).min(), (c[:, 1] - radius).min(), (c[:, 0] + radius).max(), (c[:, 1] + radius).max()


def _compact(p: np.ndarray, radius: np.ndarray, fill: float = 0.3, rounds: int = 3) -> np.ndarray:
    """Shrink the empty space between related families toward their centre, keeping their arrangement and never letting
    two overlap: while the discs fill less than ``fill`` of the picture, scale in and remove overlaps again."""
    area = float((np.pi * (1.35 * radius + 0.6) ** 2).sum())
    for _ in range(rounds):
        x0, y0, x1, y1 = _bbox(p, radius)
        box = max((x1 - x0) * (y1 - y0), 1e-9)
        if area / box >= fill:
            break
        mid = np.array([(x0 + x1) / 2, (y0 + y1) / 2])
        p = _no_overlap(mid + (p - mid) * np.sqrt(area / fill / box), radius, gap=1.2)
    return p


def arrange_force(net, labels: np.ndarray, local: np.ndarray, radius: np.ndarray, cutoff: float, seed: int = 7,
                  iterations: int = 300) -> np.ndarray:
    """Families placed by a force-directed layout of the family graph (weight = mean similarity of the pairs >= cutoff
    between two families): related families end up side by side. Only the ``CORE_FAMILIES`` largest linked families
    take part; the others are packed on rings around them, largest first."""
    G = len(radius)
    sizes = np.bincount(labels, minlength=G).astype(np.float64)
    e = net.strong(cutoff)
    fa, fb = labels[net.a[e]], labels[net.b[e]]
    cross = fa != fb
    lo, hi = np.minimum(fa[cross], fb[cross]), np.maximum(fa[cross], fb[cross])
    uk, inv = np.unique(lo * max(G, 1) + hi, return_inverse=True)
    sums = np.bincount(inv, weights=net.sim[e][cross], minlength=len(uk))
    ua, ub = uk // max(G, 1), uk % max(G, 1)
    weight = sums / (sizes[ua] * sizes[ub]) if len(uk) else np.zeros(0)
    linked = np.zeros(G, dtype=bool)
    linked[ua] = linked[ub] = True
    core = np.flatnonzero(linked)[:CORE_FAMILIES]                                # families are numbered by size
    centre = np.zeros((G, 2))
    if len(core) == 1:
        centre[core] = 0.0
    elif len(core) > 1:
        slot = np.full(G, -1)
        slot[core] = np.arange(len(core))
        both = (slot[ua] >= 0) & (slot[ub] >= 0)
        w = np.zeros((len(core), len(core)))
        w[slot[ua[both]], slot[ub[both]]] = weight[both]
        w += w.T
        centre[core] = _compact(_force_sized(w, radius[core], np.random.default_rng(seed), iterations), radius[core])
    rest = np.setdiff1d(np.arange(G), core, assume_unique=True)
    if len(rest):                         # unrelated families and singletons: a compact block beside the related ones
        if len(core):
            _, y0, x1, y1 = _bbox(centre[core], radius[core])
            height = max(y1 - y0, 8.0)
        else:
            y0 = x1 = height = 0.0
        area = float((4 * (radius[rest] + 0.75) ** 2).sum())
        width = max(2 * float(radius[rest].max()), np.sqrt(area) if not len(core) else area / max(height, 1e-9), 8.0)
        block = _shelf(radius[rest], width)
        centre[rest] = block + np.array([x1 + 3.0 if len(core) else 0.0, y0])
    return local + centre[labels]


def _rings(radius: np.ndarray, start: float, gap: float = 1.0) -> np.ndarray:
    """Discs (sorted largest first) packed on concentric rings from ``start`` outwards, never overlapping."""
    out = np.zeros((len(radius), 2))
    R = start + radius[0]
    ring_r = radius[0]
    angle = 0.0
    for i, r in enumerate(radius):
        step = 2 * np.arcsin(min(1.0, (2 * ring_r + gap) / (2 * R))) * 1.02
        if angle + step > 2 * np.pi - 1e-9 and angle > 0:
            R += ring_r + r + gap
            ring_r, angle = r, 0.0
            step = 2 * np.arcsin(min(1.0, (2 * ring_r + gap) / (2 * R))) * 1.02
        out[i] = (R * np.cos(angle), R * np.sin(angle))
        angle += step
    return out


def _force_sized(w: np.ndarray, radius: np.ndarray, rng, iterations: int) -> np.ndarray:
    """Fruchterman-Reingold for discs of the given radii: linked discs attract (by weight), all repel, then overlaps are
    removed. Unlinked discs (singletons, unrelated families) are kept on the outside by a weak pull to the centre."""
    G = len(w)
    area = float((np.pi * radius ** 2).sum())
    span = np.sqrt(area) * 1.6
    p = rng.normal(scale=span / 3, size=(G, 2))
    k = span / np.sqrt(G)
    linked = w.sum(axis=1) > 0
    t = span / 10
    for _ in range(iterations if G <= 300 else max(60, int(iterations * 300 / G))):     # many discs: fewer, costlier steps
        delta = p[:, None, :] - p[None, :, :]
        d = np.sqrt((delta ** 2).sum(-1)) + 1e-9
        rep = (k * k / d ** 2)[..., None] * delta
        att = ((w / max(w.max(), 1e-9)) * d / k * 4)[..., None] * delta
        disp = (rep - att).sum(axis=1)
        disp -= p * np.where(linked, 0.02, 0.05)[:, None] * (d.mean() / span)      # gravity keeps the picture compact
        length = np.sqrt((disp ** 2).sum(-1))[:, None] + 1e-9
        p += disp / length * np.minimum(length, t)
        t *= 0.98
    return _no_overlap(p * 1.4, radius, gap=1.2)


def _no_overlap(p: np.ndarray, radius: np.ndarray, gap: float) -> np.ndarray:
    """Place the discs largest first, each at its force-directed position or, if that overlaps a placed disc, at the
    nearest free spot around it: rings of 64 spots, 30% further each ring until one is free, then finer rings in
    between, so even when every disc starts on the same spot it takes a few dozen rings, not thousands of steps. No two discs overlap afterwards,
    and bigger discs keep more space between them (whitespace of about a third of their radii)."""
    order = np.argsort(-radius, kind="stable")
    out = p.copy()
    placed_c = np.zeros((len(p), 2))
    placed_r = np.zeros(len(p))
    ang = np.arange(64) * (2 * np.pi / 64)
    ring = np.column_stack([np.cos(ang), np.sin(ang)])
    for m, idx in enumerate(order):
        r, start = radius[idx], p[idx]
        pc, pr = placed_c[:m], placed_r[:m]
        need = 1.35 * (pr + r) + gap
        if not m or (np.sqrt(((pc - start) ** 2).sum(axis=1)) >= need).all():
            spot = start
        else:
            def free(dist):
                cand = start + dist * ring
                ok = (np.sqrt(((cand[:, None, :] - pc[None, :, :]) ** 2).sum(-1)) >= need).all(axis=1)
                return cand[int(np.argmax(ok))] if ok.any() else None
            lo = hi = max(0.3 * r, 0.3)
            spot = free(hi)
            while spot is None:                                          # coarse: 30% further each ring
                lo, hi = hi, hi * 1.3
                spot = free(hi)
            for d in np.linspace(lo, hi, 8)[1:-1]:                       # fine: the nearest free ring in between
                near = free(d)
                if near is not None:
                    spot = near
                    break
        out[idx] = spot
        placed_c[m], placed_r[m] = spot, r
    return out


def _force(w: np.ndarray, rng, iterations: int) -> np.ndarray:
    n = len(w)
    p = rng.normal(size=(n, 2))
    k = 1.0 / np.sqrt(n)
    t = 0.1
    for _ in range(iterations):
        delta = p[:, None, :] - p[None, :, :]
        d = np.sqrt((delta ** 2).sum(-1)) + 1e-9
        rep = (k * k / d ** 2)[..., None] * delta                  # repulsion between every pair
        att = (w * d / k)[..., None] * delta                        # attraction along edges, stronger when more similar
        disp = (rep - att).sum(axis=1)
        length = np.sqrt((disp ** 2).sum(-1))[:, None] + 1e-9
        p += disp / length * np.minimum(length, t)
        t *= 0.985
    return p
