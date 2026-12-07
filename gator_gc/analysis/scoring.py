"""Gator Focal Scores (GFS) and per-locus conservation percentages."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Optional, Set

import numpy as np

from ..core.models import PresenceAbsence


@dataclass
class FocalScore:
    weighted: np.ndarray        # (loci, windows) presence * positional weight
    sums: np.ndarray            # (windows,)
    gfs: np.ndarray             # (windows,) sums / max(sums)  -> 1.0 == fully conserved
    v1: Optional[np.ndarray] = None   # with --gfs-baseline subtract: the v1 scores (gfs then holds the rescaled ones)


class FocalScorer:
    """Positional weighting: each required/optional focal locus contributes a Gaussian bump
    (sd = 7.5% of the locus count) centred on its own position; where bumps overlap the maximum
    is used, so loci near a required/optional gene count more than loci far away from any.

    Identical to the previous ``norm.pdf(...)/max`` implementation, vectorised (no scipy.stats,
    no per-locus Python loop, no O(#loci_in_run) scan of all hits per window).
    """

    def __init__(self, req_opt_loci: Set[str]) -> None:
        self.req_opt_loci = req_opt_loci

    def weights(self, loci) -> Optional[np.ndarray]:
        """Positional weight of every locus (None if none is a required/optional locus)."""
        n = len(loci)
        focal_pos = np.array([i + 1 for i, l in enumerate(loci) if l in self.req_opt_loci], dtype=float)
        if n == 0 or focal_pos.size == 0:
            return None
        sd = ((n + 1) * 15) / 200
        x = np.arange(1, n + 1, dtype=float)
        return np.exp(-0.5 * ((x[None, :] - focal_pos[:, None]) / sd) ** 2).max(axis=0)

    def score(self, pa: PresenceAbsence) -> Optional[FocalScore]:
        n = len(pa.loci)
        focal_pos = np.array([i + 1 for i, l in enumerate(pa.loci) if l in self.req_opt_loci], dtype=float)
        if n == 0 or focal_pos.size == 0:
            return None
        sd = ((n + 1) * 15) / 200
        x = np.arange(1, n + 1, dtype=float)
        weights = np.exp(-0.5 * ((x[None, :] - focal_pos[:, None]) / sd) ** 2).max(axis=0)
        weighted = pa.matrix * weights[:, None]
        sums = weighted.sum(axis=0)
        peak = sums.max()
        gfs = sums / peak if peak != 0 else np.zeros_like(sums)
        return FocalScore(weighted, sums, gfs)


def shared_query_baseline(scorer: "FocalScorer", pa: PresenceAbsence, score: FocalScore) -> np.ndarray:
    """For every window: the part of its focal score that comes from the focal's query genes it also has (the pairwise
    baseline of --gfs-baseline subtract). Query genes every window has count as the shared minimum; a query gene the
    window lacks (an optional query, or the other side of an 'or' in the rule) is not part of it, so its absence lowers
    the rescaled score instead of erasing it."""
    q = np.array([l in scorer.req_opt_loci for l in pa.loci])
    peak = score.sums.max()
    if peak == 0 or not q.any():
        return np.zeros_like(score.gfs)
    return score.weighted[q].sum(axis=0) / peak


def query_baseline(scorer: "FocalScorer", loci) -> Optional[float]:
    """The focal score a window gets from sharing ALL of the focal's required/optional (query) genes and nothing else:
    their share of the focal's positional weight (the per-window baseline; runs scored with --gfs-baseline subtract use
    the pairwise one, :func:`shared_query_baseline`). It depends on the window's length (0.48 for 10 genes, 0.05 for 100 with one query gene
    in the middle), which is what --gfs-baseline subtract removes."""
    w = scorer.weights(loci)
    if w is None:
        return None
    q = np.array([l in scorer.req_opt_loci for l in loci])
    return float(w[q].sum() / w.sum())


def above_baseline(g: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Scores rescaled so the query baseline is 0 and a full match is 1: (g - b) / (1 - b), clipped to [0, 1]. A window
    made only of query genes (b = 1) has nothing to compare beyond them: 1 if matched in full, else 0."""
    g, b = np.asarray(g, dtype=np.float64), np.asarray(b, dtype=np.float64)
    room = 1 - b
    out = np.where(room > 1e-9, (g - b) / np.where(room > 1e-9, room, 1), (g >= 1 - 1e-9).astype(float))
    return np.clip(out, 0.0, 1.0)


def conservation_measures(pa: PresenceAbsence, cols: np.ndarray, weights: np.ndarray):
    """Conservation of every locus of a focal window among the unique windows ``cols``.

    unique:   share of the compared unique windows that contain the locus (each distinct window counts once);
    weighted: the same, but each unique window counts once per window it represents (``weights``), i.e. the share of
              ALL windows, assuming windows removed as duplicates have their representative's content.
    Compared windows = those that share at least one locus with the focal window. Returns
    (unique, weighted, n_unique_windows, n_all_windows); empty dicts if nothing is shared.
    """
    m = pa.matrix[:, cols]
    valid = m.any(axis=0)
    if not valid.any():
        return {}, {}, 0, 0
    m, w = m[:, valid], weights[valid]
    unique = dict(zip(pa.loci, m.mean(axis=1).tolist()))
    weighted = dict(zip(pa.loci, ((m @ w) / w.sum()).tolist()))
    return unique, weighted, int(valid.sum()), int(round(w.sum()))


def conservation_percentages(pa: PresenceAbsence) -> Dict[str, float]:
    """Fraction of windows (that share at least one locus with the focal) containing each locus."""
    valid = pa.matrix.any(axis=0)
    if not valid.any():
        return {}
    pct = pa.matrix[:, valid].mean(axis=1)
    return dict(zip(pa.loci, pct.tolist()))
