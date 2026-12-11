"""Gator Focal Scores (GFS) and per-locus conservation percentages."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Set

import numpy as np

from ..core.models import PresenceAbsence


@dataclass
class FocalScore:
    weighted: Optional[np.ndarray]   # (loci, windows) presence * positional weight (None when scored from marks)
    sums: np.ndarray            # (windows,)
    gfs: np.ndarray             # (windows,) sums / max(sums)  -> 1.0 == fully conserved
    v1: Optional[np.ndarray] = None   # with --gfs-baseline subtract: the v1 scores (gfs then holds the rescaled ones)
    query_sums: Optional[np.ndarray] = None   # (windows,) the part of ``sums`` from the focal's query genes


class FocalScorer:
    """Positional weighting: each required/optional focal locus contributes a Gaussian bump (sd = 7.5% of the locus
    count) centred on its own position; where bumps overlap the maximum is used."""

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

    def _is_query(self, loci) -> np.ndarray:
        return np.array([l in self.req_opt_loci for l in loci], dtype=bool)

    def score(self, pa: PresenceAbsence) -> Optional[FocalScore]:
        weights = self.weights(pa.loci)
        if weights is None:
            return None
        weighted = pa.matrix * weights[:, None]
        sums = weighted.sum(axis=0)
        peak = sums.max()
        gfs = sums / peak if peak != 0 else np.zeros_like(sums)
        return FocalScore(weighted, sums, gfs, query_sums=weighted[self._is_query(pa.loci)].sum(axis=0))

    def score_marks(self, loci, rows: np.ndarray, cols: np.ndarray, n: int) -> Optional[FocalScore]:
        """:meth:`score` from presence marks (focal locus ``rows`` present in window ``cols``, sorted by row), without
        the dense loci x windows matrix: the same numbers (each window's weights are added in locus order)."""
        weights = self.weights(loci)
        if weights is None:
            return None
        w = weights[rows]
        sums = np.bincount(cols, weights=w, minlength=n).astype(float)
        q = self._is_query(loci)[rows]
        peak = sums.max() if n else 0.0
        gfs = sums / peak if peak != 0 else np.zeros_like(sums)
        return FocalScore(None, sums, gfs, query_sums=np.bincount(cols[q], weights=w[q], minlength=n).astype(float))


def shared_query_baseline(score: FocalScore) -> np.ndarray:
    """For every window: the part of its focal score that comes from the focal's query genes it also has (the pairwise
    baseline of --gfs-baseline subtract). A query gene the window lacks is not part of it, so its absence lowers the
    rescaled score instead of erasing it."""
    peak = score.sums.max() if len(score.sums) else 0.0
    if peak == 0:
        return np.zeros_like(score.gfs)
    return score.query_sums / peak


def query_baseline(scorer: "FocalScorer", loci) -> Optional[float]:
    """The focal score a window gets from sharing ALL of its query genes and nothing else: their share of its positional
    weight (0.48 for 10 genes, 0.05 for 100 with one query gene in the middle)."""
    w = scorer.weights(loci)
    if w is None:
        return None
    return float(w[scorer._is_query(loci)].sum() / w.sum())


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

