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


class FocalScorer:
    """Positional weighting: each required/optional focal locus contributes a Gaussian bump
    (sd = 7.5% of the locus count) centred on its own position; where bumps overlap the maximum
    is used, so loci near a required/optional gene count more than loci far away from any.

    Identical to the previous ``norm.pdf(...)/max`` implementation, vectorised (no scipy.stats,
    no per-locus Python loop, no O(#loci_in_run) scan of all hits per window).
    """

    def __init__(self, req_opt_loci: Set[str]) -> None:
        self.req_opt_loci = req_opt_loci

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
