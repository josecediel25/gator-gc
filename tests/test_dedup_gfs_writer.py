"""deduplication_gfs.csv: the bulk writer is byte-identical to the row-by-row csv.writer it replaced."""
import csv
import os
import tempfile

import numpy as np
import pytest

from gator_gc.analysis.scoring import FocalScore, FocalScorer, above_baseline, shared_query_baseline
from gator_gc.core.config import WINDOW_EXT, GatorConfig
from gator_gc.core.models import PresenceAbsence
from gator_gc.output.tables import TableWriter


class OldWriter(TableWriter):
    """The previous append_dedup_gfs (reference)."""

    def append_dedup_gfs(self, pa, score, win_names):
        path = self.cfg.dedup_gfs
        os.makedirs(os.path.dirname(path), exist_ok=True)
        new = not os.path.exists(path) or os.stat(path).st_size == 0
        with open(path, "a", newline="") as fh:
            w = csv.writer(fh)
            if new:
                w.writerow(["Gator Focal Window", "Gator Window", "Gator Focal Score"]
                           + (["Gator Focal Score (v1)"] if score.v1 is not None else []))
            if score.v1 is None:
                for j in self._ranked(score):
                    for name in self._names(win_names[j]):
                        w.writerow([pa.focal, name, float(score.gfs[j])])
                return
            for j in np.flatnonzero(score.v1 != 0)[np.argsort(-score.gfs[score.v1 != 0], kind="stable")]:
                for name in self._names(win_names[j]):
                    w.writerow([pa.focal, name, round(float(score.gfs[j]), 6), float(score.v1[j])])


def _scores(rng, n, n_focal, subtract, n_loci):
    """As the deduplication scores them (score_marks), with many ties."""
    loci = [f"l{i}" for i in range(n_loci)]
    scorer = FocalScorer({"l1", f"l{n_loci // 2}"})
    for _ in range(n_focal):
        m = (rng.random((n_loci, n)) < rng.random(n)) & (rng.random(n) < 0.6)
        rows, cols = np.nonzero(m)
        s = scorer.score_marks(loci, rows, cols, n)
        if subtract:
            s.v1, s.gfs = s.gfs, above_baseline(s.gfs, shared_query_baseline(s))
        yield s


def _write(cls, d, names, scores, copies, track):
    """``track``: copies are done once their stand-in is in a set that grows by one stand-in per focal."""
    cfg = GatorConfig(required_faa=["x"], genomes=[], db_dir="x", output_dir=d, threads=1)
    t, gone, order = cls(cfg), set(), list(copies)
    t.copies, t.copies_done = copies, ((lambda s: s in gone) if track else None)
    for i, s in enumerate(scores):
        t.append_dedup_gfs(PresenceAbsence(names[i % len(names)], [], None), s, names)
        gone.update(order[i:i + 1])
    with open(cfg.dedup_gfs, "rb") as fh:
        return fh.read()


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("subtract", [False, True])
def test_bulk_dedup_gfs_rows_are_byte_identical(seed, subtract):
    rng = np.random.default_rng(seed)
    n = 300
    ext = WINDOW_EXT if seed != 2 else ""                     # names without the extension too
    names = [f"window_{i}--g{i % 7}{ext}" for i in range(n)]
    names[3] = f'window_3--odd, "name" 100%{ext}'               # csv quoting and a % sign
    stands = rng.choice(n, size=40, replace=False)
    copies = {names[j][:len(names[j]) - len(ext)]: [f"window_{n + 3 * k + c}--cp{c}" for c in range(1 + k % 3)]
              for k, j in enumerate(stands)}
    copies[names[3][:len(names[3]) - len(ext)]] = ["window_9999--a,b"]
    scores = list(_scores(rng, n, 12, subtract, 4 + 5 * seed))
    scores.append(FocalScore(None, np.zeros(n), np.zeros(n), v1=np.zeros(n) if subtract else None))   # nothing scored
    f32 = scores[0]                                           # float32 scores and a -0.0
    scores.append(FocalScore(None, f32.sums, f32.gfs.astype(np.float32),
                             v1=None if f32.v1 is None else f32.v1.astype(np.float32)))
    if subtract:
        g = scores[1].gfs.copy()
        g[np.flatnonzero(scores[1].v1)[:2]] = -0.0
        scores[1].gfs = g
    with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
        old = _write(OldWriter, a, names, scores, copies, seed != 1)     # seed 1: copies_done unset
        new = _write(TableWriter, b, names, scores, copies, seed != 1)
    assert old.count(b"\n") > 1000
    assert new == old
