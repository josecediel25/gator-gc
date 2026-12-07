"""Before a big deduplication: how large will the score table be? Measured on a random sample of distinct windows.

Every window carries the query genes, so almost any two windows get a focal score above 0 and a row in the score table;
how many do is a property of the data (how similar the windows are), not of the window count. A few hundred sampled
windows aligned against each other (seconds) give that share, and with it the table size."""
from __future__ import annotations

import json
import logging
import os
import random
from dataclasses import dataclass
from typing import Dict, Optional

from ..search.tools import Diamond

log = logging.getLogger(__name__)

ESTIMATE_FROM = 20_000      # distinct windows from which the estimate is made (below, even the worst case is ~30 GB)
SAMPLE = 500                # sampled distinct windows (249,500 ordered pairs)


@dataclass
class TableEstimate:
    sampled: int            # windows in the sample
    share: float            # ordered pairs of distinct windows with a focal score > 0
    rows: float             # score-table rows, at most (every distinct window a focal window)
    size: float             # bytes of those rows

    def text(self) -> str:
        return (f"{100 * self.share:.0f}% of pairs share a protein (from {self.sampled} sampled windows): score table up "
                f"to {self.rows:.2g} rows, about {_human(self.size)}")


def _human(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024:
            return f"{n:.0f} {unit}"
        n /= 1024
    return f"{n:.0f} PB"


def _dbsize(cfg) -> Optional[int]:
    try:
        with open(cfg.settings_json) as fh:
            return int(json.load(fh).get("window_protein_residues") or 0) or None
    except (OSError, ValueError):
        return None


def estimate_table(cfg, windows, proteome, prints: Dict[str, str], diamond: Optional[Diamond] = None,
                   sample: int = SAMPLE, seed: int = 0) -> Optional[TableEstimate]:
    """Align the proteins of ``sample`` random distinct windows all-vs-all (the deduplication's DIAMOND thresholds) and
    scale the share of window pairs that share a protein to the whole table. ``prints``: window -> protein-set digest."""
    reps: Dict[str, str] = {}
    for w, fp in prints.items():
        reps.setdefault(fp, w)
    distinct = sorted(reps.values())
    if len(distinct) < 2:
        return None
    picked = random.Random(seed).sample(distinct, min(sample, len(distinct)))
    os.makedirs(cfg.tmp_dir, exist_ok=True)
    faa = os.path.join(cfg.tmp_dir, "estimate_sample.faa")
    dmnd, tsv = os.path.join(cfg.tmp_dir, "estimate_sample.dmnd"), os.path.join(cfg.tmp_dir, "estimate_sample.tsv")
    try:
        found = proteome.extract_windows(picked, faa)
        col = {int(w.split("--", 1)[0].rsplit("_", 1)[1]): j for j, w in enumerate(found)}   # window number -> column
        diamond = diamond or Diamond(cfg.threads, cfg.block_size, cfg.max_targets)
        diamond.blastp(faa, diamond.makedb(faa, dmnd), tsv, cfg.query_cover, cfg.identity,
                       columns=("qseqid", "sseqid"), dbsize=_dbsize(cfg))
        pairs = set()
        with open(tsv) as fh:
            for line in fh:
                q, s = line.split("\t", 2)[:2]
                a, b = col.get(int(q.split("|", 1)[0])), col.get(int(s.split("|", 1)[0]))
                if a is not None and b is not None and a != b:
                    pairs.add((a, b))
    finally:
        for p in (faa, dmnd, tsv):
            if os.path.exists(p):
                os.remove(p)
    n_s = len(found)
    if n_s < 2:
        return None
    share = len(pairs) / (n_s * (n_s - 1))
    n = len(distinct)
    cols = n if cfg.dedup_exact else len(prints)                  # without --dedup-exact every window is a column
    name = sum(len(w) for w in picked) / len(picked) + len(".gbff")
    rows = share * n * cols
    return TableEstimate(n_s, share, rows, rows * (2 * name + 22))     # focal, window, score (~20 chars), commas
