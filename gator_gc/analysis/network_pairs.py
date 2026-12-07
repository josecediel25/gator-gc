"""Window pairs from ``concatenated_gfs.csv``, streamed: the file is read in chunks and each pair's two directed scores
are joined into one row (a < b, similarity, GFS with a as focal, GFS with b as focal). Big files go through hash
partitions on disk, so memory depends on one partition and on the pairs kept, never on the size of the file."""
from __future__ import annotations

import logging
import csv
import os
import shutil
from typing import Callable, Iterator, List, Optional, Tuple

import numpy as np

log = logging.getLogger(__name__)

RAW = np.dtype([("key", "<i8"), ("g", "<f4"), ("fwd", "u1")])                      # one directed score (13 bytes)
PAIR = np.dtype([("a", "<i4"), ("b", "<i4"), ("sim", "<f4"), ("gab", "<f4"), ("gba", "<f4")])   # one pair (20 bytes)
PART_BYTES = 1_500_000_000          # CSV bytes per partition (~20M rows; ~300 MB in memory while it is joined)
MAX_PARTS = 512
CHUNK_ROWS = 2_000_000


def stem(name: str) -> str:
    return name[:-5] if name.endswith(".gbff") else name


def window_number(name: str) -> Tuple[int, str]:
    head = name.split("--", 1)[0]
    try:
        return int(head.split("_", 1)[1]), name
    except (IndexError, ValueError):
        return 10 ** 12, name


def _combine(sim_mode: str) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
    return {"mean": lambda x, y: (x + y) / 2, "min": np.minimum, "max": np.maximum}[sim_mode]


class PairStore:
    """Read once with :meth:`read`, then iterate the joined pairs with :meth:`parts` as often as needed."""

    def __init__(self, gfs_csv: str, similarity: str, tmp_dir: str, part_bytes: int = PART_BYTES,
                 chunk_rows: int = CHUNK_ROWS, column: int = 2) -> None:
        self.csv, self.similarity, self.tmp = gfs_csv, similarity, tmp_dir
        self.column = column                              # score column: 2 (the run's score) or 3 (v1 score, if present)
        size = os.path.getsize(gfs_csv)
        self.n_parts = 1 if size <= part_bytes else int(min(MAX_PARTS, 2 ** np.ceil(np.log2(size / part_bytes))))
        self.chunk_rows = chunk_rows
        self._mem: Optional[np.ndarray] = None           # joined pairs, when everything fits in one partition
        self.windows: List[str] = []
        self.rows = 0

    # ---------------------------------------------------------------- reading
    def read(self) -> List[str]:
        """Window names (sorted by window number); the pairs are joined and ready for :meth:`parts`."""
        import pandas as pd
        raw_mem: List[np.ndarray] = []
        handles = {}
        if self.n_parts > 1:
            os.makedirs(self.tmp, exist_ok=True)
            log.info("Network: %s is large: reading it in %d partitions under %s", os.path.basename(self.csv),
                     self.n_parts, self.tmp)
        names = pd.Index([], dtype=object)
        try:
            with open(self.csv) as fh:
                ncol = len(next(csv.reader(fh), [])) or 3
            cols = ["f", "w"] + [f"s{k}" for k in range(2, ncol)]
            reader = pd.read_csv(self.csv, header=None, skiprows=1, names=cols, usecols=["f", "w", f"s{self.column}"],
                                 dtype={"f": str, "w": str, f"s{self.column}": np.float32}, chunksize=self.chunk_rows,
                                 engine="c")
            for chunk in reader:
                chunk = chunk.rename(columns={f"s{self.column}": "g"})
                m = len(chunk)
                self.rows += m
                codes, uniq = pd.factorize(np.concatenate([chunk["f"].to_numpy(), chunk["w"].to_numpy()]))
                stripped = pd.Index([stem(u) for u in uniq])
                ids = names.get_indexer(stripped)
                if (ids < 0).any():
                    names = names.append(pd.Index(stripped[ids < 0].unique()))
                    ids = names.get_indexer(stripped)
                gid = ids[codes]
                fi, wi = gid[:m], gid[m:]
                g = chunk["g"].to_numpy(dtype=np.float32)
                keep = fi != wi                                          # a window against itself is not a pair
                fi, wi, g = fi[keep], wi[keep], g[keep]
                a, b = np.minimum(fi, wi).astype(np.int64), np.maximum(fi, wi).astype(np.int64)
                rec = np.empty(len(a), dtype=RAW)
                rec["key"] = (a << 32) | b
                rec["g"] = g
                rec["fwd"] = fi == a                                     # the score with a as focal
                if self.n_parts == 1:
                    raw_mem.append(rec)
                    continue
                part = ((rec["key"].astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15)) >> np.uint64(40)) % np.uint64(self.n_parts)
                order = np.argsort(part, kind="stable")
                counts = np.bincount(part.astype(np.int64), minlength=self.n_parts)
                start = 0
                for p, c in enumerate(counts):
                    if c:
                        if p not in handles:
                            handles[p] = open(os.path.join(self.tmp, f"raw_{p}.bin"), "ab")
                        rec[order[start:start + c]].tofile(handles[p])
                    start += c
        finally:
            for h in handles.values():
                h.close()
        stripped_names = list(names)
        order = sorted(range(len(stripped_names)), key=lambda i: window_number(stripped_names[i]))
        self.windows = [stripped_names[i] for i in order]
        rank = np.empty(len(order), dtype=np.int64)
        rank[np.array(order, dtype=np.int64)] = np.arange(len(order))
        if self.n_parts == 1:
            raw = np.concatenate(raw_mem) if raw_mem else np.empty(0, dtype=RAW)
            self._mem = self._join(raw, rank)
        else:
            for p in range(self.n_parts):
                path = os.path.join(self.tmp, f"raw_{p}.bin")
                joined = self._join(np.fromfile(path, dtype=RAW) if os.path.exists(path) else np.empty(0, RAW), rank)
                joined.tofile(os.path.join(self.tmp, f"pairs_{p}.bin"))
                if os.path.exists(path):
                    os.remove(path)
        return self.windows

    def _join(self, raw: np.ndarray, rank: np.ndarray) -> np.ndarray:
        """Directed scores -> one row per pair (both directions joined; a missing direction scores 0)."""
        if not len(raw):
            return np.empty(0, dtype=PAIR)
        raw = raw[np.argsort(raw["key"], kind="stable")]
        key = raw["key"]
        first = np.empty(len(key), dtype=bool)
        first[0] = True
        np.not_equal(key[1:], key[:-1], out=first[1:])
        idx = np.cumsum(first) - 1
        m = int(idx[-1]) + 1
        gab, gba = np.zeros(m, np.float32), np.zeros(m, np.float32)
        fwd = raw["fwd"].astype(bool)
        gab[idx[fwd]] = raw["g"][fwd]
        gba[idx[~fwd]] = raw["g"][~fwd]
        k = key[first]
        a, b = rank[k >> 32], rank[k & 0xFFFFFFFF]
        swap = a > b                                                     # window order changed: keep a < b
        a, b = np.where(swap, b, a), np.where(swap, a, b)
        gab, gba = np.where(swap, gba, gab), np.where(swap, gab, gba)
        out = np.empty(m, dtype=PAIR)
        out["a"], out["b"], out["gab"], out["gba"] = a, b, gab, gba
        out["sim"] = np.clip(_combine(self.similarity)(gab, gba), 0.0, 1.0)
        return out[out["sim"] > 0]

    # ---------------------------------------------------------------- iterating
    def parts(self) -> Iterator[np.ndarray]:
        if self._mem is not None:
            yield self._mem
            return
        for p in range(self.n_parts):
            path = os.path.join(self.tmp, f"pairs_{p}.bin")
            if os.path.exists(path):
                yield np.fromfile(path, dtype=PAIR)

    def close(self) -> None:
        self._mem = None
        if self.n_parts > 1:
            shutil.rmtree(self.tmp, ignore_errors=True)
