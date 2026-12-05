"""Grouping identical proteins at any scale: fingerprints in hash-split files, each file grouped in memory, in parallel.

Identical sequences have identical fingerprints, so they always land in the same file; each file is small enough to sort in
memory. The result (copy -> representative, representative -> group size) is loaded into the .gatordb in id order.
Measured on synthetic data (100M and 300M proteins): about 15x faster than one SQLite GROUP BY, with the same groups.
"""
from __future__ import annotations

import os
import shutil
from array import array
from typing import List, Optional, Tuple

import numpy as np

PARTS = 1024                    # files; at 7 billion proteins each holds ~7M records (~200 MB to sort)
BUCKETS = 256                   # id ranges used to load the results in id order
FLUSH_ROWS = 2_000_000          # fingerprints kept in memory before they are appended to the files
LOAD_ROWS = 500_000             # rows per INSERT batch
REC = np.dtype([("hi", ">u8"), ("lo", ">u8"), ("id", "<i8"), ("len", "<i4")])   # 28 bytes; hi/lo = the 16 fingerprint bytes
_SHIFT = np.uint64(64 - 10)     # top 10 bits of the fingerprint -> one of 1024 files


class FingerprintFiles:
    """Fingerprints of stored proteins, appended to ``PARTS`` files in ``folder``. :meth:`sizes` / :meth:`truncate` let a
    --resume build keep exactly the fingerprints of committed proteins (sizes are saved with each commit)."""

    def __init__(self, folder: str, fresh: bool) -> None:
        self.folder = folder
        if fresh and os.path.isdir(folder):
            shutil.rmtree(folder)
        os.makedirs(folder, exist_ok=True)
        self._fps, self._ids, self._lens = bytearray(), array("q"), array("i")

    def path(self, k: int) -> str:
        return os.path.join(self.folder, f"fp{k:04d}.bin")

    def add(self, pid: int, fp: bytes, length: int) -> None:
        self._fps += fp
        self._ids.append(pid)
        self._lens.append(length)
        if len(self._ids) >= FLUSH_ROWS:
            self.flush()

    def flush(self) -> None:
        if not self._ids:
            return
        rec = np.empty(len(self._ids), dtype=REC)
        fp = np.frombuffer(bytes(self._fps), dtype=">u8").reshape(-1, 2)
        rec["hi"], rec["lo"] = fp[:, 0], fp[:, 1]
        rec["id"], rec["len"] = np.frombuffer(self._ids, dtype=np.int64), np.frombuffer(self._lens, dtype=np.int32)
        part = (rec["hi"].astype(np.uint64) >> _SHIFT).astype(np.int64)
        order = np.argsort(part, kind="stable")
        rec, part = rec[order], part[order]
        cuts = np.searchsorted(part, np.arange(PARTS + 1))
        for k in np.flatnonzero(np.diff(cuts)):
            with open(self.path(k), "ab") as fh:
                rec[cuts[k]:cuts[k + 1]].tofile(fh)
        self._fps, self._ids, self._lens = bytearray(), array("q"), array("i")

    def sizes(self) -> List[int]:
        """Bytes in each file (after :meth:`flush`)."""
        return [os.path.getsize(self.path(k)) if os.path.exists(self.path(k)) else 0 for k in range(PARTS)]

    def truncate(self, sizes: Optional[List[int]]) -> None:
        """Back to the sizes saved with the last commit (None: nothing was committed); drops what was written after it."""
        self._fps, self._ids, self._lens = bytearray(), array("q"), array("i")
        for k in range(PARTS):
            p = self.path(k)
            keep = sizes[k] if sizes else 0
            if os.path.exists(p) and os.path.getsize(p) > keep:
                with open(p, "r+b") as fh:
                    fh.truncate(keep)

    def remove(self) -> None:
        shutil.rmtree(self.folder, ignore_errors=True)


def group_file(path: str) -> Tuple[np.ndarray, np.ndarray, int]:
    """One fingerprint file -> (copy id, representative) pairs, (representative, group size) pairs, residues of the copies.
    The representative of a group is its smallest id."""
    a = np.fromfile(path, dtype=REC) if os.path.exists(path) else np.empty(0, dtype=REC)
    if len(a) < 2:
        return np.empty((0, 2), np.int64), np.empty((0, 2), np.int64), 0
    a = a[np.lexsort((a["id"], a["lo"], a["hi"]))]
    new = np.empty(len(a), bool)
    new[0] = True
    new[1:] = (a["hi"][1:] != a["hi"][:-1]) | (a["lo"][1:] != a["lo"][:-1])
    start = np.maximum.accumulate(np.where(new, np.arange(len(a)), 0))
    copy = ~new
    dups = np.stack([a["id"][copy], a["id"][start][copy]], axis=1).astype(np.int64)
    sizes = np.diff(np.append(np.flatnonzero(new), len(a)))
    big = sizes > 1
    reps = np.stack([a["id"][new][big], sizes[big]], axis=1).astype(np.int64)
    return dups, reps, int(a["len"][copy].astype(np.int64).sum())


def group_files(files: FingerprintFiles, first_id: int, last_id: int, workers: int):
    """Group every file (``workers`` processes) and write the results to id-range bucket files in the same folder (read them
    back with :func:`iter_loaded`). Returns (number of copies, their residues)."""
    from ..core.procs import close_pool, make_pool

    span = max(1, (last_id - first_id + 1) // BUCKETS + 1)
    out = {name: [open(os.path.join(files.folder, f"{name}{b:03d}.bin"), "wb") for b in range(BUCKETS)] for name in ("dup", "rep")}
    n_dup = dup_res = 0

    def bucket(pairs: np.ndarray, sink: list) -> None:
        if len(pairs) == 0:
            return
        b = np.clip((pairs[:, 0] - first_id) // span, 0, BUCKETS - 1)
        order = np.argsort(b, kind="stable")
        pairs, b = pairs[order], b[order]
        cuts = np.searchsorted(b, np.arange(BUCKETS + 1))
        for k in np.flatnonzero(np.diff(cuts)):
            pairs[cuts[k]:cuts[k + 1]].tofile(sink[k])

    paths = [files.path(k) for k in range(PARTS)]
    pool = make_pool(workers) if workers > 1 else None
    failed = True
    try:
        results = pool.map(group_file, paths, chunksize=4) if pool else map(group_file, paths)
        for dups, reps, res in results:
            n_dup += len(dups)
            dup_res += res
            bucket(dups, out["dup"])
            bucket(reps, out["rep"])
        failed = False
    finally:
        if pool is not None:
            close_pool(pool, failed=failed)
        for sink in out.values():
            for fh in sink:
                fh.close()
    return n_dup, dup_res


def iter_loaded(files: FingerprintFiles, name: str):
    """(id, value) rows of the ``dup`` or ``rep`` bucket files, in id order, in batches (lists of 2-item lists)."""
    for b in range(BUCKETS):
        path = os.path.join(files.folder, f"{name}{b:03d}.bin")
        if not os.path.exists(path):
            continue
        pairs = np.fromfile(path, dtype=np.int64).reshape(-1, 2)
        pairs = pairs[np.argsort(pairs[:, 0], kind="stable")]
        for i in range(0, len(pairs), LOAD_ROWS):
            yield pairs[i:i + LOAD_ROWS].tolist()
