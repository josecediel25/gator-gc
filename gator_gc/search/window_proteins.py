"""Identical proteins of the windows, collapsed for the deduplication's DIAMOND searches.

Window proteins repeat a lot (a run over 1.9 million genomes had 20 million window proteins but only 467,488 distinct
sequences). DIAMOND gives identical sequences identical alignments, so every search here runs on DISTINCT sequences only,
with ``--dbsize`` set to the residues of the full (redundant) database so E-values are those of the full search. Each hit
between two distinct sequences then stands for every pair of copies, and is expanded to windows in numpy, never written
out row by row: the presence marks are exactly those of searching every copy.
"""
from __future__ import annotations

import hashlib
import logging
from array import array
from typing import Dict, Iterator, List, Optional, Set, Tuple

import numpy as np

from ..core.exceptions import GatorError

log = logging.getLogger(__name__)

ID_BITS = 40                       # protein headers are '<window number>|<cds id>'; key = number << 40 | cds id
EXPAND_CHUNK = 20_000_000          # (focal locus, hit window) codes expanded at once


def _ranges(starts: np.ndarray, counts: np.ndarray) -> np.ndarray:
    """concatenate(arange(s, s + c) for s, c in zip(starts, counts)) without a Python loop."""
    total = int(counts.sum())
    if total == 0:
        return np.zeros(0, dtype=np.int64)
    nz = counts > 0
    s, c = starts[nz].astype(np.int64), counts[nz].astype(np.int64)
    e = np.cumsum(c)
    out = np.ones(total, dtype=np.int64)
    out[0] = s[0]
    if len(s) > 1:
        out[e[:-1]] = s[1:] - (s[:-1] + c[:-1] - 1)
    return np.cumsum(out)


class WindowProteins:
    """Every protein record of the windows' FASTA (``>number|cds\\nSEQ\\n``) with the id of its distinct sequence."""

    def __init__(self, fasta: str, distinct_path: str) -> None:
        keys, lens, digests = array("q"), array("i"), bytearray()
        with open(fasta, "rb") as fh:
            for header in fh:
                seq = fh.readline().rstrip(b"\n")
                num, _, cds = header[1:].rstrip(b"\n").partition(b"|")
                try:
                    keys.append((int(num) << ID_BITS) | int(cds))
                except ValueError:
                    raise GatorError(f"{fasta}: unexpected protein header {header[:80]!r}") from None
                lens.append(len(seq))
                digests += hashlib.blake2b(seq, digest_size=16).digest()
        self.key = np.frombuffer(keys, dtype=np.int64).copy() if len(keys) else np.zeros(0, dtype=np.int64)
        self.length = np.frombuffer(lens, dtype=np.int32).astype(np.int64) if len(lens) else np.zeros(0, dtype=np.int64)
        self.window = self.key >> ID_BITS                                       # window number of every record
        n = len(self.key)
        d = np.frombuffer(bytes(digests), dtype="<u8").reshape(-1, 2) if n else np.zeros((0, 2), dtype="<u8")
        order = np.lexsort((d[:, 1], d[:, 0])) if n else np.zeros(0, dtype=np.int64)   # stable: first copy first
        new = np.ones(n, dtype=bool)
        if n > 1:
            ds = d[order]
            new[1:] = (ds[1:] != ds[:-1]).any(axis=1)
        self.seq = np.empty(n, dtype=np.int64)
        self.seq[order] = np.cumsum(new) - 1                                    # distinct sequence id of every record
        self.n_distinct = int(new.sum())
        first = np.zeros(n, dtype=bool)
        first[order[new]] = True
        # the distinct sequences once each ('>s<id>'), with their offsets for writing subsets
        self.distinct_path = distinct_path
        self._off = np.zeros(self.n_distinct, dtype=np.int64)
        self._len = np.zeros(self.n_distinct, dtype=np.int64)
        pos = 0
        with open(fasta, "rb") as src, open(distinct_path, "wb") as out:
            for i, header in enumerate(src):
                seq = src.readline()
                if first[i]:
                    rec = b">s%d\n" % self.seq[i] + seq
                    out.write(rec)
                    self._off[self.seq[i]], self._len[self.seq[i]] = pos, len(rec)
                    pos += len(rec)
        self.col = self.row = None                                               # set by attach()
        log.info("Window proteins: %d, distinct sequences: %d (%.1fx): the deduplication searches distinct proteins only",
                 n, self.n_distinct, n / max(self.n_distinct, 1))

    def attach(self, keys: np.ndarray, cols: np.ndarray, rows: np.ndarray) -> None:
        """Matrix column (window) and row (focal locus) of every record, from the parser's sorted key index; -1 = not
        a scored locus (such records never count, as in the plain parser)."""
        self.col = np.full(len(self.key), -1, dtype=np.int64)
        self.row = np.full(len(self.key), -1, dtype=np.int64)
        if len(keys):
            pos = np.minimum(np.searchsorted(keys, self.key), len(keys) - 1)
            ok = keys[pos] == self.key
            self.col[ok], self.row[ok] = cols[pos[ok]], rows[pos[ok]]

    # ------------------------------------------------------------------ searching
    def mask(self, numbers: Set[int]) -> np.ndarray:
        """Records of the given windows (by window number)."""
        return np.isin(self.window, np.fromiter(numbers, dtype=np.int64, count=len(numbers)))

    def write_distinct(self, records: np.ndarray, path: str) -> Tuple[int, int]:
        """The distinct sequences of the selected records into ``path``. Returns (distinct sequences written, residues of
        ALL selected records): the latter is the --dbsize that keeps E-values those of the full, redundant search."""
        seqs = np.unique(self.seq[records])
        order = seqs[np.argsort(self._off[seqs], kind="stable")]               # sequential reads
        with open(self.distinct_path, "rb") as src, open(path, "wb") as out:
            for s in order:
                src.seek(int(self._off[s]))
                out.write(src.read(int(self._len[s])))
        return len(seqs), int(self.length[records].sum())

    # ------------------------------------------------------------------ hits -> windows
    @staticmethod
    def _read_pairs(table: str, chunk: int = 5_000_000) -> Iterator[Tuple[np.ndarray, np.ndarray]]:
        import os

        import pandas as pd
        if not os.path.exists(table) or os.path.getsize(table) == 0:
            return
        for df in pd.read_csv(table, sep="\t", header=None, usecols=[0, 1], dtype=str, chunksize=chunk, engine="c"):
            try:
                q = df[0].str.slice(1).astype(np.int64).to_numpy()
                s = df[1].str.slice(1).astype(np.int64).to_numpy()
            except ValueError:
                raise GatorError(f"{table}: expected 's<id><TAB>s<id>' rows; the DIAMOND table may be truncated or from "
                                 "another run.") from None
            yield q, s

    def marks(self, table: str, query: np.ndarray, subject: np.ndarray, n_win: int,
              n_row: int) -> Dict[int, Tuple[np.ndarray, np.ndarray]]:
        """Presence marks from a table of distinct-sequence hits, as the plain parser's ``parse_marks`` gives them for the
        full search: {focal window column: (focal locus rows, hit window columns)}. ``query``/``subject``: the records
        that were in the query and in the database of that search."""
        pairs = [np.unique(q * self.n_distinct + s) for q, s in self._read_pairs(table)]
        if not pairs:
            return {}
        pair = np.unique(np.concatenate(pairs))
        pq, ps = pair // self.n_distinct, pair % self.n_distinct
        # query side: records with a scored locus, grouped by sequence
        qrec = np.flatnonzero(query & (self.row >= 0))
        qrec = qrec[np.argsort(self.seq[qrec], kind="stable")]
        q_start = np.searchsorted(self.seq[qrec], np.arange(self.n_distinct + 1))
        # subject side: distinct (sequence, window column) pairs
        srec = np.flatnonzero(subject & (self.col >= 0))
        sc = np.unique(self.seq[srec] * max(n_win, 1) + self.col[srec])
        s_seq, s_col = sc // max(n_win, 1), sc % max(n_win, 1)
        s_start = np.searchsorted(s_seq, np.arange(self.n_distinct + 1))
        nq = q_start[pq + 1] - q_start[pq]
        ns = s_start[ps + 1] - s_start[ps]
        size = nq * ns
        keep = size > 0
        pq, ps, nq, ns, size = pq[keep], ps[keep], nq[keep], ns[keep], size[keep]
        parts: List[np.ndarray] = []
        cum = np.cumsum(size)
        lo = 0
        while lo < len(pq):                                              # pairs in chunks of about EXPAND_CHUNK codes
            done = int(cum[lo - 1]) if lo else 0
            hi = max(lo + 1, int(np.searchsorted(cum, done + EXPAND_CHUNK, side="right")))
            a = slice(lo, hi)
            qi = _ranges(q_start[pq[a]], nq[a])                          # every (pair, query record) ...
            rep_s, rep_ns = np.repeat(ps[a], nq[a]), np.repeat(ns[a], nq[a])
            qr = qrec[qi]
            focal_code = self.col[qr] * n_row + self.row[qr]
            si = _ranges(s_start[rep_s], rep_ns)                          # ... times every hit window of the subject
            parts.append(np.unique(np.repeat(focal_code, rep_ns) * n_win + s_col[si]))
            lo = hi
        code = np.unique(np.concatenate(parts)) if parts else np.zeros(0, dtype=np.int64)
        if not len(code):
            return {}
        hit_win = code % n_win
        t = code // n_win
        row, focal = t % n_row, t // n_row
        out: Dict[int, Tuple[np.ndarray, np.ndarray]] = {}
        cut = np.flatnonzero(np.diff(focal)) + 1
        for rows_, wins_, f in zip(np.split(row, cut), np.split(hit_win, cut), focal[np.r_[0, cut]]):
            out[int(f)] = (rows_, wins_)
        return out

    def expanded_rows(self, table: str, query: np.ndarray, subject: np.ndarray) -> Iterator[List[str]]:
        """The table as the full search would have written it: one row per pair of copies, with '<window>|<cds>' ids.
        Only for the alignment links of the neighborhood figures (they need per-gene coordinates)."""
        qrec = np.flatnonzero(query)
        qrec = qrec[np.argsort(self.seq[qrec], kind="stable")]
        q_start = np.searchsorted(self.seq[qrec], np.arange(self.n_distinct + 1))
        srec = np.flatnonzero(subject)
        srec = srec[np.argsort(self.seq[srec], kind="stable")]
        s_start = np.searchsorted(self.seq[srec], np.arange(self.n_distinct + 1))
        name = lambda r: f"{self.key[r] >> ID_BITS}|{self.key[r] & ((1 << ID_BITS) - 1)}"   # noqa: E731
        with open(table) as fh:
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if len(c) < 2:
                    continue
                q, s = int(c[0][1:]), int(c[1][1:])
                subjects = [name(r) for r in srec[s_start[s]:s_start[s + 1]]]
                for r in qrec[q_start[q]:q_start[q + 1]]:
                    qn = name(r)
                    for sn in subjects:
                        yield [qn, sn] + c[2:]

    @staticmethod
    def remove(paths: List[Optional[str]]) -> None:
        import os
        for p in paths:
            if p and os.path.exists(p):
                os.remove(p)
