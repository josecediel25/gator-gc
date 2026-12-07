"""Parse DIAMOND all-vs-all output into presence/absence matrices, link data and hit maps."""
from __future__ import annotations

import logging
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Set, Tuple

import numpy as np

from ..core.exceptions import GatorError
from ..core.models import Homology, PresenceAbsence, WindowSet

log = logging.getLogger(__name__)


@dataclass
class HomologyResult:
    presence: Dict[str, PresenceAbsence] = field(default_factory=dict)             # focal window -> PA
    links: Dict[str, Dict[str, List[Homology]]] = field(default_factory=dict)      # query win -> hit win -> items
    hits: Dict[str, Set[str]] = field(default_factory=dict)                        # query locus -> hit loci


class AllVsAllParser:
    """One pass over a DIAMOND table. Headers are ``<window number>|<cds id>``. Only the columns that are
    needed are requested from DIAMOND (see ``columns``), so the table is small and parsing is cheap.
    Presence marks are collected as index lists and written to the numpy matrix once per focal window."""

    def __init__(self, windows: WindowSet, collect_links: bool) -> None:
        self.windows = windows
        self.collect_links = collect_links
        self.win_names: List[str] = list(windows.info)               # fixed column order
        self.win_index: Dict[str, int] = {w: i for i, w in enumerate(self.win_names)}
        self.by_number: Dict[int, str] = {i.number: n for n, i in windows.info.items()}

    @property
    def columns(self) -> Tuple[str, ...]:
        """DIAMOND --outfmt 6 columns this parser reads (presence/absence needs only the two ids)."""
        if self.collect_links:
            return ("qseqid", "sseqid", "qstart", "qend", "sstart", "send", "bitscore", "pident")
        return ("qseqid", "sseqid")

    # ---- compact presence marks for the all-vs-all deduplication (no per-line Python, no links) ----
    def _key_index(self):
        """Sorted array of (window number << 40 | cds id) with the matching window column and locus row."""
        if getattr(self, "_keys", None) is None:
            keys, widx, rows = [], [], []
            for name, info in self.windows.info.items():
                j = self.win_index[name]
                for c in info.cds:
                    row = info.locus_index.get(c.locus)
                    if row is not None:
                        keys.append((info.number << 40) | c.cds_id); widx.append(j); rows.append(row)
            order = np.argsort(np.asarray(keys, dtype=np.int64), kind="stable")
            self._keys = np.asarray(keys, dtype=np.int64)[order]
            self._widx = np.asarray(widx, dtype=np.int64)[order]
            self._rows = np.asarray(rows, dtype=np.int64)[order]
        return self._keys, self._widx, self._rows

    def parse_marks(self, dmnd_out: str, chunk_lines: int = 1_000_000) -> Dict[int, Tuple[np.ndarray, np.ndarray]]:
        """Read a 2-column (qseqid, sseqid) table of ANY size and keep only the distinct (focal locus row, hit window)
        pairs per focal window: {focal window column: (rows, hit window columns)}. Memory is proportional to the number
        of distinct pairs, not to the number of alignments."""
        import os

        keys, widx, rowi = self._key_index()
        n_win = len(self.win_names)
        n_row = max((len(i.loci) for i in self.windows.info.values()), default=0) + 1
        parts: List[np.ndarray] = []
        if os.path.getsize(dmnd_out) == 0 or keys.size == 0:
            return {}

        def locate(col: List[int]):
            key = np.fromiter(col, dtype=np.int64, count=len(col))
            pos = np.minimum(np.searchsorted(keys, key), keys.size - 1)
            return pos, keys[pos] == key

        def flush(qs: List[int], ss: List[int]) -> None:
            qpos, qok = locate(qs)
            spos, sok = locate(ss)
            ok = qok & sok
            code = (widx[qpos[ok]] * n_row + rowi[qpos[ok]]) * n_win + widx[spos[ok]]
            parts.append(np.unique(code))

        qs: List[int] = []
        ss: List[int] = []
        with open(dmnd_out) as fh:                  # plain line loop: a bad line is reported with its file and number
            for n, line in enumerate(fh, 1):
                try:
                    a, b = line.split("\t", 2)[:2]
                    qw, _, qi = a.partition("|")
                    sw, _, si = b.partition("|")
                    qs.append((int(qw) << 40) | int(qi))
                    ss.append((int(sw) << 40) | int(si))
                except ValueError:
                    raise GatorError(f"{dmnd_out}:{n}: expected '<window>|<id><TAB><window>|<id>', got {line.rstrip()[:120]!r}. "
                                     "The DIAMOND table may be truncated or from another run.") from None
                if len(qs) >= chunk_lines:
                    flush(qs, ss)
                    qs, ss = [], []
        if qs:
            flush(qs, ss)
        if not parts:
            return {}
        code = np.unique(np.concatenate(parts))
        hit_win = code % n_win
        t = code // n_win
        row, focal = t % n_row, t // n_row
        out: Dict[int, Tuple[np.ndarray, np.ndarray]] = {}
        bounds = np.flatnonzero(np.diff(focal)) + 1                     # code is sorted, so each focal is contiguous
        for rows_, wins_, f in zip(np.split(row, bounds), np.split(hit_win, bounds), focal[np.r_[0, bounds]]):
            out[int(f)] = (rows_, wins_)
        return out

    def presence_from_marks(self, focal: str, marks: Dict[int, Tuple[np.ndarray, np.ndarray]]):
        """Dense PresenceAbsence of one focal window built from :meth:`parse_marks` output (None if it has no hits)."""
        entry = marks.get(self.win_index[focal])
        if entry is None:
            return None
        loci = self.windows.info[focal].loci
        matrix = np.zeros((len(loci), len(self.win_names)))
        matrix[entry[0], entry[1]] = 1
        return PresenceAbsence(focal, loci, matrix)

    def parse(self, dmnd_out: str) -> HomologyResult:
        with open(dmnd_out) as fh:
            return self.parse_rows(line.rstrip("\n").split("\t") for line in fh)

    def parse_rows(self, rows, presence: bool = True) -> HomologyResult:
        """Rows of a DIAMOND table (lists of columns; ids '<window>|<cds id>'). ``presence=False``: links and hits only
        (the deduplication builds presence from distinct-sequence marks instead)."""
        info = self.windows.info
        need = 7 if self.collect_links else 2         # the 8th column (pident) is optional
        marks: Dict[str, Tuple[List[int], List[int]]] = {}
        links: Dict[str, Dict[str, List[Homology]]] = {}
        hits: Dict[str, Set[str]] = defaultdict(set)
        unknown = 0

        for c in rows:
            if len(c) < need:
                continue
            qn, _, qi = c[0].partition("|")
            hn, _, hi = c[1].partition("|")
            try:
                qw, hw = self.by_number[int(qn)], self.by_number[int(hn)]
                qid, hid = int(qi), int(hi)
            except (KeyError, ValueError):
                unknown += 1
                continue
            q_info, col = info[qw], self.win_index[hw]
            ql = q_info.id_to_locus.get(qid)
            row = q_info.locus_index.get(ql) if ql is not None else None
            if row is not None and presence:
                m_rows, m_cols = marks.setdefault(qw, ([], []))
                m_rows.append(row)
                m_cols.append(col)
            if self.collect_links and ql is not None:
                h_info = info[hw]
                hl = h_info.id_to_locus.get(hid)
                if hl is None:
                    continue
                qc, hc = q_info.by_locus[ql], h_info.by_locus[hl]
                links.setdefault(qw, {}).setdefault(hw, []).append(Homology(
                    q_info.track_name, h_info.track_name, ql, qc.gator_nrps, qc.gator_pks,
                    qc.start, qc.end, qc.strand, int(c[2]), int(c[3]),
                    hc.start, hc.end, hc.strand, int(c[4]), int(c[5]),
                    q_info.record_length, h_info.record_length, float(c[6]),
                    float(c[7]) if len(c) > 7 else None,
                ))
                hits[ql].add(hl)

        result = HomologyResult(links=links, hits=dict(hits))
        for qw, (m_rows, m_cols) in marks.items():
            matrix = np.zeros((len(info[qw].loci), len(self.win_names)))
            matrix[m_rows, m_cols] = 1
            result.presence[qw] = PresenceAbsence(qw, info[qw].loci, matrix)
        if unknown:
            log.debug("Skipped %d alignment(s) with an unknown window or protein id", unknown)
        return result
