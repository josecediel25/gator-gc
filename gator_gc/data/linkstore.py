"""Homology links and hits for the neighborhood figures, kept on disk instead of in memory.

A figure draws links only between neighbouring tracks, so it needs the links of at most ``--max-neighbors`` window
pairs. Kept in memory for every pair of unique windows, they took ~100 GB on a run with 4,551 unique windows, and every
figure worker inherited them. Here they live in one SQLite file (one row per window pair, one per query locus); a
checkpoint stores only its path, and each process opens its own read-only connection when it first reads.
"""
from __future__ import annotations

import os
import pickle
import sqlite3
import zlib
from typing import Dict, Iterable, List, Set

from ..core.models import Homology


class LinkStore:
    """Read side: ``links(a, b)`` (Homology items of window a's genes in window b) and ``hits(locus)``."""

    def __init__(self, path: str) -> None:
        self.path = path
        self._con, self._pid = None, None

    def __getstate__(self):                                    # pickled (checkpoint, worker): the path only
        return {"path": self.path}

    def __setstate__(self, state) -> None:
        self.__init__(state["path"])

    def _db(self):
        if self._con is None or self._pid != os.getpid():      # one connection per process (forked figure workers)
            self._con = sqlite3.connect(f"file:{os.path.abspath(self.path)}?mode=ro", uri=True, check_same_thread=False)
            self._pid = os.getpid()
        return self._con

    def exists(self) -> bool:
        return os.path.exists(self.path)

    def links(self, a: str, b: str) -> List[Homology]:
        row = self._db().execute("SELECT data FROM links WHERE a = ? AND b = ?", (a, b)).fetchone()
        return [Homology(a, b, *t) for t in pickle.loads(zlib.decompress(row[0]))] if row else []

    def hits(self, locus: str) -> Set[str]:
        row = self._db().execute("SELECT data FROM hits WHERE locus = ?", (locus,)).fetchone()
        return set(pickle.loads(zlib.decompress(row[0]))) if row else set()

    def has_hits(self, locus: str) -> bool:
        return self._db().execute("SELECT 1 FROM hits WHERE locus = ?", (locus,)).fetchone() is not None


class LinkWriter:
    """Write side: ``add(links, hits)`` for one batch of query windows at a time, then ``close()`` -> LinkStore."""

    def __init__(self, path: str) -> None:
        self.path = path
        for p in (path, path + "-journal"):
            if os.path.exists(p):
                os.remove(p)
        self.con = sqlite3.connect(path)
        self.con.executescript("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;"
                               "CREATE TABLE links(a TEXT, b TEXT, data BLOB, PRIMARY KEY (a, b)) WITHOUT ROWID;"
                               "CREATE TABLE hits(locus TEXT PRIMARY KEY, data BLOB) WITHOUT ROWID;")

    @staticmethod
    def _pack(obj) -> bytes:
        return zlib.compress(pickle.dumps(obj, protocol=pickle.HIGHEST_PROTOCOL), 1)

    def add(self, links: Dict[str, Dict[str, Iterable[Homology]]], hits: Dict[str, Set[str]]) -> None:
        """Links are stored without their two window names (the key). A locus seen again adds to its hits."""
        self.con.executemany("INSERT OR REPLACE INTO links VALUES (?, ?, ?)",
                             ((a, b, self._pack([tuple(h)[2:] for h in items]))
                              for a, per in links.items() for b, items in per.items()))
        rows = []
        for locus, found in hits.items():
            old = self.con.execute("SELECT data FROM hits WHERE locus = ?", (locus,)).fetchone()
            merged = set(found) | (set(pickle.loads(zlib.decompress(old[0]))) if old else set())
            rows.append((locus, self._pack(sorted(merged))))
        self.con.executemany("INSERT OR REPLACE INTO hits VALUES (?, ?)", rows)
        self.con.commit()

    def close(self) -> LinkStore:
        self.con.commit()
        self.con.close()
        return LinkStore(self.path)


class DictLinks:
    """The same read side over in-memory dicts (small figures: gator-gc-neighborhoods, family-scored runs)."""

    def __init__(self, links=None, hits=None) -> None:
        self._links, self._hits = links or {}, hits or {}

    def exists(self) -> bool:
        return True

    def links(self, a: str, b: str) -> List[Homology]:
        return list(self._links.get(a, {}).get(b, ()))

    def hits(self, locus: str) -> Set[str]:
        return set(self._hits.get(locus, ()))

    def has_hits(self, locus: str) -> bool:
        return locus in self._hits
