"""NRPS/PKS domain search for pre-gator-gc (database proteins) and gator-gc (query proteins)."""
from __future__ import annotations

import json
import logging
from typing import Dict, Iterator, Optional, Set, Tuple

from ..core.config import modular_domains_hmmdb
from .hmm_search import classify_modular, classify_modular_proteins

log = logging.getLogger(__name__)


def modular_domain_hits(faa: str, evalue: float, threads: int, tmp_dir: str = "") -> Dict[str, Set[str]]:
    """protein id -> {NRPS-C, NRPS-A, PKS-KS, PKS-AT}, searched in-process with pyhmmer."""
    return classify_modular(faa, modular_domains_hmmdb(), evalue, threads)


def modular_protein_hits(db, first_id: int, total: int, residues: int, evalue: float, threads: int,
                         checkpoint=None, searched: Optional[int] = None) -> Dict[str, Set[str]]:
    """:func:`modular_domain_hits` for the distinct proteins of a .gatordb from ``first_id`` (streamed, resumable with a
    :class:`ModularCheckpoint`). ``total``: E-value database size (copies included); ``searched``/``residues``: the
    distinct proteins read. Copies are not in the result (see ``GatorDB.modular_for_copies``)."""
    return classify_modular_proteins(db, first_id, total, residues, modular_domains_hmmdb(), evalue, threads, checkpoint,
                                     searched=searched)


class ModularCheckpoint:
    """Progress of the NRPS/PKS search of a ``--resume`` build, saved in the .gatordb (one transaction per save).

    ``fingerprint``: what the progress is valid for (E-value, HMM library, number of proteins); other progress is discarded.
    State: table ``modular_raw`` (raw hits) and meta row ``modular_ck`` (profile counts, last finished id, proteins done)."""

    KEY = "modular_ck"

    def __init__(self, db, fingerprint: str) -> None:
        self.db, self.fingerprint = db, fingerprint
        self.done_id, self.n_done, self.counts = 0, 0, {}
        row = db.con.execute("SELECT value FROM meta WHERE key=?", (self.KEY,)).fetchone()
        if row is None:
            self.clear()                                       # (a table without its meta row is never valid)
            return
        try:
            state = json.loads(row[0])
        except ValueError:
            state = {}
        if state.get("fingerprint") == fingerprint:
            self.done_id, self.n_done, self.counts = int(state["done_id"]), int(state["n_done"]), dict(state["counts"])
        else:
            log.info("The saved NRPS/PKS search progress belongs to different settings or a different database: starting the search again")
            self.clear()
            db.commit()

    def _ensure_table(self) -> None:
        self.db.con.execute("CREATE TABLE IF NOT EXISTS modular_raw(profile TEXT NOT NULL, protein INTEGER NOT NULL, min_p REAL NOT NULL)")

    def save(self, rows, counts: Dict[str, int], done_id: int, n_done: int) -> None:
        self._ensure_table()
        self.db.con.executemany("INSERT INTO modular_raw VALUES (?,?,?)", rows)
        self.db.set_meta(self.KEY, json.dumps({"fingerprint": self.fingerprint, "done_id": done_id, "n_done": n_done,
                                               "counts": counts}))
        self.db.commit()
        self.done_id, self.n_done, self.counts = done_id, n_done, dict(counts)

    def iter_raw(self) -> Iterator[Tuple[str, int, float]]:
        self._ensure_table()
        cur = self.db.con.execute("SELECT profile, protein, min_p FROM modular_raw")
        cur.arraysize = 50000
        while True:
            rows = cur.fetchmany()
            if not rows:
                return
            yield from rows

    def clear(self) -> None:
        """Forget the saved progress (no commit: the caller does it, together with whatever replaces it)."""
        self.db.con.execute("DROP TABLE IF EXISTS modular_raw")
        self.db.con.execute("DELETE FROM meta WHERE key=?", (self.KEY,))
        self.done_id, self.n_done, self.counts = 0, 0, {}
