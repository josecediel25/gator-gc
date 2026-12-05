"""NRPS/PKS domain search shared by pre-gator-gc (whole genome collection) and gator-gc (query proteins)."""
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
    """Same as :func:`modular_domain_hits` for the proteins of a .gatordb from ``first_id`` on: no FASTA file is written.
    With a :class:`ModularCheckpoint` the search can be resumed after an interruption. Only one protein of each group of
    identical proteins is searched (``searched`` of them; ``total`` stays the E-value database size); the others get its
    domains."""
    hits = classify_modular_proteins(db, first_id, total, residues, modular_domains_hmmdb(), evalue, threads, checkpoint,
                                     searched=searched)
    for rep, others in db.copies_of(int(p) for p in hits).items():
        for other in others:
            hits[str(other)] = set(hits[str(rep)])
    return hits


class ModularCheckpoint:
    """Saves the progress of the NRPS/PKS search of a ``pre-gator-gc --resume`` build inside the .gatordb, so that an
    interruption of a multi-hour search costs minutes, not hours.

    ``fingerprint`` identifies what the saved progress is valid for (E-value, HMM library, number of proteins); progress
    saved for something else is discarded. State: the table ``modular_raw`` (compact raw hits, appended at every save) and the
    meta row ``modular_ck`` (profile counts, last finished protein id, proteins searched). Every save is one transaction."""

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
