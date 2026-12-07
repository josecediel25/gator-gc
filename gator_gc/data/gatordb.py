"""SQLite genome index: written once by pre-gator-gc, read by gator-gc (no GenBank re-parsing).

Tables: ``contig`` (length and byte range of the record in its GenBank file), ``cds`` (one row per CDS; its integer ``id``
is the protein name in the DIAMOND database; indexed by (contig, start) so a window is one range query) and ``modular``
(full NRPS/PKS proteins)."""
from __future__ import annotations

import hashlib
import json
import logging
import os
import sqlite3
import sys
import time
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, NamedTuple, Optional, Set, Tuple

from ..core.exceptions import GatorError

log = logging.getLogger(__name__)

SCHEMA_VERSION = 2

_SCHEMA = """
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE genome(id INTEGER PRIMARY KEY, name TEXT NOT NULL, path TEXT NOT NULL, size INTEGER NOT NULL);
CREATE TABLE contig(id INTEGER PRIMARY KEY, genome_id INTEGER NOT NULL, name TEXT NOT NULL,
                    length INTEGER NOT NULL, byte_offset INTEGER NOT NULL, nbytes INTEGER NOT NULL);
CREATE TABLE cds(id INTEGER PRIMARY KEY, contig_id INTEGER NOT NULL, start_pos INTEGER NOT NULL,
                 end_pos INTEGER NOT NULL, strand INTEGER, locus TEXT NOT NULL, product TEXT, translation TEXT);
CREATE TABLE modular(protein INTEGER PRIMARY KEY, is_nrps INTEGER NOT NULL, is_pks INTEGER NOT NULL);
"""
_INDEXES = """
CREATE UNIQUE INDEX IF NOT EXISTS genome_name ON genome(name);
CREATE UNIQUE INDEX IF NOT EXISTS contig_key ON contig(genome_id, name);
CREATE INDEX IF NOT EXISTS cds_range ON cds(contig_id, start_pos);
"""


def fingerprint(seq: str) -> bytes:
    """128-bit fingerprint of a protein sequence (identical sequences, identical fingerprints; a chance match between two
    different sequences is about 1e-20 even for billions of proteins)."""
    return hashlib.blake2b(seq.encode(), digest_size=16).digest()


class ContigRow(NamedTuple):
    id: int
    length: int
    byte_offset: int
    nbytes: int


class CdsRow(NamedTuple):
    id: int
    start: int
    end: int
    strand: Optional[int]
    locus_tag: str            # without the '|_|<genome>' suffix
    product: Optional[str]
    translation: Optional[str]


class GatorDB:
    """Open with ``GatorDB(path)`` to read, or ``GatorDB(path, create=True)`` to build."""

    def __init__(self, path: str, create: bool = False, durable: bool = False) -> None:
        self.path = path
        self._next_id = 1
        self._single_tx = False
        if create:
            self.con = sqlite3.connect(path)
            self.con.execute("PRAGMA page_size=65536")      # measured: storing 33% faster, grouping/indexes 20% faster, file 6% smaller
            if durable:      # --resume: every committed batch must survive a crash
                self._durable_pragmas()
            else:            # bulk-load settings: the file is rebuilt from scratch if the run dies, so durability is irrelevant
                self.con.execute("PRAGMA journal_mode=OFF")
                self.con.execute("PRAGMA synchronous=OFF")
            self.con.execute("PRAGMA temp_store=MEMORY")
            self.con.execute("PRAGMA cache_size=-262144")
            self.con.executescript(_SCHEMA)
            self._dup = False                       # (set by deduplicate)
        else:
            try:
                self.con = sqlite3.connect(f"{Path(path).resolve().as_uri()}?mode=ro", uri=True)
                self.con.execute("PRAGMA mmap_size=268435456")
                self.con.execute("PRAGMA query_only=ON")
            except sqlite3.Error as e:
                raise GatorError(f"Cannot open database {path}: {e}") from e
            self._check_version()
            self._dup = self._has_dup_table()

    def _durable_pragmas(self) -> None:
        self.con.execute("PRAGMA journal_mode=DELETE")
        self.con.execute("PRAGMA synchronous=FULL")
        self.con.execute("PRAGMA temp_store=MEMORY")
        self.con.execute("PRAGMA cache_size=-262144")
        self.con.execute("PRAGMA busy_timeout=120000")       # a save waits for the search threads that are reading blocks

    @classmethod
    def reader(cls, path: str) -> "GatorDB":
        """A read-only connection to a database that may still be under construction (no version check): for a thread that
        reads committed proteins while the build goes on (the background diamond makedb)."""
        self = cls.__new__(cls)
        self.path, self._single_tx, self._next_id = path, False, 0
        self.con = sqlite3.connect(f"{Path(path).resolve().as_uri()}?mode=ro", uri=True, timeout=120,
                                   check_same_thread=False)               # used by one thread at a time, closed by another
        self._dup = self._has_dup_table()
        return self

    @staticmethod
    def build_state(path: str) -> Optional[dict]:
        """None if there is no database file; else its meta rows ({} while a build is unfinished: no schema_version)."""
        if not os.path.exists(path):
            return None
        try:
            con = sqlite3.connect(path)
            try:
                return dict(con.execute("SELECT key,value FROM meta"))
            finally:
                con.close()
        except sqlite3.Error:
            return {}

    @classmethod
    def open_resume(cls, path: str) -> "GatorDB":
        """Re-open a database whose build was interrupted (``pre-gator-gc --resume``): committed batches are kept."""
        self = cls.__new__(cls)
        self.path, self._single_tx = path, False
        try:
            self.con = sqlite3.connect(path)
            self._durable_pragmas()
            top = self.con.execute("SELECT MAX(id) FROM cds").fetchone()[0]
            self._dup = self._has_dup_table()
        except sqlite3.Error as e:
            raise GatorError(f"Cannot resume from {path}: {e}. Delete it and start again.") from e
        self._next_id = (top or 0) + 1
        return self

    def set_meta(self, key: str, value) -> None:
        self.con.execute("INSERT OR REPLACE INTO meta VALUES (?,?)", (key, str(value)))

    def genome_count(self) -> int:
        return self.con.execute("SELECT COUNT(*) FROM genome").fetchone()[0]

    @classmethod
    def open_update(cls, path: str) -> "GatorDB":
        """Open an existing database for appending genomes (``pre-gator-gc --update``).

        Everything written until :meth:`finish_update` is ONE transaction: if the run dies, SQLite rolls the
        file back to its previous state the next time it is opened, so the database is never half-updated."""
        self = cls.__new__(cls)
        self.path = path
        self._single_tx = True
        try:
            self.con = sqlite3.connect(path, isolation_level=None)
            self.con.execute("PRAGMA synchronous=NORMAL")
            self.con.execute("PRAGMA cache_size=-262144")
            self._check_version()
            self.con.execute("BEGIN")
            top = self.con.execute("SELECT MAX(id) FROM cds").fetchone()[0]
            self._dup = self._has_dup_table()
        except sqlite3.Error as e:
            raise GatorError(f"Cannot open database {path} for update: {e}") from e
        self._next_id = (top or 0) + 1
        return self

    def genome_names(self) -> Set[str]:
        return {r[0] for r in self.con.execute("SELECT name FROM genome")}

    def shards(self) -> List[str]:
        """File names (relative to the database directory) of the delta DIAMOND databases added by --update."""
        raw = self.meta().get("shards")
        return [s["file"] for s in json.loads(raw)] if raw else []

    def shard_info(self) -> list:
        raw = self.meta().get("shards")
        return json.loads(raw) if raw else []

    def finish_update(self, shard: Optional[dict], n_genomes_added: int, n_cds_added: int, n_residues_added: int) -> None:
        """Record the new delta shard and the new totals, then commit everything at once."""
        meta = self.meta()
        shards = self.shard_info() + ([shard] if shard else [])
        old_res = meta.get("n_residues")
        values = {"shards": json.dumps(shards),
                  "n_cds": int(meta.get("n_cds", 0)) + n_cds_added,
                  "n_genomes": int(meta.get("n_genomes", 0)) + n_genomes_added,
                  "n_residues": (int(old_res) + n_residues_added) if old_res and str(old_res).isdigit() else "unknown",
                  "updated": time.strftime("%Y-%m-%d %H:%M:%S")}
        self.con.executemany("INSERT OR REPLACE INTO meta VALUES (?,?)", ((k, str(v)) for k, v in values.items()))
        self.con.execute("COMMIT")
        self.con.close()

    def clear_shards(self) -> None:
        """After --merge-shards: the main database holds everything again."""
        self.con.execute("INSERT OR REPLACE INTO meta VALUES ('shards', '[]')")
        self.con.execute("INSERT OR REPLACE INTO meta VALUES ('updated', ?)", (time.strftime("%Y-%m-%d %H:%M:%S"),))
        self.con.commit()

    def residue_count(self) -> Optional[int]:
        """Total residues of all proteins (for DIAMOND --dbsize), or None for databases built before it was recorded."""
        n = self.meta().get("n_residues")
        return int(n) if n and str(n).isdigit() else None

    # ------------------------------------------------------------------ write side
    def add_genome(self, name: str, path: str, size: int) -> int:
        return self.con.execute("INSERT INTO genome(name,path,size) VALUES (?,?,?)", (name, path, size)).lastrowid

    def add_contig(self, genome_id: int, name: str, length: int, byte_offset: int, nbytes: int) -> int:
        return self.con.execute(
            "INSERT INTO contig(genome_id,name,length,byte_offset,nbytes) VALUES (?,?,?,?,?)",
            (genome_id, name, length, byte_offset, nbytes)).lastrowid

    def add_cds(self, contig_id: int, rows: Iterable[tuple]) -> range:
        """rows: (start, end, strand, locus_tag, product, translation). Returns the integer ids assigned
        (consecutive, in row order) - these are the protein names used in the FASTA / DIAMOND database."""
        rows = list(rows)
        first = self._next_id
        self._next_id += len(rows)
        self.con.executemany("INSERT INTO cds VALUES (?,?,?,?,?,?,?,?)",
                             ((first + i, contig_id, *r) for i, r in enumerate(rows)))
        return range(first, first + len(rows))

    # ------------------------------------------------------------------ identical proteins
    def deduplicate(self, files, workers: int = 1, first_id: int = 0) -> Tuple[int, int]:
        """Group the proteins (from ``first_id``) that have identical sequences, from their fingerprints in ``files`` (a
        :class:`~gator_gc.data.protein_groups.FingerprintFiles`). The first one of each group (smallest id) is its
        representative: only representatives are searched, and their hits are copied to the others. Tables: ``dup`` (protein
        id -> its representative, for every protein that is a copy) and ``rep_copies`` (representative -> size of its group).
        An --update passes only its new proteins (they are grouped among themselves). Returns (number of copies, their
        residues). Safe to repeat after an interruption; the caller commits and then removes ``files``."""
        from .protein_groups import group_files, iter_loaded
        con = self.con
        self._spill_to_disk()
        files.flush()
        last = con.execute("SELECT MAX(id) FROM cds").fetchone()[0] or first_id
        con.execute("CREATE TABLE IF NOT EXISTS dup(id INTEGER PRIMARY KEY, rep INTEGER NOT NULL)")
        con.execute("CREATE TABLE IF NOT EXISTS rep_copies(rep INTEGER PRIMARY KEY, copies INTEGER NOT NULL)")
        con.execute("DELETE FROM dup WHERE id >= ?", (first_id,))
        con.execute("DELETE FROM rep_copies WHERE rep >= ?", (first_id,))
        n_dup, dup_res = group_files(files, first_id, last, workers)
        for rows in iter_loaded(files, "dup"):
            con.executemany("INSERT INTO dup VALUES (?,?)", rows)
        for rows in iter_loaded(files, "rep"):
            con.executemany("INSERT INTO rep_copies VALUES (?,?)", rows)
        con.execute("CREATE INDEX IF NOT EXISTS dup_rep ON dup(rep)")
        con.execute("DROP TABLE IF EXISTS fp_tmp")                  # (left by builds of an intermediate version)
        meta = self.meta()
        self.set_meta("dedup", 1)
        self.set_meta("n_dup", int(meta.get("n_dup") or 0) + n_dup)
        self.set_meta("n_dup_residues", int(meta.get("n_dup_residues") or 0) + dup_res)
        self._dup = True
        return n_dup, dup_res

    def add_modular(self, rows: Iterable[Tuple[int, bool, bool]]) -> None:
        self.con.executemany("INSERT INTO modular VALUES (?,?,?)", ((p, int(n), int(k)) for p, n, k in rows))

    def commit(self) -> None:
        if not self._single_tx:                       # update mode: one transaction, committed by finish_update()
            self.con.commit()

    def rollback(self) -> None:
        try:
            self.con.execute("ROLLBACK")
        except sqlite3.Error:
            pass

    def _spill_to_disk(self) -> None:
        """Big sorts (the final indexes) go to temporary files next to the database, not to memory or /tmp: for billions of
        proteins they need hundreds of GB."""
        self.con.execute("PRAGMA temp_store=FILE")
        try:
            folder = os.path.dirname(os.path.abspath(self.path)).replace("'", "''")
            self.con.execute(f"PRAGMA temp_store_directory='{folder}'")
        except sqlite3.Error:                               # (a SQLite built without this pragma: its default temporary directory)
            pass

    def finalize(self, **meta) -> None:
        """Create indexes (after loading: much faster), store metadata, close."""
        self.con.commit()
        self._spill_to_disk()
        self.con.executescript(_INDEXES)
        meta = {"schema_version": SCHEMA_VERSION, "created": time.strftime("%Y-%m-%d %H:%M:%S"), **meta}
        self.con.executemany("INSERT OR REPLACE INTO meta VALUES (?,?)", ((k, str(v)) for k, v in meta.items()))
        self.con.execute("PRAGMA journal_mode=DELETE")
        self.con.execute("ANALYZE")
        self.con.commit()
        self.con.close()

    # ------------------------------------------------------------------ read side
    def _check_version(self) -> None:
        try:
            version = self.meta().get("schema_version")
        except sqlite3.Error as e:
            raise GatorError(f"{self.path} is not a GATOR-GC database: {e}") from e
        if version != str(SCHEMA_VERSION):
            raise GatorError(f"Database schema {version} != expected {SCHEMA_VERSION}; rebuild it with pre-gator-gc")

    def meta(self) -> dict:
        return dict(self.con.execute("SELECT key,value FROM meta"))

    def genome(self, name: str) -> Optional[Tuple[str, int]]:
        """(path, size) of the indexed GenBank file."""
        return self.con.execute("SELECT path,size FROM genome WHERE name=?", (name,)).fetchone()

    def contig(self, genome: str, contig: str) -> Optional[ContigRow]:
        row = self.con.execute(
            "SELECT c.id,c.length,c.byte_offset,c.nbytes FROM contig c JOIN genome g ON g.id=c.genome_id "
            "WHERE g.name=? AND c.name=?", (genome, contig)).fetchone()
        return ContigRow(*row) if row else None

    def cds_in_range(self, contig_id: int, lo: int, hi: int) -> List[CdsRow]:
        """CDS lying entirely inside [lo, hi) in record order (same rule Biopython's slicing applies)."""
        cur = self.con.execute(
            "SELECT id,start_pos,end_pos,strand,locus,product,translation FROM cds "
            "WHERE contig_id=? AND start_pos>=? AND end_pos<=? ORDER BY id", (contig_id, lo, hi))
        return [CdsRow(*r) for r in cur]

    def protein_count(self) -> int:
        """Number of proteins (CDS rows): taken from the metadata written at build time, else counted."""
        n = self.meta().get("n_cds")
        if n and str(n).isdigit():
            return int(n)
        return self.con.execute("SELECT COUNT(*) FROM cds").fetchone()[0]

    def iter_proteins(self, first_id: int = 0, representatives: bool = False) -> Iterator[Tuple[int, str]]:
        """(protein id, sequence) for every CDS (from ``first_id``), in id order, streamed from disk (no FASTA file, constant
        memory)."""
        skip = " AND NOT EXISTS (SELECT 1 FROM dup WHERE dup.id = cds.id)" if representatives and self.dedup_active() else ""
        cur = self.con.execute("SELECT id, translation FROM cds WHERE id >= ? AND translation IS NOT NULL AND translation != ''"
                               + skip, (first_id,))
        cur.arraysize = 20000
        while True:
            rows = cur.fetchmany()
            if not rows:
                return
            yield from rows

    def _has_dup_table(self) -> bool:
        return self.con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='dup'").fetchone() is not None

    def dedup_active(self) -> bool:
        """True when identical proteins were grouped (tables ``dup`` / ``rep_copies``); older databases search everything.
        Known from the moment the database is opened, so search threads never touch this connection."""
        return bool(getattr(self, "_dup", False))

    def searched_stats(self) -> Tuple[int, int]:
        """(proteins, residues) that a search actually reads: everything, minus the copies of identical proteins."""
        meta = self.meta()
        total = self.protein_count()
        residues = self.residue_count() or total * 350
        if not self.dedup_active():
            return total, residues
        return total - int(meta.get("n_dup") or 0), residues - int(meta.get("n_dup_residues") or 0)

    def copies_in(self, lo: int, hi: int, own: bool = True) -> Dict[int, int]:
        """representative -> number of identical proteins it stands for (itself included), for representatives in [lo, hi)
        that have copies. Empty without grouping. ``own`` as in :meth:`fasta_chunk`."""
        if not self.dedup_active():
            return {}
        query = "SELECT rep, copies FROM rep_copies WHERE rep >= ? AND rep < ?"
        if not own:
            return dict(self.con.execute(query, (lo, hi)))
        con = sqlite3.connect(f"{Path(self.path).resolve().as_uri()}?mode=ro", uri=True, timeout=120)
        try:
            return dict(con.execute(query, (lo, hi)))
        finally:
            con.close()

    def copies_of(self, reps: Iterable[int], chunk: int = 900) -> Dict[int, List[int]]:
        """representative -> ids of the other proteins with the same sequence (only representatives that have copies)."""
        out: Dict[int, List[int]] = {}
        if not self.dedup_active():
            return out
        reps = sorted(set(int(r) for r in reps))
        for i in range(0, len(reps), chunk):
            part = reps[i:i + chunk]
            for rep, pid in self.con.execute(f"SELECT rep, id FROM dup WHERE rep IN ({','.join('?' * len(part))}) ORDER BY id", part):
                out.setdefault(rep, []).append(pid)
        return out

    @property
    def reads_from_other_threads(self) -> bool:
        """False while new proteins sit in an uncommitted transaction (``--update``): only this connection can see them."""
        return not self._single_tx

    def id_span(self, first_id: int = 0) -> int:
        """How many protein ids lie from ``first_id`` to the last one (ids of copies and of CDS without a protein included)."""
        first = self.con.execute("SELECT id FROM cds WHERE id >= ? ORDER BY id LIMIT 1", (first_id,)).fetchone()
        last = self.con.execute("SELECT id FROM cds ORDER BY id DESC LIMIT 1").fetchone()
        return 0 if first is None or last is None else last[0] - first[0] + 1

    def protein_id_ranges(self, first_id: int, step: int) -> Iterator[Tuple[int, int]]:
        """``(lo, hi)`` id ranges (``hi`` excluded) of ``step`` ids that together cover every protein from ``first_id``."""
        first = self.con.execute("SELECT id FROM cds WHERE id >= ? ORDER BY id LIMIT 1", (first_id,)).fetchone()
        last = self.con.execute("SELECT id FROM cds ORDER BY id DESC LIMIT 1").fetchone()
        if first is None or last is None:
            return
        for lo in range(first[0], last[0] + 1, max(1, step)):
            yield lo, min(lo + max(1, step), last[0] + 1)

    def fasta_chunk(self, lo: int, hi: int, own: bool = True) -> Tuple[int, bytes]:
        """``(number of proteins, FASTA text)`` of the proteins with ``lo <= id < hi`` (representatives only when identical
        proteins are grouped), assembled inside SQLite: no
        per-protein Python work, so many threads can read at once. ``own``: use a private read-only connection (safe from any
        thread, sees committed data only); False: this connection (main thread only; needed for an uncommitted ``--update``)."""
        query = ("SELECT COUNT(*), CAST(group_concat('>' || id || char(10) || translation, char(10)) || char(10) AS BLOB) "
                 "FROM cds WHERE id >= ? AND id < ? AND translation IS NOT NULL AND translation != ''"
                 + (" AND NOT EXISTS (SELECT 1 FROM dup WHERE dup.id = cds.id)" if self.dedup_active() else ""))
        if not own:
            n, text = self.con.execute(query, (lo, hi)).fetchone()
        else:
            con = sqlite3.connect(f"{Path(self.path).resolve().as_uri()}?mode=ro", uri=True, timeout=120)
            try:
                n, text = con.execute(query, (lo, hi)).fetchone()
            finally:
                con.close()
        return n, text or b""

    def fasta_chunks(self, first_id: int = 0, step: int = 50_000) -> Iterator[bytes]:
        """The proteins from ``first_id`` as FASTA text, in id order, ``step`` ids at a time (for ``diamond makedb``)."""
        for lo, hi in self.protein_id_ranges(first_id, step):
            n, text = self.fasta_chunk(lo, hi, own=self.reads_from_other_threads)
            if n:
                yield text

    def protein_stats(self, first_id: int = 0) -> Tuple[int, int]:
        """(number of proteins, total residues) from ``first_id`` on, counted in SQL."""
        n, residues = self.con.execute("SELECT COUNT(*), COALESCE(SUM(LENGTH(translation)), 0) FROM cds WHERE id >= ? "
                                       "AND translation IS NOT NULL AND translation != ''", (first_id,)).fetchone()
        return n, residues

    _LOOKUP_SQL = ("SELECT d.id,g.name,c.name,d.start_pos,d.end_pos,d.locus FROM cds d "
                   "JOIN contig c ON c.id=d.contig_id JOIN genome g ON g.id=c.genome_id WHERE d.id IN ({})")

    def cds_lookup(self, ids: Iterable[int], chunk: int = 900, threads: int = 1,
                   min_parallel: int = 20_000) -> Dict[int, Tuple[str, str, int, int, str]]:
        """id -> (genome name, contig name, start, end, locus_tag) for DIAMOND/HMM hit ids (primary-key lookups).

        Hits of a common query are spread over the whole database, so each is about one random disk read. With many ids
        they are read by ``threads`` read-only connections at once (SQLite releases the GIL while it reads; SSDs serve
        parallel random reads far faster than one at a time), with a progress bar."""
        ids = list(ids)
        parts = [ids[i:i + chunk] for i in range(0, len(ids), chunk)]
        out: Dict[int, Tuple[str, str, int, int, str]] = {}
        if threads <= 1 or len(ids) < min_parallel or self.path is None:
            for part in parts:
                for r in self.con.execute(self._LOOKUP_SQL.format(",".join("?" * len(part))), part):
                    out[r[0]] = r[1:]
            return out
        import threading
        from concurrent.futures import ThreadPoolExecutor

        from ..core.log import Progress
        local, cons = threading.local(), []
        uri = f"{Path(self.path).resolve().as_uri()}?mode=ro"

        def work(part):
            con = getattr(local, "con", None)
            if con is None:
                con = local.con = sqlite3.connect(uri, uri=True, timeout=120, check_same_thread=False)
                cons.append(con)
            return con.execute(self._LOOKUP_SQL.format(",".join("?" * len(part))), part).fetchall()
        bar = Progress("Locating hits", len(ids), "hits")
        done = 0
        try:
            with ThreadPoolExecutor(max_workers=min(threads, 32)) as ex:
                for part, rows in zip(parts, ex.map(work, parts)):
                    for r in rows:
                        out[r[0]] = r[1:]
                    done += len(part)
                    bar.set(done)
        finally:
            bar.close(summary=sys.exc_info()[0] is None)
            for con in cons:
                con.close()
        return out

    def translations(self, ids: Iterable[int], chunk: int = 900) -> Dict[int, str]:
        """id -> protein sequence (primary-key lookups)."""
        ids = list(ids)
        out: Dict[int, str] = {}
        for i in range(0, len(ids), chunk):
            part = ids[i:i + chunk]
            marks = ",".join("?" * len(part))
            out.update(self.con.execute(f"SELECT id, translation FROM cds WHERE id IN ({marks})", part))
        return out

    def _ranges_key(self) -> str:
        """What the genome id ranges depend on: the build/update times and the highest genome, contig and protein ids
        (each MAX(id) is one index lookup)."""
        m = self.meta()
        tops = [self.con.execute(f"SELECT MAX(id) FROM {t}").fetchone()[0] for t in ("genome", "contig", "cds")]
        return "|".join(str(x) for x in (m.get("created"), m.get("updated"), *tops))

    def ranges_cache_path(self) -> str:
        return os.path.splitext(os.path.abspath(self.path))[0] + ".genome_ranges.npz"

    def genome_id_ranges(self, chunk: int = 1_000_000):
        """genome_id_ranges, read from the cache next to the database when it matches this database; else computed (one
        scan of the CDS index: about 13 min for 7.6 billion CDS) and saved there for later runs (if the folder is
        writable)."""
        import numpy as np
        path, key = self.ranges_cache_path(), self._ranges_key()
        try:
            with np.load(path, allow_pickle=False) as z:
                if str(z["key"]) == key:
                    log.debug("Genome id ranges read from %s", path)
                    return (z["lo"], z["hi"], z["gid"]) if z["ok"] else None
        except (OSError, KeyError, ValueError):
            pass
        t0 = time.time()
        got = self._compute_genome_id_ranges(chunk)
        try:
            tmp = path + f".{os.getpid()}.tmp.npz"
            e = np.empty(0, dtype=np.int64)
            lo, hi, gid = got if got is not None else (e, e, e)
            np.savez(tmp, key=np.array(key), ok=np.array(got is not None), lo=lo, hi=hi, gid=gid)
            os.replace(tmp, path)
            log.info("Genome id ranges: computed in %.0f s and saved to %s (later runs read them from there)",
                     time.time() - t0, path)
        except OSError as err:
            log.info("Genome id ranges: computed in %.0f s; not saved (%s), so every run computes them", time.time() - t0, err)
        return got

    def _compute_genome_id_ranges(self, chunk: int = 1_000_000):
        """(first protein id, last protein id, genome id) of every genome with proteins, sorted by first id, or None.

        Proteins are numbered contig by contig as genomes are indexed (one writer), so every genome owns one block of
        consecutive ids and a hit's genome follows from its id alone (``np.searchsorted``), without a lookup per hit.
        Read from the indexes in two sequential scans. None when the blocks overlap (an unusual database): callers then
        look up every id."""
        import numpy as np

        g = np.array(self.con.execute("SELECT genome_id, MIN(id), MAX(id) FROM contig GROUP BY genome_id").fetchall(),
                     dtype=np.int64).reshape(-1, 3)
        if not len(g):
            return None
        order = np.argsort(g[:, 1], kind="stable")
        g = g[order]
        if np.any(g[1:, 1] <= g[:-1, 2]):                             # contigs of two genomes interleave
            return None
        lo = np.full(len(g), np.iinfo(np.int64).max)
        hi = np.full(len(g), -1, dtype=np.int64)
        cur = self.con.execute("SELECT contig_id, MIN(id), MAX(id) FROM cds GROUP BY contig_id")
        while True:
            rows = cur.fetchmany(chunk)
            if not rows:
                break
            r = np.asarray(rows, dtype=np.int64)
            k = np.searchsorted(g[:, 1], r[:, 0], side="right") - 1    # genome (row of g) of each contig
            if np.any(k < 0) or np.any(r[:, 0] > g[k, 2]):
                return None                                            # a contig outside every genome block
            np.minimum.at(lo, k, r[:, 1])
            np.maximum.at(hi, k, r[:, 2])
        has = hi >= 0
        lo, hi, gid = lo[has], hi[has], g[has, 0]
        order = np.argsort(lo, kind="stable")
        lo, hi, gid = lo[order], hi[order], gid[order]
        if np.any(lo[1:] <= hi[:-1]):                                  # protein blocks of two genomes overlap
            return None
        return lo, hi, gid

    def modular_ids(self) -> Tuple[Set[int], Set[int]]:
        """(protein ids that are full NRPS, protein ids that are full PKS)."""
        nrps, pks = set(), set()
        for protein, is_nrps, is_pks in self.con.execute("SELECT protein,is_nrps,is_pks FROM modular"):
            if is_nrps:
                nrps.add(protein)
            if is_pks:
                pks.add(protein)
        return nrps, pks

    def close(self) -> None:
        self.con.close()
