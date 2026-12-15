"""SQLite genome index (.gatordb): written by pre-gator-gc, read by gator-gc. Table layout: see ``_SCHEMA``."""
from __future__ import annotations

import hashlib
import json
import logging
import os
import sqlite3
import sys
import time
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, NamedTuple, Optional, Sequence, Set, Tuple

from ..core.exceptions import GatorError

log = logging.getLogger(__name__)

SCHEMA_VERSION = 3

# cds.rep: the protein holding the CDS's sequence (the id of the first CDS with that sequence; NULL without one).
# protein: each distinct sequence once, under that id (its DIAMOND name), with copies = CDS sharing it.
# protein_fp: fingerprint -> protein. product: each name once. modular: NRPS/PKS CDS ids, copies included.
_SCHEMA = """
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE genome(id INTEGER PRIMARY KEY, name TEXT NOT NULL, path TEXT NOT NULL, size INTEGER NOT NULL);
CREATE TABLE contig(id INTEGER PRIMARY KEY, genome_id INTEGER NOT NULL, name TEXT NOT NULL,
                    length INTEGER NOT NULL, byte_offset INTEGER NOT NULL, nbytes INTEGER NOT NULL);
CREATE TABLE cds(id INTEGER PRIMARY KEY, contig_id INTEGER NOT NULL, start_pos INTEGER NOT NULL,
                 end_pos INTEGER NOT NULL, strand INTEGER, locus TEXT NOT NULL, product INTEGER, rep INTEGER);
CREATE TABLE product(id INTEGER PRIMARY KEY, name TEXT NOT NULL);
CREATE TABLE protein(id INTEGER PRIMARY KEY, copies INTEGER NOT NULL, translation TEXT NOT NULL);
CREATE TABLE protein_fp(fp BLOB PRIMARY KEY, id INTEGER NOT NULL) WITHOUT ROWID;
CREATE TABLE modular(protein INTEGER PRIMARY KEY, is_nrps INTEGER NOT NULL, is_pks INTEGER NOT NULL);
"""
_REP_INDEX = "CREATE INDEX IF NOT EXISTS cds_rep ON cds(rep) WHERE rep IS NOT NULL AND rep != id"   # copies of a protein
_INDEXES = """
CREATE UNIQUE INDEX IF NOT EXISTS genome_name ON genome(name);
CREATE UNIQUE INDEX IF NOT EXISTS contig_key ON contig(genome_id, name);
CREATE INDEX IF NOT EXISTS cds_range ON cds(contig_id, start_pos);
""" + _REP_INDEX + ";\n"


def fingerprint(seq: str) -> bytes:
    """128-bit fingerprint of a protein sequence (identical sequences, identical fingerprints; a chance match between two
    different sequences is about 1e-20 even for billions of proteins)."""
    return hashlib.blake2b(seq.encode(), digest_size=16).digest()


def _writer_cache_kib() -> int:
    """SQLite page cache for a connection that writes (build, --update): every new CDS looks up its sequence in
    ``protein_fp``, a table that reaches several GB for large collections. Measured: once the table outgrows the cache,
    inserts and lookups slow about 3-fold. 1/8 of the machine's memory, between 256 MB and 16 GB."""
    try:
        ram = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        ram = 0
    return max(256 * 1024, min(16 * 1024 * 1024, ram // 8 // 1024))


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


# A block of proteins (lo <= id < hi), as read by the searches (also by their worker processes): (count, FASTA text)
# assembled inside SQLite, and protein -> copies (itself included) for those that have copies.
FASTA_SQL = ("SELECT COUNT(*), CAST(group_concat('>' || id || char(10) || translation, char(10)) || char(10) AS BLOB) "
             "FROM protein WHERE id >= ? AND id < ?")
COPIES_SQL = "SELECT id, copies FROM protein WHERE id >= ? AND id < ? AND copies > 1"


class GatorDB:
    """Open with ``GatorDB(path)`` to read, or ``GatorDB(path, create=True)`` to build."""

    def __init__(self, path: str, create: bool = False, durable: bool = False) -> None:
        self.path = path
        self._next_id = 1
        self._single_tx = False
        self.read_only = not create                # a finished database opened for searching (see protein_cuts)
        self.spare_dir: Optional[str] = None       # where cache files go if the database folder is read-only
        if create:
            self.con = sqlite3.connect(path)
            self.con.execute("PRAGMA page_size=65536")      # measured: storing 33% faster, grouping/indexes 20% faster, file 6% smaller
            if durable:      # --resume: every committed batch must survive a crash
                self._durable_pragmas()
            else:            # bulk-load settings: the file is rebuilt from scratch if the run dies, so durability is irrelevant
                self.con.execute("PRAGMA journal_mode=OFF")
                self.con.execute("PRAGMA synchronous=OFF")
            self.con.execute("PRAGMA temp_store=MEMORY")
            self.con.execute(f"PRAGMA cache_size=-{_writer_cache_kib()}")
            self.con.executescript(_SCHEMA)
        else:
            try:
                self.con = sqlite3.connect(f"{Path(path).resolve().as_uri()}?mode=ro", uri=True)
                self.con.execute("PRAGMA mmap_size=268435456")
                self.con.execute("PRAGMA query_only=ON")
            except sqlite3.Error as e:
                raise GatorError(f"Cannot open database {path}: {e}") from e
            self._check_version()
        self._writer_state()

    def _writer_state(self) -> None:
        """What add_cds keeps between calls: product ids, copy counts not yet written, and this session's totals."""
        self._products: Optional[Dict[str, int]] = None          # loaded on first use (an update or a resumed build)
        self._copies: Dict[int, int] = {}                        # protein id -> copies added since the last commit
        self.new_proteins = self.new_residues = 0                # distinct sequences stored by this session
        self.n_copies = self.copy_residues = 0                   # CDS of this session that reuse a stored sequence

    def _durable_pragmas(self) -> None:
        self.con.execute("PRAGMA journal_mode=DELETE")
        self.con.execute("PRAGMA synchronous=FULL")
        self.con.execute("PRAGMA temp_store=MEMORY")
        self.con.execute(f"PRAGMA cache_size=-{_writer_cache_kib()}")
        self.con.execute("PRAGMA busy_timeout=120000")       # a save waits for the search threads that are reading blocks

    @classmethod
    def reader(cls, path: str) -> "GatorDB":
        """A read-only connection to a database that may still be under construction (no version check): for a thread that
        reads committed proteins while the build goes on (the background diamond makedb)."""
        self = cls.__new__(cls)
        self.path, self._single_tx, self._next_id = path, False, 0
        self.con = sqlite3.connect(f"{Path(path).resolve().as_uri()}?mode=ro", uri=True, timeout=120,
                                   check_same_thread=False)               # used by one thread at a time, closed by another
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
        except sqlite3.Error as e:
            raise GatorError(f"Cannot resume from {path}: {e}. Delete it and start again.") from e
        self._next_id = (top or 0) + 1
        self._writer_state()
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
            self.con.execute(f"PRAGMA cache_size=-{_writer_cache_kib()}")
            self._check_version()
            self.con.execute("BEGIN")
            top = self.con.execute("SELECT MAX(id) FROM cds").fetchone()[0]
        except sqlite3.Error as e:
            raise GatorError(f"Cannot open database {path} for update: {e}") from e
        self._next_id = (top or 0) + 1
        self._writer_state()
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
        self.flush_copies()
        meta = self.meta()
        shards = self.shard_info() + ([shard] if shard else [])
        old_res = meta.get("n_residues")
        values = {"shards": json.dumps(shards),
                  "n_cds": int(meta.get("n_cds", 0)) + n_cds_added,
                  "n_genomes": int(meta.get("n_genomes", 0)) + n_genomes_added,
                  "n_residues": (int(old_res) + n_residues_added) if old_res and str(old_res).isdigit() else "unknown",
                  "n_proteins": int(meta.get("n_proteins", 0)) + self.new_proteins,
                  "n_protein_residues": int(meta.get("n_protein_residues", 0)) + self.new_residues,
                  "n_dup": int(meta.get("n_dup", 0)) + self.n_copies,
                  "n_dup_residues": int(meta.get("n_dup_residues", 0)) + self.copy_residues,
                  "updated": time.strftime("%Y-%m-%d %H:%M:%S")}
        self.con.executemany("INSERT OR REPLACE INTO meta VALUES (?,?)", ((k, str(v)) for k, v in values.items()))
        self.con.execute("COMMIT")
        self.con.close()

    def clear_shards(self) -> None:
        """After --merge-shards (on an :meth:`open_update` connection): no delta shards; commits and closes."""
        self.con.execute("INSERT OR REPLACE INTO meta VALUES ('shards', '[]')")
        self.con.execute("INSERT OR REPLACE INTO meta VALUES ('updated', ?)", (time.strftime("%Y-%m-%d %H:%M:%S"),))
        self.con.execute("COMMIT")
        self.con.close()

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

    def add_cds(self, contig_id: int, rows: Iterable[tuple], fps: Optional[Sequence] = None) -> range:
        """rows: (start, end, strand, locus_tag, product, translation); ``fps``: each translation's fingerprint (computed
        here when missing). Returns the integer ids assigned (consecutive, in row order). A sequence already stored (by
        any earlier CDS, this build or an earlier one) is not stored again: the CDS points to it (``rep``)."""
        rows = list(rows)
        first = self._next_id
        self._next_id += len(rows)
        prints = fps if fps is not None else [fingerprint(r[5]) if r[5] else None for r in rows]
        found = self._find_proteins([f for f in prints if f is not None])
        products = self._product_ids(r[4] for r in rows)
        out, new_p, new_fp = [], [], []
        for i, r in enumerate(rows):
            cid, seq, fp = first + i, r[5], prints[i]
            rep = None
            if fp is not None:
                rep = found.get(fp)
                if rep is None:                              # a new sequence: stored under this CDS id
                    rep = found[fp] = cid
                    new_p.append((cid, 1, seq))
                    new_fp.append((fp, cid))
                    self.new_proteins += 1
                    self.new_residues += len(seq)
                else:
                    if self._single_tx:                      # --update: few rows, counted as they come
                        self._copies[rep] = self._copies.get(rep, 0) + 1   # a build counts them once at the end
                    self.n_copies += 1
                    self.copy_residues += len(seq)
            out.append((cid, contig_id, r[0], r[1], r[2], r[3], products.get(r[4]) if r[4] else None, rep))
        self.con.executemany("INSERT INTO cds VALUES (?,?,?,?,?,?,?,?)", out)
        if new_p:
            self.con.executemany("INSERT INTO protein VALUES (?,?,?)", new_p)
            self.con.executemany("INSERT INTO protein_fp VALUES (?,?)", new_fp)
        return range(first, first + len(rows))

    def _find_proteins(self, prints: List[bytes], chunk: int = 900) -> Dict[bytes, int]:
        """fingerprint -> protein id for the fingerprints already stored (one indexed lookup each)."""
        out: Dict[bytes, int] = {}
        uniq = list(dict.fromkeys(prints))
        for i in range(0, len(uniq), chunk):
            part = uniq[i:i + chunk]
            out.update(self.con.execute(f"SELECT fp, id FROM protein_fp WHERE fp IN ({','.join('?' * len(part))})", part))
        return out

    def _product_ids(self, names: Iterable[Optional[str]]) -> Dict[str, int]:
        if self._products is None:
            self._products = {n: i for i, n in self.con.execute("SELECT id, name FROM product")}
            self._top_product = max(self._products.values(), default=0)
        new = [n for n in dict.fromkeys(names) if n and n not in self._products]
        if new:                                     # (no max() over all ids per call: millions of names in a large build)
            rows = [(self._top_product + k + 1, n) for k, n in enumerate(new)]
            self._top_product += len(rows)
            self.con.executemany("INSERT INTO product VALUES (?,?)", rows)
            self._products.update({n: i for i, n in rows})
        return self._products

    def flush_copies(self) -> None:
        """Write the copy counts gathered by an --update so far (in the same transaction as their CDS)."""
        if self._copies:
            self.con.executemany("UPDATE protein SET copies = copies + ? WHERE id = ?",
                                 ((n, p) for p, n in self._copies.items()))
            self._copies = {}

    def count_copies(self) -> None:
        """After a build: each protein's number of CDS, in one ordered pass over the copies index (counting while indexing
        meant scattered updates at every commit: measured 60x slower). Sets, does not add: safe to repeat."""
        self.con.execute("UPDATE protein SET copies = c.n FROM (SELECT rep, COUNT(*) + 1 AS n FROM cds INDEXED BY cds_rep "
                         "WHERE rep IS NOT NULL AND rep != id GROUP BY rep) AS c WHERE protein.id = c.rep")

    def create_rep_index(self) -> None:
        """The index that finds the copies of a protein (needed by searches): built once after indexing (much faster than
        maintaining it during the bulk load); an --update finds it there and keeps it current."""
        self._spill_to_disk()
        self.con.execute(_REP_INDEX)

    def modular_for_copies(self, first_id: int = 0) -> int:
        """Copies (CDS from ``first_id`` whose sequence is stored under another id) get their protein's NRPS/PKS flags,
        in SQL. A build (``first_id`` 0) walks the NRPS/PKS proteins through the copies index; an --update scans its new
        CDS. Returns the rows added."""
        if first_id:
            sql = ("INSERT INTO modular SELECT c.id, m.is_nrps, m.is_pks FROM cds c CROSS JOIN modular m "
                   "WHERE c.id >= ? AND m.protein = c.rep AND c.rep != c.id")
        else:
            sql = ("INSERT INTO modular SELECT c.id, m.is_nrps, m.is_pks FROM modular m CROSS JOIN cds c INDEXED BY cds_rep "
                   "WHERE c.rep = m.protein AND c.rep IS NOT NULL AND c.rep != c.id AND c.id >= ?")
        return self.con.execute(sql, (first_id,)).rowcount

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
        """Create indexes (after loading: much faster), store metadata, close. ``n_proteins``/``n_protein_residues``
        default to the distinct proteins stored by this connection."""
        meta.setdefault("n_proteins", self.new_proteins)
        meta.setdefault("n_protein_residues", self.new_residues)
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
            raise GatorError(f"{self.path} was built by an older pre-gator-gc; rebuild it with this version")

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
            "SELECT c.id, c.start_pos, c.end_pos, c.strand, c.locus, n.name, p.translation FROM cds c "
            "LEFT JOIN product n ON n.id = c.product LEFT JOIN protein p ON p.id = c.rep "
            "WHERE c.contig_id=? AND c.start_pos>=? AND c.end_pos<=? ORDER BY c.id", (contig_id, lo, hi))
        return [CdsRow(*r) for r in cur]

    def protein_count(self) -> int:
        """Number of proteins (CDS rows): taken from the metadata written at build time, else counted."""
        n = self.meta().get("n_cds")
        if n and str(n).isdigit():
            return int(n)
        return self.con.execute("SELECT COUNT(*) FROM cds").fetchone()[0]

    def iter_proteins(self, first_id: int = 0) -> Iterator[Tuple[int, str]]:
        """(protein id, sequence) of every distinct protein from ``first_id``, in id order, streamed."""
        cur = self.con.execute("SELECT id, translation FROM protein WHERE id >= ? ORDER BY id", (first_id,))
        cur.arraysize = 20000
        while True:
            rows = cur.fetchmany()
            if not rows:
                return
            yield from rows

    def searched_stats(self) -> Tuple[int, int]:
        """(proteins, residues) that a search actually reads: the distinct proteins (from the metadata)."""
        meta = self.meta()
        return int(meta["n_proteins"]), int(meta["n_protein_residues"])

    def copies_in(self, lo: int, hi: int, own: bool = True) -> Dict[int, int]:
        """protein -> number of CDS sharing it (itself included), for proteins in [lo, hi) that have copies.
        ``own`` as in :meth:`fasta_chunk`."""
        query = COPIES_SQL
        if not own:
            return dict(self.con.execute(query, (lo, hi)))
        con = sqlite3.connect(f"{Path(self.path).resolve().as_uri()}?mode=ro", uri=True, timeout=120)
        try:
            return dict(con.execute(query, (lo, hi)))
        finally:
            con.close()

    def copies_of(self, reps: Iterable[int], chunk: int = 900) -> Dict[int, List[int]]:
        """protein -> ids of the other CDS with the same sequence (only proteins that have copies)."""
        out: Dict[int, List[int]] = {}
        reps = sorted(set(int(r) for r in reps))
        for i in range(0, len(reps), chunk):
            part = reps[i:i + chunk]
            for rep, pid in self.con.execute(f"SELECT rep, id FROM cds WHERE rep IN ({','.join('?' * len(part))}) "
                                             "AND rep != id ORDER BY id", part):
                out.setdefault(rep, []).append(pid)
        return out

    @property
    def reads_from_other_threads(self) -> bool:
        """False while new proteins sit in an uncommitted transaction (``--update``): only this connection can see them."""
        return not self._single_tx

    def protein_id_ranges(self, first_id: int, step: int) -> Iterator[Tuple[int, int]]:
        """``(lo, hi)`` id ranges (``hi`` excluded) of ``step`` ids that together cover every protein from ``first_id``."""
        first = self.con.execute("SELECT id FROM protein WHERE id >= ? ORDER BY id LIMIT 1", (first_id,)).fetchone()
        last = self.con.execute("SELECT id FROM protein ORDER BY id DESC LIMIT 1").fetchone()
        if first is None or last is None:
            return
        for lo in range(first[0], last[0] + 1, max(1, step)):
            yield lo, min(lo + max(1, step), last[0] + 1)

    def fasta_chunk(self, lo: int, hi: int, own: bool = True) -> Tuple[int, bytes]:
        """``(number of proteins, FASTA text)`` of the proteins with ``lo <= id < hi``, assembled inside SQLite (no per-protein
        Python work, so many threads can read at once). ``own``: a private read-only connection (any thread, committed data
        only); False: this connection (main thread only; needed for an uncommitted ``--update``)."""
        query = FASTA_SQL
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

    _LOOKUP_SQL = ("SELECT d.id,g.name,c.name,d.start_pos,d.end_pos,d.locus FROM cds d "
                   "JOIN contig c ON c.id=d.contig_id JOIN genome g ON g.id=c.genome_id WHERE d.id IN ({})")

    def cds_lookup(self, ids: Iterable[int], chunk: int = 900, threads: int = 1, min_parallel: int = 20_000,
                   bar=None) -> Dict[int, Tuple[str, str, int, int, str]]:
        """id -> (genome name, contig name, start, end, locus_tag) for DIAMOND/HMM hit ids (primary-key lookups).

        Hits of a common query are spread over the whole database, so each is about one random disk read. With many ids
        they are read by ``threads`` read-only connections at once (SQLite releases the GIL while it reads; SSDs serve
        parallel random reads far faster than one at a time), with a progress bar (``bar``: a caller's bar to advance,
        e.g. one bar over several calls; left open)."""
        ids = list(ids)
        parts = [ids[i:i + chunk] for i in range(0, len(ids), chunk)]
        out: Dict[int, Tuple[str, str, int, int, str]] = {}
        if threads <= 1 or len(ids) < min_parallel or self.path is None:
            for part in parts:
                for r in self.con.execute(self._LOOKUP_SQL.format(",".join("?" * len(part))), part):
                    out[r[0]] = r[1:]
                if bar is not None:
                    bar.update(len(part))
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
        own = bar is None
        if own:
            bar = Progress("Locating hits", len(ids), "hits")
        try:
            with ThreadPoolExecutor(max_workers=min(threads, 32)) as ex:
                for part, rows in zip(parts, ex.map(work, parts)):
                    for r in rows:
                        out[r[0]] = r[1:]
                    bar.update(len(part))
        finally:
            if own:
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
            out.update(self.con.execute(f"SELECT c.id, p.translation FROM cds c JOIN protein p ON p.id = c.rep "
                                        f"WHERE c.id IN ({marks})", part))
        return out

    def _ranges_key(self) -> str:
        """What the genome id ranges depend on: the build time and the highest genome, contig and CDS ids (every --update
        raises them; --merge-shards, which changes only 'updated', keeps the cache)."""
        tops = [self.con.execute(f"SELECT MAX(id) FROM {t}").fetchone()[0] for t in ("genome", "contig", "cds")]
        return "|".join(str(x) for x in (self.meta().get("created"), *tops))

    def ranges_cache_path(self) -> str:
        return os.path.splitext(os.path.abspath(self.path))[0] + ".genome_ranges.npz"

    def genome_id_ranges(self, chunk: int = 1_000_000):
        """:meth:`_compute_genome_id_ranges`, cached next to the database (computing scans the CDS index: ~13 min for 7.6
        billion CDS)."""
        import numpy as np
        path, key = self.ranges_cache_path(), self._ranges_key()
        try:
            with np.load(path, allow_pickle=False) as z:
                if str(z["key"]) == key:
                    log.debug("Genome id ranges read from %s", path)
                    return (z["lo"], z["hi"], z["gid"]) if z["ok"] else None
        except (OSError, KeyError, ValueError):
            pass
        log.info("Genome id ranges: computing them once for this database (one scan of the CDS index, ~15 min for "
                 "7.6 billion CDS); later runs read them from %s", path)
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

    CUTS_PER_FILE = 1_000_000          # about how many cut points are kept (8 MB); step = proteins / this

    def cuts_cache_path(self, folder: Optional[str] = None) -> str:
        name = os.path.splitext(os.path.basename(self.path))[0] + ".protein_cuts.npz"
        return os.path.join(folder or os.path.dirname(os.path.abspath(self.path)), name)

    def protein_cuts(self):
        """``(ids, step)``: ``ids[i]`` is the protein id of rank ``i * step`` in id order (rank 0: the first protein), so
        searches cut blocks of equal protein count without walking rows. Computed once (one pass over the protein ids) and
        saved next to the database (or in ``spare_dir`` if its folder is read-only); proteins added later by --update are
        appended (one pass over the new ids). Keyed by the build time: a rebuilt database computes them again."""
        import numpy as np
        meta = self.meta()
        top = self.con.execute("SELECT MAX(id) FROM protein").fetchone()[0]
        if top is None:
            return np.empty(0, dtype=np.int64), 1
        mem = getattr(self, "_cut_state", None)                    # computed earlier on this connection
        if "created" not in meta:                                  # a build (pre-gator-gc): in memory, saved once finished
            if mem is None or mem[2] != top:
                step = max(1, int(meta.get("build_n_proteins") or self.new_proteins or top) // self.CUTS_PER_FILE)
                t0 = time.time()
                ids, last, n = self._scan_cuts(-1, 0, step)
                self._cut_state = mem = (ids, step, last, n)
                log.info("Protein block cuts: %d proteins in %.0f s (kept for this build's searches)", n, time.time() - t0)
            return mem[0], mem[1]
        key = str(meta.get("created"))
        spare = getattr(self, "spare_dir", None)
        folders = [None] + ([spare] if spare else [])
        got = None
        for folder in folders:
            try:
                with np.load(self.cuts_cache_path(folder), allow_pickle=False) as z:
                    if str(z["key"]) == key and int(z["top"]) <= top:
                        got = z["ids"], int(z["step"]), int(z["top"]), int(z["n"])
                        break
            except (OSError, KeyError, ValueError):
                pass
        t0 = time.time()
        expected = int(meta.get("n_proteins") or 0)
        if got is not None and got[2] == top:
            return got[0], got[1]
        if got is None and mem is not None and mem[2] == top and (not expected or mem[3] == expected):
            got = mem                                               # computed during the build: saved, not scanned again
        if got is not None:                                         # proteins added by --update: only those are read
            ids, step, last, n = got
            more, last, n = self._scan_cuts(last, n, step)
            got = np.concatenate([ids, more]), step, last, n
            if expected and n != expected:                          # (not what the metadata says: start again)
                got = None
        if got is None:
            step = max(1, expected // self.CUTS_PER_FILE)
            log.info("Protein block cuts: computing them once for this database (one pass over the protein ids, a few "
                     "minutes for 250 million proteins); later runs read them from %s", self.cuts_cache_path())
            ids, last, n = self._scan_cuts(-1, 0, step)
            got = ids, step, last, n
        ids, step, last, n = got
        err = None
        for folder in folders:
            path = self.cuts_cache_path(folder)
            try:
                tmp = path + f".{os.getpid()}.tmp.npz"
                np.savez(tmp, key=np.array(key), ids=ids, step=np.array(step), top=np.array(last), n=np.array(n))
                os.replace(tmp, path)
                log.info("Protein block cuts: %d proteins in %.0f s, saved to %s", n, time.time() - t0, path)
                return ids, step
            except OSError as e:
                err = e
        log.info("Protein block cuts: %d proteins in %.0f s; not saved (%s), so every run computes them", n,
                 time.time() - t0, err)
        return ids, step

    def save_search_files(self) -> None:
        """The files searches read next to the database (genome id ranges, protein block cuts), made by pre-gator-gc when a
        build or --update finishes, so the first search does not compute them."""
        self.genome_id_ranges()
        self.protein_cuts()

    def _scan_cuts(self, after: int, rank: int, step: int):
        """Ids of the proteins above ``after`` whose rank (counting on from ``rank``) is a multiple of ``step``, with the
        last protein id and the new rank count (one ordered pass over the ids)."""
        import itertools
        import numpy as np
        cur = self.con.execute("SELECT id FROM protein WHERE id > ? ORDER BY id", (after,))
        ids = np.fromiter((r[0] for r in itertools.islice(cur, (-rank) % step, None, step)), dtype=np.int64)
        start = int(ids[-1]) if len(ids) else after
        tail, last = self.con.execute("SELECT COUNT(*), MAX(id) FROM protein WHERE id > ?", (start,)).fetchone()
        if len(ids):
            n = rank + (-rank) % step + (len(ids) - 1) * step + 1 + tail
        else:
            n = rank + tail
        return ids, (last if last is not None else start), n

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
