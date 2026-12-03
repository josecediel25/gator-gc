"""SQLite genome index: written once by pre-gator-gc, read by gator-gc.

Why: gator-gc used to re-parse GenBank files to rebuild windows. Everything it needs is stored here:
  * ``contig``  - length plus the byte range of the record inside its GenBank file
                  (so a window .gbff needs ONE record parsed, not the whole genome);
  * ``cds``     - one row per CDS; its integer ``id`` IS the protein name in the FASTA / DIAMOND database
                  (headers are ">123456", not locus|genome|start|end|contig), coordinates, strand, product and
                  translation, indexed by (contig, start)
                  (a window is one range query, no GenBank parsing at all);
  * ``modular`` - proteins that are full NRPS and/or PKS (replaces the huge .domtblout text file).
"""
from __future__ import annotations

import json
import logging
import os
import sqlite3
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
            if durable:      # --resume: every committed batch must survive a crash
                self._durable_pragmas()
            else:            # bulk-load settings: the file is rebuilt from scratch if the run dies, so durability is irrelevant
                self.con.execute("PRAGMA journal_mode=OFF")
                self.con.execute("PRAGMA synchronous=OFF")
            self.con.execute("PRAGMA temp_store=MEMORY")
            self.con.execute("PRAGMA cache_size=-262144")
            self.con.executescript(_SCHEMA)
        else:
            try:
                self.con = sqlite3.connect(f"{Path(path).resolve().as_uri()}?mode=ro", uri=True)
                self.con.execute("PRAGMA mmap_size=268435456")
                self.con.execute("PRAGMA query_only=ON")
            except sqlite3.Error as e:
                raise GatorError(f"Cannot open database {path}: {e}") from e
            self._check_version()

    def _durable_pragmas(self) -> None:
        self.con.execute("PRAGMA journal_mode=DELETE")
        self.con.execute("PRAGMA synchronous=FULL")
        self.con.execute("PRAGMA temp_store=MEMORY")
        self.con.execute("PRAGMA cache_size=-262144")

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

    def finalize(self, **meta) -> None:
        """Create indexes (after loading: much faster), store metadata, close."""
        self.con.commit()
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

    def iter_proteins(self, first_id: int = 0) -> Iterator[Tuple[int, str]]:
        """(protein id, sequence) for every CDS (from ``first_id``), in id order, streamed from disk (no FASTA file, constant
        memory)."""
        cur = self.con.execute("SELECT id, translation FROM cds WHERE id >= ? AND translation IS NOT NULL AND translation != ''",
                               (first_id,))
        cur.arraysize = 20000
        while True:
            rows = cur.fetchmany()
            if not rows:
                return
            yield from rows

    def protein_stats(self, first_id: int = 0) -> Tuple[int, int]:
        """(number of proteins, total residues) from ``first_id`` on, counted in SQL."""
        n, residues = self.con.execute("SELECT COUNT(*), COALESCE(SUM(LENGTH(translation)), 0) FROM cds WHERE id >= ? "
                                       "AND translation IS NOT NULL AND translation != ''", (first_id,)).fetchone()
        return n, residues

    def cds_lookup(self, ids: Iterable[int], chunk: int = 900) -> Dict[int, Tuple[str, str, int, int, str]]:
        """id -> (genome name, contig name, start, end, locus_tag) for DIAMOND/HMM hit ids (primary-key lookups)."""
        ids = list(ids)
        out: Dict[int, Tuple[str, str, int, int, str]] = {}
        for i in range(0, len(ids), chunk):
            part = ids[i:i + chunk]
            marks = ",".join("?" * len(part))
            for r in self.con.execute(
                    "SELECT d.id,g.name,c.name,d.start_pos,d.end_pos,d.locus FROM cds d "
                    "JOIN contig c ON c.id=d.contig_id JOIN genome g ON g.id=c.genome_id "
                    f"WHERE d.id IN ({marks})", part):
                out[r[0]] = r[1:]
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
