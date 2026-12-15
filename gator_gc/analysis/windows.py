"""Build gator windows from the SQLite index (one range query per window), and write window .gbff files by parsing only
the contig records that carry a window."""
from __future__ import annotations

import io
import logging
import multiprocessing
import os
import sys
from collections import deque
from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

from ..core.config import EDGE_THRESHOLD, FIELD_SEP, GENOME_SEP, KB, WINDOW_EXT, GatorConfig
from ..core.config import genome_id as genome_id_of
from ..core.exceptions import GenomeProcessingError
from ..core.procs import close_pool, make_pool
from ..data.fileio import FastaDBWriter, list_genomes
from ..data.gatordb import ContigRow, GatorDB
from ..data.genomefile import RecordReader
from ..core.log import Progress
from ..core.models import CDSMeta, Hit, WindowInfo, WindowSet

log = logging.getLogger(__name__)

Annotation = Tuple[Optional[str], bool, bool, Optional[str]]     # gator_query, nrps, pks, hit


@dataclass
class WindowSpec:
    number: int
    min_start: int
    max_end: int
    annotations: Dict[str, Annotation]       # composed locus -> gator_* values


class WindowBuilder:
    def __init__(self, cfg: GatorConfig, db: GatorDB, req_hits: Dict[str, List[Hit]],
                 opt_hits: Dict[str, List[Hit]], proteome: FastaDBWriter) -> None:
        self.cfg, self.db, self.proteome = cfg, db, proteome
        self.ext_bp = int(cfg.window_extension_kb * KB)
        # req first, then opt: an opt hit overrides a req hit on the same CDS
        self._hit_index = [self._index(req_hits), self._index(opt_hits)]

    @staticmethod
    def _index(hits_by_contig: Dict[str, List[Hit]]) -> Dict[str, Dict[str, List[Hit]]]:
        out: Dict[str, Dict[str, List[Hit]]] = {}
        for contig_id, hits in hits_by_contig.items():
            per_locus: Dict[str, List[Hit]] = defaultdict(list)
            for h in hits:
                per_locus[h.locus].append(h)
            out[contig_id] = per_locus
        return out

    @staticmethod
    def _annotate(per_locus: List[Dict[str, List[Hit]]], locus: str) -> Annotation:
        """gator_* values of one CDS from its contig's hits (req, then opt)."""
        query, nrps, pks = None, False, False
        names: List[str] = []                       # a protein hit by several queries/HMMs lists all of them
        for index in per_locus:
            for h in index.get(locus, ()):
                query = h.query_type
                nrps, pks = nrps or h.is_nrps, pks or h.is_pks
                if not h.is_nrps and not h.is_pks and h.query_protein not in names:
                    names.append(h.query_protein)
        return query, nrps, pks, ", ".join(names) if names and not (nrps or pks) else None

    # ------------------------------------------------------------------ public
    def build(self, final_windows: List[List[Hit]]) -> WindowSet:
        os.makedirs(self.cfg.genbanks_dir, exist_ok=True)
        jobs = []
        for hits in final_windows:
            genome_id, contig = hits[0].genome_contig_id.split(FIELD_SEP)
            jobs.append((genome_id, contig, hits))
        jobs.sort(key=lambda j: (j[0], j[1], min(h.start_position for h in j[2])))   # deterministic numbering

        result, number = WindowSet(), 0
        bar = Progress("Building windows", len(jobs), "windows")
        try:
            for genome_id, contig, hits, ctg, lo, hi, rows in self._prefetch(jobs):
                number += 1
                self._build_one(number, genome_id, ctg, hits, result, lo, hi, rows)
                result.where[window_name(number, genome_id)] = (genome_id, contig, lo)
                bar.set(number)
        finally:
            bar.close(summary=sys.exc_info()[0] is None)
        return result

    BATCH = 2048                                     # windows read ahead per batch (two batches in flight)

    def _fetch(self, db: GatorDB, job):
        """The database part of one window: its contig and the CDS in its range (runs on a reader thread)."""
        genome_id, contig, hits = job
        ctg = db.contig(genome_id, contig)
        if ctg is None:
            raise GenomeProcessingError(f"Contig '{contig}' of genome '{genome_id}' is not in the database index; "
                                        "were the hits and the index built from the same genomes?")
        lo = max(0, min(h.start_position for h in hits) - self.ext_bp)
        hi = min(max(h.end_position for h in hits) + self.ext_bp, ctg.length)
        return genome_id, contig, hits, ctg, lo, hi, db.cds_in_range(ctg.id, lo, hi)

    def _prefetch(self, jobs):
        """Every window's database rows, in job order. Windows of a common query are spread over the whole database
        (about one random disk read each), so with many windows several read-only connections read ahead in batches
        while this thread builds the windows in order: numbering and output are identical to reading one by one."""
        threads = min(self.cfg.threads, 32)
        if threads <= 1 or len(jobs) < 2 * self.BATCH or not getattr(self.db, "path", None):
            for job in jobs:
                yield self._fetch(self.db, job)
            return
        import threading
        from concurrent.futures import ThreadPoolExecutor
        local, readers = threading.local(), []

        def fetch(job):
            db = getattr(local, "db", None)
            if db is None:
                db = local.db = GatorDB.reader(self.db.path)
                readers.append(db)
            return self._fetch(db, job)
        batches = [jobs[i:i + self.BATCH] for i in range(0, len(jobs), self.BATCH)]
        try:
            with ThreadPoolExecutor(max_workers=threads) as ex:
                ahead = deque(ex.map(fetch, b) for b in batches[:2])
                for k in range(len(batches)):
                    results = ahead.popleft()
                    if k + 2 < len(batches):
                        ahead.append(ex.map(fetch, batches[k + 2]))
                    yield from results
        finally:
            for db in readers:
                db.con.close()

    # ------------------------------------------------------------------ internals
    def _build_one(self, number: int, genome_id: str, ctg: ContigRow, hits: List[Hit], result: WindowSet,
                   min_start: int, max_end: int, rows) -> None:
        name = window_name(number, genome_id)
        contig_id = hits[0].genome_contig_id
        suffix = f"{GENOME_SEP}{genome_id}"
        per_locus = [index.get(contig_id, {}) for index in self._hit_index]

        cds_list: List[CDSMeta] = []
        for row in rows:
            locus = row.locus_tag + suffix
            ann = self._annotate(per_locus, locus)
            cds_list.append(CDSMeta(
                row.start - min_start, row.end - min_start, row.strand, locus, row.product or "no_annotation",
                ann[0], ann[1], ann[2], ann[3],
                row.start <= EDGE_THRESHOLD or row.end >= ctg.length - EDGE_THRESHOLD, row.id))
            if row.translation:
                self.proteome.write(name, f"{number}|{row.id}", row.translation)
            result.locus_to_window[locus] = number

        result.info[name] = WindowInfo(name, max_end - min_start, cds_list)
        if number % 100 == 0:                       # one line per 100 windows (a big run has hundreds of thousands)
            log.debug("Built %d windows (latest: %s, %d CDS)", number, name, len(cds_list))


def window_name(number: int, genome_id: str) -> str:
    """'window_3--G2.gbff' for genome 'G2.gbk' (or 'G2.gbff'): the window's name and the name of its GenBank file."""
    return f"window_{number}--{os.path.splitext(genome_id)[0]}{WINDOW_EXT}"


def write_genbanks(cfg: GatorConfig, db: GatorDB, windows: WindowSet, names) -> int:
    """Window GenBank files (-wgbff), written after the deduplication for the given windows: each window's contig is
    read from its genome file and cut, as before, by up to ``cfg.threads`` processes (one genome per task). Same files as
    writing them while building the windows. Returns the number written."""
    os.makedirs(cfg.genbanks_dir, exist_ok=True)
    by_genome: Dict[str, Dict[str, List[WindowSpec]]] = {}
    for name in names:
        info, where = windows.info.get(name), windows.where.get(name)
        if info is None or where is None:
            continue
        genome_id, contig, start = where
        ann = {c.locus: (c.gator_query, c.gator_nrps, c.gator_pks, c.gator_hit) for c in info.cds}
        by_genome.setdefault(genome_id, {}).setdefault(contig, []).append(
            WindowSpec(info.number, start, start + info.record_length, ann))
    writer = GenbankWindowWriter(cfg, db)
    workers = cfg.threads if cfg.threads > 1 else 0
    ctx = multiprocessing.get_context("fork") if sys.platform == "linux" else None
    tasks = []                                       # (genome, its contigs, windows, bytes of GenBank text to parse)
    for genome_id in sorted(by_genome):
        items = []
        for contig in sorted(by_genome[genome_id]):
            ctg = db.contig(genome_id, contig)
            if ctg is None:
                raise GenomeProcessingError(f"Contig '{contig}' of genome '{genome_id}' is not in the database index")
            items.append((contig, ctg, sorted(by_genome[genome_id][contig], key=lambda s: s.number)))
        tasks.append((genome_id, items, sum(len(s) for _, _, s in items), sum(c.nbytes for _, c, _ in items)))
    total = sum(t[2] for t in tasks)
    pool = make_pool(workers, ctx) if workers else None
    pending: deque = deque()
    # the time goes into parsing contig records: the ETA follows their bytes, not the number of windows
    bar = Progress("Writing GenBank files", total, "windows", work=sum(t[3] for t in tasks))
    try:
        for genome_id, items, n, nbytes in tasks:
            if pool is not None:
                pending.append((pool.submit(writer.write_genome, genome_id, items, writer._path(genome_id)), n, nbytes))
                while len(pending) > 2 * workers:                       # bounded queue: memory stays small
                    _finished(pending, bar)
            else:
                writer.write_genome(genome_id, items)
                bar.update(n, work=nbytes)
        while pending:
            _finished(pending, bar)
    finally:
        if pool is not None:
            close_pool(pool, failed=sys.exc_info()[0] is not None)
        bar.close(summary=sys.exc_info()[0] is None)
    return total


def _finished(pending: deque, bar: Progress) -> None:
    """Wait for the oldest GenBank task; re-raises a worker's error (e.g. a changed genome file)."""
    future, n, nbytes = pending.popleft()
    future.result()
    bar.update(n, work=nbytes)


class GenbankWindowWriter:
    """Writes ``window_N--<genome id>`` GenBank slices. Per genome the file is opened once and its contig records
    are read in ascending offset order (one sequential pass, also for .gz/.xz); only contigs that carry a window are
    parsed, one record at a time."""

    def __init__(self, cfg: GatorConfig, db: GatorDB) -> None:
        self.cfg, self.db = cfg, db
        self.relocated = {genome_id_of(p): p for p in list_genomes(cfg.genomes)} if cfg.genomes else {}

    def _path(self, gid: str) -> str:
        info = self.db.genome(gid)
        if info is None:
            raise GenomeProcessingError(f"Genome '{gid}' is not in the database index")
        path, size = info
        relocated = gid in self.relocated
        path = self.relocated.get(gid, path)
        if not os.path.isfile(path):
            raise GenomeProcessingError(f"GenBank file not found: {path}. If the genomes moved, pass their "
                                        "location with -g (gator-gc or gator-gc-genbanks).")
        if not relocated and os.path.getsize(path) != size:       # relocated copies may be (de)compressed: record check below
            raise GenomeProcessingError(f"{path} changed since it was indexed (size differs); rebuild the database.")
        return path

    def __getstate__(self) -> dict:
        state = self.__dict__.copy()
        state["db"] = None                           # an open SQLite connection cannot be sent to a worker process
        return state

    def write_genome(self, gid: str, items: List[Tuple[str, ContigRow, List[WindowSpec]]], path: Optional[str] = None) -> None:
        """``path`` (resolved in the parent with :meth:`_path`) lets a worker process write without the database."""
        from Bio import SeqIO                       # lazy: only needed for .gbff output

        path = path or self._path(gid)
        with RecordReader(path) as reader:
            for contig, ctg, specs in sorted(items, key=lambda it: it[1].byte_offset):
                self._write_contig(SeqIO, path, gid, contig, reader.read(ctg.byte_offset, ctg.nbytes), specs)

    def _write_contig(self, SeqIO, path: str, gid: str, contig: str, text: str, specs: List[WindowSpec]) -> None:
        rec = SeqIO.read(io.StringIO(text), "genbank")
        if rec.id != contig:
            raise GenomeProcessingError(f"Index mismatch in {path}: expected contig {contig}, found {rec.id}. Rebuild the database.")
        for feat in rec.features:
            if feat.type == "CDS":
                feat.qualifiers["contig_edge"] = (int(feat.location.start) <= EDGE_THRESHOLD
                                                  or int(feat.location.end) >= len(rec) - EDGE_THRESHOLD)
        suffix = f"{GENOME_SEP}{gid}"
        for spec in specs:
            window = rec[spec.min_start:spec.max_end]
            for feature in window.features:
                if feature.type != "CDS":
                    continue
                q = feature.qualifiers = {k: (list(v) if isinstance(v, list) else v) for k, v in feature.qualifiers.items()}
                for key in ("locus_tag", "protein_id"):
                    if q.get(key):
                        q[key] = [q[key][0] + suffix] + q[key][1:]
                locus = (q.get("locus_tag") or [""])[0] or (q.get("protein_id") or [""])[0]
                query, nrps, pks, hit = spec.annotations.get(locus, (None, False, False, None))
                q.update(gator_query=query, gator_nrps=nrps, gator_pks=pks, gator_hit=hit, gator_window=spec.number)
            SeqIO.write(window, os.path.join(self.cfg.genbanks_dir, window_name(spec.number, gid)), "genbank")
