"""pyhmmer searches (blocks of proteins searched in worker processes): custom HMMs, NRPS/PKS domains, and a per-profile
hit cache. pyhmmer is imported lazily, so the rest of the package works without it."""
from __future__ import annotations

import hashlib
import importlib
import io
import itertools
import logging
import multiprocessing
import os
import signal
import sqlite3
import threading
import time
from collections import defaultdict
from collections.abc import Mapping
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from typing import Callable, Dict, FrozenSet, Iterable, Iterator, List, Optional, Sequence, Set, Tuple

import numpy as np

from ..core.config import MODULE_TYPE
from ..core.log import Progress
from ..core.exceptions import GatorError, UnknownDomainError
from .queries import HmmHits

log = logging.getLogger(__name__)

MIN_BLOCK_RESIDUES = 250_000        # smallest block worth a worker
CHUNK_RESIDUES = 16_000_000       # residues per target block; a worker process holds one at a time
_CUT = {"ga": ("gathering_available", "gathering"),
        "tc": ("trusted_available", "trusted"),
        "nc": ("noise_available", "noise")}


def pyhmmer_available() -> bool:
    try:
        import pyhmmer  # noqa: F401
    except ImportError:
        return False
    return True


def _s(x) -> str:
    return x.decode() if isinstance(x, (bytes, bytearray)) else str(x)


def count_records(fasta: str) -> int:
    with open(fasta, "rb") as fh:
        return sum(1 for line in fh if line.startswith(b">"))


def file_digest(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------ HMM library
class HmmLibrary:
    """Profiles from one or more HMM files (multi-model Pfam-style files are fine).

    ``aliases`` lets rules use the NAME, the accession (PF00668.25) or the version-less accession (PF00668).
    """

    def __init__(self) -> None:
        self.hmms: Dict[str, object] = {}
        self.source: Dict[str, str] = {}
        self.aliases: Dict[str, str] = {}
        self.accession: Dict[str, str] = {}

    def add_file(self, path: str, with_aliases: bool = True, wanted: Optional[Set[str]] = None,
                 why: str = "only those named in -rule") -> None:
        """Load the profiles of an HMM file. With ``wanted`` (the names written in -rule) only profiles whose name,
        accession or version-less accession is in it are kept: a 25,000-profile Pfam file used with a 3-term rule then
        costs 3 profiles of memory and search time, not 25,000."""
        import pyhmmer
        if not os.path.isfile(path):
            raise GatorError(f"HMM file not found: {path}")
        import contextlib
        import gzip
        n = scanned = 0
        with (gzip.open(path, "rb") if path.endswith(".gz") else contextlib.nullcontext(path)) as src, \
                pyhmmer.plan7.HMMFile(src) as hf:
            for hmm in hf:
                scanned += 1
                name = _s(hmm.name)
                acc = _s(hmm.accession) if getattr(hmm, "accession", None) else None
                if wanted is not None and not ({name, acc, acc.split(".")[0] if acc else None} & wanted):
                    continue
                if name in self.hmms:
                    raise GatorError(f"Duplicate HMM name '{name}' ({self.source[name]} and {path})")
                self.hmms[name], self.source[name] = hmm, path
                self.accession[name] = acc or ""
                if with_aliases:
                    for alias in {name, acc, acc.split(".")[0] if acc else None} - {None}:
                        if self.aliases.setdefault(alias, name) != name:
                            other = self.aliases[alias]
                            raise GatorError(
                                f"HMM identifier '{alias}' matches two different profiles: '{other}' "
                                f"(accession {self.accession.get(other) or 'none'}, in {self.source[other]}) and '{name}' "
                                f"(accession {acc or 'none'}, in {path}). Keep only one of them in the files you give, "
                                f"or name the one you mean in -rule by its profile name ('{other}' or '{name}').")
                n += 1
        if scanned == 0 or (n == 0 and wanted is None):
            raise GatorError(f"No HMM profiles found in {path}")
        if wanted is None:
            log.info("Loaded %d HMM profile(s) from %s", n, path)
        else:
            log.info("Loaded %d of %d HMM profile(s) from %s (%s)", n, scanned, path, why)


# ------------------------------------------------------------------ core search
def _threshold_groups(hmms: List, evalue: float, cutoff: str, trusted: Set[str] = frozenset()) -> List[Tuple[dict, List]]:
    """Profile groups with their thresholds. ``trusted``: names of profiles always filtered with their own trusted
    cutoff (TC), whatever ``cutoff`` says: the antiSMASH profiles, which carry antiSMASH's bit-score cutoffs there."""
    if trusted:
        own = [h for h in hmms if _s(h.name) in trusted]
        rest = [h for h in hmms if _s(h.name) not in trusted]
        return ([({"bit_cutoffs": "trusted"}, own)] if own else []) + (_threshold_groups(rest, evalue, cutoff) if rest else [])
    if cutoff == "evalue":
        return [({"_evalue": evalue}, list(hmms))]      # handled by the reproducible two-phase E-value logic below
    avail, option = _CUT[cutoff]
    with_cut, without = [], []
    for h in hmms:
        (with_cut if getattr(h.cutoffs, avail)() else without).append(h)
    if without:
        log.warning("%d HMM(s) have no %s cutoff; using E-value %g for them (e.g. %s)",
                    len(without), cutoff.upper(), evalue, _s(without[0].name))
    groups = []
    if with_cut:
        groups.append(({"bit_cutoffs": option}, with_cut))
    if without:
        groups.append(({"_evalue": evalue}, without))
    return groups


def _query_name(top) -> str:
    q = getattr(top, "query", None)
    return _s(q.name) if q is not None else _s(top.query_name)


def _hmm_stats(hit) -> Tuple[float, float]:
    """(full-sequence E-value, % of the profile covered by the best reported domain; NaN if unavailable)."""
    try:
        cover = _domain_cover(max((d for d in hit.domains if d.reported), key=lambda d: d.score))
    except (AttributeError, ValueError, TypeError):
        cover = float("nan")
    return float(hit.evalue), cover


_COUNT, _RAW = "\0count", "\0raw"     # markers of the intermediate records of the E-value threshold (see _resolve)
_MARK = "\0block"                      # emitted after the last record of a block when block boundaries are wanted (checkpoints)


def _domain_cover(d) -> float:
    try:
        aln = d.alignment
        return round(100.0 * (aln.hmm_to - aln.hmm_from + 1) / aln.hmm_length, 2)
    except (AttributeError, ZeroDivisionError, TypeError):
        return float("nan")


def _search_block(groups, block, total: int, weights: Optional[Dict[int, int]] = None) -> list:
    """Search every profile group against one block of target sequences (single-threaded; the C code releases the GIL).

    Bit-score-cutoff groups return final rows ``(profile, protein, full-sequence E-value, % of profile covered)``.
    E-value groups return intermediate records, because HMMER's conditional domain E-value (what ``-he``/``-e`` filter on)
    is p-value x domZ, where domZ = the number of reported sequences in the WHOLE search. That count is not known inside
    one block, so using the per-block count would make results depend on how the database was cut. Instead a block returns
    its reported-sequence count and, for each reported sequence, its domains' p-values (independent E-value / Z); the
    filter is applied by :func:`_resolve` once all blocks are done. Sequences that cannot pass (even with the smallest
    possible domZ, the block's own count) are dropped here to keep memory small.

    ``weights``: protein id -> number of identical proteins it stands for (when only one of each is searched); the count
    of reported sequences then counts every copy, so domZ - and the result - is the same as searching all of them."""
    import pyhmmer

    found: list = []
    for opts, group in groups:
        evalue = opts.get("_evalue")
        run_opts = {k: v for k, v in opts.items() if k != "_evalue"}
        for top in pyhmmer.hmmsearch(group, block, cpus=1, Z=total, **run_opts):
            name = _query_name(top)
            if evalue is None:                                # bit-score cutoffs: final rows, with each domain's place
                for hit in top:
                    doms = tuple((d.alignment.target_from - 1, d.alignment.target_to, float(d.score))
                                 for d in hit.domains if d.reported)
                    if doms:
                        found.append((name, _s(hit.name), *_hmm_stats(hit), doms))
                continue
            reported = [h for h in top if getattr(h, "reported", True)]
            n_rep = sum(weights.get(int(_s(h.name)), 1) for h in reported) if weights else len(reported)
            found.append((_COUNT, name, n_rep))
            for hit in reported:
                doms = tuple((d.i_evalue / total, float(d.score), _domain_cover(d)) for d in hit.domains)
                keep = tuple(x for x in doms if x[0] * n_rep <= evalue)               # lower bound of the final c-Evalue
                if keep:
                    found.append((_RAW, name, _s(hit.name), float(hit.evalue), keep))
    return found


def _resolve(items: Iterable, evalue: float) -> Iterator[Tuple[str, str, float, float]]:
    """Final hits from the block outputs: domZ of a profile = its reported sequences summed over all blocks, so the
    conditional domain E-value (p x domZ) - and with it the hit list - is the same for any block size or thread count."""
    counts: Dict[str, int] = defaultdict(int)
    raw: list = []
    for item in items:
        if item[0] == _COUNT:
            counts[item[1]] += item[2]
        elif item[0] == _RAW:
            raw.append(item)
        else:
            yield item
    for _, name, protein, seq_evalue, doms in raw:
        passing = [(score, cover) for p, score, cover in doms if p * counts[name] <= evalue]
        if passing:
            yield name, protein, seq_evalue, max(passing, key=lambda t: t[0])[1]


class _Tally:
    """Residues searched so far, for a progress bar. Blocks are few (about four per worker), so counting a block only
    when it is finished made the bar move in big steps and lag by the blocks in flight (first ETAs ~2x too long). A
    running block is credited with its search time so far x the speed measured on finished blocks (at most 99% of it).
    Blocks searched in worker processes are counted when they finish (:meth:`add`)."""

    def __init__(self, done: float = 0.0, unit: str = "residues") -> None:
        self.done, self._lock = float(done), threading.Lock()
        self.unit = unit                                   # what a block adds: its 'residues', or 'n' (proteins)
        self._running: Dict[object, Tuple[float, int]] = {}
        self._time = self._residues = 0.0                 # search time and residues of the finished blocks

    def start(self, block, residues: int) -> None:
        with self._lock:
            self._running[block] = (time.monotonic(), residues)

    def finish(self, block) -> None:
        with self._lock:
            t0, residues = self._running.pop(block)
            self.done += residues
            self._time += time.monotonic() - t0
            self._residues += residues

    def add(self, residues: int) -> None:
        with self._lock:
            self.done += residues

    def estimate(self) -> float:
        with self._lock:
            if not self._time:
                return self.done
            speed, now = self._residues / self._time, time.monotonic()
            return self.done + sum(min(0.99 * r, (now - t0) * speed) for t0, r in self._running.values())


def _work(groups, make, total: int, tally: Optional[_Tally] = None) -> list:
    """One block in a thread of this process (one worker, or tests whose stand-ins only exist here)."""
    block = make()
    if tally is not None:
        tally.start(make, getattr(make, tally.unit, 0))
    weights = getattr(make, "weights", None)
    found = _search_block(groups, block, total, weights) if weights else _search_block(groups, block, total)
    if tally is not None:
        tally.finish(make)
    return found


# ------------------------------------------------------------------ worker processes
# Reading + parsing a block holds the GIL most of the time: threads fed ~9 blocks/s at most, and fewer the more of them
# there were, so cheap searches left most cores idle. Each worker process reads (its own SQLite connection), parses and
# searches whole blocks; the main process only hands out id ranges and puts the results back in block order.
_W: dict = {}                          # a worker process's state (see _init)


def _ref(fn) -> Optional[str]:
    """'module:name' by which a worker process imports ``fn``; None for a stand-in it cannot import (made in a test)."""
    mod, name = getattr(fn, "__module__", None), getattr(fn, "__qualname__", "")
    if not mod or mod == "__main__" or "<" in name:
        return None
    try:
        obj = importlib.import_module(mod)
        for part in name.split("."):
            obj = getattr(obj, part)
    except (ImportError, AttributeError):
        return None
    return f"{mod}:{name}" if obj is fn else None


def _named(ref: str):
    mod, name = ref.split(":")
    obj = importlib.import_module(mod)
    for part in name.split("."):
        obj = getattr(obj, part)
    return obj


def _hmm_bytes(hmms) -> bytes:
    buf = io.BytesIO()
    for h in hmms:
        h.write(buf, binary=True)
    return buf.getvalue()


def _unpack(groups) -> list:
    out = []
    for opts, g in groups:
        if isinstance(g, bytes):
            from pyhmmer.plan7 import HMMFile
            with HMMFile(io.BytesIO(g)) as hf:
                g = list(hf)
        out.append((opts, g))
    return out


def _pack(groups) -> list:
    """The profile groups for the worker processes, sent once to each: pyhmmer HMMs in HMMER's binary format (every value
    exact, bit-score cutoffs included; checked by reading it back here), anything else as it is (pickled)."""
    try:
        packed = [(opts, _hmm_bytes(g)) for opts, g in groups]
        if [[_s(h.name) for h in g] for _, g in _unpack(packed)] == [[_s(h.name) for h in g] for _, g in groups]:
            return packed
    except Exception:  # noqa: BLE001 - objects without write() (tests), or a format that does not read back
        pass
    return groups


def _init(spec: dict) -> None:
    signal.signal(signal.SIGINT, signal.SIG_IGN)       # Ctrl-C: the main process stops the workers
    _W.clear()
    _W.update(groups=_unpack(spec["groups"]), total=spec["total"], search=_named(spec["search"]),
              parse=_named(spec["parse"]), con=None)
    if spec["path"]:
        from pathlib import Path
        _W["con"] = sqlite3.connect(f"{Path(spec['path']).resolve().as_uri()}?mode=ro", uri=True, timeout=120)


def _residues(text: bytes, n: int, lo: int) -> int:
    return max(0, len(text) - n * (len(str(lo)) + 3))           # minus the '>id' lines and newlines


def _load(task: tuple, con) -> Tuple[bytes, int, int, Optional[Dict[int, int]]]:
    """(FASTA text, proteins, residues, copies) of a task: ``("ids", lo, hi)`` and ``("list", ids)`` are read here, through
    ``con`` (fetchall: no read lock is kept between tasks), ``("text", n, text, copies, residues)`` came with it."""
    if task[0] == "text":
        _, n, text, weights, residues = task
        return text, n, residues, weights
    if task[0] == "list":
        return (*_read_ids(con, task[1]), None)
    from ..data.gatordb import COPIES_SQL, FASTA_SQL
    _, lo, hi = task
    n, text = con.execute(FASTA_SQL, (lo, hi)).fetchall()[0]
    text = text or b""
    return text, n, _residues(text, n, lo), dict(con.execute(COPIES_SQL, (lo, hi)).fetchall())


def _task(task: tuple) -> Tuple[list, int, int]:
    """Read, parse and search one block in a worker process: (records, proteins, residues)."""
    w = _W
    text, n, residues, weights = _load(task, w["con"])
    block = w["parse"](text, n)
    del text
    found = w["search"](w["groups"], block, w["total"], weights) if weights else w["search"](w["groups"], block, w["total"])
    return found, n, residues


def _spec(groups, total: int, path: Optional[str]) -> Optional[dict]:
    """What a worker process needs, or None when the search and parse functions in use cannot be imported there."""
    search, parse = _ref(_search_block), _ref(_digital_block)
    if search is None or parse is None:
        return None
    return {"groups": _pack(groups), "total": total, "search": search, "parse": parse, "path": path}


_ONE_THREAD = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")


class _Pool:
    """``workers`` processes (spawned: this process has threads and open SQLite connections, which fork would copy), each
    initialised once with ``spec``. Numeric libraries get one thread per worker (88 workers x 88 BLAS threads would hit
    the system's thread limit). Stopped at once (terminated) if the search does not finish normally."""

    def __init__(self, spec: dict, workers: int) -> None:
        from concurrent.futures import ProcessPoolExecutor
        self._env = {k: os.environ.get(k) for k in _ONE_THREAD}
        for k in _ONE_THREAD:
            os.environ.setdefault(k, "1")             # (workers are started on demand, while this pool is open)
        self.ex = ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn"), initializer=_init,
                                      initargs=(spec,))

    def submit(self, make):
        return self.ex.submit(_task, make.task())

    def close(self, ok: bool) -> None:
        try:
            if not ok:                                # (no public way before Python 3.14's terminate_workers)
                for p in list((getattr(self.ex, "_processes", None) or {}).values()):
                    p.terminate()
            self.ex.shutdown(wait=True, cancel_futures=not ok)     # (joins its threads: none is left running)
        finally:
            for k, v in self._env.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v


TICK_SECONDS = 0.5                     # how often the main thread passes the tally to the progress bar while it waits
AHEAD = 2                              # lazy blocks (id ranges, nothing in memory yet) queued per worker


def _search_parallel(groups, blocks: Iterable[Callable], total: int, cpus: int, markers: bool = False,
                     tally: Optional[_Tally] = None, tick: Optional[Callable[[], None]] = None,
                     path: Optional[str] = None) -> Iterator[tuple]:
    """Search ``blocks`` on ``cpus`` worker processes (one: a thread of this process).

    A block is a callable returning a digital block (searched in this process) with a ``task()`` giving what a worker
    process needs (see :class:`_DbBlock`, :class:`_TextBlock`); ``path``: the database that workers read id ranges from.
    Blocks run in threads of this process when ``cpus`` is 1, there is a single block (nothing to share; no process
    started), the blocks are plain callables, or the search / parse functions are stand-ins that a worker process cannot
    import (tests).
    Parallelism is over blocks of targets, so all cores stay busy even with a single profile. Blocks that hold their data are
    limited to cpus + 1 in flight (memory); lazy blocks (``lazy = True``) are queued ahead so that no worker waits for the
    oldest block to finish. Results come back in block order (deterministic).
    With ``markers`` a ``(_MARK, last protein id, number of proteins)`` record follows the records of every block that
    carries those attributes (see :class:`_DbBlock`): everything before it belongs to blocks that are completely searched.
    ``tally`` collects the residues searched (see :class:`_Tally`); ``tick()`` is called in this thread every
    TICK_SECONDS while it waits, to show them.
    """
    workers = max(1, cpus)
    blocks = iter(blocks)
    head = list(itertools.islice(blocks, 2))
    blocks = itertools.chain(head, blocks)
    spec = _spec(groups, total, path) if workers > 1 and len(head) > 1 and hasattr(head[0], "task") else None
    if spec is None:
        threads = ThreadPoolExecutor(max_workers=workers)
        pool, submit = None, (lambda make: threads.submit(_work, groups, make, total, tally))
    else:
        pool = _Pool(spec, workers)
        submit = pool.submit

    def emit(make, found):
        yield from found
        if markers and hasattr(make, "last_id"):
            yield (_MARK, make.last_id, make.n)

    # Results are handed over in block order, but a slow block must not stall the others: workers keep getting new blocks
    # while finished results wait their turn (hits are small). Only blocks not yet finished count against the limit:
    # lazy blocks cost nothing until a worker picks them up, blocks that hold their data (a FASTA file, an --update) are
    # limited to workers + 1 to bound the memory.
    ok = False
    try:
        running: Dict[object, int] = {}                 # future -> block number, not finished
        done: Dict[int, tuple] = {}                     # block number -> (block, results), finished, not yet handed over
        order: Dict[int, object] = {}
        nxt = submitted = 0
        exhausted = False
        while True:
            while not exhausted:
                lazy = getattr(order.get(submitted - 1), "lazy", False)
                held = len(running) if lazy else len(running) + len(done)     # finished data blocks are still in memory
                if held >= (workers * AHEAD if lazy else workers + 1):
                    break
                make = next(blocks, None)
                if make is None:
                    exhausted = True
                    break
                order[submitted] = make
                running[submit(make)] = submitted
                submitted += 1
            while nxt in done:                          # hand over, in order, everything ready
                make, found = done.pop(nxt)
                del order[nxt]
                nxt += 1
                yield from emit(make, found)
                if tick is not None:
                    tick()
            if not running:
                if exhausted:
                    break
                continue
            finished, _ = wait(running, timeout=TICK_SECONDS if tick else None, return_when=FIRST_COMPLETED)
            for fut in finished:
                i = running.pop(fut)
                found = fut.result()                    # re-raises a worker's error here
                if pool is not None:
                    found, order[i].n, order[i].residues = found
                    if tally is not None:
                        tally.add(getattr(order[i], tally.unit))
                done[i] = (order[i], found)
            if tick is not None:
                tick()
        ok = True
    finally:
        if pool is None:
            threads.shutdown(wait=True, cancel_futures=not ok)
        else:
            pool.close(ok)


def _block_size(total_residues: float, workers: int) -> int:
    """Residues per target block. Parallelism is over blocks, so a small database must still be cut into about four
    blocks per worker (never below MIN_BLOCK_RESIDUES): with one big block only a single core would search."""
    share = total_residues / (max(1, workers) * 4)
    return int(min(CHUNK_RESIDUES, max(share, min(MIN_BLOCK_RESIDUES, CHUNK_RESIDUES))))


class _TextBlock:
    """``n`` proteins as FASTA text (read by this process), parsed where it is searched."""
    lazy = False

    def __init__(self, text: bytes, n: int, residues: int) -> None:
        self.text, self.n, self.residues = text, n, residues

    def task(self) -> tuple:
        return ("text", self.n, self.text, None, self.residues)

    def __call__(self):
        return _digital_block(self.text, self.n)


def _fasta_blocks(fasta: str, residues: int = CHUNK_RESIDUES) -> Iterator[_TextBlock]:
    """Blocks of whole records of at least ``residues`` residues (the last one: the rest)."""
    buf: List[bytes] = []
    n = size = 0
    with open(fasta, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if size >= residues:
                    yield _TextBlock(b"".join(buf), n, size)
                    buf, n, size = [], 0, 0
                n += 1
            else:
                size += len(line.strip())
            buf.append(line)
    if n:
        yield _TextBlock(b"".join(buf), n, size)


def _digital_block(text: bytes, n: int):
    """``n`` proteins of FASTA text as a digital block (parsed in C)."""
    from pyhmmer.easel import Alphabet, DigitalSequenceBlock, SequenceFile

    abc = Alphabet.amino()
    if n == 0:
        return DigitalSequenceBlock(abc, [])
    with SequenceFile(io.BytesIO(text), format="fasta", digital=True, alphabet=abc) as sf:
        block = sf.read_block(sequences=n)
    if len(block) != n:
        raise GatorError(f"internal error: parsed {len(block)} of {n} proteins from the database")
    return block


class _DbBlock:
    """A range of database ids to search, read where it is searched: by a worker process (``task()``: the range only), or,
    in this process, when called. ``last_id`` / ``n`` tell the checkpoint logic how far the search has got once the block
    is finished, ``residues`` how much work it was. With ``preload`` the text is read now, in the calling (main) thread
    (an --update: its proteins are not committed, so only this connection sees them)."""

    def __init__(self, db, lo: int, hi: int, preload: bool = False) -> None:
        self.db, self.lo, self.hi, self.last_id, self.n, self.residues = db, lo, hi, hi - 1, 0, 0
        self.text = self.weights = None
        if preload:
            self.n, self.text = db.fasta_chunk(lo, hi, own=False)
            self.weights = db.copies_in(lo, hi, own=False)       # representative -> copies (identical proteins)
            self.residues = _residues(self.text, self.n, lo)
        self.lazy = not preload                      # nothing is read until a worker takes it

    def task(self) -> tuple:
        if self.text is None:
            return ("ids", self.lo, self.hi)
        text, self.text = self.text, None
        return ("text", self.n, text, self.weights, self.residues)

    def __call__(self):
        if self.text is None:
            self.n, text = self.db.fasta_chunk(self.lo, self.hi)
            self.weights = self.db.copies_in(self.lo, self.hi)
            self.residues = _residues(text, self.n, self.lo)
        else:
            text, self.text = self.text, None
        return _digital_block(text, self.n)


def _id_ranges(db, first_id: int, per: int) -> Iterator[Tuple[int, int]]:
    """``(lo, hi)`` id ranges (``hi`` excluded) of ``per`` proteins each, from ``first_id``. A protein has the id of the first
    CDS with its sequence, and later genomes mostly repeat earlier proteins, so proteins thin out along the ids: ranges of
    equal id span held very unequal work (on a test database the first of 8 blocks had 2.9x the residues of the others).
    A finished database cuts them from its saved cut points (GatorDB.protein_cuts: nothing is read per block; walking the
    rows of every block in the main thread left 84 of 88 threads idle on cheap profiles). A database being built or
    updated (pre-gator-gc) finds each cut with an OFFSET step instead."""
    con = getattr(db, "con", None)
    if con is None:                                   # (test doubles: ranges of equal id span)
        yield from db.protein_id_ranges(first_id, per)
        return
    first = con.execute("SELECT id FROM protein WHERE id >= ? ORDER BY id LIMIT 1", (first_id,)).fetchone()
    if first is None:
        return
    end = con.execute("SELECT MAX(id) FROM protein").fetchone()[0] + 1
    lo = first[0]
    if getattr(db, "read_only", False) or getattr(db, "_cut_state", None) is not None:
        ids, step = db.protein_cuts()
        j = int(np.searchsorted(ids, lo, side="right"))           # cut points after lo; lo has rank ~ (j - 1) * step
        n = (len(ids) - j) * step // per + 2
        at = np.unique(j - 1 + np.arange(1, n + 1, dtype=np.int64) * per // step)
        for hi in ids[at[(at >= j) & (at < len(ids))]].tolist():
            yield lo, hi
            lo = hi
        yield lo, end
        return
    while lo < end:
        cut = con.execute("SELECT id FROM protein WHERE id >= ? ORDER BY id LIMIT 1 OFFSET ?", (lo, per)).fetchone()
        hi = cut[0] if cut else end
        yield lo, hi
        lo = hi


def _db_blocks(db, first_id: int, total: int, residues: int, cpus: int) -> Iterator[_DbBlock]:
    """Blocks of about ``_block_size`` residues covering the proteins from ``first_id``; ``total``/``residues`` are those of
    the proteins that are read (one of each distinct sequence)."""
    per = max(1, int(_block_size(residues, cpus) / max(residues / max(total, 1), 1.0)))      # proteins per block
    for lo, hi in _id_ranges(db, first_id, per):
        yield _DbBlock(db, lo, hi, preload=not db.reads_from_other_threads)     # an --update is not committed: only this connection sees it


def _residue_bar(label: str, residues: int, initial: int = 0):
    """``(Progress, tally, tick)`` for a search counted in residues (millions of them for big databases): a block's search
    time is about its residues x the profiles' length, however many proteins it has. ``tick()`` shows the tally."""
    scale = 1_000_000 if residues >= 100_000_000 else 1
    bar = Progress(label, -(-residues // scale), "M residues" if scale > 1 else "residues", initial=initial // scale)
    tally = _Tally(initial)
    return bar, tally, lambda: bar.set(int(tally.estimate() // scale))


def iter_hits(hmms: List, fasta: str, evalue: float, cutoff: str, cpus: int) -> Iterator[Tuple[str, str]]:
    """Yield (hmm name, protein id) for every protein of ``fasta`` with at least one reported domain.

    Z is fixed to the total record count, so sequence E-values match a single hmmsearch run (domain
    i-Evalues can differ marginally on multi-block runs).
    """
    total = count_records(fasta)
    if total == 0 or not hmms:
        return
    size = _block_size(os.path.getsize(fasta), cpus)             # file size ~ residues (headers are short)
    for name, protein, *_ in _resolve(_search_parallel(_threshold_groups(hmms, evalue, cutoff), _fasta_blocks(fasta, size),
                                                       total, cpus), evalue):
        yield name, protein


def search_db(hmms: List, db, evalue: float, cutoff: str, cpus: int,
              label: str = "HMM search", trusted: Set[str] = frozenset()) -> list:
    """Hits of the proteins searched (one of each identical sequence; copies are not added): (profile name, protein id,
    full-sequence E-value, % of the profile covered[, domains]). Proteins come straight from the .gatordb (no temporary
    FASTA; Z comes from the database metadata)."""
    total = db.protein_count()
    searched, residues = db.searched_stats()                     # identical proteins: one of each is read
    if total == 0 or not hmms:
        return []
    groups = _threshold_groups(hmms, evalue, cutoff, trusted) if trusted else _threshold_groups(hmms, evalue, cutoff)
    bar, tally, tick = _residue_bar(label, residues)
    with bar:
        results = list(_resolve(_search_parallel(groups, _db_blocks(db, 0, searched, residues, cpus), total, cpus,
                                                 tally=tally, tick=tick, path=getattr(db, "path", None)), evalue))
        bar.set(bar.total)
    return results


def search_ids(hmms: List, db, ids: Sequence[int], cpus: int) -> list:
    """:func:`search_db` rows of ``hmms`` (bit-score cutoffs: their TC) on the proteins ``ids`` only, read by id in the
    worker processes (ids that are not stored proteins, e.g. copies, are skipped). With bit-score cutoffs a protein's hits do not depend on the other
    proteins searched, and Z is the whole database, so its rows are those of a search of the whole database."""
    if not hmms or not len(ids):
        return []
    total = db.protein_count()
    searched, residues = db.searched_stats()
    ids = np.unique(np.asarray(ids, dtype=np.int64))
    expected = int(len(ids) * residues / max(searched, 1))          # residues, from the database's mean protein length
    size = _block_size(expected, cpus)
    path = getattr(db, "path", None)
    if path and getattr(db, "reads_from_other_threads", False):     # each worker reads its own id lists
        per = max(1, int(size * max(searched, 1) / max(residues, 1)))
        # many small blocks: these proteins are often huge multi-domain PKS that every related profile scores in full, so
        # equal protein counts are very unequal work; with >= 16 blocks per worker no few heavy blocks hold up the end
        per = max(50, min(per, -(-len(ids) // (16 * max(1, cpus)))))
        blocks: Iterable = (_IdListBlock(path, ids[i:i + per]) for i in range(0, len(ids), per))
    else:                                                           # (uncommitted data: read here)
        blocks = _id_blocks(db, ids.tolist(), size)
    groups = [({"bit_cutoffs": "trusted"}, list(hmms))]
    # counted in proteins, known exactly (their residues are not: these proteins are often much longer than average)
    bar, tally = Progress("Related profiles", len(ids), "proteins"), _Tally(unit="n")
    tick = lambda: bar.set(int(tally.estimate()))                   # noqa: E731
    with bar:
        rows = list(_resolve(_search_parallel(groups, blocks, total, cpus, tally=tally, tick=tick, path=path), 0.0))
        bar.set(bar.total)
    return rows


def _read_ids(con, ids, chunk: int = 900) -> Tuple[bytes, int, int]:
    """(FASTA text, proteins, residues) of the proteins ``ids`` (ids that are not stored proteins are skipped)."""
    ids = [int(i) for i in ids]
    texts: List[bytes] = []
    n = residues = 0
    for i in range(0, len(ids), chunk):
        part = ids[i:i + chunk]
        c, text, r = con.execute(
            "SELECT COUNT(*), CAST(group_concat('>' || id || char(10) || translation, char(10)) || char(10) AS BLOB), "
            f"SUM(LENGTH(translation)) FROM protein WHERE id IN ({','.join('?' * len(part))})", part).fetchall()[0]
        if c:
            texts.append(text)
            n, residues = n + c, residues + r
    return b"".join(texts), n, residues


class _IdListBlock:
    """A list of protein ids, read where it is searched: by a worker process (``task()``: the ids only) or, in this
    process, through a private read-only connection (committed data only)."""
    lazy = True

    def __init__(self, path: str, ids: np.ndarray) -> None:
        self.path, self.ids, self.n, self.residues = path, ids, 0, 0

    def task(self) -> tuple:
        return ("list", self.ids)

    def __call__(self):
        from pathlib import Path
        con = sqlite3.connect(f"{Path(self.path).resolve().as_uri()}?mode=ro", uri=True, timeout=120)
        try:
            text, self.n, self.residues = _read_ids(con, self.ids)
        finally:
            con.close()
        return _digital_block(text, self.n)


def _id_blocks(db, ids: List[int], size: int, chunk: int = 900) -> Iterator[_TextBlock]:
    """Blocks of about ``size`` residues of the proteins ``ids`` (read here, parsed by the worker)."""
    text: List[bytes] = []
    n = residues = 0
    for i in range(0, len(ids), chunk):
        part = ids[i:i + chunk]
        for pid, seq in db.con.execute(f"SELECT id, translation FROM protein WHERE id IN ({','.join('?' * len(part))}) "
                                       "ORDER BY id", part):
            text.append(f">{pid}\n{seq}\n".encode())
            n, residues = n + 1, residues + len(seq)
            if residues >= size:
                yield _TextBlock(b"".join(text), n, residues)
                text, n, residues = [], 0, 0
    if n:
        yield _TextBlock(b"".join(text), n, residues)


def iter_hits_db(hmms: List, db, evalue: float, cutoff: str, cpus: int,
                 label: str = "HMM search", trusted: Set[str] = frozenset()) -> Iterator[Tuple[str, str, float, float]]:
    """:func:`search_db` with the copies of every hit protein (identical proteins get the same hit)."""
    results = search_db(hmms, db, evalue, cutoff, cpus, label, trusted)
    copies = db.copies_of(int(p) for _, p, *_ in results)
    yield from results
    for name, protein, *stats in results:
        for other in copies.get(int(protein), ()):
            yield (name, str(other), *stats)


def _copies(db, reps: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """(protein, copy) id arrays: the other CDS with the sequence of each of ``reps`` (sorted). Read as one id list per
    protein (group_concat): 4-5x faster than a row per copy for millions of copies."""
    con = getattr(db, "con", None)
    if db is None or not len(reps):
        e = np.empty(0, dtype=np.int64)
        return e, e
    if con is None:                                              # (test doubles)
        got = db.copies_of(reps.tolist())
        src = np.array([r for r, v in got.items() for _ in v], dtype=np.int64)
        return src, np.array([i for v in got.values() for i in v], dtype=np.int64)
    src, n, text = [], [], []
    reps = reps.tolist()
    for i in range(0, len(reps), 900):
        part = reps[i:i + 900]
        for rep, ids in con.execute(f"SELECT rep, group_concat(id) FROM cds WHERE rep IN ({','.join('?' * len(part))}) "
                                    "AND rep != id GROUP BY rep", part):
            src.append(rep)
            n.append(ids.count(",") + 1)
            text.append(ids)
    if not src:
        e = np.empty(0, dtype=np.int64)
        return e, e
    return np.repeat(np.array(src, dtype=np.int64), n), np.fromstring(",".join(text), dtype=np.int64, sep=",")


def rep_arrays(rows: Iterable[tuple]) -> Tuple[Dict[str, HmmHits], Dict[str, Dict[str, tuple]]]:
    """Search rows (see :func:`search_db`) -> ({profile: HmmHits of the proteins searched, no copies}, {profile: {protein:
    domains}} for rows that carry domains). E-values are rounded to 6 digits, as the cache stores them."""
    by: Dict[str, list] = defaultdict(list)
    for r in rows:
        by[r[0]].append(r)
    hits, doms = {}, {}
    for name, rs in by.items():
        p = np.array([int(r[1]) for r in rs], dtype=np.int64)
        o = np.argsort(p, kind="stable")
        ev = np.array([float(f"{rs[k][2]:.6g}") for k in o.tolist()])
        cov = np.array([rs[k][3] for k in o.tolist()], dtype=np.float64)
        hits[name] = HmmHits(p[o], ev, cov)
        if any(len(r) > 4 for r in rs):
            doms[name] = {str(int(r[1])): r[4] for r in rs if len(r) > 4}
    return hits, doms


class Copies:
    """The copies of some proteins (other CDS with the same sequence), as arrays sorted by protein: ``src`` -> ``dst``."""

    def __init__(self, db, reps: np.ndarray) -> None:
        src, dst = _copies(db, np.unique(np.asarray(reps, dtype=np.int64)))
        o = np.argsort(src, kind="stable")
        self.src, self.dst = src[o], dst[o]

    def rows(self, p: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """(copy ids, index in ``p`` of their protein) of the proteins ``p``."""
        lo, hi = np.searchsorted(self.src, p, "left"), np.searchsorted(self.src, p, "right")
        n = hi - lo
        k = np.repeat(np.arange(len(p)), n)
        pos = np.repeat(lo - (np.cumsum(n) - n), n) + np.arange(int(n.sum()))
        return self.dst[pos], k

    def count(self, p: np.ndarray) -> int:
        return int((np.searchsorted(self.src, p, "right") - np.searchsorted(self.src, p, "left")).sum())

    def add(self, hits: HmmHits) -> Tuple[HmmHits, np.ndarray]:
        """(``hits`` with the copies of their proteins, each with its protein's values; row of ``hits`` of each)."""
        cp, k = self.rows(hits.ids)
        ids = np.concatenate([hits.ids, cp])
        row = np.concatenate([np.arange(len(hits.ids)), k])
        o = np.argsort(ids, kind="stable")
        ids, row = ids[o], row[o]
        return HmmHits(ids, hits.evalue[row], hits.cover[row]), row


def hit_arrays(rows: Iterable[tuple], db) -> Tuple[Dict[str, HmmHits], Dict[str, Dict[str, tuple]]]:
    """:func:`rep_arrays` with the copies added to the hits and to the domains."""
    reps, rep_doms = rep_arrays(rows)
    copies = Copies(db, np.concatenate([h.ids for h in reps.values()]) if reps else np.empty(0, dtype=np.int64))
    hits, doms = {}, {}
    for name, h in reps.items():
        hits[name], row = copies.add(h)
        if name in rep_doms:
            d, p = rep_doms[name], h.ids.tolist()
            doms[name] = {str(i): d[str(p[j])] for i, j in zip(hits[name].ids.tolist(), row.tolist()) if str(p[j]) in d}
    return hits, doms


def classify_modular(fasta: str, hmmdb: str, evalue: float, cpus: int) -> Dict[str, Set[str]]:
    """NRPS/PKS domains of the given proteins, searched with pyhmmer."""
    lib = HmmLibrary()
    lib.add_file(hmmdb, with_aliases=False)
    out: Dict[str, Set[str]] = defaultdict(set)
    for name, protein in iter_hits(list(lib.hmms.values()), fasta, evalue, "evalue", cpus):
        module = MODULE_TYPE.get(name)
        if module is None:
            raise UnknownDomainError(f"Unknown HMM '{name}' (protein {protein}); add it to MODULE_TYPE")
        out[protein].add(module)
    return out


CHECKPOINT_SECONDS = 300.0      # how often the NRPS/PKS search saves its progress (when it has somewhere to save it)


class _ModularAccumulator:
    """What the NRPS/PKS search has found so far, kept so that it can be saved and resumed.

    The E-value rule needs the number of reported sequences per profile over the WHOLE search (see :func:`_resolve`), so
    the state is: those counts, the compact raw hits ``(profile, protein id, smallest domain p-value)`` and how far the
    search has got (``done_id``: the last protein of the last finished block). The records of a block are collected apart and
    applied only when the block is finished, so the state never holds half a block and a resume cannot count anything twice.
    Without a ``checkpoint`` object everything simply stays in memory."""

    def __init__(self, checkpoint=None) -> None:
        self.ck = checkpoint
        self.counts: Dict[str, int] = defaultdict(int, checkpoint.counts if checkpoint else {})
        self.done_id = checkpoint.done_id if checkpoint else 0
        self.n_done = checkpoint.n_done if checkpoint else 0
        self.rows: list = []                                  # raw hits not yet saved
        self._blk_counts: Dict[str, int] = defaultdict(int)
        self._blk_rows: list = []
        self._consistent = True
        self._last_save = time.time()

    def feed(self, item) -> None:
        if item[0] == _COUNT:
            self._blk_counts[item[1]] += item[2]
        elif item[0] == _RAW:
            self._blk_rows.append((item[1], int(item[2]), min(d[0] for d in item[4])))
        else:
            raise GatorError("internal error: the NRPS/PKS search expects E-value records only")

    def end_block(self, last_id: int, n: int) -> None:
        self._consistent = False                              # (an interrupt in the next few lines must not be saved)
        for name, c in self._blk_counts.items():
            self.counts[name] += c
        self.rows.extend(self._blk_rows)
        self.done_id, self.n_done = last_id, self.n_done + n
        self._blk_counts, self._blk_rows = defaultdict(int), []
        self._consistent = True

    def save(self, force: bool = False) -> None:
        """Write the state to the checkpoint every CHECKPOINT_SECONDS (``force``: now, if the state is consistent)."""
        if self.ck is None or (force and not self._consistent):
            return
        if force or time.time() - self._last_save >= CHECKPOINT_SECONDS:
            self.ck.save(self.rows, dict(self.counts), self.done_id, self.n_done)
            self.rows, self._last_save = [], time.time()

    def resolve(self, evalue: float) -> Dict[str, Set[str]]:
        """protein id -> modules, once the counts are final: a hit passes when its smallest domain p-value times the
        profile's count of reported sequences is within ``evalue`` (the conditional domain E-value, as in :func:`_resolve`)."""
        out: Dict[str, Set[str]] = defaultdict(set)
        saved = self.ck.iter_raw() if self.ck else ()
        for name, protein, min_p in itertools.chain(saved, self.rows):
            if min_p * self.counts[name] <= evalue:
                module = MODULE_TYPE.get(name)
                if module is None:
                    raise UnknownDomainError(f"Unknown HMM '{name}' (protein {protein}); add it to MODULE_TYPE")
                out[str(protein)].add(module)
        return out


def classify_modular_proteins(db, first_id: int, total: int, residues: int, hmmdb: str, evalue: float,
                              cpus: int, checkpoint=None, searched: Optional[int] = None) -> Dict[str, Set[str]]:
    """Like :func:`classify_modular` for the proteins of a .gatordb from ``first_id`` on (no FASTA file).

    ``checkpoint`` (see :class:`gator_gc.search.modular.ModularCheckpoint`) makes the search resumable: its state is saved
    every few minutes and when the run is interrupted, and a later call continues where it stopped (``first_id`` must then
    be ``checkpoint.done_id + 1``; ``total`` stays the size of the whole database, which fixes the E-values). ``searched``:
    how many proteins are actually read (identical proteins grouped: one of each; default ``total``); ``residues`` are theirs.
    Returns the representatives' domains; the caller copies them to identical proteins."""
    lib = HmmLibrary()
    lib.add_file(hmmdb, with_aliases=False)
    hmms = list(lib.hmms.values())
    if total == 0 or not hmms:
        return {}
    groups = _threshold_groups(hmms, evalue, "evalue")
    acc = _ModularAccumulator(checkpoint)
    searched = total if searched is None else searched
    bar, tally, tick = _residue_bar("NRPS/PKS domain search", residues,
                                    initial=residues * acc.n_done // max(searched, 1))      # (resumed: an estimate)
    with bar:
        try:
            for item in _search_parallel(groups, _db_blocks(db, first_id, searched, residues, cpus), total, cpus,
                                         markers=True, tally=tally, tick=tick, path=getattr(db, "path", None)):
                if item[0] == _MARK:
                    acc.end_block(item[1], item[2])
                    acc.save()
                else:
                    acc.feed(item)
        except BaseException:                                 # Ctrl-C, kill, crash: keep everything that is finished
            acc.save(force=True)
            raise
        bar.set(bar.total)
    return acc.resolve(evalue)


# ------------------------------------------------------------------ cache
class HmmHitCache:
    """One .npz per PROFILE, hits of the distinct proteins only (copies are added when the hits are returned): ``ids``
    (int64, sorted), ``evalue`` (6 significant digits) and ``cover`` (% of the profile, 2 decimals) as float64, and the
    domains kept for profiles filtered with antiSMASH's equivalence groups: ``nd`` (domains per row), ``dom`` (start, end)
    and ``score``. Key = the profile itself + cutoff kind + -he + database stamp (+ format version): adding a profile to a
    rule searches only that profile; editing a profile, changing -he or rebuilding the database searches it again."""

    VERSION = "p3"              # p3: distinct proteins only (p2: with copies, p1: text .tsv; no longer read)

    def __init__(self, directory: str) -> None:
        self.dir = directory

    @classmethod
    def key(cls, profile_digest: str, cutoff: str, evalue: float, db_stamp: str) -> str:
        h = hashlib.sha256(f"{profile_digest}|{cutoff}|{evalue:g}|{db_stamp}|{cls.VERSION}".encode())
        return h.hexdigest()[:24]

    def _path(self, key: str) -> str:
        return os.path.join(self.dir, f"hmmprofile_{key}.npz")

    def load(self, key: str, domains: bool = True):
        """(HmmHits, DomainTable {protein: ((start, end, score), ...)}) or None if not cached. ``domains=False``: the
        domains are not read (a profile outside every equivalence group never needs them)."""
        path = self._path(key)
        if not os.path.exists(path):
            return None
        with np.load(path, allow_pickle=False) as z:
            hits = HmmHits(z["ids"], z["evalue"], z["cover"])
            if not domains:
                return hits, DomainTable()
            return hits, DomainTable(hits.ids, z["nd"], z["dom"], z["score"])

    def save(self, key: str, hits, doms: Optional[Dict[str, tuple]] = None) -> None:
        """``hits``: HmmHits (or a dict protein -> (evalue, cover)). Saved also when empty: a profile without hits is
        not searched again. Values are rounded as the text cache wrote them (so a load gives the same hits)."""
        os.makedirs(self.dir, exist_ok=True)
        if isinstance(hits, HmmHits):
            ids, ev, cov = hits.ids, hits.evalue, hits.cover
        else:
            ids = np.array([int(p) for p in hits], dtype=np.int64)
            ev = np.array([hits[p][0] for p in hits], dtype=np.float64)
            cov = np.array([hits[p][1] for p in hits], dtype=np.float64)
        o = np.argsort(ids, kind="stable")
        ids, ev, cov = ids[o], _rounded(ev[o], ".6g"), _rounded(cov[o], ".2f")
        rows = [doms.get(p, ()) for p in map(str, ids.tolist())] if doms else []
        nd = np.array([len(d) for d in rows], dtype=np.int32) if doms else np.zeros(len(ids), dtype=np.int32)
        flat = [x for d in rows for x in d]
        tmp = self._path(key) + ".part"
        with open(tmp, "wb") as fh:
            np.savez(fh, ids=ids, evalue=ev, cover=cov, nd=nd,
                     dom=np.array([(a, b) for a, b, _ in flat], dtype=np.int32).reshape(-1, 2),
                     score=np.array([sc for _, _, sc in flat], dtype=np.float64))
        os.replace(tmp, self._path(key))


class DomainTable(Mapping):
    """Domains of one profile's hits as cached (arrays): protein id (str) -> ((start, end, score), ...). Tuples are made
    only for the proteins asked for (:meth:`select`): a dict for every hit of a big profile took GBs."""

    def __init__(self, ids=(), nd=(), dom=(), score=()) -> None:
        ids, nd = np.asarray(ids, dtype=np.int64), np.asarray(nd, dtype=np.int32)
        has = nd > 0
        self.ids, self.n = (ids, nd) if has.all() else (ids[has], nd[has])     # (bit-score rows all have domains)
        self.dom, self.score = np.asarray(dom, dtype=np.int32).reshape(-1, 2), np.asarray(score, dtype=np.float64)
        self._end: Optional[np.ndarray] = None

    @property
    def end(self) -> np.ndarray:
        if self._end is None:
            self._end = np.cumsum(self.n, dtype=np.int64)
        return self._end

    def _row(self, k: int) -> tuple:
        b = int(self.end[k])
        a = b - int(self.n[k])
        return tuple(zip(self.dom[a:b, 0].tolist(), self.dom[a:b, 1].tolist(), self.score[a:b].tolist()))

    def __getitem__(self, key):
        try:
            i = int(key)
        except (TypeError, ValueError):
            raise KeyError(key) from None
        k = int(np.searchsorted(self.ids, i))
        if k >= len(self.ids) or self.ids[k] != i:
            raise KeyError(key)
        return self._row(k)

    def __iter__(self):
        return map(str, self.ids.tolist())

    def __len__(self) -> int:
        return len(self.ids)

    def select(self, wanted: np.ndarray) -> Dict[str, tuple]:
        """The domains of the proteins in ``wanted`` (sorted ids) that have some."""
        if not len(self.ids) or not len(wanted):
            return {}
        k = np.minimum(np.searchsorted(self.ids, wanted), len(self.ids) - 1)
        hit = self.ids[k] == wanted
        k, n = k[hit], self.n[k[hit]].astype(np.int64)
        pos = np.repeat(self.end[k] - np.cumsum(n), n) + np.arange(int(n.sum()))    # their domains' rows
        flat = list(zip(self.dom[pos, 0].tolist(), self.dom[pos, 1].tolist(), self.score[pos].tolist()))
        out, e = {}, 0
        for i, c in zip(wanted[hit].tolist(), n.tolist()):
            out[str(i)] = tuple(flat[e:e + c])
            e += c
        return out


def _domain_ids(doms) -> np.ndarray:
    """Sorted ids of the proteins that have domains in ``doms`` (a DomainTable or a dict)."""
    if isinstance(doms, DomainTable):
        return doms.ids
    return np.sort(np.fromiter(map(int, doms), dtype=np.int64, count=len(doms)))


def _select(doms, wanted: np.ndarray) -> Dict[str, tuple]:
    if isinstance(doms, DomainTable):
        return doms.select(wanted)
    return {str(p): doms[str(p)] for p in wanted.tolist() if str(p) in doms}


def _contested(dom_of: Dict[str, Mapping], groups: Sequence[FrozenSet[str]]) -> Dict[str, Dict[str, tuple]]:
    """protein -> profile -> domains (the input of :func:`equivalence_filter`) for the proteins where two profiles of one
    group have domains: on any other protein the filter removes nothing. Profiles in ``dom_of`` order, as before."""
    hot = []
    for g in groups:
        parts = [_domain_ids(dom_of[name]) for name in g if name in dom_of]
        if len(parts) > 1:
            ids, times = np.unique(np.concatenate(parts), return_counts=True)
            hot.append(ids[times > 1])
    wanted = np.unique(np.concatenate(hot)) if hot else np.empty(0, dtype=np.int64)
    doms: Dict[str, Dict[str, tuple]] = defaultdict(dict)
    for name, d in dom_of.items():
        for protein, x in _select(d, wanted).items():
            doms[protein][name] = x
    return doms


def _rounded(a: np.ndarray, spec: str) -> np.ndarray:
    """``float(f"{x:{spec}}")`` of each value (what the text cache gave back). '.2f': values np.round leaves unchanged
    already are (all covers: round(x, 2)), so only the others are formatted."""
    a = np.asarray(a, dtype=np.float64)
    if spec == ".2f":
        with np.errstate(invalid="ignore"):
            odd = np.flatnonzero((np.round(a, 2) != a) & ~np.isnan(a))
        if not len(odd):
            return a
        a = a.copy()
        a[odd] = [float(f"{x:.2f}") for x in a[odd].tolist()]
        return a
    return np.array([float(f"{x:{spec}}") for x in a.tolist()], dtype=np.float64)


def profile_digest(hmm, source: str = "") -> str:
    """A digest of one profile (its HMMER text), so a cache entry follows the profile wherever it is stored."""
    try:
        buf = io.BytesIO()
        hmm.write(buf)
        return hashlib.sha256(buf.getvalue()).hexdigest()
    except Exception:  # noqa: BLE001 - objects without write() (tests): the file and the name
        name = getattr(hmm, "name", None)
        return hashlib.sha256(f"{file_digest(source) if source else ''}|{_s(name) if name else id(hmm)}".encode()).hexdigest()


def equivalence_filter(doms: Dict[str, Dict[str, tuple]], groups: Sequence[FrozenSet[str]],
                       max_overlap: int = 20) -> Set[Tuple[str, str]]:
    """antiSMASH's filter_results: on each protein, domains of profiles from one equivalence group that overlap by more
    than ``max_overlap`` residues are joined, and only the best scoring of each joined set is kept. ``doms``: protein ->
    profile -> ((start, end, bit score), ...). Returns the (profile, protein) pairs left with no domain."""
    removed: Set[Tuple[str, str]] = set()
    for protein, by_name in doms.items():
        hsps = [(name, a, b, sc) for name, ds in by_name.items() for a, b, sc in ds]
        for group in groups:
            if len({h[0] for h in hsps} & group) < 2:
                continue
            joined: List[Set[int]] = []
            for i, h in enumerate(hsps):
                if h[0] not in group:
                    continue
                for j, o in enumerate(hsps):
                    if i == j or o[0] not in group or min(h[2], o[2]) - max(h[1], o[1]) <= max_overlap:
                        continue
                    pair, new = {i, j}, True
                    for g in joined:
                        if pair & g:
                            g.update(pair)
                            new = False
                    if new:
                        joined.append(pair)
            drop: Set[int] = set()
            for g in joined:
                best = max(sorted(g), key=lambda k: hsps[k][3])
                drop |= g - {best}
            hsps = [h for k, h in enumerate(hsps) if k not in drop]
        left = {h[0] for h in hsps}
        removed |= {(name, protein) for name in by_name if name not in left}
    return removed


def stamp(path: str) -> str:
    st = os.stat(path)
    return f"{st.st_size}-{int(st.st_mtime)}"


# ------------------------------------------------------------------ orchestration
class CustomHmmSearch:
    """Search the user's HMM profiles against the whole genome collection. Profiles not in the cache (see
    :class:`HmmHitCache`; ``<db_dir>/hmm_cache``, or ``<output>/hmm_cache`` if that is read-only) are searched together in
    ONE pass over the proteins, streamed from the .gatordb."""

    CUTOFF = "evalue"                   # the default: profiles are filtered with the domain E-value -he

    def __init__(self, cfg) -> None:
        self.cfg = cfg
        self.cutoff = getattr(cfg, "hmm_cutoff", None) or self.CUTOFF     # -hc: ga/tc/nc use each profile's own cutoff

    def _cache_dir(self) -> str:
        wanted = os.path.join(self.cfg.db_dir, "hmm_cache")
        try:
            os.makedirs(wanted, exist_ok=True)
            if os.access(wanted, os.W_OK):
                return wanted
        except OSError:
            pass
        fallback = os.path.join(self.cfg.output_dir, "hmm_cache")
        log.warning("Cache directory %s is not writable; using %s", wanted, fallback)
        return fallback

    def run(self, library: HmmLibrary, files: List[str], dmnd_db: str, db,
            trusted_files: Set[str] = frozenset(), equivalence: Sequence[FrozenSet[str]] = (),
            helpers: Sequence = ()) -> Dict[str, HmmHits]:
        """Return {hmm name: HmmHits (a mapping genome protein id -> (E-value, % of profile covered))}; HMMs without hits
        are absent.
        ``trusted_files``: files whose profiles are filtered with their own bit-score cutoff (TC), not -he (antiSMASH).
        ``equivalence``: antiSMASH's groups of related profiles; where hits of one group overlap on a protein only the
        best scoring is kept (see equivalence_filter). ``helpers``: other profiles of those groups, searched only for
        that comparison (their hits are not returned), and only on the proteins hit by the profiles that share a group
        with them (see :meth:`_helper_domains`). Hits, domains and the filter are per distinct protein; the copies
        (identical CDS) are added once, at the end."""
        cfg = self.cfg
        db_stamp = stamp(dmnd_db)
        if db is not None:                           # --update adds proteins without touching the main .dmnd
            meta = db.meta()
            db_stamp += f"-{meta.get('n_cds', '')}-{meta.get('updated', '')}"
        cache = HmmHitCache(self._cache_dir())
        result: Dict[str, HmmHits] = {}              # hits of the distinct proteins; copies are added at the end
        grouped = set().union(*equivalence) if equivalence else set()  # only their domains can matter (equivalence_filter)
        dom_of: Dict[str, Mapping] = {}              # antiSMASH profile of a group -> its domains, in the order of before
        wanted = set(files)
        names = [n for n, src in library.source.items() if src in wanted]
        trusted = {n for n in names if library.source[n] in trusted_files}
        keys = {n: cache.key(profile_digest(library.hmms[n], library.source[n]), "tc" if n in trusted else self.cutoff,
                             cfg.hmm_evalue, db_stamp) for n in names}
        todo: List[str] = []
        for n in names:
            cached = cache.load(keys[n], domains=n in grouped)
            if cached is None:
                todo.append(n)
                continue
            result[n] = cached[0]
            if n in grouped and cached[1]:
                dom_of[n] = cached[1]
        if len(todo) < len(names):
            log.info("Custom HMM hits of %d of %d profile(s) loaded from cache", len(names) - len(todo), len(names))
        if todo:
            searched_trusted = {n for n in todo if n in trusted}
            if searched_trusted:
                log.info("%d antiSMASH profile(s) use antiSMASH's bit-score cutoffs instead of -he", len(searched_trusted))
            how = f"{self.cutoff.upper()} cutoffs" if self.cutoff != "evalue" else f"E-value {cfg.hmm_evalue:g}"
            log.info("Searching %d custom HMM profile(s) with pyhmmer (%s, %d processes)", len(todo), how, cfg.threads)
            log.info("  not in the cache: %s", ", ".join(todo))
            extra = {"trusted": searched_trusted} if searched_trusted else {}
            rows = search_db([library.hmms[n] for n in todo], db, cfg.hmm_evalue, self.cutoff, cfg.threads, **extra)
            new, new_doms = rep_arrays(rows)
            del rows
            for n in todo:                           # one file per profile, also without hits, before any filtering
                own = new_doms.get(n) if n in searched_trusted else None
                result[n] = new.pop(n, None) or HmmHits()
                cache.save(keys[n], result[n], own)
                if n in grouped and own:
                    dom_of[n] = own
        helper_names = {_s(h.name) for h in helpers} if trusted else set()
        if helper_names and equivalence and dom_of:
            dom_of.update(self._helper_domains(helpers, helper_names, equivalence, dom_of, db))
        for n in helper_names:
            result.pop(n, None)
        gone: Dict[str, np.ndarray] = {}
        if equivalence and dom_of:
            t0 = time.monotonic()
            contested = _contested(dom_of, equivalence)
            t1 = time.monotonic()
            removed = equivalence_filter(contested, equivalence)
            log.info("  equivalence groups: %d contested distinct protein(s) tabled in %.1f s, filtered in %.1f s",
                     len(contested), t1 - t0, time.monotonic() - t1)
            del contested
            by: Dict[str, List[int]] = defaultdict(list)
            for name, protein in removed:
                if name in result:
                    by[name].append(int(protein))
            gone = {name: np.unique(np.array(ids, dtype=np.int64)) for name, ids in by.items()}
            for name, ids in gone.items():
                result[name] = result[name].drop(ids)
        t0 = time.monotonic()
        kept = [h.ids for h in result.values()] + list(gone.values())
        copies = Copies(db, np.concatenate(kept) if kept else np.empty(0, dtype=np.int64))
        result = {n: copies.add(h)[0] for n, h in result.items() if h}
        log.log(logging.INFO if equivalence and dom_of else logging.DEBUG, "  copies of identical proteins (%d) added to the "
                "HMM hits in %.1f s", len(copies.dst), time.monotonic() - t0)
        if equivalence and dom_of:
            n_rep, n_copies = sum(len(v) for v in gone.values()), sum(copies.count(v) for v in gone.values())
            log.info("antiSMASH equivalence groups: %d hit(s) removed (%d distinct protein(s) + %d identical copies; a better "
                     "scoring related profile covers the same part of the protein)", n_rep + n_copies, n_rep, n_copies)
        return result

    def _helper_domains(self, helpers: Sequence, names: Set[str], equivalence: Sequence[FrozenSet[str]],
                        dom_of: Dict[str, Mapping], db) -> Dict[str, Dict[str, tuple]]:
        """helper -> its domains, searched only on the (distinct) proteins hit by a profile that shares a group with a
        helper. The filter needs no more: a helper changes the result only through a domain of such a profile on the same
        protein (on other proteins only helpers' own hits, never returned, can be removed), and every helper is searched on
        all of these proteins, so each of them gets the same domains as in a search of the whole database (bit-score
        cutoffs, Z = the whole database: see :func:`search_ids`). Not cached: a few seconds."""
        mates = {n for g in equivalence if g & names for n in g} - names
        parts = [_domain_ids(d) for n, d in dom_of.items() if n in mates]
        targets = np.unique(np.concatenate(parts)) if parts else np.empty(0, dtype=np.int64)
        if not len(targets):
            return {}
        log.info("Searching %d related antiSMASH profile(s) on the %d distinct protein(s) hit by their group, only to compare "
                 "scores (as antiSMASH does): %s", len(names), len(targets), ", ".join(sorted(names)))
        t0 = time.monotonic()
        rows = search_ids(list(helpers), db, targets, self.cfg.threads)
        t1 = time.monotonic()
        got: Dict[str, Dict[str, tuple]] = defaultdict(dict)
        for r in rows:
            if len(r) > 4:
                got[r[0]][str(int(r[1]))] = r[4]
        log.info("  related profiles: read and searched in %.1f s (%d hit(s)), domains tabled in %.1f s", t1 - t0, len(rows),
                 time.monotonic() - t1)
        return {n: got[n] for n in dict.fromkeys(_s(h.name) for h in helpers) if got.get(n)}   # (ties: the first listed wins)
