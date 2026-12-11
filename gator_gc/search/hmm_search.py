"""pyhmmer searches (in-process, threaded over blocks of proteins): custom HMMs, NRPS/PKS domains, and a per-profile
hit cache. pyhmmer is imported lazily, so the rest of the package works without it."""
from __future__ import annotations

import hashlib
import io
import itertools
import logging
import os
import threading
import time
from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from typing import Callable, Dict, FrozenSet, Iterable, Iterator, List, Optional, Sequence, Set, Tuple

import numpy as np

from ..core.config import MODULE_TYPE
from ..core.log import Progress
from ..core.exceptions import GatorError, UnknownDomainError
from .queries import HmmHits

log = logging.getLogger(__name__)

MIN_BLOCK_RESIDUES = 250_000        # smallest block worth a thread
FEED_THREADS = 1                  # threads that read and parse blocks at the same time (the rest search; see _DbBlock)
CHUNK_RESIDUES = 16_000_000       # residues per target block; at most (threads + 1) blocks are in memory at once
_CUT = {"ga": ("gathering_available", "gathering"),
        "tc": ("trusted_available", "trusted"),
        "nc": ("noise_available", "noise")}


_FEED = threading.BoundedSemaphore(FEED_THREADS)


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
    """Residues searched so far, for a progress bar. Blocks are few (about four per thread), so counting a block only
    when it is finished made the bar move in big steps and lag by the blocks in flight (first ETAs ~2x too long). A
    running block is credited with its search time so far x the speed measured on finished blocks (at most 99% of it)."""

    def __init__(self, done: float = 0.0) -> None:
        self.done, self._lock = float(done), threading.Lock()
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

    def estimate(self) -> float:
        with self._lock:
            if not self._time:
                return self.done
            speed, now = self._residues / self._time, time.monotonic()
            return self.done + sum(min(0.99 * r, (now - t0) * speed) for t0, r in self._running.values())


def _work(groups, make, total: int, tally: Optional[_Tally] = None) -> list:
    block = make()
    if tally is not None:
        tally.start(make, getattr(make, "residues", 0))
    weights = getattr(make, "weights", None)
    found = _search_block(groups, block, total, weights) if weights else _search_block(groups, block, total)
    if tally is not None:
        tally.finish(make)
    return found


TICK_SECONDS = 0.5                     # how often the main thread passes the tally to the progress bar while it waits


def _search_parallel(groups, blocks: Iterable[Callable], total: int, cpus: int, markers: bool = False,
                     tally: Optional[_Tally] = None, tick: Optional[Callable[[], None]] = None) -> Iterator[tuple]:
    """Run ``blocks`` (zero-argument callables returning a digital block) on ``cpus`` threads.

    Parallelism is over blocks of targets, so all cores stay busy even with a single profile. Blocks that hold their data are
    limited to cpus + 1 in flight (memory); lazy blocks (``lazy = True``) are queued ahead so that no worker waits for the
    oldest block to finish. Results come back in block order (deterministic).
    With ``markers`` a ``(_MARK, last protein id, number of proteins)`` record follows the records of every block that
    carries those attributes (see :class:`_DbBlock`): everything before it belongs to blocks that are completely searched.
    ``tally`` collects the residues searched (see :class:`_Tally`); ``tick()`` is called in this thread every
    TICK_SECONDS while it waits, to show them.
    """
    workers = max(1, cpus)
    AHEAD = 4                          # lazy blocks (id ranges, nothing in memory yet) may be queued this many times per worker

    def emit(make, found):
        yield from found
        if markers and hasattr(make, "last_id"):
            yield (_MARK, make.last_id, make.n)

    # Results are handed over in block order, but a slow block must not stall the others: workers keep getting new blocks
    # while finished results wait their turn (hits are small). Only blocks not yet finished count against the limit:
    # lazy blocks cost nothing until a worker picks them up, blocks that hold their data (a FASTA file, an --update) are
    # limited to workers + 1 to bound the memory.
    with ThreadPoolExecutor(max_workers=workers) as pool:
        running: Dict[object, int] = {}                 # future -> block number, not finished
        done: Dict[int, tuple] = {}                     # block number -> (block, results), finished, not yet handed over
        order: Dict[int, object] = {}
        blocks = iter(blocks)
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
                running[pool.submit(_work, groups, make, total, tally)] = submitted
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
                done[i] = (order[i], fut.result())      # re-raises a worker's error here
            if tick is not None:
                tick()


def _block_size(total_residues: float, workers: int) -> int:
    """Residues per target block. Parallelism is over blocks, so a small database must still be cut into about four
    blocks per thread (never below MIN_BLOCK_RESIDUES): with one big block only a single core would search."""
    share = total_residues / (max(1, workers) * 4)
    return int(min(CHUNK_RESIDUES, max(share, min(MIN_BLOCK_RESIDUES, CHUNK_RESIDUES))))


def _fasta_blocks(fasta: str, residues: int = CHUNK_RESIDUES) -> Iterator[Callable]:
    from pyhmmer.easel import Alphabet, SequenceFile

    with SequenceFile(fasta, digital=True, alphabet=Alphabet.amino()) as sf:
        while True:
            block = sf.read_block(residues=residues)
            if len(block) == 0:
                return
            yield lambda b=block: b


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
    """A range of database ids to search. Calling it (in a worker thread) reads the proteins as FASTA text assembled by
    SQLite and parses it in C, so no thread waits for a single reader. ``last_id`` / ``n`` tell the checkpoint logic how far
    the search has got once the block is finished, ``residues`` how much work it was. With ``preload`` the text is read
    now, in the calling (main) thread."""

    def __init__(self, db, lo: int, hi: int, preload: bool = False) -> None:
        self.db, self.lo, self.hi, self.last_id, self.n, self.residues = db, lo, hi, hi - 1, 0, 0
        self.text = db.fasta_chunk(lo, hi, own=False) if preload else None
        self.weights = db.copies_in(lo, hi, own=False) if preload else None     # representative -> copies (identical proteins)
        self.lazy = not preload                      # nothing is read until a worker calls it

    def __call__(self):
        # Reading + parsing takes ~0.1 s for one block but slows down enormously when dozens of threads do it at once:
        # the searching threads take turns.
        with _FEED:
            n, text = self.text if self.text is not None else self.db.fasta_chunk(self.lo, self.hi)
            if self.weights is None:
                self.weights = self.db.copies_in(self.lo, self.hi)
            self.n, self.text = n, None
            self.residues = max(0, len(text) - n * (len(str(self.lo)) + 3))      # minus the '>id' lines and newlines
            block = _digital_block(text, n)
        return block


def _id_ranges(db, first_id: int, per: int) -> Iterator[Tuple[int, int]]:
    """``(lo, hi)`` id ranges (``hi`` excluded) of ``per`` proteins each, from ``first_id``. A protein has the id of the first
    CDS with its sequence, and later genomes mostly repeat earlier proteins, so proteins thin out along the ids: ranges of
    equal id span held very unequal work (on a test database the first of 8 blocks had 2.9x the residues of the others).
    The cut points are found with one OFFSET step per block in the main thread (~5-10% of the time to read the block)."""
    con = getattr(db, "con", None)
    if con is None:                                   # (test doubles: ranges of equal id span)
        yield from db.protein_id_ranges(first_id, per)
        return
    first = con.execute("SELECT id FROM protein WHERE id >= ? ORDER BY id LIMIT 1", (first_id,)).fetchone()
    if first is None:
        return
    end = con.execute("SELECT MAX(id) FROM protein").fetchone()[0] + 1
    lo = first[0]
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
                                                 tally=tally, tick=tick), evalue))
        bar.set(bar.total)
    return results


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


def hit_arrays(rows: Iterable[tuple], db) -> Tuple[Dict[str, HmmHits], Dict[str, Dict[str, tuple]]]:
    """Search rows (see :func:`search_db`) -> ({profile: HmmHits with the copies added}, {profile: {protein: domains}} for
    rows that carry domains). E-values are rounded to 6 digits, as the cache stores them (same output either way)."""
    by: Dict[str, list] = defaultdict(list)
    for r in rows:
        by[r[0]].append(r)
    reps = np.unique(np.array([int(r[1]) for rs in by.values() for r in rs], dtype=np.int64))
    src, dst = _copies(db, reps)
    hits, doms = {}, {}
    for name, rs in by.items():
        p = np.array([int(r[1]) for r in rs], dtype=np.int64)
        o = np.argsort(p, kind="stable")
        p = p[o]
        ev = np.array([float(f"{rs[k][2]:.6g}") for k in o.tolist()])
        cov = np.array([rs[k][3] for k in o.tolist()], dtype=np.float64)
        k = np.minimum(np.searchsorted(p, src), len(p) - 1)
        mine = p[k] == src                                        # copies of this profile's proteins
        ids = np.concatenate([p, dst[mine]])
        row = np.concatenate([np.arange(len(p)), k[mine]])
        o2 = np.argsort(ids, kind="stable")
        ids, row = ids[o2], row[o2]
        hits[name] = HmmHits(ids, ev[row], cov[row])
        if any(len(r) > 4 for r in rs):
            d = [rs[k][4] if len(rs[k]) > 4 else None for k in o.tolist()]
            doms[name] = {str(i): d[j] for i, j in zip(ids.tolist(), row.tolist()) if d[j] is not None}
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
                                         markers=True, tally=tally, tick=tick):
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
    """One TSV per PROFILE: ``protein_id, evalue, profile_cover_pct[, domains]`` (domains: 'start-end-score;...', kept for
    profiles filtered with antiSMASH's equivalence groups, which compare domains after loading). Key = the profile itself
    + cutoff kind + -he + database stamp (+ format version): adding a profile to a rule searches only that profile;
    editing a profile, changing -he or rebuilding the database searches it again."""

    VERSION = "p1"              # p1: one file per profile (the older files, one per HMM file, are no longer read)

    def __init__(self, directory: str) -> None:
        self.dir = directory

    @classmethod
    def key(cls, profile_digest: str, cutoff: str, evalue: float, db_stamp: str) -> str:
        h = hashlib.sha256(f"{profile_digest}|{cutoff}|{evalue:g}|{db_stamp}|{cls.VERSION}".encode())
        return h.hexdigest()[:24]

    def _path(self, key: str) -> str:
        return os.path.join(self.dir, f"hmmprofile_{key}.tsv")

    def load(self, key: str):
        """(HmmHits, domains {protein: ((start, end, score), ...)}) or None if not cached."""
        import pandas as pd
        path = self._path(key)
        if not os.path.exists(path):
            return None
        try:                                    # C parser; round_trip: the same floats as float() gives
            t = pd.read_csv(path, sep="\t", header=None, skiprows=1, names=["p", "e", "c", "d"], quoting=3,
                            dtype={"p": np.int64, "e": np.float64, "c": np.float64, "d": object},
                            float_precision="round_trip")
        except pd.errors.EmptyDataError:
            return HmmHits(), {}
        ids = t["p"].to_numpy()
        o = np.argsort(ids, kind="stable")
        hits = HmmHits(ids[o], t["e"].to_numpy()[o], t["c"].to_numpy()[o])
        doms: Dict[str, tuple] = {}
        has = t["d"].notna().to_numpy()
        for protein, d in zip(ids[has].tolist(), t["d"].to_numpy()[has].tolist()):
            if d:
                doms[str(protein)] = tuple((int(a), int(b), float(c)) for a, b, c in (x.split("_") for x in d.split(";")))
        return hits, doms

    def save(self, key: str, hits, doms: Optional[Dict[str, tuple]] = None) -> None:
        """``hits``: HmmHits (or a dict protein -> (evalue, cover)). Saved also when empty: a profile without hits is
        not searched again. Rows in text order of the protein ids."""
        os.makedirs(self.dir, exist_ok=True)
        tmp = self._path(key) + ".part"
        doms = doms or {}
        if isinstance(hits, HmmHits):
            o = _text_order(hits.ids)
            parts = ((hits.ids[k], hits.evalue[k], hits.cover[k]) for k in (o[i:i + 100_000] for i in range(0, len(o), 100_000)))
            parts = (list(zip(map(str, a.tolist()), e.tolist(), c.tolist())) for a, e, c in parts)
        else:
            rows = [(p, *hits[p]) for p in sorted(hits)]
            parts = [rows]
        with open(tmp, "w") as fh:
            fh.write("#protein\tevalue\tprofile_cover_pct\tdomains (start_end_score;...)\n")
            for part in parts:
                fh.write("".join(f"{p}\t{e:.6g}\t{c:.2f}\t"
                                 f"{';'.join(f'{a}_{b}_{s!r}' for a, b, s in doms.get(p, ())) if doms else ''}\n"
                                 for p, e, c in part))
        os.replace(tmp, self._path(key))


def _text_order(ids: np.ndarray) -> np.ndarray:
    """Order of ``ids`` (non-negative) sorted as text, as the cache always wrote them: '10' < '9'. Padding each number
    with zeros to the longest length, ties (one a prefix of the other) shortest first."""
    digits = np.maximum(np.searchsorted(10 ** np.arange(19, dtype=np.int64), ids, side="right"), 1)
    top = int(digits.max()) if len(ids) else 0
    if top > 18:
        return np.array(sorted(range(len(ids)), key=lambda k: str(ids[k])), dtype=np.int64)
    pad = ids * (10 ** (top - digits)).astype(np.int64)
    return np.lexsort((digits, pad))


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

    CUTOFF = "evalue"                   # profiles are filtered with the domain E-value -he

    def __init__(self, cfg) -> None:
        self.cfg = cfg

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
        that comparison (their hits are not returned)."""
        cfg = self.cfg
        db_stamp = stamp(dmnd_db)
        if db is not None:                           # --update adds proteins without touching the main .dmnd
            meta = db.meta()
            db_stamp += f"-{meta.get('n_cds', '')}-{meta.get('updated', '')}"
        cache = HmmHitCache(self._cache_dir())
        result: Dict[str, HmmHits] = {}
        doms: Dict[str, Dict[str, tuple]] = defaultdict(dict)        # protein -> profile -> domains (antiSMASH profiles)
        wanted = set(files)
        names = [n for n, src in library.source.items() if src in wanted]
        trusted = {n for n in names if library.source[n] in trusted_files}
        profiles = {n: library.hmms[n] for n in names}
        sources = {n: library.source[n] for n in names}
        helper_names = [_s(h.name) for h in helpers] if trusted else []
        for h, n in zip(helpers, helper_names):    # related profiles, only to compare scores (antiSMASH)
            profiles[n], sources[n] = h, next(iter(trusted_files), "")
            trusted.add(n)
        keys = {n: cache.key(profile_digest(h, sources[n]), "tc" if n in trusted else self.CUTOFF, cfg.hmm_evalue,
                             db_stamp) for n, h in profiles.items()}
        todo: List[str] = []
        for n in profiles:
            cached = cache.load(keys[n])
            if cached is None:
                todo.append(n)
                continue
            result[n] = cached[0]
            for protein, d in cached[1].items():
                doms[protein][n] = d
        if len(todo) < len(profiles):
            log.info("Custom HMM hits of %d of %d profile(s) loaded from cache", len(profiles) - len(todo), len(profiles))
        if todo:
            searched_trusted = {n for n in todo if n in trusted}
            if searched_trusted:
                n_help = len(searched_trusted & set(helper_names))
                log.info("%d antiSMASH profile(s) use antiSMASH's bit-score cutoffs instead of -he%s",
                         len(searched_trusted) - n_help,
                         f" (+{n_help} related profile(s) searched only to compare scores, as antiSMASH does)" if n_help else "")
            log.info("Searching %d custom HMM profile(s) with pyhmmer (E-value %g, %d threads)", len(todo), cfg.hmm_evalue,
                     cfg.threads)
            helpers = set(helper_names)
            log.info("  not in the cache: %s", ", ".join(n for n in todo if n not in helpers) or "none")
            if helpers & set(todo):
                log.info("  related, to compare scores only: %s", ", ".join(n for n in todo if n in helpers))
            extra = {"trusted": searched_trusted} if searched_trusted else {}
            rows = search_db([profiles[n] for n in todo], db, cfg.hmm_evalue, self.CUTOFF, cfg.threads, **extra)
            new, new_doms = hit_arrays(rows, db)
            del rows
            for n in todo:                           # one file per profile, also without hits, before any filtering
                own = new_doms.get(n) if n in searched_trusted else None
                result[n] = new.pop(n, None) or HmmHits()
                cache.save(keys[n], result[n], own)
                for protein, d in (own or {}).items():
                    doms[protein][n] = d
        if equivalence and doms:
            removed = equivalence_filter(doms, equivalence)
            gone: Dict[str, List[int]] = defaultdict(list)
            for name, protein in removed:
                gone[name].append(int(protein))
            for name, ids in gone.items():
                if name in result:
                    result[name] = result[name].drop(ids)
            log.info("antiSMASH equivalence groups: %d hit(s) removed (a better scoring related profile covers the same "
                     "part of the protein)", len(removed))
        for n in helper_names:
            result.pop(n, None)
        return {n: h for n, h in result.items() if h}
