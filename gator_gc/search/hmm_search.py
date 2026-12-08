"""pyhmmer searches: custom required/optional HMMs, NRPS/PKS classification, and a hit cache.

pyhmmer runs in-process and multithreaded: no hmmsearch subprocess, no domtblout text file.
Everything here imports pyhmmer lazily, so the rest of the package works without it.
"""
from __future__ import annotations

import hashlib
import io
import itertools
import logging
import os
import threading
import time
from collections import defaultdict, deque
from concurrent.futures import ThreadPoolExecutor
from typing import Callable, Dict, FrozenSet, Iterable, Iterator, List, Optional, Sequence, Set, Tuple

from ..core.config import MODULE_TYPE
from ..core.log import Progress
from ..core.exceptions import GatorError, UnknownDomainError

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

    def add_file(self, path: str, with_aliases: bool = True, wanted: Optional[Set[str]] = None) -> None:
        """Load the profiles of an HMM file. With ``wanted`` (the names written in -rule) only profiles whose name,
        accession or version-less accession is in it are kept: a 25,000-profile Pfam file used with a 3-term rule then
        costs 3 profiles of memory and search time, not 25,000."""
        import pyhmmer
        if not os.path.isfile(path):
            raise GatorError(f"HMM file not found: {path}")
        n = scanned = 0
        import contextlib
        import gzip
        with (gzip.open(path, "rb") if path.endswith(".gz") else contextlib.nullcontext(path)) as src, \
                pyhmmer.plan7.HMMFile(src) as hf:
            for hmm in hf:
                scanned += 1
                name = _s(hmm.name)
                if wanted is not None:
                    acc_ = _s(hmm.accession) if getattr(hmm, "accession", None) else ""
                    if not ({name, acc_, acc_.split(".")[0]} & wanted):
                        continue
                if name in self.hmms:
                    raise GatorError(f"Duplicate HMM name '{name}' ({self.source[name]} and {path})")
                self.hmms[name], self.source[name] = hmm, path
                acc = _s(hmm.accession) if getattr(hmm, "accession", None) else None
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
            log.info("Loaded %d of %d HMM profile(s) from %s (only those named in -rule)", n, scanned, path)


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
    with_cut = [h for h in hmms if getattr(h.cutoffs, avail)()]
    without = [h for h in hmms if h not in with_cut]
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
    cover = float("nan")
    try:
        best = max((d for d in hit.domains if d.reported), key=lambda d: d.score)
        aln = best.alignment
        cover = round(100.0 * (aln.hmm_to - aln.hmm_from + 1) / aln.hmm_length, 2)
    except (AttributeError, ValueError, ZeroDivisionError, TypeError):
        pass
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


def _work(groups, make, total: int) -> list:
    block = make()
    weights = getattr(make, "weights", None)
    return _search_block(groups, block, total, weights) if weights else _search_block(groups, block, total)


def _search_parallel(groups, blocks: Iterable[Callable], total: int, cpus: int,
                     markers: bool = False) -> Iterator[Tuple[str, str, float, float]]:
    """Run ``blocks`` (zero-argument callables returning a digital block) on ``cpus`` threads.

    Parallelism is over blocks of targets, so all cores stay busy even with a single profile. Blocks that hold their data are
    limited to cpus + 1 in flight (memory); lazy blocks (``lazy = True``) are queued ahead so that no worker waits for the
    oldest block to finish. Results come back in block order (deterministic).
    With ``markers`` a ``(_MARK, last protein id, number of proteins)`` record follows the records of every block that
    carries those attributes (see :class:`_DbBlock`): everything before it belongs to blocks that are completely searched.
    """
    workers = max(1, cpus)
    AHEAD = 4                          # lazy blocks (id ranges, nothing in memory yet) may be queued this many times per worker

    def finished(make, found):
        yield from found
        if markers and hasattr(make, "last_id"):
            yield (_MARK, make.last_id, make.n)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending: deque = deque()
        for make in blocks:
            pending.append((pool.submit(_work, groups, make, total), make))
            # Results are collected in order, so one slow block must not stop the others from being replaced: a lazy block costs
            # nothing until a worker picks it up, so far more of them than workers can be queued; blocks that already hold their
            # data (a FASTA file, an --update) are limited to workers + 1 to bound the memory.
            if len(pending) > (workers * AHEAD if getattr(make, "lazy", False) else workers):
                future, done = pending.popleft()
                yield from finished(done, future.result())
        while pending:
            future, done = pending.popleft()
            yield from finished(done, future.result())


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
    the search has got once the block is finished. With ``preload`` the text is read now, in the calling (main) thread."""

    def __init__(self, db, lo: int, hi: int, preload: bool = False) -> None:
        self.db, self.lo, self.hi, self.last_id, self.n = db, lo, hi, hi - 1, 0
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
            block = _digital_block(text, n)
        return block


def _db_blocks(db, first_id: int, total: int, residues: int, cpus: int) -> Iterator[_DbBlock]:
    """Blocks of about ``_block_size`` residues covering the proteins from ``first_id``; ``total``/``residues`` are the proteins
    that are read (representatives only when identical proteins are grouped). A block is a range of ids, so with grouping
    it holds fewer proteins than ids; the step accounts for that."""
    avg = max(residues / max(total, 1), 1.0)
    span = max((db.id_span(first_id) if hasattr(db, "id_span") else total) / max(total, 1), 1.0)   # ids per protein read
    step = max(1, int(_block_size(residues, cpus) / avg * span))
    for lo, hi in db.protein_id_ranges(first_id, step):
        yield _DbBlock(db, lo, hi, preload=not db.reads_from_other_threads)     # an --update is not committed: only this connection sees it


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


def iter_hits_db(hmms: List, db, evalue: float, cutoff: str, cpus: int,
                 label: str = "HMM search", trusted: Set[str] = frozenset()) -> Iterator[Tuple[str, str, float, float]]:
    """Same as :func:`iter_hits` but the proteins come straight from the .gatordb (no temporary FASTA, no extra pass to
    count records: Z comes from the database metadata). Yields (profile name, protein id, full-sequence E-value, % of the
    profile covered)."""
    total = db.protein_count()
    searched, residues = db.searched_stats()                     # identical proteins: one of each is read
    if total == 0 or not hmms:
        return

    def finished_blocks(bar):
        groups = _threshold_groups(hmms, evalue, cutoff, trusted) if trusted else _threshold_groups(hmms, evalue, cutoff)
        for item in _search_parallel(groups, _db_blocks(db, 0, searched, residues, cpus),
                                     total, cpus, markers=True):
            if item[0] == _MARK:
                bar.update(item[2])
            else:
                yield item

    with Progress(label, searched, "proteins") as bar:
        results = list(_resolve(finished_blocks(bar), evalue))
    copies = db.copies_of(int(p) for _, p, *_ in results)
    yield from results
    for name, protein, *stats in results:                        # identical proteins get the same hit
        for other in copies.get(int(protein), ()):
            yield (name, str(other), *stats)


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
    with Progress("NRPS/PKS domain search", searched, "proteins", initial=acc.n_done) as bar:
        blocks = _db_blocks(db, first_id, searched, residues, cpus)
        try:
            for item in _search_parallel(groups, blocks, total, cpus, markers=True):
                if item[0] == _MARK:
                    acc.end_block(item[1], item[2])
                    bar.set(acc.n_done)
                    acc.save()
                else:
                    acc.feed(item)
        except BaseException:                                 # Ctrl-C, kill, crash: keep everything that is finished
            acc.save(force=True)
            raise
        return acc.resolve(evalue)


# ------------------------------------------------------------------ cache
class HmmHitCache:
    """One TSV per HMM file: ``hmm_name, protein_id, evalue, profile_cover_pct``. Key = HMM file content + thresholds +
    database stamp (+ format version), so editing an HMM file, changing -he, or rebuilding the database triggers a
    fresh search."""

    VERSION = "v3"              # v3: reproducible domain E-value (domZ over the whole search)

    def __init__(self, directory: str) -> None:
        self.dir = directory

    @classmethod
    def key(cls, hmm_file: str, cutoff: str, evalue: float, db_stamp: str, names=()) -> str:
        """``names``: the profiles searched from this file (a rule can select a subset of a big file)."""
        h = hashlib.sha256(file_digest(hmm_file).encode())
        h.update(f"|{cutoff}|{evalue:g}|{db_stamp}|{cls.VERSION}|{','.join(sorted(names))}".encode())
        return h.hexdigest()[:24]

    def _path(self, key: str) -> str:
        return os.path.join(self.dir, f"hmmhits_{key}.tsv")

    def load(self, key: str) -> Optional[Dict[str, Dict[str, Tuple[float, float]]]]:
        path = self._path(key)
        if not os.path.exists(path):
            return None
        hits: Dict[str, Dict[str, Tuple[float, float]]] = defaultdict(dict)
        with open(path) as fh:
            for line in fh:
                if not line.startswith("#"):
                    name, protein, evalue, cover = line.rstrip("\n").split("\t")
                    hits[name][protein] = (float(evalue), float(cover))
        return dict(hits)

    def save(self, key: str, hits: Dict[str, Dict[str, Tuple[float, float]]]) -> None:
        os.makedirs(self.dir, exist_ok=True)
        tmp = self._path(key) + ".part"
        with open(tmp, "w") as fh:
            fh.write("#hmm\tprotein\tevalue\tprofile_cover_pct\n")
            for name in sorted(hits):
                for protein in sorted(hits[name]):
                    evalue, cover = hits[name][protein]
                    fh.write(f"{name}\t{protein}\t{evalue:.6g}\t{cover:.2f}\n")
        os.replace(tmp, self._path(key))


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
    """Search the user's HMM files against the whole genome collection, using the cache when possible.

    Cache miss: all uncached HMM files are searched in ONE pass over the proteins, streamed from the .gatordb
    (no temporary FASTA). Hits are cached in ``<db_dir>/hmm_cache`` (or ``<output>/hmm_cache`` if that is read-only),
    keyed by HMM-file content + E-value + database stamp.
    """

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
            helpers: Sequence = ()) -> Dict[str, Dict[str, Tuple[float, float]]]:
        """Return {hmm name: {genome protein id: (E-value, % of profile covered)}}; HMMs without hits are absent.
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
        helper_names = sorted(_s(h.name) for h in helpers)
        eq_tag = hashlib.sha256(repr(sorted(sorted(g) for g in equivalence)).encode()).hexdigest()[:8] if equivalence else ""
        result: Dict[str, Dict[str, Tuple[float, float]]] = {}
        todo: List[Tuple[str, str]] = []
        for f in dict.fromkeys(files):
            own = [n for n, src in library.source.items() if src == f]
            if f in trusted_files:
                key = cache.key(f, f"tc{eq_tag}", cfg.hmm_evalue, db_stamp, own + [f"+{n}" for n in helper_names])
            else:
                key = cache.key(f, self.CUTOFF, cfg.hmm_evalue, db_stamp, own)
            cached = cache.load(key)
            if cached is None:
                todo.append((f, key))
            else:
                log.info("Custom HMM hits for %s loaded from cache", os.path.basename(f))
                result.update(cached)
        if not todo:
            return result

        todo_files = {f for f, _ in todo}
        names = [n for n, src in library.source.items() if src in todo_files]
        profiles = [library.hmms[n] for n in names]
        trusted = {n for n in names if library.source[n] in trusted_files}
        if trusted:
            profiles += list(helpers)
            trusted |= set(helper_names)
            log.info("%d antiSMASH profile(s) use antiSMASH's bit-score cutoffs instead of -he%s", len(trusted) - len(helpers),
                     f" (+{len(helpers)} related profile(s) searched only to compare scores, as antiSMASH does)"
                     if helpers else "")
        log.info("Searching %d custom HMM profile(s) with pyhmmer (E-value %g, %d threads)", len(profiles), cfg.hmm_evalue,
                 cfg.threads)
        hits: Dict[str, Dict[str, Tuple[float, float]]] = defaultdict(dict)
        doms: Dict[str, Dict[str, tuple]] = defaultdict(dict)        # protein -> profile -> domains (antiSMASH profiles)
        extra = {"trusted": trusted} if trusted else {}
        for name, protein, evalue, cover, *rest in iter_hits_db(profiles, db, cfg.hmm_evalue, self.CUTOFF, cfg.threads, **extra):
            hits[name][protein] = (evalue, cover)
            if rest and name in trusted:
                doms[protein][name] = rest[0]
        if equivalence and doms:
            removed = equivalence_filter(doms, equivalence)
            for name, protein in removed:
                hits[name].pop(protein, None)
            log.info("antiSMASH equivalence groups: %d hit(s) removed (a better scoring related profile covers the same "
                     "part of the protein)", len(removed))
        for n in helper_names:
            hits.pop(n, None)
        for f, key in todo:
            per_file = {n: hits[n] for n in names if library.source[n] == f and hits.get(n)}
            cache.save(key, per_file)
            result.update(per_file)
        return result

        todo_files = {f for f, _ in todo}
        names = [n for n, src in library.source.items() if src in todo_files]
        log.info("Searching %d custom HMM profile(s) with pyhmmer (E-value %g, %d threads)", len(names), cfg.hmm_evalue, cfg.threads)
        hits: Dict[str, Dict[str, Tuple[float, float]]] = defaultdict(dict)
        profiles = [library.hmms[n] for n in names]
        trusted = {n for n in names if library.source[n] in trusted_files}
        if trusted:
            log.info("%d antiSMASH profile(s) use antiSMASH's bit-score cutoffs instead of -he", len(trusted))
        extra = {"trusted": trusted} if trusted else {}
        for name, protein, evalue, cover in iter_hits_db(profiles, db, cfg.hmm_evalue, self.CUTOFF, cfg.threads, **extra):
            hits[name][protein] = (evalue, cover)
        for f, key in todo:
            per_file = {n: hits[n] for n in names if library.source[n] == f and n in hits}
            cache.save(key, per_file)
            result.update(per_file)
        return result
