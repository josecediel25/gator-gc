"""Genome-wide hit parsing and detection of gator windows (clusters of required proteins)."""
from __future__ import annotations

import logging
import time
from bisect import bisect_left, bisect_right
from collections import Counter
from operator import attrgetter
from typing import Dict, List, Optional, Set, Tuple

import numpy as np

from ..core.config import FIELD_SEP, GENOME_SEP
from ..core.exceptions import GatorError, NoValidWindowsError
from ..data.gatordb import GatorDB
from ..core.models import Hit
from .queries import QuerySet
from .rules import Rule

log = logging.getLogger(__name__)


class GenomeFilter:
    """Genomes that could hold a window under the rule, found from the hit ids alone (see GatorDB.genome_id_ranges):
    only hits in those genomes are located in the database. The full rule still decides every window afterwards."""

    def __init__(self, lo: np.ndarray, hi: np.ndarray, gid: np.ndarray, keep: np.ndarray, db: GatorDB) -> None:
        self.lo, self.hi, self.gid, self.keep, self.db = lo, hi, gid, keep, db
        self.disabled = False
        self._names: Optional[Dict[int, str]] = None

    def genomes(self, ids: np.ndarray) -> np.ndarray:
        """Genome id of each protein id (-1 if outside every genome block)."""
        k = np.searchsorted(self.lo, ids, side="right") - 1
        ok = (k >= 0) & (ids <= self.hi[np.maximum(k, 0)])
        return np.where(ok, self.gid[np.maximum(k, 0)], -1)

    def kept(self, ids: Set[int]) -> np.ndarray:
        """The ids (sorted) in genomes that could hold a window; ids of unknown genome are kept (they fail as before)."""
        a = np.fromiter(ids, dtype=np.int64, count=len(ids))
        a.sort()
        g = self.genomes(a)
        return a[(g < 0) | np.isin(g, self.keep, assume_unique=False)]

    def name(self, genome_id: int) -> Optional[str]:
        if self._names is None:
            keep = set(self.keep.tolist())
            self._names = {i: n for i, n in self.db.con.execute("SELECT id, name FROM genome") if i in keep}
        return self._names.get(genome_id)


def genome_prefilter(queries: QuerySet, rule: Rule, db: GatorDB) -> Optional[GenomeFilter]:
    """A GenomeFilter for the 'req' hits, or None when it cannot exclude anything (or the database is unusual)."""
    t0 = time.time()
    ranges = db.genome_id_ranges()
    if ranges is None:
        log.info("Genome prefilter not used: protein ids are not in one block per genome in this database")
        return None
    lo, hi, gid = ranges
    t1 = time.time()
    probe = GenomeFilter(lo, hi, gid, np.empty(0, dtype=np.int64), db)
    sets, total = {}, 0
    for q in queries.of_type("req"):
        a = np.fromiter(q.hits, dtype=np.int64, count=len(q.hits))
        g = probe.genomes(a)
        sets[q.header] = np.unique(g[g >= 0])
        total += len(a)
    keep = rule.possible_genomes(sets)
    with_hits = np.unique(np.concatenate(list(sets.values()))) if sets else np.empty(0, dtype=np.int64)
    if keep is None or len(keep) >= len(with_hits):
        log.info("Genome prefilter: every genome with hits could hold a window under this rule (id ranges %.0f s, rule "
                 "%.0f s)", t1 - t0, time.time() - t1)
        return None
    probe.keep = keep
    log.info("Genome prefilter: %d of %d genomes with hits could hold a window under this rule; only their hits are "
             "located (id ranges %.0f s, rule %.0f s)", len(keep), len(with_hits), t1 - t0, time.time() - t1)
    return probe


def group_hits_by_contig(queries: QuerySet, query_type: str, db: GatorDB, threads: int = 1,
                         keep: Optional[GenomeFilter] = None) -> Tuple[Dict[str, List[Hit]], Set[str]]:
    """Group every hit of the 'req' (or 'opt') queries by ``<genome file>|-|<contig>``.
    Hit ids are integers; coordinates / locus / genome / contig come from the .gatordb in batched key lookups.
    ``keep``: only hits in genomes that could hold a window (checked against the lookup; on any mismatch every hit is
    located instead)."""
    wanted = list(queries.of_type(query_type))
    use = keep is not None and not keep.disabled
    ids_of = {q.header: (keep.kept(q.hits).tolist() if use else sorted(q.hits)) for q in wanted}
    todo = sorted({i for ids in ids_of.values() for i in ids})
    if use:
        log.info("Hits of '%s' queries to locate: %d of %d", query_type, len(todo), len({i for q in wanted for i in q.hits}))
    info = db.cds_lookup(todo, threads=threads)
    if use and todo:
        a = np.asarray(todo, dtype=np.int64)
        for sid, g in zip(a.tolist(), keep.genomes(a).tolist()):
            row = info.get(sid)
            if g >= 0 and row is not None and row[0] != keep.name(g):
                log.warning("Genome prefilter: protein %d belongs to %s, not %s as its id says; locating every hit "
                            "instead", sid, row[0], keep.name(g))
                keep.disabled = True
                return group_hits_by_contig(queries, query_type, db, threads)
    by_contig: Dict[str, List[Hit]] = {}
    proteins: Set[str] = set()
    for q in wanted:
        proteins.add(q.header)
        for sid in ids_of[q.header]:                        # sorted -> reproducible runs
            row = info.get(sid)
            if row is None:
                raise GatorError(f"Hit id {sid} is not in the database index. Were the .dmnd and .gatordb built together "
                                 "by the same pre-gator-gc run?")
            genome_file, contig, start, end, tag = row
            contig_id = f"{genome_file}{FIELD_SEP}{contig}"
            st = q.stats.get(sid)                           # (identity %, cover %, E-value, bit score) or None
            by_contig.setdefault(contig_id, []).append(
                Hit(q.header, q.query_type, q.is_nrps, q.is_pks, start, end, f"{tag}{GENOME_SEP}{genome_file}", contig_id,
                    identity_pct=st[0] if st else None, query_cover_pct=st[1] if st else None,
                    evalue=st[2] if st else None))
    log.debug("Grouped %d '%s' proteins into %d contigs", len(proteins), query_type, len(by_contig))
    return by_contig, proteins


class WindowFinder:
    """Splits each contig's hits wherever the gap exceeds ``max_gap_bp`` and keeps the runs that
    satisfy the window rule (a boolean expression over query/HMM names; default: all required)."""

    def __init__(self, max_gap_bp: float, rule: Rule) -> None:
        self.max_gap_bp = max_gap_bp
        self.rule = rule

    def find(self, req_hits_by_contig: Dict[str, List[Hit]]) -> List[List[Hit]]:
        windows: List[List[Hit]] = []
        self._dropped: Counter = Counter()           # feature set -> hit runs dropped by the rule (one summary line)
        # With @rules, hits of names the rule only wants absent (e.g. Pkinase in cds(LANC_like and not Pkinase)) do not
        # link hits or stretch a window, as in antiSMASH (they never start or extend a cluster): runs are built from the
        # other hits, and these are only looked up within -rd of a run to check the rule. Plain rules chain every hit.
        absent_only = self.rule.terms - self.rule.positive_terms if self.rule.has_sub else frozenset()
        for hits in req_hits_by_contig.values():
            hits.sort(key=attrgetter("start_position"))
            others = [h for h in hits if h.query_protein in absent_only]
            if others:
                hits = [h for h in hits if h.query_protein not in absent_only]
                starts = [h.start_position for h in others]
            run: List[Hit] = []
            prev = None
            for hit in hits:
                if prev is not None and hit.start_position - prev.end_position <= self.max_gap_bp:
                    run.append(hit)
                else:
                    self._check(run, windows, others, starts if others else None)
                    run = [hit]
                prev = hit
            self._check(run, windows, others, starts if others else None)
        self._log_dropped()
        if not windows:
            log.info("No valid windows found for rule: %s. Try different -qc/-idt/-he values, another "
                     "protein/HMM combination, a different -rule, or a larger -rd.", self.rule)
            raise NoValidWindowsError("No valid windows found.")
        log.info("Number of windows found: %d", len(windows))
        return windows

    def _check(self, run: List[Hit], out: List[List[Hit]], others: List[Hit], starts) -> None:
        """Test a run; ``others`` (hits that only count when absent, sorted) within -rd of it are seen by the rule but
        not kept in the window."""
        if not run or not others:
            self._keep_if_valid(run, out)
            return
        lo = run[0].start_position - self.max_gap_bp
        hi = max(h.end_position for h in run) + self.max_gap_bp
        near = [h for h in others[max(0, bisect_left(starts, lo) - 1):bisect_right(starts, hi)]
                if h.end_position >= lo and h.start_position <= hi]
        self._keep_if_valid(run, out, near)

    def _keep_if_valid(self, run: List[Hit], out: List[List[Hit]], near: Optional[List[Hit]] = None) -> None:
        if not run:
            return
        seen = run + near if near else run
        present = {h.query_protein for h in seen}
        genes = spans = None
        if self.rule.has_cds or self.rule.has_sub:   # cds(...) / @rules: names grouped by gene (with positions)
            by_gene: Dict[str, Set[str]] = {}
            where: Dict[str, Tuple[int, int]] = {}
            for h in seen:
                by_gene.setdefault(h.locus, set()).add(h.query_protein)
                s, e = where.get(h.locus, (h.start_position, h.end_position))
                where[h.locus] = (min(s, h.start_position), max(e, h.end_position))
            genes = list(by_gene.values())
            spans = [where[k] for k in by_gene]
        ok = self.rule.evaluate(present, genes, spans)
        if ok and self.rule.is_conjunction:      # classic mode: each required feature on its own gene
            ok = len({h.locus for h in run}) >= len(self.rule.terms)
        if ok:
            out.append(list(run))
        else:
            self._dropped[tuple(sorted(present))] += 1

    def _log_dropped(self, top: int = 5) -> None:
        """One line instead of one per dropped run (millions on big searches): how many, and the commonest feature sets."""
        if not self._dropped:
            return
        common = "; ".join(f"{' + '.join(k)}: {v:,}" for k, v in self._dropped.most_common(top))
        log.info("Hit runs not matching the rule: %s (commonest feature sets: %s%s)", f"{sum(self._dropped.values()):,}",
                 common, "; ..." if len(self._dropped) > top else "")
