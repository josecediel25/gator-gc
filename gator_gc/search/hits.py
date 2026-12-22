"""Genome-wide hit parsing and detection of gator windows (clusters of required proteins)."""
from __future__ import annotations

import gc
import logging
import time
from bisect import bisect_left, bisect_right
from collections import Counter
from operator import attrgetter
from typing import Dict, List, Optional, Set, Tuple

import numpy as np

from ..core.config import FIELD_SEP, GENOME_SEP
from ..core.exceptions import GatorError, NoValidWindowsError
from ..core.log import Progress
from ..data.gatordb import GatorDB
from ..core.models import Hit
from .queries import HmmStats, QuerySet, hit_ids
from .rules import Rule, sub_groups

log = logging.getLogger(__name__)

LOCATE_CHUNK = 2_000_000     # hits located at a time (see group_hits_by_contig)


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

    def kept(self, ids) -> np.ndarray:
        """The ids (sorted) in genomes that could hold a window; ids of unknown genome are kept (they fail as before)."""
        a = hit_ids(ids)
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
        a = hit_ids(q.hits)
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


def _with_stats(q, ids: np.ndarray, step: int = 100_000):
    """(CDS id, (identity %, cover %, E-value)) for ``ids`` (sorted hits of ``q``); None where not applicable. HMM hits
    keep their statistics as arrays: read a slice at a time."""
    if not isinstance(q.stats, HmmStats):
        for sid in ids.tolist():
            st = q.stats.get(sid)
            yield sid, ((st[0], st[1], st[2]) if st else (None, None, None))
        return
    h, same = q.stats.hits, {}               # copies of a protein share its values: one float object each (memory)
    for i in range(0, len(ids), step):
        part = ids[i:i + step]
        k = np.searchsorted(h.ids, part)
        for sid, c, e in zip(part.tolist(), h.cover[k].tolist(), h.evalue[k].tolist()):
            yield sid, (None, None if c != c else same.setdefault(c, c), same.setdefault(e, e))


def group_hits_by_contig(queries: QuerySet, query_type: str, db: GatorDB, threads: int = 1,
                         keep: Optional[GenomeFilter] = None) -> Tuple[Dict[str, List[Hit]], Set[str]]:
    """Group every hit of the 'req' (or 'opt') queries by ``<genome file>|-|<contig>``.
    Hit ids are integers; coordinates / locus / genome / contig come from the .gatordb in batched key lookups.
    ``keep``: only hits in genomes that could hold a window (checked against the lookup; on any mismatch every hit is
    located instead)."""
    wanted = list(queries.of_type(query_type))
    use = keep is not None and not keep.disabled
    ids_of = {q.header: (keep.kept(q.hits) if use else hit_ids(q.hits)) for q in wanted}
    todo = np.unique(np.concatenate(list(ids_of.values()))) if ids_of else np.empty(0, dtype=np.int64)
    if use and wanted:                                       # (no optional queries: nothing to say)
        log.info("Hits of '%s' queries to locate: %d of %d", query_type, len(todo),
                 len(np.unique(np.concatenate([hit_ids(q.hits) for q in wanted]))))
    by_q: Dict[str, Dict[str, List[Hit]]] = {q.header: {} for q in wanted}      # query -> contig -> hits
    names: Dict[Tuple[str, str], str] = {}                  # one contig id string per contig, shared by its hits
    done = dict.fromkeys(by_q, 0)
    was = gc.isenabled()
    gc.disable()                        # millions of new objects, none in cycles: collector passes are pure cost
    bar = Progress("Locating hits", len(todo), "hits") if len(todo) >= 20_000 else None    # one bar over all slices
    try:
        for lo in range(0, len(todo), LOCATE_CHUNK):            # the lookup rows cost ~400 B per hit: a slice at a time
            part = todo[lo:lo + LOCATE_CHUNK]
            info = db.cds_lookup(part.tolist(), threads=threads, bar=bar)
            if use:
                for sid, g in zip(part.tolist(), keep.genomes(part).tolist()):
                    row = info.get(sid)
                    if g >= 0 and row is not None and row[0] != keep.name(g):
                        log.warning("Genome prefilter: protein %d belongs to %s, not %s as its id says; locating every hit "
                                    "instead", sid, row[0], keep.name(g))
                        keep.disabled = True
                        if bar is not None:
                            bar.close(summary=False)
                            bar = None
                        return group_hits_by_contig(queries, query_type, db, threads)
            for q in wanted:
                ids, out = ids_of[q.header], by_q[q.header]
                end = int(np.searchsorted(ids, part[-1], side="right"))
                header, qtype, nrps, pks = q.header, q.query_type, q.is_nrps, q.is_pks
                for sid, (ident, cover, evalue) in _with_stats(q, ids[done[q.header]:end]):     # sorted -> reproducible runs
                    row = info.get(sid)
                    if row is None:
                        raise GatorError(f"Hit id {sid} is not in the database index. Were the .dmnd and .gatordb built "
                                         "together by the same pre-gator-gc run?")
                    genome_file, contig, start, end_pos, tag = row
                    contig_id = names.get((genome_file, contig))
                    if contig_id is None:
                        contig_id = names[genome_file, contig] = f"{genome_file}{FIELD_SEP}{contig}"
                    hits = out.get(contig_id)
                    if hits is None:
                        hits = out[contig_id] = []
                    hits.append(Hit(header, qtype, nrps, pks, start, end_pos, f"{tag}{GENOME_SEP}{genome_file}", contig_id,
                                    ident, cover, evalue))
                done[q.header] = end
            del info
    finally:
        if was:
            gc.enable()
        if bar is not None:
            bar.close(summary=bar.done >= len(todo))
    by_contig: Dict[str, List[Hit]] = {}                    # contigs and hits in query order, then id order (as always)
    for q in wanted:
        for contig_id, hits in by_q.pop(q.header).items():
            if contig_id in by_contig:
                by_contig[contig_id].extend(hits)
            else:
                by_contig[contig_id] = hits
    proteins = {q.header for q in wanted}
    log.debug("Grouped %d '%s' proteins into %d contigs", len(proteins), query_type, len(by_contig))
    return by_contig, proteins


def subrule_layout(rule: Rule, hits: List[Hit]) -> Tuple[List[Hit], List[Tuple[int, int]]]:
    """One contig's hits against the @rules: (hits of names used only inside @rules whose gene belongs to no @rule
    holding around it: they link nothing and make no query gene; the spans (start, end) of the places an @rule holds,
    overlapping ones merged: their genes are linked by the rule's CUTOFF, not -rd). See rules.sub_groups."""
    by_gene: Dict[str, Set[str]] = {}
    where: Dict[str, Tuple[int, int]] = {}
    for h in hits:
        by_gene.setdefault(h.locus, set()).add(h.query_protein)
        st, en = where.get(h.locus, (h.start_position, h.end_position))
        where[h.locus] = (min(st, h.start_position), max(en, h.end_position))
    loci = list(by_gene)
    groups = sub_groups(rule.subrules, [by_gene[k] for k in loci], [where[k] for k in loci])
    inside = {loci[i] for g in groups for i in g}
    spans = sorted((min(where[loci[i]][0] for i in g), max(where[loci[i]][1] for i in g)) for g in groups if g)
    merged: List[Tuple[int, int]] = []
    for s, e in spans:
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    return [h for h in hits if h.query_protein in rule.sub_only and h.locus not in inside], merged


def outside_subrules(rule: Rule, hits: List[Hit]) -> List[Hit]:
    """Hits of names used only inside @rules whose gene belongs to no @rule holding around it (subrule_layout)."""
    return subrule_layout(rule, hits)[0]


def _same_block(blocks: List[Tuple[int, int]], starts: List[int], a: Hit, b: Hit) -> bool:
    """Do hits ``a`` and ``b`` (b after a) both lie in one place where an @rule holds?"""
    k = bisect_right(starts, a.start_position) - 1
    return k >= 0 and a.end_position <= blocks[k][1] and b.start_position <= blocks[k][1]


def each_on_own_gene(run: List[Hit], terms) -> bool:
    """Can every term be given a different gene among its hits? (A matching: two queries found only on one gene fail,
    even when other genes carry extra copies of a third query.)"""
    genes: Dict[str, Set[str]] = {}
    for h in run:
        if h.query_protein in terms:
            genes.setdefault(h.query_protein, set()).add(h.locus)
    if len(set().union(*genes.values()) if genes else ()) < len(terms):
        return False                                     # quick answer for most runs
    owner: Dict[str, str] = {}                           # gene -> term using it

    def place(term: str, seen: Set[str]) -> bool:
        for gene in genes.get(term, ()):
            if gene not in seen:
                seen.add(gene)
                if gene not in owner or place(owner[gene], seen):
                    owner[gene] = term
                    return True
        return False
    return all(place(t, set()) for t in terms)


class WindowFinder:
    """Splits each contig's hits wherever the gap exceeds ``max_gap_bp`` and keeps the runs that
    satisfy the window rule (a boolean expression over query/HMM names; default: all required)."""

    def __init__(self, max_gap_bp: float, rule: Rule) -> None:
        self.max_gap_bp = max_gap_bp
        self.rule = rule

    def find(self, req_hits_by_contig: Dict[str, List[Hit]]) -> List[List[Hit]]:
        windows: List[List[Hit]] = []
        self._dropped: Counter = Counter()           # feature set -> hit runs dropped by the rule (one summary line)
        # Hits of names the rule only wants absent (e.g. Pkinase in cds(LANC_like and not Pkinase)) do not link hits or
        # stretch a window (as in antiSMASH, they never start or extend a cluster): runs are built from the other hits,
        # and these are only looked up within -rd of a run to check the rule (so 'not c' still rejects a c within -rd).
        # Likewise a hit of a name used only inside @rules (APH of class-v) links nothing unless its gene belongs to an
        # @rule holding around it (sub_members): next to a class-ii cluster, without HopA1, it is a neighbour.
        # The genes of a place where an @rule holds are linked by its CUTOFF (as in antiSMASH); -rd links the rest
        # (PF00067 to the cluster, two clusters to each other).
        absent_only = self.rule.terms - self.rule.positive_terms
        for hits in req_hits_by_contig.values():
            hits.sort(key=attrgetter("start_position"))
            demoted, blocks = set(), []
            if self.rule.subrules:
                out, blocks = subrule_layout(self.rule, hits)
                demoted = {id(h) for h in out}
            block_starts = [b[0] for b in blocks]
            others = [h for h in hits if h.query_protein in absent_only or id(h) in demoted]
            starts, reach = None, 0
            if others:
                kept = {id(h) for h in others}
                hits = [h for h in hits if id(h) not in kept]
                starts = [h.start_position for h in others]
                reach = max(h.end_position - h.start_position for h in others)
            run: List[Hit] = []
            prev, run_end = None, 0
            for hit in hits:                  # the gap is measured from the furthest end so far (a long gene spans short ones)
                if prev is not None and (hit.start_position - run_end <= self.max_gap_bp
                                         or _same_block(blocks, block_starts, prev, hit)):
                    run.append(hit)
                    run_end = max(run_end, hit.end_position)
                else:
                    self._check(run, windows, others, starts, reach)
                    run, run_end = [hit], hit.end_position
                prev = hit
            self._check(run, windows, others, starts, reach)
        self._log_dropped()
        if not windows:
            log.info("No valid windows found for rule: %s. Try different -qc/-idt/-he values, another "
                     "protein/HMM combination, a different -rule, or a larger -rd.", self.rule)
            raise NoValidWindowsError("No valid windows found.")
        log.info("Number of windows found: %d", len(windows))
        return windows

    def _check(self, run: List[Hit], out: List[List[Hit]], others: List[Hit], starts, reach: int = 0) -> None:
        """Test a run; ``others`` (hits that only count when absent, sorted by start; ``reach``: the longest) within -rd
        of it are seen by the rule but not kept in the window."""
        if not run or not others:
            self._keep_if_valid(run, out)
            return
        lo = run[0].start_position - self.max_gap_bp
        hi = max(h.end_position for h in run) + self.max_gap_bp
        near = [h for h in others[bisect_left(starts, lo - reach):bisect_right(starts, hi)]     # (a gene starting before
                if h.end_position >= lo and h.start_position <= hi]                                # lo can still reach it)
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
            ok = each_on_own_gene(run, self.rule.terms)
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
