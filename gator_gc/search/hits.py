"""Genome-wide hit parsing and detection of gator windows (clusters of required proteins)."""
from __future__ import annotations

import logging
from operator import attrgetter
from typing import Dict, List, Set, Tuple

from ..core.config import FIELD_SEP, GENOME_SEP
from ..core.exceptions import GatorError, NoValidWindowsError
from ..data.gatordb import GatorDB
from ..core.models import Hit
from .queries import QuerySet
from .rules import Rule

log = logging.getLogger(__name__)


def group_hits_by_contig(queries: QuerySet, query_type: str, db: GatorDB,
                         threads: int = 1) -> Tuple[Dict[str, List[Hit]], Set[str]]:
    """Group every hit of the 'req' (or 'opt') queries by ``<genome file>|-|<contig>``.
    Hit ids are integers; coordinates / locus / genome / contig come from the .gatordb in batched key lookups."""
    wanted = list(queries.of_type(query_type))
    info = db.cds_lookup(sorted({i for q in wanted for i in q.hits}), threads=threads)
    by_contig: Dict[str, List[Hit]] = {}
    proteins: Set[str] = set()
    for q in wanted:
        proteins.add(q.header)
        for sid in sorted(q.hits):                          # sorted -> reproducible runs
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
        for hits in req_hits_by_contig.values():
            hits.sort(key=attrgetter("start_position"))
            run: List[Hit] = []
            prev = None
            for hit in hits:
                if prev is not None and hit.start_position - prev.end_position <= self.max_gap_bp:
                    run.append(hit)
                else:
                    self._keep_if_valid(run, windows)
                    run = [hit]
                prev = hit
            self._keep_if_valid(run, windows)
        if not windows:
            log.info("No valid windows found for rule: %s. Try different -qc/-idt/-he values, another "
                     "protein/HMM combination, a different -rule, or a larger -rd.", self.rule)
            raise NoValidWindowsError("No valid windows found.")
        log.info("Number of windows found: %d", len(windows))
        return windows

    def _keep_if_valid(self, run: List[Hit], out: List[List[Hit]]) -> None:
        if not run:
            return
        present = {h.query_protein for h in run}
        genes = None
        if self.rule.has_cds:                    # cds(...): names grouped by gene
            by_gene: Dict[str, Set[str]] = {}
            for h in run:
                by_gene.setdefault(h.locus, set()).add(h.query_protein)
            genes = list(by_gene.values())
        ok = self.rule.evaluate(present, genes)
        if ok and self.rule.is_conjunction:      # classic mode: each required feature on its own gene
            ok = len({h.locus for h in run}) >= len(self.rule.terms)
        if ok:
            out.append(list(run))
        else:
            log.debug("Dropped run with features %s (rule: %s)", sorted(present), self.rule)
