"""Pre-flight check: which query features are likely to hit the SAME genes in the target genomes?

Run before the (much longer) genome search. Three kinds of overlap are detected:

* ``protein-protein``     DIAMOND of the query proteins against themselves, using the configured -qc / -idt;
* ``hmm-protein``         a custom HMM (-rh/-oh) that matches one of the query proteins (same -he as the real search);
* ``same modular class``  NRPS/PKS queries match every database gene that has the same module domains, so queries of the
                          same class hit identical gene sets by construction (``modular subset``: hybrid vs NRPS/PKS).

HMM-vs-HMM overlap cannot be judged without sequences and is not checked.

Why it matters: in a pure-AND window rule every required feature must be found on its own gene. Two overlapping
required queries are served by one shared gene, so windows that carry only that gene are rejected without notice.
"""
from __future__ import annotations

import csv
import logging
import os
from dataclasses import dataclass
from itertools import combinations
from typing import Dict, List, Optional, Tuple

from ..core.config import GatorConfig
from .queries import QuerySet
from .tools import Diamond

log = logging.getLogger(__name__)

COLUMNS = ("qseqid", "sseqid", "pident", "qcovhsp", "scovhsp", "bitscore")
MAX_LISTED = 10
CONSEQUENCE = ("In a pure-AND rule each required feature must be found on its own gene, so windows where overlapping "
               "required queries are served by a single shared gene are rejected. Keep one of each overlapping pair, "
               "make one optional (-op / -oh), or combine them with OR in -rule. Silence this check with -qo off.")


@dataclass
class Overlap:
    a: str
    b: str
    kind: str
    role_a: str
    role_b: str
    identity: Optional[float] = None
    cover_a: Optional[float] = None
    cover_b: Optional[float] = None
    bitscore: Optional[float] = None
    note: str = ""

    @property
    def both_required(self) -> bool:
        return self.role_a == "req" and self.role_b == "req"

    def describe(self) -> str:
        detail = ""
        if self.identity is not None:
            detail = f"  {self.identity:.1f}% identity, cover {self.cover_a:.0f}%/{self.cover_b:.0f}%"
        return f"{self.a} <-> {self.b}  [{self.kind}; {self.role_a}/{self.role_b}]{detail}"


class QueryOverlapChecker:
    def __init__(self, cfg: GatorConfig, queries: QuerySet, library=None, hmm_roles: Optional[Dict[str, str]] = None) -> None:
        self.cfg, self.queries = cfg, queries
        self.library, self.hmm_roles = library, hmm_roles or {}

    # ------------------------------------------------------------------ public
    def run(self, merged_faa: str) -> List[Overlap]:
        found: Dict[Tuple[str, str], Overlap] = {}
        self._modular(found)
        self._protein_pairs(merged_faa, found)
        self._hmm_pairs(merged_faa, found)
        return sorted(found.values(), key=lambda o: (not o.both_required, o.kind, o.a, o.b))

    def report(self, overlaps: List[Overlap]) -> None:
        if not overlaps:
            log.info("Query overlap check: no overlapping query pairs found")
            return
        log.warning("Query overlap check: %d query pair(s) are likely to hit the same genes:", len(overlaps))
        for o in overlaps[:MAX_LISTED]:
            log.warning("  %s", o.describe())
        if len(overlaps) > MAX_LISTED:
            log.warning("  ... and %d more (all pairs are in %s)", len(overlaps) - MAX_LISTED, os.path.basename(self.cfg.overlaps_file))
        if any(o.both_required for o in overlaps):
            log.warning(CONSEQUENCE)

    def write(self, overlaps: List[Overlap]) -> None:
        with open(self.cfg.overlaps_file, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["query_a", "query_b", "kind", "role_a", "role_b", "identity_pct", "cover_a_pct", "cover_b_pct",
                        "bitscore", "note"])
            for o in overlaps:
                w.writerow([o.a, o.b, o.kind, o.role_a, o.role_b] + ["" if v is None else round(v, 2)
                           for v in (o.identity, o.cover_a, o.cover_b, o.bitscore)] + [o.note])

    # ------------------------------------------------------------------ detectors
    def _add(self, found, a: str, b: str, kind: str, role_a: str, role_b: str, note: str = "", **numbers) -> Overlap:
        key = tuple(sorted((a, b)))
        if key[0] != a:                                   # keep (a, b) in sorted order, swapping roles and covers with them
            a, b, role_a, role_b = b, a, role_b, role_a
            if "cover_a" in numbers:
                numbers["cover_a"], numbers["cover_b"] = numbers["cover_b"], numbers["cover_a"]
        entry = found.get(key)
        if entry is None:
            entry = found[key] = Overlap(a, b, kind, role_a, role_b, note=note, **numbers)
        else:
            if kind not in entry.kind:
                entry.kind += f" + {kind}"
            entry.note = "; ".join(x for x in (entry.note, note) if x)
            for k, v in numbers.items():
                if getattr(entry, k) is None:
                    setattr(entry, k, v)
        return entry

    def _role(self, name: str) -> str:
        p = self.queries.proteins.get(name)
        return p.given_type if p is not None else self.hmm_roles.get(name, "opt")

    def _modular(self, found) -> None:
        groups: Dict[str, List[str]] = {"NRPS": [], "PKS": [], "hybrid NRPS/PKS": []}
        for name, p in self.queries.proteins.items():
            if p.kind != "protein":
                continue
            if p.is_nrps and p.is_pks:
                groups["hybrid NRPS/PKS"].append(name)
            elif p.is_nrps:
                groups["NRPS"].append(name)
            elif p.is_pks:
                groups["PKS"].append(name)
        for label, names in groups.items():
            for a, b in combinations(names, 2):
                self._add(found, a, b, "same modular class", self._role(a), self._role(b),
                          f"both are {label}: they match every gene with the same module domains")
        for hybrid in groups["hybrid NRPS/PKS"]:
            for label in ("NRPS", "PKS"):
                for other in groups[label]:
                    self._add(found, hybrid, other, "modular subset", self._role(hybrid), self._role(other),
                              f"genes hit by the hybrid query are a subset of those hit by the {label} query")

    def _protein_pairs(self, merged_faa: str, found) -> None:
        cfg = self.cfg
        n = sum(1 for _ in self.queries.sequences())
        if n < 2:
            return
        tmp = cfg.tmp_dir
        dmnd = os.path.join(tmp, "query_overlap.dmnd")
        table = os.path.join(tmp, "query_overlap.tsv")
        diamond = Diamond(cfg.threads, cfg.block_size, n + 1)
        diamond.makedb(merged_faa, dmnd)
        diamond.blastp(merged_faa, dmnd, table, cfg.query_cover, cfg.identity, False, columns=COLUMNS)
        if cfg.ultra_sensitive:
            log.info("Query overlap check uses -qc/-idt even with -us; the genome search is more sensitive, so "
                     "weaker overlaps may exist than are listed")
        best: Dict[Tuple[str, str], Tuple[float, float, float, float]] = {}
        with open(table) as fh:
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if len(c) < 6 or c[0] == c[1]:
                    continue
                ident, qcov, scov, bit = (float(x) for x in c[2:6])
                a, b = c[0], c[1]
                key = tuple(sorted((a, b)))
                cover_a, cover_b = (qcov, scov) if key[0] == a else (scov, qcov)
                if key not in best or bit > best[key][3]:
                    best[key] = (ident, cover_a, cover_b, bit)
        for (a, b), (ident, cover_a, cover_b, bit) in best.items():
            self._add(found, a, b, "protein-protein", self._role(a), self._role(b), identity=ident,
                      cover_a=cover_a, cover_b=cover_b, bitscore=bit)

    def _hmm_pairs(self, merged_faa: str, found) -> None:
        if self.library is None or not self.library.hmms:
            return
        from .hmm_search import iter_hits                 # lazy: needs pyhmmer

        cfg = self.cfg
        seen = set()
        for hmm_name, protein in iter_hits(list(self.library.hmms.values()), merged_faa,
                                           cfg.hmm_evalue, "evalue", cfg.threads):
            if (hmm_name, protein) in seen or protein not in self.queries.proteins:
                continue
            seen.add((hmm_name, protein))
            self._add(found, hmm_name, protein, "hmm-protein", self._role(hmm_name), self._role(protein),
                      "the HMM matches the query protein, so both will hit the same genes")
