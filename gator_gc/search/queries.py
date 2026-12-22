"""Query features: protein sequences (-rq/-op) and HMM profiles (HMM files in -rq/-op/-q), NRPS/PKS classification, hits."""
from __future__ import annotations

import logging
import os
import re
from collections import Counter
from collections.abc import Mapping, Set as AbstractSet
from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, List, Set, Tuple

import numpy as np

from ..core.config import NRPS, PKS
from ..core.exceptions import GatorError

log = logging.getLogger(__name__)
_WHITESPACE = re.compile(r"\s")


@dataclass
class QueryProtein:
    """A named query feature. kind='protein' has a sequence; kind='hmm' only has precomputed hits."""

    header: str
    query_type: str                      # 'req' | 'opt'
    seq: str = ""
    kind: str = "protein"
    is_nrps: bool = False
    is_pks: bool = False
    hits: Set[int] = field(default_factory=set)   # integer CDS ids (primary key of the .gatordb cds table)
    # per-hit statistics: CDS id -> (identity %, query/profile cover %, E-value, bit score); None = not applicable
    stats: Dict[int, tuple] = field(default_factory=dict)
    alias: str = ""                      # first word of the FASTA header (usable in -rule when unambiguous)
    source: str = ""                     # file the feature came from (base name)
    given_type: str = field(default="", init=False)   # role as given on the command line (the window rule may change query_type)

    def __post_init__(self) -> None:
        self.given_type = self.query_type


def sniff_query_file(path: str) -> str:
    """'fasta' (starts with '>') or 'hmm' (HMMER3 profile file, starts with 'HMMER'); anything else is an error."""
    try:
        with open(path, "rb") as fh:
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(b">"):
                    return "fasta"
                if line.startswith(b"HMMER"):
                    return "hmm"
                raise GatorError(f"{path}: not recognised as a query file. Expected protein FASTA (first line starts "
                                 "with '>') or a HMMER3 profile file (first line starts with 'HMMER3').")
    except FileNotFoundError as e:
        raise GatorError(f"Query file not found: {path}") from e
    raise GatorError(f"Query file is empty: {path}")


def split_query_files(paths: Iterable[str]) -> Tuple[List[str], List[str]]:
    """Sort -rq / -op files by content: (protein FASTA files, HMM profile files)."""
    fasta, hmm = [], []
    for path in paths:
        (fasta if sniff_query_file(path) == "fasta" else hmm).append(path)
    return fasta, hmm


class HmmHits(Mapping):
    """Hits of one profile as arrays (a common profile hits tens of millions of CDS: Python objects per hit cost ~10x the
    memory): ``ids`` sorted int64 CDS ids, ``evalue`` / ``cover`` float64 (cover NaN = unknown). As a mapping:
    protein id (str) -> (E-value, cover), as the search used to return them."""

    def __init__(self, ids=(), evalue=(), cover=()) -> None:
        self.ids = np.asarray(ids, dtype=np.int64)
        self.evalue = np.asarray(evalue, dtype=np.float64)
        self.cover = np.asarray(cover, dtype=np.float64)

    def find(self, i) -> int:
        """Row of CDS id ``i`` (-1 if absent)."""
        if not isinstance(i, (int, np.integer)):
            return -1
        k = int(np.searchsorted(self.ids, i))
        return k if k < len(self.ids) and self.ids[k] == i else -1

    def __getitem__(self, key):
        try:
            k = self.find(int(key))
        except (TypeError, ValueError):
            k = -1
        if k < 0:
            raise KeyError(key)
        return float(self.evalue[k]), float(self.cover[k])

    def __iter__(self):
        return map(str, self.ids.tolist())

    def __len__(self) -> int:
        return len(self.ids)

    def drop(self, ids: Iterable[int]) -> "HmmHits":
        keep = ~np.isin(self.ids, np.fromiter(ids, dtype=np.int64))
        return HmmHits(self.ids[keep], self.evalue[keep], self.cover[keep])


class IdSet(AbstractSet):
    """Read-only set of CDS ids over a sorted int64 array (HMM hits); ``|`` gives a plain set."""

    def __init__(self, ids) -> None:
        self.ids = ids

    def __contains__(self, i) -> bool:
        if not isinstance(i, (int, np.integer)):
            return False
        k = int(np.searchsorted(self.ids, i))
        return k < len(self.ids) and self.ids[k] == i

    def __iter__(self):
        return iter(self.ids.tolist())

    def __len__(self) -> int:
        return len(self.ids)

    @classmethod
    def _from_iterable(cls, it):
        return set(it)


class HmmStats(Mapping):
    """CDS id -> (None, cover or None, E-value, None) over :class:`HmmHits` (the layout of ``QueryProtein.stats``)."""

    def __init__(self, hits: HmmHits) -> None:
        self.hits = hits

    def __getitem__(self, i):
        k = self.hits.find(i)
        if k < 0:
            raise KeyError(i)
        c = float(self.hits.cover[k])
        return None, None if c != c else c, float(self.hits.evalue[k]), None

    def __iter__(self):
        return iter(self.hits.ids.tolist())

    def __len__(self) -> int:
        return len(self.hits)


def hit_ids(hits) -> np.ndarray:
    """``QueryProtein.hits`` as a sorted int64 array."""
    if isinstance(hits, IdSet):
        return hits.ids
    a = np.fromiter(hits, dtype=np.int64, count=len(hits))
    a.sort()
    return a


class QuerySet:
    """All query features by name (replaces the nested ``protein_dict``)."""

    def __init__(self) -> None:
        self.proteins: Dict[str, QueryProtein] = {}

    # ---- loading ----
    def add_fasta(self, path: str, query_type: str) -> None:
        source = os.path.basename(path)
        try:
            with open(path) as fh:
                header, chunks = None, []
                for line in fh:
                    line = line.rstrip("\n")
                    if line.startswith(">"):
                        self._store(header, chunks, query_type, source)
                        header, chunks = line[1:], []
                    else:
                        chunks.append(line)
                self._store(header, chunks, query_type, source)
        except FileNotFoundError as e:
            raise GatorError(f"Query file not found: {path}") from e

    def _store(self, header, chunks, query_type, source="") -> None:
        if header is None:
            return
        raw = header.strip()
        name = _WHITESPACE.sub("_", raw)                  # every blank (tabs too: DIAMOND cuts names at any) becomes '_'
        first = raw.split()[0] if raw else ""
        seq = "".join("".join(c.split()) for c in chunks)  # no stray '\r' (Windows files) or spaces in the sequence
        if not seq:
            raise GatorError(f"Query '{name}' in {source} has no sequence")
        old = self.proteins.get(name)
        if old is not None:
            if old.seq == seq and old.query_type == query_type:
                return                                    # the same query given twice
            raise GatorError(f"Two query proteins are named '{name}' ({old.source}, {source}): names must be unique")
        self.proteins[name] = QueryProtein(name, query_type, seq=seq, source=source, alias=first if first != name else "")

    def aliases(self) -> Dict[str, str]:
        """Short names usable in -rule: the first word of a FASTA header, when it is unique and not itself a name."""
        counts = Counter(p.alias for p in self.proteins.values() if p.alias)
        return {p.alias: n for n, p in self.proteins.items()
                if p.alias and counts[p.alias] == 1 and p.alias not in self.proteins}

    def keep_only(self, wanted: Set[str]) -> int:
        """Rule mode: drop the loaded proteins the rule does not name (by full name or unique first-word alias).
        Returns how many were dropped. HMM queries are handled when the profiles are loaded."""
        alias_of = {n: a for a, n in self.aliases().items()}
        drop = [n for n, p in self.proteins.items()
                if p.kind == "protein" and n not in wanted and alias_of.get(n) not in wanted]
        for n in drop:
            del self.proteins[n]
        return len(drop)

    def add_hmm(self, name: str, query_type: str, subjects: Iterable = (), source: str = "") -> None:
        if name in self.proteins:
            raise GatorError(f"'{name}' is both a query protein and an HMM name; rename one of them")
        self.proteins[name] = QueryProtein(name, query_type, kind="hmm", source=source)
        self.set_hmm_hits(name, subjects)

    def set_hmm_hits(self, name: str, subjects) -> None:
        """``subjects``: database ids, a mapping id -> (full-sequence E-value, % of the profile covered), or
        :class:`HmmHits` (kept as arrays)."""
        p = self.proteins[name]
        if isinstance(subjects, HmmHits):
            p.hits, p.stats = IdSet(subjects.ids), HmmStats(subjects)
            return
        try:
            p.hits = {int(s) for s in subjects}
            p.stats = {}
            if isinstance(subjects, Mapping):
                for s, (evalue, cover) in subjects.items():
                    p.stats[int(s)] = (None, None if cover != cover else cover, evalue, None)   # NaN cover -> None
        except ValueError as e:
            raise GatorError("HMM hits must be integer database ids from the current pre-gator-gc database.") from e

    def roles_lines(self, rule_mode: bool = False, absent: Set[str] = frozenset()) -> List[str]:
        """Table of every query feature and the role it ended up with (after -rule / -rq / -op are resolved).
        ``absent``: names the rule only wants absent (not x)."""
        lines = [f"  {'name':<30}{'source':<26}{'kind':<9}role"]
        for name, p in self.proteins.items():
            role = "required" if p.query_type == "req" else "optional"
            if name in absent:
                role = "not (in -rule: must be absent)"
            elif rule_mode:
                role += " (in -rule)" if p.query_type == "req" else " (-ro)"
            elif p.given_type != p.query_type:
                role += " (by -rule)" if p.query_type == "req" else " (not in -rule)"
            lines.append(f"  {name[:29]:<30}{p.source[:25]:<26}{p.kind:<9}{role}")
        return lines

    def of_type(self, query_type: str) -> Iterator[QueryProtein]:
        return (p for p in self.proteins.values() if p.query_type == query_type)

    def sequences(self) -> Iterator[QueryProtein]:
        return (p for p in self.proteins.values() if p.kind == "protein")

    def apply_rule(self, terms: Set[str]) -> None:
        """Features used by the window rule become 'req' (they define windows); all others 'opt'."""
        demoted = []
        for name, p in self.proteins.items():
            role = "req" if name in terms else "opt"
            if p.query_type == "req" and role == "opt":
                demoted.append(name)
            p.query_type = role
        if demoted:
            log.warning("%d query(ies) given as required are not used in the window rule; treated as optional: %s%s",
                        len(demoted), ", ".join(demoted[:10]), f" and {len(demoted) - 10} more" if len(demoted) > 10 else "")

    def write_fasta(self, path: str, nonmodular_only: bool = False) -> int:
        n = 0
        with open(path, "w") as fh:
            for p in self.sequences():
                if nonmodular_only and (p.is_nrps or p.is_pks):
                    continue
                fh.write(f">{p.header}\n{p.seq}\n")
                n += 1
        return n

    # ---- modular (NRPS / PKS) handling ----
    def classify_modular(self, domain_hits: Dict[str, Set[str]]) -> None:
        """Mark queries that contain a full NRPS (C+A) and/or PKS (KS+AT) module set."""
        if not domain_hits:
            log.debug("No query protein has modular-domain hits")
        for name, domains in domain_hits.items():
            protein = self.proteins.get(name)
            if protein is None:
                log.warning("HMM search reported unknown query protein %s", name)
                continue
            protein.is_nrps = NRPS <= domains
            protein.is_pks = PKS <= domains
            if protein.is_nrps:
                log.debug("Query %s marked as NRPS", name)
            if protein.is_pks:
                log.debug("Query %s marked as PKS", name)

    def has_modular(self) -> bool:
        return any(p.is_nrps or p.is_pks for p in self.proteins.values())

    def assign_modular_hits(self, nrps: Set[int], pks: Set[int]) -> None:
        """Modular queries hit every database protein of the same modular class (hybrid/NRPS/PKS)."""
        hybrid = nrps & pks
        for q in self.proteins.values():
            if q.is_nrps and q.is_pks:
                q.hits |= hybrid
            elif q.is_nrps:
                q.hits |= nrps
            elif q.is_pks:
                q.hits |= pks

    # ---- DIAMOND hits for non-modular queries ----
    DIAMOND_COLUMNS = ("qseqid", "sseqid", "pident", "qcovhsp", "evalue", "bitscore")

    def add_diamond_hits(self, dmnd_file: str) -> int:
        """Read a table with :attr:`DIAMOND_COLUMNS` (a plain two-column table also works, without statistics).
        Per (query, subject) the alignment with the highest bit score gives identity, cover and E-value."""
        n = 0
        with open(dmnd_file) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                protein = self.proteins.get(parts[0])
                if protein is None:
                    log.warning("DIAMOND reported unknown query %s", parts[0])
                    continue
                try:
                    sid = int(parts[1])
                except ValueError as e:
                    raise GatorError(f"Unexpected DIAMOND subject id '{parts[1]}': was this database built by an older "
                                     "pre-gator-gc? Rebuild it with the current version.") from e
                protein.hits.add(sid)
                if len(parts) >= 6:
                    try:
                        row = (float(parts[2]), float(parts[3]), float(parts[4]), float(parts[5]))
                    except ValueError:
                        row = None
                    old = protein.stats.get(sid)
                    if row is not None and (old is None or row[3] > old[3]):
                        protein.stats[sid] = row
                n += 1
        if n == 0:
            log.warning("DIAMOND found no hits in %s (try lower -qc/-idt or -us)", dmnd_file)
        return n
