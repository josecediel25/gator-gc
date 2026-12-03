"""Window deduplication: greedy rounds, biggest window first, scored with the Gator Focal Score.

One round = take the largest remaining window as the *focal* representative, align it against the current database,
score every window against it, and drop windows whose GFS is exactly 1.0 (identical gene content). Duplicates leave the
database, so later rounds compare against fewer windows.

Speed-ups that keep the result identical to running one focal window at a time against an always-shrinking database
(``masked`` below = hits to already-removed windows are ignored):

* batches: ``--dedup-batch K`` focal windows share one DIAMOND call (members already resolved by an earlier member of
  the batch are skipped, exactly as in the one-at-a-time order);
* the DIAMOND database is rebuilt only after a quarter of it has been removed; hits to removed windows are masked.

Optional (change the per-focal tables, not the unique windows / ``unq_comp.tsv``):

* ``--dedup-exact``: windows with the same protein sequences are collapsed before any alignment;
* ``--dedup-method all-vs-all``: one DIAMOND run for the whole collection, then the greedy rounds run in memory.
"""
from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field
from typing import Dict, List, Set

import numpy as np

from ..core.config import WINDOW_EXT, GatorConfig, strip_ext
from ..data.fileio import FastaDB, remove_files
from ..search.homology import AllVsAllParser, HomologyResult
from ..core.log import Progress
from ..core.models import Homology, WindowSet
from ..analysis.scoring import FocalScorer, conservation_measures
from ..output.tables import TableWriter
from ..search.tools import Diamond

log = logging.getLogger(__name__)

REBUILD_FRACTION = 0.25          # rebuild the DIAMOND database once this share of its windows has been removed


@dataclass
class DedupResult:
    unique_windows: Set[str] = field(default_factory=set)                          # with .gbff
    conservation: Dict[str, Dict[str, float]] = field(default_factory=dict)        # measure used by the figures (--conservation-plot)
    conservation_unique: Dict[str, Dict[str, float]] = field(default_factory=dict)   # focal -> locus -> share of unique windows
    conservation_weighted: Dict[str, Dict[str, float]] = field(default_factory=dict)  # focal -> locus -> share of all windows
    conservation_n: Dict[str, tuple] = field(default_factory=dict)                 # focal -> (unique windows, all windows) compared
    links: Dict[str, Dict[str, List[Homology]]] = field(default_factory=dict)
    hits: Dict[str, Set[str]] = field(default_factory=dict)


@dataclass
class _State:
    pending: Set[str]                                          # windows that still need an assignment
    n_targets: int
    n_exact: int = 0
    dup_to_focal: Dict[str, str] = field(default_factory=dict)   # window -> focal that reproduced it with GFS == 1
    reassigned: Dict[str, str] = field(default_factory=dict)     # window already assigned that a later focal also matched
    reps: Set[str] = field(default_factory=set)
    removed: Set[str] = field(default_factory=set)               # duplicates that left the database (never a rep)
    removed_idx: List[int] = field(default_factory=list)         # their columns in the presence matrices
    rounds: int = 0
    finished: bool = False
    bar: object = None                                           # progress bar (windows resolved)
    marks: object = None                                         # all-vs-all presence pairs, reused for conservation
    result: DedupResult = field(default_factory=DedupResult)


class Deduplicator:
    def __init__(self, cfg: GatorConfig, windows: WindowSet, proteome: FastaDB,
                 req_opt_loci: Set[str], tables: TableWriter) -> None:
        self.cfg, self.windows, self.proteome = cfg, windows, proteome
        self.tables = tables
        self.scorer = FocalScorer(req_opt_loci)
        self.diamond = Diamond(cfg.threads, cfg.block_size, cfg.max_targets)
        self.parser = AllVsAllParser(windows, collect_links=not cfg.no_neighborhood_figs)

    def _sort_key(self, window: str):
        size = self.windows.info[window].record_length
        return size, window.split("--", 1)[1] if "--" in window else window

    # ------------------------------------------------------------------ driver
    def run(self) -> DedupResult:
        cfg = self.cfg
        win_names = self.parser.win_names
        order = [strip_ext(w) for w in sorted(win_names, key=self._sort_key, reverse=True)]
        st = _State(pending={strip_ext(w) for w in win_names}, n_targets=len(win_names))

        db = self.proteome
        exact: Dict[str, str] = {}
        if cfg.dedup_exact:
            exact, db = self._collapse_exact(order, db)
            st.pending -= set(exact)
            st.n_exact = len(exact)
        remaining = [w for w in order if w not in exact]

        with Progress("Deduplication", st.n_targets, "windows resolved") as bar:
            st.bar = bar
            bar.set(st.n_exact)
            if cfg.dedup_method == "all-vs-all":
                self._all_vs_all(st, remaining, db)
            else:
                self._iterative(st, remaining, db)

        for dup, stand_in in exact.items():                    # a collapsed window is removed by the same focal as its stand-in
            if stand_in in st.dup_to_focal:
                st.dup_to_focal[dup] = st.dup_to_focal[stand_in]
        st.result.unique_windows = self.tables.write_unique_comp(st.dup_to_focal, st.reassigned)
        self._conservation(st)
        return st.result

    def _conservation(self, st: _State) -> None:
        """Conservation of each unique window's loci among the UNIQUE windows (each counted once) and weighted by the
        number of windows each unique window represents (= all windows). Independent of the order of the rounds."""
        from collections import Counter

        cfg, res = self.cfg, st.result
        sizes = Counter(st.dup_to_focal.values())
        unique = sorted({w for m in (st.dup_to_focal, st.reassigned) for w in m.values()})
        if not unique:
            return
        cols = np.array([self.parser.win_index[u + WINDOW_EXT] for u in unique])
        weights = np.array([max(1, sizes.get(u, 0)) for u in unique], dtype=float)
        marks = st.marks if st.marks is not None else self._unique_marks(unique)
        for u in unique:
            pa = self.parser.presence_from_marks(u + WINDOW_EXT, marks)
            if pa is None:
                continue
            uniq, weighted, n_u, n_all = conservation_measures(pa, cols, weights)
            res.conservation_unique[u], res.conservation_weighted[u], res.conservation_n[u] = uniq, weighted, (n_u, n_all)
        res.conservation = res.conservation_unique if cfg.conservation_plot == "unique" else res.conservation_weighted

    def _unique_marks(self, unique: List[str]):
        """One small DIAMOND run of the unique windows against each other (all of them were in every round's database)."""
        cfg, tmp = self.cfg, self.cfg.tmp_dir
        small = self.proteome.subset(set(self.proteome.index) - set(unique), os.path.join(tmp, "final_unique.faa"))
        dmnd = self.diamond.makedb(small.path, os.path.join(tmp, "final_unique.dmnd"))
        out = os.path.join(tmp, "final_unique.tsv")
        self.diamond.blastp(small.path, dmnd, out, cfg.query_cover, cfg.identity, columns=("qseqid", "sseqid"))
        marks = self.parser.parse_marks(out)
        remove_files([small.path, dmnd, out])
        return marks

    # ------------------------------------------------------------------ pieces
    def _collapse_exact(self, order: List[str], db: FastaDB):
        """Windows with the same protein sequences: keep the first in processing order, drop the rest from the database."""
        seen: Dict[str, str] = {}
        exact: Dict[str, str] = {}
        prints = db.fingerprints()
        for w in order:
            fp = prints.get(w)
            if fp is None:
                continue
            if fp in seen:
                exact[w] = seen[fp]
            else:
                seen[fp] = w
        log.info("Exact duplicates: %d of %d windows have the same proteins as another window and skip alignment",
                 len(exact), len(order))
        if exact:
            db = db.subset(set(exact), os.path.join(self.cfg.tmp_dir, "exact_unique.faa"))
        return exact, db

    def _mask(self, pa, hom: HomologyResult, focal: str, st: _State) -> None:
        """Make a focal's results look as if the already-removed windows were not in the database."""
        if not st.removed_idx:
            return
        pa.matrix[:, st.removed_idx] = 0
        removed_full = {w + WINDOW_EXT for w in st.removed}
        if focal in hom.links:
            hom.links[focal] = {hw: items for hw, items in hom.links[focal].items() if hw not in removed_full}
        numbers = {self.windows.info[w].number for w in removed_full if w in self.windows.info}
        l2w = self.windows.locus_to_window
        for locus in self.windows.info[focal].loci:
            hs = hom.hits.get(locus)
            if hs:
                hom.hits[locus] = {h for h in hs if l2w.get(h) not in numbers}

    def _record(self, pa, st: _State) -> None:
        """Conservation, score tables and duplicate assignment of one focal window."""
        cfg, win_names = self.cfg, self.parser.win_names
        score = self.scorer.score(pa)
        if score is None:
            log.warning("Focal %s has no required/optional loci to score", pa.focal)
            return
        if cfg.verbose:
            self.tables.write_presence_absence(pa, win_names)
        self.tables.write_gfs(pa, score, win_names)
        self.tables.append_dedup_gfs(pa, score, win_names)
        focal = strip_ext(pa.focal)
        for j in np.flatnonzero(score.gfs == 1.0):
            window = strip_ext(win_names[j])
            if window not in st.dup_to_focal:
                st.dup_to_focal[window] = focal
                if window not in st.reps:
                    st.removed.add(window)
                    st.removed_idx.append(int(j))
            else:
                st.reassigned[window] = focal

    def _finish_focal(self, rep: str, st: _State) -> None:
        resolved = st.n_exact + len(st.pending & st.dup_to_focal.keys())
        st.bar.set(resolved)
        if st.pending.issubset(st.dup_to_focal):
            st.finished = True

    # ------------------------------------------------------------------ method 1: iterative (default)
    def _iterative(self, st: _State, remaining: List[str], db: FastaDB) -> None:
        cfg, tmp = self.cfg, self.cfg.tmp_dir
        dmnd = self.diamond.makedb(db.path, os.path.join(tmp, "allvall.dmnd"))
        absent: Set[str] = set()                    # removed windows that are physically missing from the current database
        temp_subsets: List[str] = []
        batch_no, size = 0, max(1, cfg.dedup_batch)

        while remaining and not st.finished:
            batch, remaining = remaining[:size], remaining[size:]
            batch_no += 1
            qfile = os.path.join(tmp, f"focal_batch_{batch_no}.faa")
            present = db.extract_windows(batch, qfile)
            for w in set(batch) - set(present):
                log.debug("Window %s has no proteins; skipping", w)
            if present:
                table = qfile[:-4] + ".tsv"
                self.diamond.blastp(qfile, dmnd, table, cfg.query_cover, cfg.identity, columns=self.parser.columns)
                hom = self.parser.parse(table)
                for rep in present:
                    if rep in st.removed:           # resolved by an earlier focal of this batch: never a focal itself
                        continue
                    st.reps.add(rep)
                    st.rounds += 1
                    focal = rep + WINDOW_EXT
                    pa = hom.presence.get(focal)
                    if pa is not None:
                        self._mask(pa, hom, focal, st)
                        self._record(pa, st)
                        st.result.links.update({focal: hom.links[focal]} if focal in hom.links else {})
                        st.result.hits.update({l: hom.hits[l] for l in self.windows.info[focal].loci if l in hom.hits})
                    self._finish_focal(rep, st)
                    if st.finished:
                        break
            remove_files([qfile, qfile[:-4] + ".tsv"])
            if st.finished:
                break
            remaining = [w for w in remaining if w not in st.removed]
            stale = len(st.removed) - len(absent)
            if remaining and stale and stale >= REBUILD_FRACTION * len(db.index):
                subset = db.subset(st.removed, os.path.join(tmp, f"subset_{batch_no}.faa"))
                new_dmnd = self.diamond.makedb(subset.path, os.path.join(tmp, f"subset_{batch_no}.dmnd"))
                remove_files(temp_subsets)
                temp_subsets = [subset.path, new_dmnd]
                db, dmnd, absent = subset, new_dmnd, set(st.removed)
        remove_files(temp_subsets)

    # ------------------------------------------------------------------ method 2: one all-vs-all run
    def _all_vs_all(self, st: _State, remaining: List[str], db: FastaDB) -> None:
        cfg, tmp = self.cfg, self.cfg.tmp_dir
        dmnd = self.diamond.makedb(db.path, os.path.join(tmp, "allvall.dmnd"))
        table = os.path.join(tmp, "allvall_full.tsv")
        log.info("All-vs-all deduplication: one DIAMOND run over %d windows", len(db.index))
        self.diamond.blastp(db.path, dmnd, table, cfg.query_cover, cfg.identity, columns=("qseqid", "sseqid"))
        marks = st.marks = self.parser.parse_marks(table)
        remove_files([table])

        for rep in remaining:
            if st.finished:
                break
            if rep in st.removed or rep not in db:
                continue
            st.reps.add(rep)
            st.rounds += 1
            pa = self.parser.presence_from_marks(rep + WINDOW_EXT, marks)
            if pa is not None:
                if st.removed_idx:
                    pa.matrix[:, st.removed_idx] = 0
                self._record(pa, st)
            self._finish_focal(rep, st)

        unique = {w for m in (st.dup_to_focal, st.reassigned) for w in m.values()}
        if self.parser.collect_links and len(unique) > 1:        # alignments for the neighborhood figures: unique windows only
            small = db.subset(set(db.index) - unique, os.path.join(tmp, "unique_windows.faa"))
            small_dmnd = self.diamond.makedb(small.path, os.path.join(tmp, "unique_windows.dmnd"))
            out = os.path.join(tmp, "unique_windows.tsv")
            self.diamond.blastp(small.path, small_dmnd, out, cfg.query_cover, cfg.identity, columns=self.parser.columns)
            hom = self.parser.parse(out)
            st.result.links.update(hom.links)
            st.result.hits.update(hom.hits)
            remove_files([small.path, small_dmnd, out])
        remove_files([dmnd])
