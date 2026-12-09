"""Window deduplication: greedy rounds, biggest window first, scored with the Gator Focal Score (GFS).

A round takes the largest remaining window as the focal one, scores every window against it and drops those with GFS 1.0.
The speed-ups (batches, lazy database rebuild, --dedup-exact, --dedup-method all-vs-all) never change which windows are
kept in the default mode: it equals one focal window at a time against an always-shrinking database (docs/deduplication.md)."""
from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field
from typing import Dict, List, Set

import numpy as np

from ..core.config import NEIGHBORHOOD_MAX, WINDOW_EXT, GatorConfig, strip_ext
from ..data.fileio import FastaDB, remove_files
from ..search.window_proteins import WindowProteins
from ..search.homology import AllVsAllParser, HomologyResult
from ..core.log import Progress
from ..core.models import PresenceAbsence, WindowSet
from ..analysis.scoring import FocalScorer, above_baseline, conservation_measures, shared_query_baseline
from ..output.tables import TableWriter
from ..search.tools import Diamond
from ..search.rules import GeneRoles

log = logging.getLogger(__name__)

LINK_CHUNK = 200                 # unique windows per DIAMOND call of the figure-link search (bounds its memory)
REBUILD_FRACTION = 0.25          # rebuild the DIAMOND database once this share of its windows has been removed


@dataclass
class DedupResult:
    unique_windows: Set[str] = field(default_factory=set)                          # with .gbff
    conservation: Dict[str, Dict[str, float]] = field(default_factory=dict)        # measure used by the figures (--conservation-plot)
    conservation_unique: Dict[str, Dict[str, float]] = field(default_factory=dict)   # focal -> locus -> share of unique windows
    conservation_weighted: Dict[str, Dict[str, float]] = field(default_factory=dict)  # focal -> locus -> share of all windows
    conservation_n: Dict[str, tuple] = field(default_factory=dict)                 # focal -> (unique windows, all windows) compared
    query_loci: Set[str] = field(default_factory=set)                              # loci whose conservation counts query/HMM hits
    links: object = None                       # figure links: a LinkStore on disk (or dicts, from family scoring)
    hits: Dict[str, Set[str]] = field(default_factory=dict)      # with dict links only (the LinkStore holds its hits)
    scoring: str = "exact"                                                         # exact (1.x) | families
    full: bool = False                                                             # families: all scores and figures too


@dataclass
class _State:
    pending: Set[str]                                          # windows that still need an assignment
    n_targets: int
    n_exact: int = 0
    no_proteins: int = 0                                       # windows skipped as focal: no proteins
    dup_to_focal: Dict[str, str] = field(default_factory=dict)   # window -> focal that reproduced it with GFS == 1
    reassigned: Dict[str, str] = field(default_factory=dict)     # window already assigned that a later focal also matched
    reps: Set[str] = field(default_factory=set)
    removed: Set[str] = field(default_factory=set)               # duplicates that left the database (never a rep)
    removed_idx: List[int] = field(default_factory=list)         # their columns in the presence matrices
    rounds: int = 0
    finished: bool = False
    bar: object = None                                           # progress bar (windows resolved)
    marks: object = None                                         # all-vs-all presence pairs, reused for conservation
    dbsize: int = 0                                              # residues of all windows: --dbsize of every search
    result: DedupResult = field(default_factory=DedupResult)


class Deduplicator:
    def __init__(self, cfg: GatorConfig, windows: WindowSet, proteome: FastaDB,
                 req_opt_loci: Set[str], tables: TableWriter) -> None:
        self.cfg, self.windows, self.proteome = cfg, windows, proteome
        self.tables = tables
        self.scorer = FocalScorer(req_opt_loci)
        self.diamond = Diamond(cfg.threads, cfg.block_size, cfg.max_targets)
        self.parser = AllVsAllParser(windows, collect_links=not cfg.no_neighborhood_figs)
        self.roles = GeneRoles.of(cfg)               # which hits make a gene part of the cluster
        self._features = self._feature_index()

    # ------------------------------------------------------------------ query genes
    @staticmethod
    def _gene_features(c, roles=None) -> Set[str]:
        """The query features a gene carries: the names of the queries/HMMs that hit it, or its NRPS/PKS class.
        ``roles`` (GeneRoles): only the hits that make the gene part of the cluster; none = a plain neighbour (a gene
        hit only by a not() name, or failing its cds(...) part)."""
        if c.gator_query not in ("req", "opt"):
            return set()
        if c.gator_hit:
            names = {n.strip() for n in str(c.gator_hit).split(",") if n.strip()}
            return roles.counts(names) if roles is not None else names
        return {k for k, on in (("#NRPS", c.gator_nrps), ("#PKS", c.gator_pks)) if on}

    def _feature_index(self) -> Dict[str, np.ndarray]:
        """query feature -> columns (windows) that hold a gene carrying it."""
        cols: Dict[str, List[int]] = {}
        for name, j in self.parser.win_index.items():
            info = self.windows.info.get(name) or self.windows.info.get(strip_ext(name))
            if info is None:
                continue
            for f in {f for c in info.cds for f in self._gene_features(c, self.roles)}:
                cols.setdefault(f, []).append(j)
        return {f: np.array(sorted(v), dtype=np.int64) for f, v in cols.items()}

    def _with_query_genes(self, pa: PresenceAbsence) -> PresenceAbsence:
        """The presence table for CONSERVATION only: a required/optional gene of the focal also counts as present in
        every window holding a gene hit by the same query/HMM (or of the same NRPS/PKS class), on top of DIAMOND - the
        definition that found the windows (HMM hits can be too divergent for DIAMOND at -idt/-qc). Focal scores,
        deduplication and the network keep the DIAMOND-only table, as in GATOR-GC 1.x."""
        info = self.windows.info.get(pa.focal) or self.windows.info.get(strip_ext(pa.focal))
        if info is None:
            return pa
        matrix = pa.matrix.copy()
        for i, locus in enumerate(pa.loci):
            c = info.by_locus.get(locus)
            for f in (self._gene_features(c, self.roles) if c is not None else ()):
                cols = self._features.get(f)
                if cols is not None:
                    matrix[i, cols] = 1
        return PresenceAbsence(pa.focal, pa.loci, matrix)

    def _sort_key(self, window: str):
        size = self.windows.info[window].record_length
        return size, window.split("--", 1)[1] if "--" in window else window

    # ------------------------------------------------------------------ distinct-protein searches
    def _proteins(self) -> WindowProteins:
        """Identical window proteins grouped once (see search/window_proteins.py); every DIAMOND search below runs on
        distinct sequences and is expanded back to windows, with the same presence marks and links as before."""
        if getattr(self, "_wp", None) is None:
            self._wp = WindowProteins(self.proteome.path, os.path.join(self.cfg.tmp_dir, "distinct_proteins.faa"))
            self._wp.attach(*self.parser._key_index())
            self._number = {strip_ext(n): i.number for n, i in self.windows.info.items()}
            self._n_row = max((len(i.loci) for i in self.windows.info.values()), default=0) + 1
        return self._wp

    def _records(self, windows) -> np.ndarray:
        wp = self._proteins()
        return wp.mask({self._number[w] for w in windows if w in self._number})

    def _distinct_db(self, windows, tag: str):
        """A DIAMOND database of the distinct proteins of ``windows``: (dmnd, its records, --dbsize, fasta)."""
        recs = self._records(windows)
        faa = os.path.join(self.cfg.tmp_dir, f"{tag}.faa")
        n, residues = self._proteins().write_distinct(recs, faa)
        log.debug("%s: %d windows, %d proteins, %d distinct", tag, len(windows), int(recs.sum()), n)
        return self.diamond.makedb(faa, os.path.join(self.cfg.tmp_dir, f"{tag}.dmnd")), recs, residues, faa

    def _distinct_search(self, query_windows, dmnd: str, subject: np.ndarray, dbsize: int, tag: str,
                         query_faa: str = None, links: bool = None):
        """DIAMOND of the query windows' distinct proteins against a distinct database; returns (presence marks, links
        and hits as HomologyResult). Same marks as searching every copy: identical sequences align identically, and
        --dbsize keeps E-values those of the full database."""
        cfg, wp = self.cfg, self._proteins()
        links = self.parser.collect_links if links is None else links
        query = self._records(query_windows)
        qfaa = query_faa or os.path.join(cfg.tmp_dir, f"{tag}.faa")
        if query_faa is None:
            wp.write_distinct(query, qfaa)
        table = os.path.join(cfg.tmp_dir, f"{tag}.tsv")
        cols = self.parser.columns if links else ("qseqid", "sseqid")
        self.diamond.blastp(qfaa, dmnd, table, cfg.query_cover, cfg.identity, columns=cols, dbsize=dbsize)
        marks = wp.marks(table, query, subject, len(self.parser.win_names), self._n_row)
        hom = self.parser.parse_rows(wp.expanded_rows(table, query, subject), presence=False) if links else HomologyResult()
        remove_files([table] + ([] if query_faa else [qfaa]))
        return marks, hom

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

        # exact duplicates are resolved instantly: start the bar there so the ETA uses the alignment speed only
        with Progress("Deduplication", st.n_targets, "windows resolved", initial=st.n_exact,
                      initial_note="grouped first: same proteins as a larger window") as bar:
            st.bar = bar
            if cfg.dedup_method == "all-vs-all":
                self._all_vs_all(st, remaining, db)
            else:
                self._iterative(st, remaining, db)

        for dup, stand_in in exact.items():                    # a collapsed window is removed by the same focal as its stand-in
            if stand_in in st.dup_to_focal:
                st.dup_to_focal[dup] = st.dup_to_focal[stand_in]
        st.result.unique_windows = self.tables.write_unique_comp(st.dup_to_focal, st.reassigned)
        self._conservation(st)
        self._figure_links(st)
        return st.result

    def _figure_links(self, st: _State) -> None:
        """The alignments the neighborhood figures draw: unique windows against each other only, LINK_CHUNK query windows
        per DIAMOND call, each chunk written to a LinkStore in tmp/ and dropped, so memory stays that of one chunk."""
        from ..data.linkstore import LinkWriter
        unique = sorted({w for m in (st.dup_to_focal, st.reassigned) for w in m.values()})
        if not self.parser.collect_links or len(unique) < 2 or len(unique) > NEIGHBORHOOD_MAX:
            return                                   # above NEIGHBORHOOD_MAX no neighborhood figures are drawn
        path = os.path.join(self.cfg.tmp_dir, "figure_links.sqlite")
        dmnd, recs, dbsize, faa = self._distinct_db(unique, "unique_windows")
        writer = LinkWriter(path)
        with Progress("Figure links", len(unique), "unique windows") as bar:
            for k in range(0, len(unique), LINK_CHUNK):
                chunk = unique[k:k + LINK_CHUNK]
                _, hom = self._distinct_search(chunk, dmnd, recs, st.dbsize or dbsize, f"unique_links_{k // LINK_CHUNK}",
                                               links=True)
                writer.add(hom.links, hom.hits)
                bar.update(len(chunk))
        st.result.links, st.result.hits = writer.close(), {}
        remove_files([faa, dmnd])
        log.info("Figure links of %d unique windows: %.1f MB on disk (%s)", len(unique), os.path.getsize(path) / 1e6, path)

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
            uniq, weighted, n_u, n_all = conservation_measures(self._with_query_genes(pa), cols, weights)
            info = self.windows.info.get(u + WINDOW_EXT) or self.windows.info.get(u)
            if info is not None:
                res.query_loci.update(c.locus for c in info.cds if self._gene_features(c, self.roles))
            res.conservation_unique[u], res.conservation_weighted[u], res.conservation_n[u] = uniq, weighted, (n_u, n_all)
        res.conservation = res.conservation_unique if cfg.conservation_plot == "unique" else res.conservation_weighted

    def _unique_marks(self, unique: List[str]):
        """One small DIAMOND run of the unique windows against each other (all of them were in every round's database)."""
        dmnd, recs, dbsize, faa = self._distinct_db(unique, "final_unique")
        marks, _ = self._distinct_search(unique, dmnd, recs, dbsize, "final_unique_q", query_faa=faa, links=False)
        remove_files([faa, dmnd])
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
        score = self.scorer.score(pa)                             # DIAMOND for every gene (scores, duplicates)
        if score is None:
            log.warning("Focal %s has no required/optional loci to score", pa.focal)
            return
        if cfg.gfs_baseline == "subtract":                        # everything below uses the rescaled score
            b = shared_query_baseline(self.scorer, pa, score)      # the focal's query genes each window also has
            score.v1, score.gfs = score.gfs, above_baseline(score.gfs, b)
        if cfg.score_tables:                                      # per-focal tables only on request (--score-tables)
            self.tables.write_presence_absence(pa, win_names)
            self.tables.write_gfs(pa, score, win_names)
        self.tables.append_dedup_gfs(pa, score, win_names)
        focal = strip_ext(pa.focal)
        cut = cfg.dedup_cutoff
        hits = np.flatnonzero(score.gfs == 1.0) if cut >= 1 else np.flatnonzero(score.gfs >= cut - 1e-9)
        if cut < 1:                                               # below 1.0 the window must also explain the focal
            hits = self._reverse_ok(pa.focal, [int(j) for j in hits], cut, st)
        for j in hits:
            window = strip_ext(win_names[j])
            if window not in st.dup_to_focal:
                st.dup_to_focal[window] = focal
                if window not in st.reps:
                    st.removed.add(window)
                    st.removed_idx.append(int(j))
            else:
                st.reassigned[window] = focal

    def _reverse_ok(self, focal: str, cols: List[int], cut: float, st: _State) -> List[int]:
        """The columns whose window scores >= ``cut`` with the FOCAL as the other window (the reverse direction): one small
        DIAMOND search of those windows' distinct proteins against the focal's. Already-assigned windows keep their
        assignment and need no check."""
        names = self.parser.win_names
        todo = [j for j in cols if strip_ext(names[j]) != strip_ext(focal) and strip_ext(names[j]) not in st.dup_to_focal]
        keep = [j for j in cols if j not in set(todo)]
        if not todo:
            return keep
        tag = f"reverse_{st.rounds}"
        dmnd, subject, dbsize, faa = self._distinct_db({strip_ext(focal)}, tag)
        marks, _ = self._distinct_search([strip_ext(names[j]) for j in todo], dmnd, subject, dbsize, tag + "_q", links=False)
        remove_files([faa, dmnd])
        fcol = self.parser.win_index[focal]
        for j in todo:
            w = self.scorer.weights(self.windows.info[names[j]].loci)
            entry = marks.get(j)
            if w is None or entry is None:
                continue
            rows = np.unique(entry[0][entry[1] == fcol])
            rev = w[rows].sum() / w.sum()
            if self.cfg.gfs_baseline == "subtract":                # the candidate's query genes the focal also has
                loci = self.windows.info[names[j]].loci
                q = np.array([l in self.scorer.req_opt_loci for l in loci])
                b = w[rows[q[rows]]].sum() / w.sum()
                rev = float(above_baseline([rev], [b])[0])
            if rev >= cut - 1e-9:
                keep.append(j)
        return sorted(keep)

    def _finish_focal(self, rep: str, st: _State) -> None:
        resolved = st.n_exact + len(st.pending & st.dup_to_focal.keys())
        st.bar.set(resolved)
        if st.pending.issubset(st.dup_to_focal):
            st.finished = True

    # ------------------------------------------------------------------ method 1: iterative (default)
    def _iterative(self, st: _State, remaining: List[str], db: FastaDB) -> None:
        cfg = self.cfg
        current = set(db.index)                     # windows in the current DIAMOND database
        dmnd, subject, dbsize, faa = self._distinct_db(current, "allvall")
        st.dbsize = st.dbsize or dbsize
        absent: Set[str] = set()                    # removed windows that are physically missing from the current database
        temp: List[str] = [faa, dmnd]
        batch_no, size = 0, max(1, cfg.dedup_batch)

        while remaining and not st.finished:
            batch, remaining = remaining[:size], remaining[size:]
            batch_no += 1
            present = [w for w in batch if w in db]
            st.no_proteins += len(batch) - len(present)
            if present:
                # presence only: the figures' links are searched once, among the unique windows (_figure_links)
                marks, hom = self._distinct_search(present, dmnd, subject, dbsize, f"focal_batch_{batch_no}", links=False)
                for rep in present:
                    if rep in st.removed:           # resolved by an earlier focal of this batch: never a focal itself
                        continue
                    st.reps.add(rep)
                    st.rounds += 1
                    focal = rep + WINDOW_EXT
                    pa = self.parser.presence_from_marks(focal, marks)
                    if pa is not None:
                        self._mask(pa, hom, focal, st)
                        self._record(pa, st)
                    self._finish_focal(rep, st)
                    if st.finished:
                        break
            if st.finished:
                break
            remaining = [w for w in remaining if w not in st.removed]
            stale = len(st.removed) - len(absent)
            if remaining and stale and stale >= REBUILD_FRACTION * len(current):
                current -= st.removed
                remove_files(temp)
                dmnd, subject, dbsize, faa = self._distinct_db(current, f"subset_{batch_no}")
                temp, absent = [faa, dmnd], set(st.removed)
        remove_files(temp)
        if st.no_proteins:
            log.debug("%d window(s) without proteins were skipped as focal windows", st.no_proteins)

    # ------------------------------------------------------------------ method 2: one all-vs-all run
    def _all_vs_all(self, st: _State, remaining: List[str], db: FastaDB) -> None:
        log.info("All-vs-all deduplication: one DIAMOND run over %d windows", len(db.index))
        dmnd, recs, dbsize, faa = self._distinct_db(set(db.index), "allvall")
        st.dbsize = dbsize
        marks = st.marks = self._distinct_search(set(db.index), dmnd, recs, dbsize, "allvall_full", query_faa=faa,
                                                 links=False)[0]
        remove_files([faa, dmnd])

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

