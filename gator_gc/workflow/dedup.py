"""Window deduplication: greedy rounds, biggest window first, scored with the Gator Focal Score (GFS).
Batches, lazy database rebuilds and --dedup-method never change which windows are kept (docs/deduplication.md)."""
from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set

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
    removed_cols: Optional[np.ndarray] = None                    # bool per window column: in ``removed``
    resolved: int = 0                                            # windows of ``pending`` assigned so far
    rounds: int = 0
    finished: bool = False
    bar: object = None                                           # progress bar (windows resolved)
    left: object = None                                          # _Forecast: focal windows to come (the bar's ETA)
    marks: object = None                                        # all-vs-all presence pairs, reused for conservation
    dbsize: int = 0                                              # residues of all windows: --dbsize of every search
    result: DedupResult = field(default_factory=DedupResult)


class _Forecast:
    """Focal windows still to come, the work unit of the Deduplication bar's ETA (each focal is one share of DIAMOND and
    scoring; windows resolved run far ahead of it, as early focals absorb the big groups). s = how far ahead in the
    order absorbed windows lay (0: right after their focal, 1: spread at random over the windows left); h = focals per
    window resolved in the recent rounds (the last 20% when s = 1, all when s = 0). Left = alive windows x h^(1 - s/2):
    h when groups lie together in the order; sqrt(h) when spread, as the groups left are then smaller than the recent
    ones (fit on simulated runs)."""
    RECENT = 40                                                  # rounds in the recent stretch, at least

    def __init__(self, order: List[str], alive: int) -> None:
        self.pos = {w: i for i, w in enumerate(order)}
        self.alive = alive                                       # windows with proteins (focal or absorbed, in the end)
        self.spread, self.absorbed = 0.0, 0
        self.hist = [(0, 0)]                                     # (focals, resolved) after each round

    def absorb(self, focal: str, window: str) -> None:
        if window != focal:
            p = self.pos[focal]
            self.spread += min(max(self.pos[window] - p, 0) / max(len(self.pos) - p - 1, 1), 1.0)
            self.absorbed += 1

    def total(self, focals: int, resolved: int) -> float:
        """Focal windows in all, forecast after ``focals`` rounds resolved ``resolved`` windows."""
        self.hist.append((focals, resolved))
        s = min(2 * self.spread / self.absorbed, 1.0) if self.absorbed else 1.0
        n = len(self.hist)
        k = max(0, n - 1 - max(self.RECENT, int(n * (1 - 0.8 * s))))
        f, r = focals - self.hist[k][0], resolved - self.hist[k][1]
        h = min(f / r, 1.0) if r else 1.0
        return focals + max(self.alive - resolved, 0) * h ** (1 - s / 2)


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

    def _sort_key(self, window: str):
        return window_sort_key(self.windows, window)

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
        st = _State(pending={strip_ext(w) for w in win_names}, n_targets=len(win_names),
                    removed_cols=np.zeros(len(win_names), dtype=bool))

        db = self.proteome
        exact: Dict[str, str] = {}
        if cfg.dedup_exact:
            exact, db = self._collapse_exact(order, db)
            st.pending -= set(exact)
            st.n_exact = len(exact)
            copies: Dict[str, List[str]] = {}
            for dup, stand_in in exact.items():                # their score-table rows are the stand-in's (same proteins)
                copies.setdefault(stand_in, []).append(dup)
            self.tables.copies = copies
            self.tables.copies_done = lambda stand_in: stand_in in st.dup_to_focal
        remaining = [w for w in order if w not in exact]

        # the bar counts only the windows that go through DIAMOND (identical ones were grouped above and logged there);
        # its ETA follows the focal windows (the work), forecast as the rounds go
        alive = sum(w in db for w in remaining)
        st.left = _Forecast(remaining, alive)
        with Progress("Deduplication", st.n_targets - st.n_exact, "windows resolved", work=alive) as bar:
            st.bar = bar
            if cfg.dedup_method == "all-vs-all":
                self._all_vs_all(st, remaining, db)
            else:
                self._iterative(st, remaining, db)

        for dup, stand_in in exact.items():                    # a collapsed window is removed by the same focal as its stand-in
            if stand_in in st.dup_to_focal:
                st.dup_to_focal[dup] = st.dup_to_focal[stand_in]
        st.result.unique_windows = self.tables.write_unique_comp(st.dup_to_focal, st.reassigned)
        unique = sorted({w for m in (st.dup_to_focal, st.reassigned) for w in m.values()})
        link_marks = self._figure_links(st, unique)
        self._conservation(st, unique, st.marks if st.marks is not None else link_marks)
        return st.result

    def _figure_links(self, st: _State, unique: List[str]) -> Optional[dict]:
        """The alignments the neighborhood figures draw: unique windows against each other, LINK_CHUNK query windows per
        DIAMOND call, each chunk written to a LinkStore in tmp/. Returns the presence marks of the same searches (for the
        conservation), or None when no figures are drawn."""
        from ..data.linkstore import LinkWriter
        if not self.parser.collect_links or len(unique) < 2 or len(unique) > NEIGHBORHOOD_MAX:
            return None                              # above NEIGHBORHOOD_MAX no neighborhood figures are drawn
        path = os.path.join(self.cfg.tmp_dir, "figure_links.sqlite")
        dmnd, recs, dbsize, faa = self._distinct_db(unique, "unique_windows")
        writer, marks = LinkWriter(path), {}
        with Progress("Figure links", len(unique), "unique windows") as bar:
            for k in range(0, len(unique), LINK_CHUNK):
                chunk = unique[k:k + LINK_CHUNK]
                got, hom = self._distinct_search(chunk, dmnd, recs, st.dbsize or dbsize, f"unique_links_{k // LINK_CHUNK}",
                                                 links=True)
                marks.update(got)                    # chunks hold different query windows
                writer.add(hom.links, hom.hits)
                bar.update(len(chunk))
        st.result.links, st.result.hits = writer.close(), {}
        remove_files([faa, dmnd])
        log.info("Figure links of %d unique windows: %.1f MB on disk (%s)", len(unique), os.path.getsize(path) / 1e6, path)
        return marks

    def _conservation(self, st: _State, unique: List[str], marks: Optional[dict]) -> None:
        """Conservation of each unique window's loci among the UNIQUE windows (each counted once) and weighted by the
        number of windows each unique window represents (= all windows). A query gene of the focal also counts as present
        in every window holding a gene hit by the same query/HMM (or of the same NRPS/PKS class), on top of DIAMOND."""
        from collections import Counter

        cfg, res = self.cfg, st.result
        if not unique:
            return
        sizes = Counter(st.dup_to_focal.values())
        win_index = self.parser.win_index
        cols = np.array([win_index[u + WINDOW_EXT] for u in unique])
        pos = np.full(len(self.parser.win_names), -1, dtype=np.int64)      # window column -> unique window position
        pos[cols] = np.arange(len(unique))
        everyone = np.arange(len(unique))
        weights = np.array([max(1, sizes.get(u, 0)) for u in unique], dtype=float)
        with_feature = {f: p[p >= 0] for f, c in self._features.items() for p in (pos[c],)}
        if marks is None:
            marks = self._unique_marks(unique, st.dbsize)
        for u in unique:
            entry = marks.get(win_index[u + WINDOW_EXT])
            if entry is None:
                continue
            info = self.windows.info[u + WINDOW_EXT]
            p = pos[entry[1]]
            ok = p >= 0
            matrix = np.zeros((len(info.loci), len(unique)), dtype=bool)   # only the unique windows' columns (1 byte each)
            matrix[entry[0][ok], p[ok]] = True
            for i, locus in enumerate(info.loci):
                for f in self._gene_features(info.by_locus[locus], self.roles):
                    if f in with_feature:
                        matrix[i, with_feature[f]] = 1
            uniq, weighted, n_u, n_all = conservation_measures(PresenceAbsence(info.name, info.loci, matrix), everyone,
                                                               weights)
            res.query_loci.update(c.locus for c in info.cds if self._gene_features(c, self.roles))
            res.conservation_unique[u], res.conservation_weighted[u], res.conservation_n[u] = uniq, weighted, (n_u, n_all)
        res.conservation = res.conservation_unique if cfg.conservation_plot == "unique" else res.conservation_weighted

    def _unique_marks(self, unique: List[str], dbsize: int = 0):
        """One DIAMOND run of the unique windows against each other, with the rounds' --dbsize."""
        dmnd, recs, own, faa = self._distinct_db(unique, "final_unique")
        marks, _ = self._distinct_search(unique, dmnd, recs, dbsize or own, "final_unique_q", query_faa=faa, links=False)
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

    def _record(self, focal: str, entry, st: _State) -> None:
        """Score one focal window from its presence marks ``entry`` (locus rows, window columns), write its score rows
        and assign the windows it duplicates. Windows already removed count as absent from the database."""
        cfg, win_names = self.cfg, self.parser.win_names
        rows, cols = entry
        if st.removed:
            keep = ~st.removed_cols[cols]
            rows, cols = rows[keep], cols[keep]
        loci = self.windows.info[focal].loci
        score = self.scorer.score_marks(loci, rows, cols, len(win_names))     # DIAMOND for every gene
        if score is None:
            log.warning("Focal %s has no required/optional loci to score", focal)
            return
        if cfg.gfs_baseline == "subtract":                        # everything below uses the rescaled score
            score.v1, score.gfs = score.gfs, above_baseline(score.gfs, shared_query_baseline(score))
        matrix = None
        if cfg.score_tables:                                      # per-focal tables only on request (--score-tables)
            matrix = np.zeros((len(loci), len(win_names)))
            matrix[rows, cols] = 1
            score.weighted = matrix * self.scorer.weights(loci)[:, None]
        pa = PresenceAbsence(focal, loci, matrix)
        if cfg.score_tables:
            self.tables.write_presence_absence(pa, win_names)
            self.tables.write_gfs(pa, score, win_names)
        self.tables.append_dedup_gfs(pa, score, win_names)
        stem = strip_ext(focal)
        cut = cfg.dedup_cutoff
        hits = np.flatnonzero(score.gfs == 1.0) if cut >= 1 else np.flatnonzero(score.gfs >= cut - 1e-9)
        if cut < 1:                                               # below 1.0 the window must also explain the focal
            hits = self._reverse_ok(focal, [int(j) for j in hits], cut, st)
        for j in hits:
            window = strip_ext(win_names[j])
            if window not in st.dup_to_focal:
                st.dup_to_focal[window] = stem
                if window in st.pending:
                    st.resolved += 1
                    st.left.absorb(stem, window)
                if window not in st.reps:
                    st.removed.add(window)
                    st.removed_cols[j] = True
            else:
                st.reassigned[window] = stem

    def _reverse_ok(self, focal: str, cols: List[int], cut: float, st: _State) -> List[int]:
        """The columns whose window scores >= ``cut`` with the FOCAL as the other window (the reverse direction): one small
        DIAMOND search of those windows' distinct proteins against the focal's. Already-assigned windows keep their
        assignment and need no check."""
        names = self.parser.win_names
        todo = [j for j in cols if strip_ext(names[j]) != strip_ext(focal) and strip_ext(names[j]) not in st.dup_to_focal]
        checked = set(todo)
        keep = [j for j in cols if j not in checked]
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

    @staticmethod
    def _finish_focal(st: _State) -> None:
        st.bar.set(st.resolved, work=st.rounds, work_total=st.left.total(st.rounds, st.resolved))
        st.finished = st.resolved >= len(st.pending)

    def _round(self, rep: str, marks: dict, st: _State) -> None:
        """One focal window: score it (if DIAMOND found anything) and update the bar."""
        st.reps.add(rep)
        st.rounds += 1
        focal = rep + WINDOW_EXT
        entry = marks.get(self.parser.win_index[focal])
        if entry is not None:
            self._record(focal, entry, st)
        self._finish_focal(st)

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
                marks, _ = self._distinct_search(present, dmnd, subject, dbsize, f"focal_batch_{batch_no}", links=False)
                for rep in present:
                    if rep in st.removed:           # resolved by an earlier focal of this batch: never a focal itself
                        continue
                    self._round(rep, marks, st)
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
            self._round(rep, marks, st)



def window_sort_key(windows: WindowSet, window: str):
    """Deduplication order (reversed): window length, then the genome part of the name."""
    return windows.info[window].record_length, window.split("--", 1)[1] if "--" in window else window
