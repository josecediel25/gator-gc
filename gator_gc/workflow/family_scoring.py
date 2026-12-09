"""Protein-family scoring for very large runs (--scoring families, or auto above --diamond-cluster-above distinct windows).

The 1.x deduplication aligns every focal window against every window, so its time and its score table grow with the
square of the number of windows. Here:

1. The distinct window proteins are grouped once into families with ``diamond cluster`` (``-idt`` as approximate identity,
   ``-qc`` as member cover). A window becomes the list of its genes' families.
2. A gene of window A is present in window B when B has a gene of the same family. The Gator focal score keeps its 1.x
   formula (positional weights around the query genes), with this presence.
3. Deduplication (largest window first, as in 1.x): windows scoring >= --dedup-cutoff in BOTH directions are grouped
   under the focal window. Candidates come from an index family -> windows with a prefix filter (rarest families first),
   which never misses a window that can reach the cutoff.
4. Network pairs: each unique window keeps its best --network-neighbors windows above --gfs-floor, found among at most
   CANDIDATES windows that share its rarest families. Output: concatenated_scores/neighbor_pairs.npz (16 bytes a pair).

Memory and output grow with the number of windows and proteins, not with their square (docs/scaling.md)."""
from __future__ import annotations

import csv
import logging
import os
from typing import Dict, List, Optional, Set

import numpy as np
from scipy import sparse

from ..core.config import GENOME_SEP, NEIGHBORHOOD_MAX, GatorConfig, strip_ext
from ..core.log import Progress
from ..core.models import WindowSet
from ..data.fileio import FastaDB, remove_files
from ..analysis.scoring import FocalScorer, above_baseline
from ..output.tables import TableWriter
from ..search.homology import AllVsAllParser
from ..search.tools import Diamond
from ..search.window_proteins import WindowProteins

log = logging.getLogger(__name__)

CANDIDATES = 500            # windows scored per unique window when looking for its network neighbours
EPS = 1e-9


class FamilyScoring:
    def __init__(self, cfg: GatorConfig, windows: WindowSet, proteome: FastaDB, req_opt_loci: Set[str],
                 tables: TableWriter, diamond: Optional[Diamond] = None) -> None:
        self.cfg, self.windows, self.proteome, self.tables = cfg, windows, proteome, tables
        self.scorer = FocalScorer(req_opt_loci)
        from ..search.rules import GeneRoles
        self.roles = GeneRoles.of(cfg)
        self.diamond = diamond or Diamond(cfg.threads, cfg.block_size, cfg.max_targets)
        self.names: List[str] = list(windows.info)                      # with .gbff; column order
        self.floor = cfg.gfs_floor if cfg.gfs_floor >= 0 else min(cfg.network_cutoffs or [0.3])

    # ------------------------------------------------------------------ families and the window x family matrices
    def _families(self, wp: WindowProteins) -> np.ndarray:
        """Family id of every distinct sequence (diamond cluster; a sequence missing from its output is its own family)."""
        out = os.path.join(self.cfg.tmp_dir, "protein_families.tsv")
        log.info("Protein families: clustering %d distinct proteins (diamond cluster, approx. identity %g%%, member "
                 "cover %g%%)", wp.n_distinct, self.cfg.identity, self.cfg.query_cover)
        self.diamond.cluster(wp.distinct_path, out, self.cfg.identity, self.cfg.query_cover)
        fam = np.full(wp.n_distinct, -1, dtype=np.int64)
        rep_id: Dict[int, int] = {}
        with open(out) as fh:
            for line in fh:
                c = line.split("\t")
                if len(c) < 2 or not c[0].startswith("s"):
                    continue
                rep, member = int(c[0][1:]), int(c[1].strip()[1:])
                fam[member] = rep_id.setdefault(rep, len(rep_id))
        missing = fam < 0
        fam[missing] = len(rep_id) + np.arange(int(missing.sum()))
        remove_files([out])
        log.info("Protein families: %d (from %d distinct proteins)", int(fam.max()) + 1 if len(fam) else 0, wp.n_distinct)
        return fam

    def _matrices(self):
        """V (windows x families): positional weight of each family in each window; W: total weight of each window
        (genes without a protein included: they can only be present in their own window)."""
        parser = AllVsAllParser(self.windows, collect_links=False)
        wp = WindowProteins(self.proteome.path, os.path.join(self.cfg.tmp_dir, "distinct_proteins.faa"))
        wp.attach(*parser._key_index())
        fam_of_seq = self._families(wp)
        ok = (wp.col >= 0) & (wp.row >= 0)
        col, row, fam = wp.col[ok], wp.row[ok], fam_of_seq[wp.seq[ok]]
        _, first = np.unique(col * (1 << 20) + row, return_index=True)            # one protein per locus
        col, row, fam = col[first], row[first], fam[first]
        n_win, n_fam = len(self.names), int(fam_of_seq.max()) + 1 if len(fam_of_seq) else 0
        W = np.zeros(n_win)
        weight_of: List[Optional[np.ndarray]] = [None] * n_win
        query_of: List[Optional[np.ndarray]] = [None] * n_win                    # which loci are query genes
        for j, name in enumerate(self.names):
            loci = self.windows.info[name].loci
            w = self.scorer.weights(loci)
            if w is not None:
                weight_of[j], W[j] = w, w.sum()
                query_of[j] = np.array([l in self.scorer.req_opt_loci for l in loci])
        starts = np.zeros(n_win + 1, dtype=np.int64)
        lens = np.array([len(w) if w is not None else 0 for w in weight_of], dtype=np.int64)
        starts[1:] = np.cumsum(lens)
        flat = np.concatenate([w for w in weight_of if w is not None]) if lens.sum() else np.zeros(0)
        flat_q = np.concatenate([q for q in query_of if q is not None]) if lens.sum() else np.zeros(0, dtype=bool)
        has = lens[col] > row
        col, row, fam = col[has], row[has], fam[has]
        val = flat[starts[col] + row]
        V = sparse.csr_matrix((val, (col, fam)), shape=(n_win, n_fam))          # duplicates (same family twice) add up
        V.sum_duplicates()
        q = flat_q[starts[col] + row]                                            # the query genes' part of V
        self.Vq = sparse.csr_matrix((val[q], (col[q], fam[q])), shape=(n_win, n_fam))
        self.Vq.sum_duplicates()
        self._row_family = (col, row, fam)
        del wp
        return V, W

    # ------------------------------------------------------------------ scores
    @staticmethod
    def _scores(V, B, W, i: int, cands: np.ndarray, Vq=None):
        """GFS with window i as focal against ``cands`` (fwd) and with each candidate as focal against i (rev). With
        ``Vq`` (the query genes' weights), both are rescaled above the query genes the two windows share (the pairwise
        baseline of --gfs-baseline subtract)."""
        vi, bi = V[i], B[i]
        Bc = B[cands]
        if Vq is None:
            fwd = np.asarray((Bc @ vi.T).todense()).ravel() / max(W[i], EPS)
            rev = np.asarray((V[cands] @ bi.T).todense()).ravel() / np.maximum(W[cands], EPS)
            return fwd, rev
        fwd = np.asarray((Bc @ vi.T).todense()).ravel() / max(W[i], EPS)
        rev = np.asarray((V[cands] @ bi.T).todense()).ravel() / np.maximum(W[cands], EPS)
        bf = np.asarray((Bc @ Vq[i].T).todense()).ravel() / max(W[i], EPS)
        br = np.asarray((Vq[cands] @ bi.T).todense()).ravel() / np.maximum(W[cands], EPS)
        return above_baseline(fwd, bf), above_baseline(rev, br), fwd, rev

    # ------------------------------------------------------------------ driver
    def run(self):
        from .dedup import DedupResult

        cfg = self.cfg
        V, W = self._matrices()
        B = V.copy()
        B.data[:] = 1.0
        missing = W - np.asarray(V.sum(axis=1)).ravel()                          # weight of genes without a family match
        order = sorted(range(len(self.names)), key=lambda j: self._sort_key(self.names[j]), reverse=True)
        dup_to_focal: Dict[str, str] = {}

        # identical weighted family profiles (same families at the same weights, no gene without a protein): they score
        # 1.0 both ways and exactly alike against every other window, so they are grouped at once, at any cutoff
        alive = np.ones(len(self.names), dtype=bool)
        seen: Dict[bytes, int] = {}
        for j in order:
            if W[j] <= 0:
                alive[j] = False
                dup_to_focal[strip_ext(self.names[j])] = strip_ext(self.names[j])
                continue
            if missing[j] > EPS:
                continue
            lo, hi = V.indptr[j], V.indptr[j + 1]
            o = np.argsort(V.indices[lo:hi], kind="stable")
            key = V.indices[lo:hi][o].tobytes() + np.round(V.data[lo:hi][o] / W[j], 9).tobytes()
            if key in seen:
                alive[j] = False
                dup_to_focal[strip_ext(self.names[j])] = strip_ext(self.names[seen[key]])
            else:
                seen[key] = j
        log.info("Family scoring: %d windows have the same weighted gene families as a larger window", len(dup_to_focal))

        cut = cfg.dedup_cutoff
        subtract = cfg.gfs_baseline == "subtract"
        df = np.asarray(B[alive].sum(axis=0)).ravel()
        Bc = B.tocsc()
        reps: List[int] = []
        with Progress("Deduplication (families)", len(self.names), "windows resolved", initial=len(dup_to_focal),
                      initial_note="grouped first: same weighted gene families as a larger window") as bar:
            for j in order:
                if not alive[j]:
                    continue
                reps.append(j)
                alive[j] = False
                name = strip_ext(self.names[j])
                dup_to_focal[name] = name
                cands = self._dedup_candidates(V, Bc, df, missing, W, j, cut, alive)
                if len(cands):
                    fwd, rev = self._scores(V, B, W, j, cands, self.Vq if subtract else None)[:2]
                    dups = cands[(fwd >= cut - EPS) & (rev >= cut - EPS)]
                    alive[dups] = False
                    for d in dups:
                        dup_to_focal[strip_ext(self.names[d])] = name
                bar.set(len(dup_to_focal))
        for w, rep in list(dup_to_focal.items()):                               # identical-family windows: follow their stand-in
            dup_to_focal[w] = dup_to_focal.get(rep, rep)
        unique = self.tables.write_unique_comp(dup_to_focal, {})
        log.info("Family scoring: %d unique windows (dedup cutoff %g, both directions)", len(reps), cut)

        reps = np.array(sorted(reps), dtype=np.int64)
        self._neighbors(V, B, W, reps)
        res = DedupResult(unique_windows=unique)
        res.scoring = "families"
        limit = cfg.max_heatmap or 4000
        if len(reps) <= limit:            # small enough to draw: the same outputs as exact scoring (all scores, figures)
            self._full_scores(V, B, W, reps)
            self._figure_data(B, reps, dup_to_focal, res)
            res.full = True
            log.info("Family scoring: %d unique windows (up to --max-heatmap %d): all their scores, conservation tables "
                     "and figures are written as with exact scoring", len(reps), limit)
        else:
            self._conservation(B, reps, dup_to_focal, res)
        return res

    # ------------------------------------------------------------------ small runs: everything exact scoring writes
    def _full_scores(self, V, B, W, reps: np.ndarray) -> None:
        """Every unique window's score against every other (a dense matrix: up to --max-heatmap windows), written like
        the exact scoring's deduplication_gfs.csv, so concatenated_gfs.csv, the heatmap, the figures' order and the
        network (all pairs, not only the best neighbours) work as with exact scoring."""
        cfg = self.cfg
        Vr, Br, Wr = V[reps], B[reps], np.maximum(W[reps], EPS)
        v1 = (Vr @ Br.T).toarray() / Wr[:, None]                                 # v1[i, j]: window j, i as focal
        used = above_baseline(v1, (self.Vq[reps] @ Br.T).toarray() / Wr[:, None]) if cfg.gfs_baseline == "subtract" else v1
        names = [self.names[j] for j in reps]                                    # with .gbff, as the tables expect
        os.makedirs(os.path.dirname(cfg.dedup_gfs), exist_ok=True)
        with open(cfg.dedup_gfs, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Gator Focal Window", "Gator Window", "Gator Focal Score"]
                       + (["Gator Focal Score (v1)"] if used is not v1 else []))
            for i in range(len(reps)):
                nz = np.flatnonzero(v1[i] != 0)
                for j in nz[np.argsort(-used[i, nz], kind="stable")]:
                    w.writerow([names[i], names[j], round(float(used[i, j]), 6)]
                               + ([float(v1[i, j])] if used is not v1 else []))

    def _figure_data(self, B, reps: np.ndarray, dup_to_focal: Dict[str, str], res) -> None:
        """Conservation per unique window in the exact scoring's format (presence by family; query genes also by the
        same query, as in 1.x), and the homology links drawn between neighbouring tracks: one DIAMOND search of the
        unique windows' proteins against each other."""
        from collections import Counter
        from ..analysis.scoring import conservation_measures
        from ..core.models import PresenceAbsence
        from .dedup import Deduplicator

        cfg = self.cfg
        sizes = Counter(dup_to_focal.values())
        stems = [strip_ext(self.names[j]) for j in reps]
        weights = np.array([max(1, sizes.get(s, 0)) for s in stems], dtype=float)
        Bd = B[reps].tocsc()
        col, row, fam = self._row_family
        fam_at = {(int(c), int(r)): int(f) for c, r, f in zip(col, row, fam)}
        feats = []                                                               # query features of every unique window
        for j in reps:
            info = self.windows.info[self.names[j]]
            feats.append(set().union(*[Deduplicator._gene_features(c, self.roles) for c in info.cds]) if info.cds else set())
        everyone = np.arange(len(reps))
        for p, j in enumerate(reps):
            info = self.windows.info[self.names[j]]
            m = np.zeros((len(info.loci), len(reps)))
            for r, locus in enumerate(info.loci):
                f = fam_at.get((int(j), r))
                if f is not None:
                    m[r, Bd.indices[Bd.indptr[f]:Bd.indptr[f + 1]]] = 1.0
                m[r, p] = 1.0
                c = info.by_locus.get(locus)
                q = Deduplicator._gene_features(c, self.roles) if c is not None else set()
                if q:
                    m[r] = np.maximum(m[r], [1.0 if q & fs_ else 0.0 for fs_ in feats])
                    res.query_loci.add(locus)
            uniq, wtd, n_u, n_all = conservation_measures(PresenceAbsence(self.names[j], info.loci, m), everyone, weights)
            res.conservation_unique[stems[p]], res.conservation_weighted[stems[p]] = uniq, wtd
            res.conservation_n[stems[p]] = (n_u, n_all)
        res.conservation = res.conservation_unique if cfg.conservation_plot == "unique" else res.conservation_weighted
        if cfg.no_neighborhood_figs or len(reps) < 2 or len(reps) > NEIGHBORHOOD_MAX:
            return
        from ..search.homology import AllVsAllParser
        from .estimate import _dbsize
        faa = os.path.join(cfg.tmp_dir, "unique_windows.faa")
        self.proteome.extract_windows(stems, faa)
        parser = AllVsAllParser(self.windows, collect_links=True)
        # every target (-k 0), with the run's DIAMOND (or the stand-in given to the class)
        diamond = Diamond(cfg.threads, cfg.block_size, 0) if type(self.diamond) is Diamond else self.diamond
        dmnd = diamond.makedb(faa, os.path.join(cfg.tmp_dir, "unique_windows.dmnd"))
        table = os.path.join(cfg.tmp_dir, "unique_links.tsv")
        diamond.blastp(faa, dmnd, table, cfg.query_cover, cfg.identity, columns=parser.columns, dbsize=_dbsize(cfg))
        hom = parser.parse(table)
        res.links, res.hits = hom.links, hom.hits
        remove_files([faa, dmnd, table])

    def _sort_key(self, window: str):
        size = self.windows.info[window].record_length
        return size, window.split("--", 1)[1] if "--" in window else window

    @staticmethod
    def _dedup_candidates(V, Bc, df, missing, W, j, cut, alive) -> np.ndarray:
        """Windows that can reach ``cut`` with j as focal: a window without any of j's rarest families carrying more than
        (1 - cut) of j's weight misses that much weight and scores below ``cut`` (prefix filter: exact)."""
        lo, hi = V.indptr[j], V.indptr[j + 1]
        fams, vals = V.indices[lo:hi], V.data[lo:hi]
        budget = (1 - cut) * W[j] - missing[j]
        if budget < -EPS or not len(fams):
            return np.zeros(0, dtype=np.int64)
        o = np.argsort(df[fams], kind="stable")
        cum = np.cumsum(vals[o])
        k = int(np.searchsorted(cum, budget + EPS, side="right"))                # first prefix carrying > budget
        prefix = fams[o[:k + 1]]
        posts = [Bc.indices[Bc.indptr[f]:Bc.indptr[f + 1]] for f in prefix]
        cands = np.unique(np.concatenate(posts)) if posts else np.zeros(0, dtype=np.int64)
        return cands[alive[cands]]

    # ------------------------------------------------------------------ network neighbours
    def _neighbors(self, V, B, W, reps: np.ndarray) -> None:
        cfg, k, floor = self.cfg, max(1, self.cfg.network_neighbors), self.floor
        Vr, Br = V[reps], B[reps]
        Wr = W[reps]
        Brc = Br.tocsc()
        df = np.diff(Brc.indptr)
        subtract = cfg.gfs_baseline == "subtract"
        Vqr = self.Vq[reps] if subtract else None
        a1_all, b1_all = [], []                                                  # the v1 scores, kept apart
        a_all, b_all, ga_all, gb_all = [], [], [], []
        with Progress("Network neighbours (families)", len(reps), "unique windows") as bar:
            for i in range(len(reps)):
                lo, hi = Br.indptr[i], Br.indptr[i + 1]
                fams = Br.indices[lo:hi][np.argsort(df[Br.indices[lo:hi]], kind="stable")]
                picked: List[np.ndarray] = []
                n = 0
                for f in fams:                                                   # rarest families first
                    post = Brc.indices[Brc.indptr[f]:Brc.indptr[f + 1]]
                    need = CANDIDATES - n
                    if len(post) > need:                                        # evenly spaced: deterministic
                        post = post[np.linspace(0, len(post) - 1, need).astype(np.int64)]
                    picked.append(post)
                    n += len(post)
                    if n >= CANDIDATES:
                        break
                cands = np.unique(np.concatenate(picked)) if picked else np.zeros(0, dtype=np.int64)
                cands = cands[cands != i]
                if len(cands):
                    got = self._scores(Vr, Br, Wr, i, cands, Vqr)
                    fwd, rev = got[:2]                                       # the run's score: rank and cut on it
                    fwd1, rev1 = got[2:] if subtract else (fwd, rev)
                    sim = (fwd + rev) / 2
                    ok = np.flatnonzero(sim >= floor - EPS)
                    if len(ok) > k:
                        ok = ok[np.argsort(-sim[ok], kind="stable")[:k]]
                    a_all.append(np.full(len(ok), i)); b_all.append(cands[ok])
                    ga_all.append(fwd[ok]); gb_all.append(rev[ok])
                    a1_all.append(fwd1[ok]); b1_all.append(rev1[ok])
                bar.update(1)
        a = np.concatenate(a_all) if a_all else np.zeros(0, dtype=np.int64)
        b = np.concatenate(b_all) if b_all else np.zeros(0, dtype=np.int64)
        ga = np.concatenate(ga_all) if ga_all else np.zeros(0)
        gb = np.concatenate(gb_all) if gb_all else np.zeros(0)
        g1 = np.concatenate(a1_all) if a1_all else np.zeros(0)
        h1 = np.concatenate(b1_all) if b1_all else np.zeros(0)
        swap = a > b                                                             # one row per pair, a < b
        a, b, ga, gb = np.where(swap, b, a), np.where(swap, a, b), np.where(swap, gb, ga), np.where(swap, ga, gb)
        g1, h1 = np.where(swap, h1, g1), np.where(swap, g1, h1)
        _, first = np.unique(a * len(reps) + b, return_index=True)
        names = [strip_ext(self.names[j]) for j in reps]
        os.makedirs(cfg.concatenated_dir, exist_ok=True)
        extra = {"gab_v1": g1[first].astype(np.float32), "gba_v1": h1[first].astype(np.float32)} if subtract else {}
        np.savez_compressed(cfg.neighbor_pairs, windows=np.array(names), a=a[first].astype(np.int32),
                            b=b[first].astype(np.int32), gab=ga[first].astype(np.float32), gba=gb[first].astype(np.float32),
                            neighbors=k, floor=floor, dedup_cutoff=cfg.dedup_cutoff, **extra)
        log.info("Family scoring: %d network pairs (best %d per window, score >= %g%s) written to %s", len(first), k, floor,
                 " above the query baseline" if subtract else "", cfg.neighbor_pairs)

    # ------------------------------------------------------------------ conservation
    def _conservation(self, B, reps: np.ndarray, dup_to_focal: Dict[str, str], res) -> None:
        """One table for all unique windows: share of the unique windows (and of all windows, each unique window counted
        once per window it groups) holding a gene of the same family; query genes also count windows hit by the same
        query, as in 1.x. Compared windows: all of them (every window holds the query genes)."""
        from collections import Counter
        from .dedup import Deduplicator

        cfg = self.cfg
        sizes = Counter(dup_to_focal.values())
        rep_names = [strip_ext(self.names[j]) for j in reps]
        size = np.array([max(1, sizes.get(n, 0)) for n in rep_names], dtype=float)
        Br = B[reps]
        n_u, n_all = len(reps), float(size.sum())
        per_fam_u = np.asarray(Br.sum(axis=0)).ravel()
        per_fam_w = np.asarray(Br.T @ size).ravel()
        feats: Dict[str, np.ndarray] = {}                                           # query feature -> rep positions
        rep_feats: List[Dict[int, Set[str]]] = []
        for p, j in enumerate(reps):
            info = self.windows.info[self.names[j]]
            per_row = {}
            for r, locus in enumerate(info.loci):
                c = info.by_locus.get(locus)
                f = Deduplicator._gene_features(c, self.roles) if c is not None else set()
                if f:
                    per_row[r] = f
                    for x in f:
                        feats.setdefault(x, []).append(p)
            rep_feats.append(per_row)
        feat_u = {x: len(set(v)) for x, v in feats.items()}
        feat_w = {x: float(size[np.unique(v)].sum()) for x, v in feats.items()}
        col, row, fam = self._row_family
        fam_at = {(int(c), int(r)): int(f) for c, r, f in zip(col, row, fam)}
        os.makedirs(cfg.conservation_tables_dir, exist_ok=True)
        path = os.path.join(cfg.conservation_tables_dir, "conservation_all_unique_windows.csv")
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Window", "Locus", "Conservation % (unique windows)", "Conservation % (all windows, weighted)",
                        "Unique windows compared", "Windows represented", "Matched by"])
            for p, j in enumerate(reps):
                info = self.windows.info[self.names[j]]
                for r, locus in enumerate(info.loci):
                    f = fam_at.get((int(j), r))
                    u = per_fam_u[f] if f is not None else 1.0
                    a = per_fam_w[f] if f is not None else size[p]
                    by = "protein family"
                    if r in rep_feats[p]:                                         # query genes: same query counts too
                        u = max([u] + [feat_u[x] for x in rep_feats[p][r]])
                        a = max([a] + [feat_w[x] for x in rep_feats[p][r]])
                        by = "query/HMM hit"
                        res.query_loci.add(locus)
                    w.writerow([strip_ext(self.names[j]), locus.split(GENOME_SEP, 1)[0], round(100 * u / n_u, 2),
                                round(100 * a / n_all, 2), n_u, int(n_all), by])
        log.info("Family scoring: conservation of every unique window written to %s", path)


def load_neighbor_pairs(path: str):
    """(window names, a, b, gab, gba) of a neighbor_pairs.npz."""
    z = np.load(path, allow_pickle=False)
    return [str(x) for x in z["windows"]], z["a"], z["b"], z["gab"], z["gba"]
