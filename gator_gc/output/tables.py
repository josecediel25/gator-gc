"""Every CSV/TSV the pipeline reads or writes lives here."""
from __future__ import annotations

import csv
import io
import logging
import os
from collections import defaultdict
from dataclasses import fields
from operator import attrgetter
from typing import Dict, List, Set, Tuple

import numpy as np

from ..core.config import GENOME_SEP, WINDOW_EXT, GatorConfig
from ..core.models import Hit, PresenceAbsence
from ..analysis.scoring import FocalScore

log = logging.getLogger(__name__)


class TableWriter:
    def __init__(self, cfg: GatorConfig) -> None:
        self.cfg = cfg
        self.copies: Dict[str, List[str]] = {}         # stand-in window -> windows with exactly the same proteins
        self.copies_done = None                         # stand-in -> True once its copies would have been grouped (gone)

    # ---- gator_hits.tsv ----
    def write_hits(self, hits: List[Hit], locus_to_window: Dict[str, int]) -> None:
        """gator_hits.tsv, contigs in window order, hits by position; streamed (tens of millions of hits in big runs).
        Missing statistics (None, or NaN from an HMM hit without alignment details) are written as NA."""
        grouped: Dict[str, List[Hit]] = defaultdict(list)
        for h in hits:
            if h.locus in locus_to_window:
                h.window = locus_to_window[h.locus]
            grouped[h.genome_contig_id].append(h)
        for lst in grouped.values():
            lst.sort(key=attrgetter("start_position"))
        ordered = sorted(grouped.values(), key=lambda lst: min(h.window for h in lst))
        cols = [f.name for f in fields(Hit)]
        stats = {cols.index(k): k for k in ("identity_pct", "query_cover_pct", "evalue")}
        i_win = cols.index("window")
        os.makedirs(os.path.dirname(self.cfg.hits_tsv), exist_ok=True)
        with open(self.cfg.hits_tsv, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(cols)
            for lst in ordered:
                for h in lst:
                    r = [getattr(h, c) for c in cols]
                    if r[i_win] == float("inf"):
                        r[i_win] = "NA"
                    for i, key in stats.items():
                        v = r[i]
                        r[i] = "NA" if v is None or v != v else (format(v, ".3g") if key == "evalue" else round(v, 2))
                    w.writerow(r)
        log.debug("Wrote %s", self.cfg.hits_tsv)

    def write_windows(self, windows) -> None:
        """windows.tsv: every window's genome, contig and coordinates (0-based start, end) and size in CDS: the map
        the follow-up commands use to rebuild windows from the database without the run's checkpoints."""
        os.makedirs(os.path.dirname(self.cfg.windows_tsv), exist_ok=True)
        with open(self.cfg.windows_tsv, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["window", "genome", "contig", "start", "end", "cds"])
            for name, info in sorted(windows.info.items(), key=lambda kv: kv[1].number):
                genome, contig, start = windows.where[name]
                w.writerow([name[:-len(WINDOW_EXT)], genome, contig, start, start + info.record_length, len(info.cds)])

    @staticmethod
    def _short(loci: List[str]) -> List[str]:
        """Column headers: the locus tag only. The ``|_|<genome file>`` suffix is the same for every focal locus and the
        focal window (file name / 'Gator Focal Window') already names the genome; dropping it keeps the tables small."""
        return [locus.split(GENOME_SEP, 1)[0] for locus in loci]

    # ---- windows grouped before aligning (identical proteins): their rows are those of the window standing in ----
    def _names(self, name: str) -> List[str]:
        """A window's name, then the windows grouped with it for having the same proteins: their rows are identical, for
        as long as they would still be compared (until the focal window that groups them)."""
        stem = name[:-len(WINDOW_EXT)] if name.endswith(WINDOW_EXT) else name
        if self.copies_done is not None and self.copies_done(stem):
            return [name]
        ext = WINDOW_EXT if name.endswith(WINDOW_EXT) else ""
        return [name] + [c + ext for c in self.copies.get(stem, ())]

    # ---- presence/absence (verbose only) ----
    def write_presence_absence(self, pa: PresenceAbsence, win_names: List[str]) -> None:
        os.makedirs(self.cfg.pa_dir, exist_ok=True)
        path = os.path.join(self.cfg.pa_dir, f"{pa.focal[:-len(WINDOW_EXT)]}.csv")
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Gator Windows/Focal Loci"] + self._short(pa.loci))
            for j in range(len(win_names)):
                col = pa.matrix[:, j]
                if col.any():
                    for name in self._names(win_names[j]):
                        w.writerow([name] + col.tolist())

    # ---- per-focal GFS ----
    @staticmethod
    def _ranked(score: FocalScore) -> List[int]:
        idx = [j for j in range(len(score.gfs)) if score.gfs[j] != 0]
        return sorted(idx, key=lambda j: score.gfs[j], reverse=True)

    def write_gfs(self, pa: PresenceAbsence, score: FocalScore, win_names: List[str]) -> None:
        os.makedirs(self.cfg.scores_dir, exist_ok=True)
        path = os.path.join(self.cfg.scores_dir, f"{pa.focal[:-len(WINDOW_EXT)]}_GFS.csv")
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Gator Windows/Focal Loci"] + self._short(pa.loci) + ["Gator Focal Score"])
            for j in self._ranked(score):
                for name in self._names(win_names[j]):
                    w.writerow([name] + score.weighted[:, j].tolist() + [float(score.gfs[j])])      # the focal is the file name

    @staticmethod
    def _cell(s: str) -> str:
        """``s`` as csv.writer writes it inside a row (quoted when needed)."""
        buf = io.StringIO()
        csv.writer(buf).writerow([s, ""])
        return buf.getvalue()[:-3]                                  # drop ',' + '\r\n'

    def _name_index(self, win_names: List[str]):
        """Once per run (win_names and copies): every window's CSV name then its copies' (``flat``), where each window
        starts in it, its number of copies and its stem."""
        key = getattr(self, "_nix", None)
        if key is not None and key[0] is win_names and key[1] == len(win_names) and key[2] is self.copies:
            return key[3]
        flat, off, ncp = [], np.zeros(len(win_names), dtype=np.int64), np.zeros(len(win_names), dtype=np.int64)
        stems = []
        for j, name in enumerate(win_names):
            stem = name[:-len(WINDOW_EXT)] if name.endswith(WINDOW_EXT) else name
            ext = WINDOW_EXT if name.endswith(WINDOW_EXT) else ""
            cs = self.copies.get(stem, ())
            off[j], ncp[j] = len(flat), len(cs)
            flat += [self._cell(n) for n in [name] + [c + ext for c in cs]]
            stems.append(stem)
        idx = (np.array(flat, dtype=object), off, ncp, stems)
        self._nix = (win_names, len(win_names), self.copies, idx)
        return idx

    @staticmethod
    def _reprs(a: np.ndarray, r6: bool = False) -> np.ndarray:
        """repr of every float of ``a`` (of round(x, 6) with ``r6``), made once per distinct value (by bits, so -0.0
        apart; ties are common). round(x, 6) == float('%.6f' % x): both correctly rounded."""
        u, inv = np.unique(a.view(np.int64), return_inverse=True)
        u = u.view(np.float64).tolist()
        if r6:
            u = list(map(float, ("%.6f " * len(u) % tuple(u)).split()))
        return np.array(("%r " * len(u) % tuple(u)).split(), dtype=object)[inv]

    def append_dedup_gfs(self, pa: PresenceAbsence, score: FocalScore, win_names: List[str]) -> None:
        """All scored windows of one focal, best first (stable on ties, as ``_ranked``), copies after their stand-in:
        byte for byte what csv.writer wrote row by row, formatted with one % (floats by repr, as csv.writer)."""
        path = self.cfg.dedup_gfs
        os.makedirs(os.path.dirname(path), exist_ok=True)
        g = np.asarray(score.gfs, dtype=float)
        v1 = None if score.v1 is None else np.asarray(score.v1, dtype=float)
        keep = np.flatnonzero(g != 0 if v1 is None else v1 != 0)
        cols = keep[np.argsort(-g[keep], kind="stable")]
        flat, off, ncp, stems = self._name_index(win_names)
        reps = np.ones(len(cols), dtype=np.int64)
        has = np.flatnonzero(ncp[cols])
        if has.size:                                              # copies still compared follow their stand-in
            done = self.copies_done
            live = [done is None or not done(stems[j]) for j in cols[has].tolist()]
            reps[has] += ncp[cols[has]] * np.array(live, dtype=np.int64)
        n = int(reps.sum())
        k = 2 if v1 is None else 3                                # fields after the focal
        args: list = [None] * (n * k)
        args[0::k] = flat[np.repeat(off[cols] - (np.cumsum(reps) - reps), reps) + np.arange(n)].tolist()
        args[1::k] = np.repeat(self._reprs(g[cols], v1 is not None), reps).tolist()
        if v1 is not None:
            args[2::k] = np.repeat(self._reprs(v1[cols]), reps).tolist()
        row = self._cell(pa.focal).replace("%", "%%") + ",%s" * k + "\r\n"
        with open(path, "a", newline="") as fh:
            if fh.tell() == 0:
                csv.writer(fh).writerow(["Gator Focal Window", "Gator Window", "Gator Focal Score"]
                                        + (["Gator Focal Score (v1)"] if v1 is not None else []))
            if n:
                fh.write(row * n % tuple(args))

    # ---- deduplication outputs ----
    def write_unique_comp(self, dup_to_focal: Dict[str, str], reassigned: Dict[str, str]) -> Set[str]:
        os.makedirs(self.cfg.dedup_dir, exist_ok=True)
        unique: Set[str] = set()
        with open(self.cfg.unq_comp_tsv, "w") as fh:
            for mapping in (dup_to_focal, reassigned):
                for window, focal in mapping.items():
                    fh.write(f"{window}\t{focal}\n")
                    unique.add(focal + WINDOW_EXT)
        log.info("Unique gator windows after deduplication: %d", len(unique))
        return unique

    def write_concatenated(self, unique_windows: Set[str]) -> None:
        """Keep only comparisons where both windows survived deduplication (all columns: with --gfs-baseline subtract,
        the score used by the run, then the v1 score). Streamed: the score table can hold billions of rows."""
        os.makedirs(self.cfg.concatenated_dir, exist_ok=True)
        with open(self.cfg.dedup_gfs, newline="") as src, open(self.cfg.concatenated_gfs, "w", newline="") as fh:
            reader = csv.reader(src)
            w = csv.writer(fh)
            w.writerow(next(reader))
            w.writerows(r for r in reader if r[0] in unique_windows and r[1] in unique_windows)

    def read_concatenated(self) -> Tuple[Dict[str, List[str]], Dict[str, Dict[str, float]]]:
        """focal -> windows ranked by score (focal first), and focal -> {window: score}."""
        scores: Dict[str, Dict[str, float]] = defaultdict(dict)
        with open(self.cfg.concatenated_gfs, newline="") as fh:
            reader = csv.reader(fh)
            next(reader)
            for row in reader:                                 # a 4th column (score above the baseline) may follow
                scores[row[0]][row[1]] = float(row[2])
        ranked: Dict[str, List[str]] = {}
        for focal, d in scores.items():
            by_score = sorted(d.items(), key=lambda kv: kv[1], reverse=True)
            ranked[focal] = [focal] + [w for w, _ in by_score if w != focal]
            scores[focal] = dict(by_score)
        return ranked, dict(scores)

    # ---- conservation ----
    def write_conservation(self, result) -> None:
        """One table per unique window with both measures (see ``scoring.conservation_measures``) and how many windows
        each is based on."""
        os.makedirs(self.cfg.conservation_tables_dir, exist_ok=True)
        for window, unique in result.conservation_unique.items():
            weighted = result.conservation_weighted[window]
            n_unique, n_all = result.conservation_n[window]
            path = os.path.join(self.cfg.conservation_tables_dir, f"{window}_percentages.csv")
            with open(path, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["Locus", "Conservation % (unique windows)", "Conservation % (all windows, weighted)",
                            "Unique windows compared", "Windows represented", "Matched by"])
                query_loci = getattr(result, "query_loci", set())
                for locus in sorted(unique):
                    w.writerow([locus.split(GENOME_SEP, 1)[0], round(unique[locus] * 100, 2), round(weighted[locus] * 100, 2),
                                n_unique, n_all, "query/HMM hit" if locus in query_loci else "DIAMOND"])
