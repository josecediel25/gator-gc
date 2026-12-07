"""Every CSV/TSV the pipeline reads or writes lives here."""
from __future__ import annotations

import csv
import logging
import os
from collections import defaultdict
from dataclasses import asdict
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

    # ---- gator_hits.tsv ----
    def write_hits(self, hits: List[Hit], locus_to_window: Dict[str, int]) -> None:
        grouped: Dict[str, List[Hit]] = defaultdict(list)
        for h in hits:
            if h.locus in locus_to_window:
                h.window = locus_to_window[h.locus]
            grouped[h.genome_contig_id].append(h)
        for lst in grouped.values():
            lst.sort(key=attrgetter("start_position"))
        ordered = sorted(grouped.values(), key=lambda lst: min(h.window for h in lst))
        rows = [asdict(h) for lst in ordered for h in lst]
        for r in rows:
            r["window"] = "NA" if r["window"] == float("inf") else r["window"]
            for key in ("identity_pct", "query_cover_pct", "evalue"):
                v = r[key]
                r[key] = "NA" if v is None else (format(v, ".3g") if key == "evalue" else round(v, 2))
        os.makedirs(os.path.dirname(self.cfg.hits_tsv), exist_ok=True)
        with open(self.cfg.hits_tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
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
                    w.writerow([win_names[j]] + col.tolist())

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
                w.writerow([win_names[j]] + score.weighted[:, j].tolist() + [float(score.gfs[j])])      # the focal is the file name

    def append_dedup_gfs(self, pa: PresenceAbsence, score: FocalScore, win_names: List[str]) -> None:
        path = self.cfg.dedup_gfs
        os.makedirs(os.path.dirname(path), exist_ok=True)
        new = not os.path.exists(path) or os.stat(path).st_size == 0
        with open(path, "a", newline="") as fh:
            w = csv.writer(fh)
            if new:
                w.writerow(["Gator Focal Window", "Gator Window", "Gator Focal Score"]
                           + (["Gator Focal Score (v1)"] if score.v1 is not None else []))
            if score.v1 is None:
                for j in self._ranked(score):
                    w.writerow([pa.focal, win_names[j], float(score.gfs[j])])
                return
            for j in np.flatnonzero(score.v1 != 0)[np.argsort(-score.gfs[score.v1 != 0], kind="stable")]:
                w.writerow([pa.focal, win_names[j], round(float(score.gfs[j]), 6), float(score.v1[j])])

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
        the score used by the run, then the v1 score)."""
        with open(self.cfg.dedup_gfs, newline="") as fh:
            reader = csv.reader(fh)
            head = next(reader)
            rows = [r for r in reader if r[0] in unique_windows and r[1] in unique_windows]
        os.makedirs(self.cfg.concatenated_dir, exist_ok=True)
        with open(self.cfg.concatenated_gfs, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(head)
            w.writerows(rows)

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
