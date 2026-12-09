"""``gator-gc --resume``: stage checkpoints in ``<output>/checkpoint/`` so an interrupted run continues.

A checkpoint is used only when a fingerprint of everything that influences the results matches, so stale work is never
reused. SEARCH, WINDOWS and FULL checkpoints survive different option changes (docs/resume.md)."""
from __future__ import annotations

import dataclasses
import hashlib
import json
import logging
import os
import pickle
import shutil
import time
from typing import Dict, List, Optional

log = logging.getLogger(__name__)

FORMAT = "2"
# options that do not change the data computed before the figures (or are paths derived from the output directory)
_IGNORED = {"output_dir", "threads", "verbose", "keep_tmp", "command_line", "resume", "dry_run",
            "no_conservation_figs", "max_neighbors", "max_heatmap", "genomes", "force",
            "no_network", "network_cutoffs", "network_metadata", "network_max_pairs", "network_linkage", "genbanks",
            "stop_after", "absent_queries", "cds_clauses", "restricted_queries"}


# options that only affect what happens AFTER the searches (windows, scoring, deduplication, outputs)
_DEDUP_ONLY = {"score_tables", "dedup_batch", "dedup_exact", "dedup_method", "conservation_plot", "no_neighborhood_figs", "dedup_cutoff", "scoring", "network_neighbors", "gfs_floor", "diamond_cluster_above", "gfs_baseline"}
_DOWNSTREAM = {"rule", "rule_optional", "required_distance_kb", "window_extension_kb"} | _DEDUP_ONLY
SEARCH, WINDOWS, FULL = "search", "windows", "full"


def _digest(path: str) -> str:
    h = hashlib.sha256()
    try:
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
    except OSError:
        return "missing"
    return h.hexdigest()[:16]


# Modules that only draw or write pages and reports from finished results: they never produce checkpoint state, and their
# outputs are made again, so a change to them (a figure fix) must not make a 2-hour search unusable.
_DISPLAY_ONLY = {os.path.join("output", n) for n in ("plotting.py", "heatmap_html.py", "network_html.py", "network_files.py",
                                                     "report.py")}


def code_digest() -> str:
    """Hash of the tool's own source files: a checkpoint pickles internal objects, so it is only valid for the exact code
    that wrote it (an upgrade between a stop and the resume could otherwise restore state the new code no longer expects).
    Display-only modules are left out (see _DISPLAY_ONLY)."""
    h = hashlib.sha256()
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the gator_gc package directory
    for folder, dirs, files in sorted(os.walk(root)):
        dirs[:] = sorted(d for d in dirs if d != "__pycache__")
        for name in sorted(files):
            rel = os.path.relpath(os.path.join(folder, name), root)
            if name.endswith(".py") and rel not in _DISPLAY_ONLY:
                with open(os.path.join(folder, name), "rb") as fh:
                    h.update(os.path.relpath(os.path.join(folder, name), root).encode() + fh.read())
    return h.hexdigest()[:16]


def _fingerprint(cfg, db_stamp: str, ignored: set, extra: dict) -> str:
    opts = {k: v for k, v in dataclasses.asdict(cfg).items() if k not in ignored}
    for key in ("required_faa", "optional_faa", "required_hmms", "optional_hmms"):
        opts[key] = [(os.path.basename(p), _digest(p)) for p in opts[key]]      # content, not location
    opts["db_dir"] = os.path.basename(os.path.abspath(cfg.db_dir))
    blob = json.dumps({"opts": opts, "db": db_stamp, "format": FORMAT, "code": code_digest(), **extra},
                      sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()[:24]


def run_fingerprint(cfg, db_stamp: str) -> str:
    """Hash of every input and option that influences the checkpointed results."""
    return _fingerprint(cfg, db_stamp, _IGNORED, {})


def windows_fingerprint(cfg, db_stamp: str) -> str:
    """Hash of what the window building depends on: everything except the deduplication/figure options."""
    return _fingerprint(cfg, db_stamp, _IGNORED | _DEDUP_ONLY, {})


def output_fingerprint(cfg, db_stamp: str, also_ignore: tuple = ()) -> str:
    """Hash of everything that shapes the final outputs, figure options included (only paths, threads, logging and
    ``--force`` are left out). Equal hashes on a finished run mean there is nothing left to do. ``also_ignore=
    ("genbanks",)``: equal hashes mean only the window GenBank choice (-wgbff) changed."""
    return _fingerprint(cfg, db_stamp, {"output_dir", "threads", "verbose", "keep_tmp", "command_line", "resume", "dry_run",
                                        "genomes", "force", *also_ignore}, {})


def search_fingerprint(cfg, db_stamp: str) -> str:
    """Hash of what the SEARCH stages depend on: inputs, database and thresholds. The rule (logic AND names), window
    sizes, dedup and figure options are left out: a rule that names a subset of what the saved search covered is
    served from it by filtering (the pipeline checks the names against the checkpoint's ``known`` list)."""
    return _fingerprint(cfg, db_stamp, _IGNORED | _DOWNSTREAM, {})


class Checkpoints:
    def __init__(self, directory: str, fingerprint: str, search_fingerprint: str = "", windows_fingerprint: str = "") -> None:
        self.dir, self.fingerprint = directory, fingerprint
        self.search_fingerprint = search_fingerprint or fingerprint
        self.windows_fingerprint = windows_fingerprint or fingerprint

    def _fp(self, kind: str) -> str:
        return {SEARCH: self.search_fingerprint, WINDOWS: self.windows_fingerprint}.get(kind, self.fingerprint)

    def claim(self, wipe_downstream=None) -> Optional[str]:
        """Tie the output directory to this run. Returns None when everything matches; "dedup" when only the
        deduplication/figure options changed (windows are reused); "search" when the window or later options changed (only
        the search is reused). ``wipe_downstream(level)`` is called first, to remove the old run's outputs of the stages that
        will run again, so old and new results never mix. A directory left by a run with different queries, thresholds or
        database, or by another version of gator-gc, is refused."""
        from ..core.exceptions import GatorError

        os.makedirs(self.dir, exist_ok=True)
        path = os.path.join(self.dir, "run.fp")
        mine = {"full": self.fingerprint, "windows": self.windows_fingerprint, "search": self.search_fingerprint,
                "code": code_digest()}
        if not os.path.exists(path):
            self._write_fp(path, mine)
            return None
        try:
            with open(path) as fh:
                old = json.load(fh)
        except (OSError, ValueError):
            old = {}
        if old.get("full") == self.fingerprint:
            return None
        for level, key, fp in (("dedup", "windows", self.windows_fingerprint), ("search", "search", self.search_fingerprint)):
            if old.get(key) == fp:
                if wipe_downstream is not None:
                    wipe_downstream(level)
                self._write_fp(path, mine)
                return level
        if old.get("code") and old["code"] != mine["code"]:
            raise GatorError("The run in this output directory was saved by a different version of gator-gc (its code "
                             "changed since, e.g. by installing an update), and its checkpoints hold that version's "
                             f"internal data, so it cannot be resumed. Start it again: use a new -o, or delete {os.path.dirname(self.dir)}.")
        raise GatorError("The output directory holds a run with different queries, query/HMM files, search thresholds or "
                         "database" + ("" if old.get("code") else ", or one saved by a different version of gator-gc")
                         + f", so it cannot be resumed. Use a new -o, or delete {os.path.dirname(self.dir)}.")

    @staticmethod
    def _write_fp(path: str, fp: Dict[str, str]) -> None:
        with open(path, "w") as fh:
            json.dump(fp, fh)

    def _pkl(self, i: int) -> str: return os.path.join(self.dir, f"stage_{i:02d}.pkl")
    def _meta(self, i: int) -> str: return os.path.join(self.dir, f"stage_{i:02d}.json")

    def _read_meta(self, i: int) -> Optional[dict]:
        try:
            with open(self._meta(i)) as fh:
                return json.load(fh)
        except (OSError, ValueError):
            return None

    def _remove(self, i: int) -> None:
        for p in (self._pkl(i), self._meta(i)):
            if os.path.exists(p):
                os.remove(p)

    def meta(self, index: int) -> dict:
        return self._read_meta(index) or {}

    def save(self, index: int, stage: str, state: Dict[str, object], kind: str = FULL, extra: Optional[dict] = None) -> None:
        os.makedirs(self.dir, exist_ok=True)
        tmp = self._pkl(index) + ".part"
        with open(tmp, "wb") as fh:
            pickle.dump(state, fh, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, self._pkl(index))
        fp = self._fp(kind)
        with open(self._meta(index), "w") as fh:
            json.dump({"fingerprint": fp, "kind": kind, "stage": stage, "saved": time.strftime("%Y-%m-%d %H:%M:%S"),
                       **(extra or {})}, fh)
        for old in self._indices():
            if old < index and (self._read_meta(old) or {}).get("kind", FULL) == kind:
                self._remove(old)               # earlier checkpoints of the same kind; search/windows ones outlive later kinds
        log.debug("Checkpoint saved after stage '%s'", stage)

    def _indices(self) -> List[int]:
        if not os.path.isdir(self.dir):
            return []
        return sorted(int(f[6:8]) for f in os.listdir(self.dir) if f.startswith("stage_") and f.endswith(".json"))

    def latest(self) -> Optional[tuple]:
        """(stage index, stage name, saved time, kind) of the newest checkpoint valid for this run, else None.
        Later checkpoints made stale by changed window/dedup options are deleted, the saved search is kept."""
        for i in reversed(self._indices()):
            meta = self._read_meta(i)
            if meta is None or not os.path.exists(self._pkl(i)):
                self._remove(i)
                continue
            kind = meta.get("kind", FULL)
            if meta.get("fingerprint") == self._fp(kind):
                return i, meta["stage"], meta.get("saved", "?"), kind
            self._remove(i)
        return None

    def load(self, index: int) -> Dict[str, object]:
        with open(self._pkl(index), "rb") as fh:
            return pickle.load(fh)

    def _done_file(self) -> str:
        return os.path.join(self.dir, "done.json")

    def mark_done(self, output_fp: str, output_fp_no_genbanks: str = "") -> None:
        os.makedirs(self.dir, exist_ok=True)
        with open(self._done_file(), "w") as fh:
            json.dump({"output": output_fp, "output_no_genbanks": output_fp_no_genbanks,
                       "saved": time.strftime("%Y-%m-%d %H:%M:%S")}, fh)

    def done_at(self, output_fp: str, key: str = "output") -> Optional[str]:
        """When a finished run with exactly these options completed, or None (``key="output_no_genbanks"``: the same
        options apart from -wgbff)."""
        try:
            with open(self._done_file()) as fh:
                d = json.load(fh)
        except (OSError, ValueError):
            return None
        return d.get("saved") if output_fp and d.get(key) == output_fp else None

    def clear_done(self) -> None:
        try:
            os.remove(self._done_file())
        except OSError:
            pass

    def clear(self) -> None:
        shutil.rmtree(self.dir, ignore_errors=True)
