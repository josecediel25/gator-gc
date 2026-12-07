"""Rebuild windows of a FINISHED gator-gc run from its results folder, for the follow-up commands
(gator-gc-genbanks, gator-gc-neighborhoods). Needs no checkpoint: the run's settings (gator_gc_settings.json), where
each window is (windows_genbanks/windows.tsv), the hits (windows_genbanks/gator_hits.tsv) and the database are enough,
so it works for any finished run and after upgrading gator-gc."""
from __future__ import annotations

import csv
import dataclasses
import json
import logging
import os
from typing import Dict, Iterable, List, Optional, Set, Tuple

from ..core.config import FIELD_SEP, WINDOW_EXT, GatorConfig
from ..core.exceptions import GatorError
from ..core.models import Hit, WindowSet
from ..data.fileio import FastaDB, FastaDBWriter, find_databases
from ..data.gatordb import GatorDB

log = logging.getLogger(__name__)


class _NoProteins:
    """Stand-in for the protein writer when only GenBank files are wanted."""
    def write(self, *a) -> None:
        pass


class FinishedRun:
    def __init__(self, results_dir: str, genomes: Optional[List[str]] = None, threads: Optional[int] = None) -> None:
        self.results = os.path.abspath(results_dir)
        path = os.path.join(self.results, "gator_gc_settings.json")
        if not os.path.exists(path):
            raise GatorError(f"{path} not found: {self.results} is not a finished gator-gc run, or it was made before "
                             "gator-gc 2.0 saved its settings (re-run it to use the follow-up commands)")
        with open(path) as fh:
            saved = json.load(fh)
        fields = {f.name for f in dataclasses.fields(GatorConfig)}
        opts = {k: v for k, v in saved.items() if k in fields}
        opts["output_dir"] = self.results
        if genomes:
            opts["genomes"] = genomes
        if threads:
            opts["threads"] = threads
        for k in ("network_cutoffs",):
            if isinstance(opts.get(k), list):
                opts[k] = tuple(opts[k])
        self.cfg = GatorConfig(**opts)
        self.window_protein_residues = int(saved.get("window_protein_residues") or 0)
        if not os.path.exists(self.cfg.windows_tsv):
            raise GatorError(f"{self.cfg.windows_tsv} not found: the run did not finish building its windows")
        self.where: Dict[str, Tuple[str, str, int, int]] = {}
        with open(self.cfg.windows_tsv, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                self.where[row["window"]] = (row["genome"], row["contig"], int(row["start"]), int(row["end"]))
        self._db: Optional[GatorDB] = None

    @property
    def db(self) -> GatorDB:
        if self._db is None:
            _, gatordb = find_databases(self.cfg.db_dir)
            self._db = GatorDB(gatordb)
        return self._db

    # ------------------------------------------------------------------ which windows
    def unique(self) -> List[str]:
        """The unique windows (deduplication representatives), by window number."""
        path = os.path.join(self.cfg.dedup_dir, "unq_comp.tsv")
        if not os.path.exists(path):
            raise GatorError(f"{path} not found: the run did not finish its deduplication")
        with open(path) as fh:
            reps = {line.rstrip("\n").split("\t")[1] for line in fh if "\t" in line}
        return sorted((w for w in reps if w in self.where), key=self.number)

    def all(self) -> List[str]:
        return sorted(self.where, key=self.number)

    @staticmethod
    def number(name: str) -> int:
        return int(name.split("--", 1)[0].rsplit("_", 1)[1])

    def resolve(self, items: Iterable[str]) -> List[str]:
        """Window names from what a user typed: 'window_12', '12', 'window_12--GCF_1', with or without .gbff; a path
        to a text/TSV file is read (first column, one window per line, '#' comments). Order is kept."""
        by_number = {self.number(w): w for w in self.where}
        out: List[str] = []
        for item in items:
            if os.path.isfile(item):
                with open(item) as fh:
                    tokens = [line.split("\t")[0].split(",")[0].strip() for line in fh]
                out += self.resolve(t for t in tokens if t and not t.startswith("#") and t.lower() != "window")
                continue
            token = item[:-len(WINDOW_EXT)] if item.endswith(WINDOW_EXT) else item
            if token in self.where:
                out.append(token)
                continue
            head = token.split("--", 1)[0]
            num = head.rsplit("_", 1)[-1]
            if num.isdigit() and int(num) in by_number:
                out.append(by_number[int(num)])
            else:
                raise GatorError(f"Window '{item}' is not in {self.cfg.windows_tsv}")
        return out

    # ------------------------------------------------------------------ rebuilding
    def _hits(self) -> Tuple[Dict[str, List[Hit]], Dict[str, List[Hit]]]:
        req: Dict[str, List[Hit]] = {}
        opt: Dict[str, List[Hit]] = {}
        num = lambda v: None if v in ("", "NA", None) else float(v)          # noqa: E731
        with open(self.cfg.hits_tsv, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                h = Hit(r["query_protein"], r["query_type"], r["is_nrps"] == "True", r["is_pks"] == "True",
                        int(r["start_position"]), int(r["end_position"]), r["locus"], r["genome_contig_id"],
                        num(r.get("identity_pct")), num(r.get("query_cover_pct")), num(r.get("evalue")))
                (req if h.query_type == "req" else opt).setdefault(h.genome_contig_id, []).append(h)
        return req, opt

    def rebuild(self, names: List[str], proteins: Optional[str] = None) -> Tuple[WindowSet, Optional[FastaDB]]:
        """The windows exactly as the run built them (same numbers, genes, roles); with ``proteins`` (a path) their
        proteins are written there, headers '<window number>|<cds id>' as in the run."""
        from ..analysis.windows import WindowBuilder

        req, opt = self._hits()
        writer = FastaDBWriter(proteins) if proteins else _NoProteins()
        builder = WindowBuilder(self.cfg, self.db, req, opt, writer)
        result = WindowSet()
        try:
            for name in sorted(set(names), key=self.number):
                genome, contig, start, end = self.where[name]
                ctg = self.db.contig(genome, contig)
                if ctg is None:
                    raise GatorError(f"Contig '{contig}' of genome '{genome}' is not in the database: is this the "
                                     "database the run used?")
                stand_in = [Hit("-", "req", False, False, start, end, "-", f"{genome}{FIELD_SEP}{contig}")]
                builder._build_one(self.number(name), genome, ctg, stand_in, result, start, end,
                                   self.db.cds_in_range(ctg.id, start, end))
                result.where[name + WINDOW_EXT] = (genome, contig, start)
        finally:
            proteome = writer.close() if proteins else None
        return result, proteome

    # ------------------------------------------------------------------ for figures
    def conservation(self, names: Iterable[str]) -> Dict[str, Dict[str, float]]:
        """window -> full locus -> conservation (the measure the run's figures used), from the run's tables."""
        col = ("Conservation % (unique windows)" if self.cfg.conservation_plot == "unique"
               else "Conservation % (all windows, weighted)")
        out: Dict[str, Dict[str, float]] = {}
        for name in names:
            path = os.path.join(self.cfg.conservation_tables_dir, f"{name}_percentages.csv")
            genome = self.where[name][0]
            if os.path.exists(path):
                with open(path, newline="") as fh:
                    out[name] = {f"{r['Locus']}|_|{genome}": float(r[col]) / 100 for r in csv.DictReader(fh)}
        return out

    def scores_from(self, focal: str, names: Set[str]) -> Dict[str, float]:
        """Focal scores of ``names`` with ``focal`` as focal window, from concatenated_gfs.csv (empty if not a focal)."""
        out: Dict[str, float] = {}
        f = focal + WINDOW_EXT
        if os.path.exists(self.cfg.concatenated_gfs):
            with open(self.cfg.concatenated_gfs, newline="") as fh:
                for r in csv.reader(fh):
                    if r and r[0] == f and r[1][:-len(WINDOW_EXT)] in names:
                        out[r[1]] = float(r[2])
        return out
