"""pre-gator-gc: index genomes into a DIAMOND database (<name>.dmnd) and an SQLite index (<name>.gatordb)."""
from __future__ import annotations

import logging
import os
import sys
import threading
import time
from collections import deque
from dataclasses import dataclass
from typing import List

from .. import __version__
from ..core.config import NRPS, PKS, genome_id, modular_domains_hmmdb
from ..core.exceptions import ExternalToolError, GatorError
from ..data.fileio import create_directory, list_genomes
from ..data.gatordb import GatorDB
from ..search.hmm_search import file_digest, pyhmmer_available
from ..core.procs import close_pool, make_pool
from ..data.indexing import IndexedGenome, index_genome
from ..core.log import Progress, StageTimer, attach_log_file, format_seconds
from ..output.report import pre_parameters_text, pre_results_text, safe_write
from ..search.modular import ModularCheckpoint, modular_protein_hits
from ..search.tools import Diamond, check_binaries

log = logging.getLogger(__name__)


@dataclass
class PreConfig:
    genomes: List[str]
    output_dir: str
    batch_size: int = 0                 # genomes between commits; 0 -> 1000
    evalue: float = 1e-4
    threads: int = os.cpu_count() or 1
    keep_faa: bool = False
    skip_compound: bool = False         # old behaviour: spliced (join) CDS were not put in the protein database
    update: bool = False                # append the -g genomes to the existing database in -o (new delta DIAMOND shard)
    resume: bool = False                # build: commit per batch and continue an interrupted build on re-run
    merge_shards: bool = False          # fold the delta shards back into one main DIAMOND database
    verbose: bool = False
    command_line: str = ""

    @property
    def log_file(self) -> str:
        return os.path.join(self.output_dir, "pre_gator_gc_update.log" if (self.update or self.merge_shards) else "pre_gator_gc.log")
    @property
    def params_file(self) -> str:
        name = "pre_gator_gc_update_parameters.txt" if (self.update or self.merge_shards) else "pre_gator_gc_parameters.txt"
        return os.path.join(self.output_dir, name)
    @property
    def name(self) -> str: return os.path.basename(os.path.normpath(self.output_dir))
    @property
    def faa(self) -> str: return os.path.join(self.output_dir, f"{self.name}.faa")
    @property
    def dmnd(self) -> str: return os.path.join(self.output_dir, f"{self.name}.dmnd")
    @property
    def gatordb(self) -> str: return os.path.join(self.output_dir, f"{self.name}.gatordb")


class PreGatorPipeline:
    def __init__(self, cfg: PreConfig) -> None:
        self.cfg = cfg
        self.failed: List[str] = []
        self.timer = StageTimer()
        self.faa_path = cfg.faa                     # protein FASTA being written (a delta FASTA in --update mode)
        self.n_residues = 0
        self._base_cds = self._base_res = 0         # proteins / residues committed by earlier sessions of a --resume build
        self.shard_name = ""
        self.n_skipped_existing = 0
        self._base_prot = self._base_prot_res = 0   # distinct proteins / their residues committed by earlier sessions
        self.n_proteins = self.n_protein_residues = 0
        self.n_dup = self.dup_residues = 0          # CDS that reuse a stored sequence (this build, or this update)

    def run(self) -> None:
        cfg = self.cfg
        if not pyhmmer_available():
            raise GatorError("pyhmmer is required (HMM searches run in-process): pip install 'pyhmmer>=0.10'")
        check_binaries(("diamond",))
        st = GatorDB.build_state(cfg.gatordb)
        if st is not None and "schema_version" not in st and not (cfg.resume or cfg.update or cfg.merge_shards):
            raise GatorError(f"{cfg.output_dir} holds an unfinished database from an interrupted build. "
                             "Run the same command with --resume to continue it, or delete the directory to start over.")
        create_directory(cfg.output_dir, exist_ok=cfg.update or cfg.merge_shards or cfg.resume)   # updates work in the existing database directory
        attach_log_file(cfg.log_file, append=cfg.resume and os.path.exists(cfg.log_file))               # everything from here on is also written to <out>/pre_gator_gc.log
        if cfg.merge_shards and not cfg.genomes:
            self._guard_existing(must_exist=True)
            safe_write(cfg.params_file, lambda: pre_parameters_text(self, []), "w")
            try:
                self.merge_shards()
            except Exception as e:
                status = f"FAILED - {type(e).__name__}: {e}"
                safe_write(cfg.params_file, lambda: pre_results_text(self, status), "a")
                raise
            safe_write(cfg.params_file, lambda: pre_results_text(self, "completed"), "a")
            return
        files = list_genomes(cfg.genomes)
        if not files:
            raise GatorError("No genome files found for the provided -g patterns/directories.")
        tasks = self._tasks(files)
        self._guard_existing(must_exist=cfg.update)

        safe_write(cfg.params_file, lambda: pre_parameters_text(self, files), "w")
        try:
            if cfg.update:
                self._update(tasks)
                if cfg.merge_shards:
                    self.merge_shards()
            else:
                self._build(tasks)
        except Exception as e:                      # the parameters file records how the run ended, then the CLI reports it
            status = f"FAILED - {type(e).__name__}: {e}"
            safe_write(cfg.params_file, lambda: pre_results_text(self, status), "a")
            raise
        safe_write(cfg.params_file, lambda: pre_results_text(self, "completed"), "a")

    def _guard_existing(self, must_exist: bool) -> None:
        state = GatorDB.build_state(self.cfg.gatordb)
        exists = state is not None
        if exists and not must_exist and "schema_version" not in state:       # an interrupted build
            if self.cfg.resume:
                if "build_skip_compound" not in state:
                    raise GatorError(
                        f"{self.cfg.gatordb} was started without --resume (or stopped before its first commit), so it was written "
                        "without crash protection and cannot be continued safely: a stop in the middle of a batch can leave a "
                        "genome half-stored. Delete the directory and start again with --resume.")
                return
            raise GatorError(f"{self.cfg.gatordb} is an unfinished database from an interrupted build. "
                             "Run the same command with --resume to continue it, or delete the directory to start over.")
        if exists and must_exist and "schema_version" not in state:
            raise GatorError(f"{self.cfg.gatordb} is unfinished (interrupted build); finish it with the original command plus --resume first.")
        if must_exist and not exists:
            raise GatorError(f"--update/--merge-shards need an existing database, but {self.cfg.gatordb} does not exist. "
                             "Build it first with pre-gator-gc -g ... -o ...")
        if exists and not must_exist:
            raise GatorError(f"{self.cfg.gatordb} already exists. Use --update to add genomes to it, "
                             "or choose a new -o directory (an existing database is never overwritten).")

    def _update(self, tasks) -> None:
        """Append new genomes: their new sequences go into a delta DIAMOND database; nothing old is rebuilt. The .gatordb
        changes in one transaction, committed after the delta exists: a failed update leaves the database as it was."""
        cfg = self.cfg
        db = GatorDB.open_update(cfg.gatordb)
        known = db.genome_names()
        new = [t for t in tasks if t[1] not in known]
        self.n_skipped_existing = len(tasks) - len(new)
        if self.n_skipped_existing:
            log.info("%d genome file(s) are already in the database and were skipped", self.n_skipped_existing)
        if not new:
            log.info("Nothing to add: every genome is already in the database")
            db.rollback()
            db.close()
            return
        n_shards = len(db.shards())
        self.shard_name = f"{cfg.name}.delta{n_shards + 1:03d}"
        self.faa_path = os.path.join(cfg.output_dir, f"{self.shard_name}.faa")
        dmnd = os.path.join(cfg.output_dir, f"{self.shard_name}.dmnd")
        first_id = db._next_id
        try:
            with self.timer.stage("index new genomes"):     # sequences already stored are not stored again
                n_cds = self.n_cds = self.index_genomes(new, db)
            self.n_indexed = len(new) - len(self.failed)
            if n_cds == 0:
                raise GatorError("No protein sequences were extracted from the new genomes.")
            db.flush_copies()                               # the NRPS/PKS search weighs each protein by its copies
            self.n_dup, self.dup_residues = db.n_copies, db.copy_residues
            self.n_proteins, self.n_protein_residues = db.new_proteins, db.new_residues
            self._log_dedup(update=True)
            if db.new_proteins:
                with self.timer.stage("modular domains (NRPS/PKS)"):
                    self.classify_modular(db, first_id)
            else:
                self.n_modular = db.modular_for_copies(first_id)
                if self.n_modular:
                    log.info("%d new proteins are copies of NRPS/PKS proteins already in the database", self.n_modular)
            shard = None
            if db.new_proteins:                             # only sequences not in the database go into the delta
                with self.timer.stage("DIAMOND makedb (delta)"):
                    self._makedb(db, dmnd, first_id)
                shard = {"file": os.path.basename(dmnd), "first_id": first_id, "last_id": db._next_id - 1,
                         "n_cds": n_cds, "n_genomes": self.n_indexed, "added": time.strftime("%Y-%m-%d %H:%M:%S")}
                n_shards += 1
            db.finish_update(shard, self.n_indexed, n_cds, self.n_residues)     # committed: no rollback from here on
        except BaseException:
            db.rollback()
            db.close()
            if os.path.exists(dmnd):
                os.remove(dmnd)
            raise
        finally:
            if not cfg.keep_faa and os.path.exists(self.faa_path):
                os.remove(self.faa_path)
        self._save_search_files("update the files searches read (genome ranges, block cuts)")   # cuts: new proteins only
        log.info("Update complete: %d genomes, %d proteins (%d new sequences%s; %d delta shard(s) in total)",
                 self.n_indexed, self.n_cds, self.n_proteins,
                 f" in {os.path.basename(dmnd)}" if self.n_proteins else ", no delta needed", n_shards)
        if n_shards >= 5:
            log.warning("%d delta shards: every search now runs once per shard. Consider `pre-gator-gc -o %s --merge-shards`.",
                        n_shards, cfg.output_dir)
        self._warn_failed()

    def merge_shards(self) -> None:
        """Rebuild ONE main DIAMOND database from the .gatordb (streamed, no FASTA kept) and drop the delta shards."""
        cfg = self.cfg
        db = GatorDB(cfg.gatordb)
        tmp_dmnd = os.path.join(cfg.output_dir, f"{cfg.name}.merge.dmnd")
        faa = self.faa_path = os.path.join(cfg.output_dir, f"{cfg.name}.merge.faa")
        try:
            try:
                shard_files = db.shards()
                if not shard_files:
                    log.info("No delta shards to merge")
                    return
                log.info("Merging %d delta shard(s) into %s", len(shard_files), cfg.dmnd)
                self._makedb(db, tmp_dmnd)
            finally:
                db.close()
            os.replace(tmp_dmnd, cfg.dmnd)          # first the data, then the bookkeeping: a crash in between only duplicates hits
            GatorDB.open_update(cfg.gatordb).clear_shards()
        finally:
            for f in (faa, tmp_dmnd):
                if os.path.exists(f):
                    os.remove(f)
        for f in shard_files:
            path = os.path.join(cfg.output_dir, f)
            if os.path.exists(path):
                os.remove(path)
        log.info("Merged: one DIAMOND database again (%s)", cfg.dmnd)

    def _build(self, tasks) -> None:
        cfg = self.cfg
        state = GatorDB.build_state(cfg.gatordb) if cfg.resume else None
        resumed = state is not None
        if resumed:
            db = GatorDB.open_resume(cfg.gatordb)
            if state.get("build_skip_compound") != str(int(cfg.skip_compound)):
                db.close()
                raise GatorError("--skip-compound differs from the interrupted build; use the same options or start over.")
            known = db.genome_names()
            todo = [t for t in tasks if t[1] not in known]
            log.info("Resuming the interrupted build: %d of %d genome files are already indexed", len(tasks) - len(todo), len(tasks))
            try:
                self._load_build_totals(db, state)
            except GatorError:
                db.close()
                raise
            if state.get("stage_indexed") and todo:
                db.close()
                raise GatorError("New genome files were given after this build had finished indexing; resume it with the original "
                                 "files, then add the new ones with --update.")
        else:
            db = GatorDB(cfg.gatordb, create=True, durable=cfg.resume)
            if cfg.resume:
                db.set_meta("build_skip_compound", int(cfg.skip_compound))
                db.commit()
            todo = tasks
        try:
            self._stage = "indexing genomes"
            with self.timer.stage("index genomes"):
                self.index_genomes(todo, db, already=len(tasks) - len(todo) if resumed else 0)
            self.n_indexed = db.genome_count()
            self.n_cds = self._base_cds + self._n_written     # earlier sessions' totals were saved with each batch (--resume)
            self.n_residues = self._base_res + self.n_residues
            self.n_proteins = self._base_prot + db.new_proteins
            self.n_protein_residues = self._base_prot_res + db.new_residues
            self.n_dup, self.dup_residues = self.n_cds - self.n_proteins, self.n_residues - self.n_protein_residues
            if self.n_cds == 0:
                raise GatorError("No protein sequences were extracted; check the GenBank files (CDS with locus_tag/protein_id).")
            log.info("Indexing complete: %d genome files, %d proteins (%d residues) in %s",
                     self.n_indexed, self.n_cds, self.n_residues, os.path.basename(cfg.gatordb))
            self._log_dedup()
            if not (resumed and state.get("stage_indexed")):
                self._stage = "indexing the copies of each protein"
                with self.timer.stage("index and count the copies of each protein"):
                    db.create_rep_index()
                    db.count_copies()
                    if cfg.resume:
                        db.set_meta("stage_indexed", 1)
                    db.commit()
            with self.timer.stage("protein block cuts"):
                db.protein_cuts()                       # every protein is stored: the NRPS/PKS search cuts blocks from these
            part = os.path.join(cfg.output_dir, f"{cfg.name}.part.dmnd")        # a half-written .dmnd never carries the final name
            need_makedb = not (resumed and state.get("stage_makedb") and os.path.exists(cfg.dmnd))
            need_modular = not (resumed and state.get("stage_modular"))
            bg = None
            if need_makedb and need_modular and cfg.threads > 1:      # the two do not depend on each other: overlap them
                bg = _BackgroundMakedb(self, part)
                bg.start()
            try:
                if not need_modular:
                    self.n_modular = db.con.execute("SELECT COUNT(*) FROM modular").fetchone()[0]
                    log.info("NRPS/PKS classification was already done (%d proteins)", self.n_modular)
                else:
                    self._stage = "NRPS/PKS classification" + (" (DIAMOND makedb running alongside)" if bg else "")
                    with self.timer.stage("modular domains (NRPS/PKS)"):
                        self.classify_modular(db)
                if need_makedb:
                    self._stage = "DIAMOND makedb"
                    if bg is not None:
                        with self.timer.stage("DIAMOND makedb (finishing the background build)"):
                            bg.finish()
                    else:
                        with self.timer.stage("DIAMOND makedb"):
                            self._makedb(db, part)
                    os.replace(part, cfg.dmnd)
                    if cfg.resume:
                        db.set_meta("stage_makedb", 1)        # a later resume keeps the finished .dmnd
                        db.commit()
                else:
                    log.info("DIAMOND database was already built (%s)", os.path.basename(cfg.dmnd))
            except BaseException:
                if bg is not None:
                    bg.cancel()
                if os.path.exists(part):
                    os.remove(part)
                raise
            db.con.execute("DELETE FROM meta WHERE key LIKE 'build_n_%'")          # the running totals are only for --resume
            with self.timer.stage("finalize the database (indexes, statistics)"):
                db.finalize(version=__version__, evalue=cfg.evalue, skip_compound=int(cfg.skip_compound),
                            hmmdb_sha256=file_digest(modular_domains_hmmdb()), n_cds=self.n_cds, n_genomes=db.genome_count(),
                            n_residues=self.n_residues, shards="[]", n_proteins=self.n_proteins,
                            n_protein_residues=self.n_protein_residues, n_dup=self.n_dup, n_dup_residues=self.dup_residues)
        except BaseException:
            log.info("Stopping: closing the database (the unfinished batch is rolled back)...")
            try:
                lost = 0
                if cfg.resume:                                  # the batch in progress was never committed: it is rolled back, so count only what is kept
                    before = db.genome_count()
                    db.con.rollback()
                    lost = before - db.genome_count()
                n_g = db.genome_count()
                n_p = db.con.execute("SELECT COALESCE(MAX(id), 0) FROM cds").fetchone()[0]       # instant; COUNT/SUM would scan every protein (minutes to hours, and Ctrl-C cannot interrupt it)
                if lost:
                    log.info("%d genome(s) of the unfinished batch were not committed and will be indexed again (genomes are saved every -b genomes (default 1000); use a smaller -b to lose less).", lost)
                log.info("Build stopped during %s: %d of %d genome files indexed (about %d proteins stored; %d still to do%s).",
                         getattr(self, "_stage", "start-up"), n_g, len(tasks), n_p, max(len(tasks) - n_g - len(self.failed), 0),
                         f"; {len(self.failed)} skipped with errors" if self.failed else "")
            except Exception:                                   # never hide the real error behind a reporting problem
                pass
            db.close()
            if cfg.resume:
                log.info("Repeat the same command with --resume to continue (%s).", cfg.gatordb)
            else:
                log.info("This build was not started with --resume, so it cannot be continued: delete %s and start again "
                         "(add --resume next time).", cfg.output_dir)
            raise
        finally:
            if not cfg.keep_faa and os.path.exists(cfg.faa):
                os.remove(cfg.faa)
        self._save_search_files("save the files searches read (genome ranges, block cuts)",
                                getattr(db, "_cut_state", None))        # finalize closed the writer; its cuts are reused
        self._warn_failed()
        log.info("Database ready: %s and %s", cfg.dmnd, cfg.gatordb)

    def _save_search_files(self, stage: str, cut_state=None) -> None:
        """Save the caches searches read, after the database is committed. They are only caches: if this fails, the
        database stays valid and the first search computes them."""
        try:
            with self.timer.stage(stage):
                done = GatorDB(self.cfg.gatordb)
                try:
                    done._cut_state = cut_state
                    done.save_search_files()
                finally:
                    done.close()
        except Exception as e:  # noqa: BLE001
            log.warning("The database is complete, but its search caches were not saved (%s: %s); the first search "
                        "will compute them", type(e).__name__, e)

    def _warn_failed(self) -> None:
        if self.failed:
            log.warning("%d genome file(s) were skipped because of errors: %s (all, with the error: %s)", len(self.failed),
                        ", ".join(self.failed[:10]) + (f" and {len(self.failed) - 10} more" if len(self.failed) > 10 else ""),
                        self._skipped_path())

    def _makedb(self, db: GatorDB, out: str, first_id: int = 0, stop: "threading.Event | None" = None, on_start=None) -> None:
        """DIAMOND database of the .gatordb proteins from ``first_id``, piped into ``diamond makedb``; with --keep-faa, or if
        the pipe fails, through a FASTA file."""
        cfg = self.cfg
        diamond = Diamond(cfg.threads, 2, 0)
        if not cfg.keep_faa:
            chunks = db.fasta_chunks(first_id) if stop is None else _until_stopped(db.fasta_chunks(first_id), stop)
            try:
                diamond.makedb_stream(chunks, out, **({} if on_start is None else {"on_start": on_start}))
                return
            except ExternalToolError as e:
                if stop is not None and stop.is_set():
                    raise
                log.warning("Piping the proteins into diamond makedb failed (%s); retrying with a temporary FASTA file",
                            str(e).splitlines()[0])
                if os.path.exists(out):
                    os.remove(out)
        with open(self.faa_path, "w") as fh:
            for pid, seq in db.iter_proteins(first_id):
                fh.write(f">{pid}\n{seq}\n")
        diamond.makedb(self.faa_path, out)

    # ------------------------------------------------------------------
    @staticmethod
    def _tasks(files: List[str]):
        names, tasks = {}, []
        for path in files:
            name = genome_id(path)                   # compression suffix (.gz/.xz) is not part of the id
            if name in names:
                raise GatorError(f"Two genome files share the id '{name}': {names[name]} and {path}. "
                                 "File names must be unique (the id is part of every protein name; "
                                 "'x.gbff' and 'x.gbff.gz' count as the same genome).")
            names[name] = path
            tasks.append((path, name))
        return tasks

    def index_genomes(self, tasks, db: GatorDB, already: int = 0) -> int:
        """Parse genomes in worker processes; store them in order, committing every ``-b`` genomes. At most 4 x threads
        genomes are in flight, so memory does not depend on ``-b``. Returns the CDS with a protein stored."""
        cfg = self.cfg
        commit_every = cfg.batch_size or 1000
        jobs = [(p, n, cfg.skip_compound) for p, n in tasks]
        window = max(cfg.threads * 4, 1)
        since_commit = 0
        t_wait = t_store = t_commit = 0.0
        pool = make_pool(cfg.threads) if cfg.threads > 1 else None
        bar = Progress("Indexing genomes", len(jobs) + already, "genome files", initial=already)
        pending: deque = deque()
        feed = iter(jobs)
        try:
            while True:
                while pool is not None and len(pending) < window:        # keep the workers busy
                    job = next(feed, None)
                    if job is None:
                        break
                    pending.append(pool.submit(index_genome, job))
                t0 = time.perf_counter()
                if pool is not None:
                    if not pending:
                        break
                    g = pending.popleft().result()
                else:
                    job = next(feed, None)
                    if job is None:
                        break
                    g = index_genome(job)
                t1 = time.perf_counter()
                self._store(g, db)
                t2 = time.perf_counter()
                t_wait, t_store = t_wait + (t1 - t0), t_store + (t2 - t1)
                since_commit += 1
                bar.update(1)
                if since_commit >= commit_every:
                    self._commit(db)                    # no-op in --update mode (one transaction)
                    since_commit = 0
                    t_commit += time.perf_counter() - t2
            t3 = time.perf_counter()
            self._commit(db)
            t_commit += time.perf_counter() - t3
        finally:
            if pool is not None:
                close_pool(pool, failed=sys.exc_info()[0] is not None)
            bar.close(summary=sys.exc_info()[0] is None)
        log.debug("Indexing time: waiting for parsers %.1f s, storing in the database %.1f s, committing %.1f s "
                  "(a large 'waiting' share means parsing is the limit; a large 'storing' share means SQLite is)",
                  t_wait, t_store, t_commit)
        self._n_written = db.new_proteins + db.n_copies
        self.n_residues = db.new_residues + db.copy_residues
        return self._n_written

    def _commit(self, db: GatorDB) -> None:
        """Commit a batch. A --resume build saves its running totals in the same transaction, so a resumed build never
        counts the proteins again (hours for billions)."""
        if self.cfg.resume and not self.cfg.update:
            db.set_meta("build_n_cds", self._base_cds + db.new_proteins + db.n_copies)
            db.set_meta("build_n_residues", self._base_res + db.new_residues + db.copy_residues)
            db.set_meta("build_n_proteins", self._base_prot + db.new_proteins)
            db.set_meta("build_n_protein_residues", self._base_prot_res + db.new_residues)
        db.commit()

    def _load_build_totals(self, db: GatorDB, state: dict) -> None:
        """Proteins/residues committed by earlier sessions (saved with every batch)."""
        keys = ("build_n_cds", "build_n_residues", "build_n_proteins", "build_n_protein_residues")
        if not all(k in state for k in keys):
            if db.genome_count():                     # (never for a build of this version: the totals go with each batch)
                raise GatorError(f"{self.cfg.gatordb} has no saved build totals; delete the directory and start over.")
            return
        self._base_cds, self._base_res, self._base_prot, self._base_prot_res = (int(state[k]) for k in keys)

    def _skipped_path(self) -> str:
        return os.path.join(self.cfg.output_dir, "skipped_genomes.tsv")

    def _store(self, g: IndexedGenome, db: GatorDB) -> None:
        if g.error:
            self.failed.append(g.name)
            if len(self.failed) <= 20:
                log.error("Skipping %s: %s", g.name, g.error)
            elif len(self.failed) == 21:
                log.error("More genome files with errors: no longer logged one by one (all in %s)", self._skipped_path())
            try:
                with open(self._skipped_path(), "a") as fh:
                    error = " ".join(str(g.error).split())                  # one line, no tabs
                    fh.write(f"{g.name}\t{g.path}\t{error}\n")
            except OSError:
                pass
            return
        gid = db.add_genome(g.name, g.path, g.size)
        for c in g.contigs:
            cid = db.add_contig(gid, c.name, c.length, c.byte_offset, c.nbytes)
            db.add_cds(cid, c.cds, c.fps)                        # fingerprints made by the worker

    def _log_dedup(self, update: bool = False) -> None:
        searched = self.n_cds - self.n_dup
        log.info("Identical proteins: %d of %d are copies of %s (%.1f%%); %d distinct sequences stored and searched, their hits "
                 "copied to the copies", self.n_dup, self.n_cds, "a protein already in the database or in this update"
                 if update else "another protein", 100.0 * self.n_dup / max(self.n_cds, 1), searched)

    def classify_modular(self, db: GatorDB, first_id: int = 0) -> None:
        """Flag the full NRPS (C+A) and PKS (KS+AT) proteins from ``first_id`` (table ``modular``, copies included). The
        E-value database size is the whole collection, in a build and an --update alike."""
        cfg = self.cfg
        log.info("Searching NRPS/PKS modular domains (pyhmmer)")
        if first_id == 0:
            total, searched, residues = self.n_cds, self.n_proteins, self.n_protein_residues
        else:                                            # --update: the database before it plus the new CDS
            total = int(db.meta().get("n_cds", 0)) + self.n_cds
            searched, residues = db.new_proteins, db.new_residues
        ck, start = None, first_id
        if cfg.resume and not cfg.update and first_id == 0:      # a build that can be resumed also saves the progress of this long search
            ck = ModularCheckpoint(db, f"{cfg.evalue:g}|{file_digest(modular_domains_hmmdb())}|{total}")
            if ck.n_done:
                start = ck.done_id + 1
                log.info("Resuming the NRPS/PKS search: %d of %d proteins (%.1f%%) were already searched", ck.n_done, searched,
                         100.0 * ck.n_done / max(searched, 1))
        hits = modular_protein_hits(db, start, total, residues, cfg.evalue, cfg.threads, ck, searched=searched)
        rows = [(int(p), NRPS <= d, PKS <= d) for p, d in hits.items() if NRPS <= d or PKS <= d]
        db.add_modular(rows)
        n_copies = db.modular_for_copies(first_id)      # identical proteins get the same flags (one SQL statement)
        if ck is not None:
            ck.clear()                                   # the result replaces the saved progress (same transaction)
        if cfg.resume and not cfg.update:
            db.set_meta("stage_modular", 1)             # committed together with the rows
        db.commit()
        self.n_modular = len(rows) + n_copies
        log.info("%d NRPS/PKS proteins found (%d distinct sequences)", self.n_modular, len(rows))


class _Stopped(Exception):
    """The background diamond makedb was asked to stop."""


def _until_stopped(chunks, stop):
    for chunk in chunks:
        if stop.is_set():
            raise _Stopped()
        yield chunk


class _BackgroundMakedb:
    """``diamond makedb`` in a thread while the NRPS/PKS search runs (it only reads committed proteins, through its own
    read-only connection). :meth:`finish` waits for it and re-raises its error; :meth:`cancel` stops it (the diamond
    process is killed, the partial file is removed by the caller)."""

    def __init__(self, pipe: "PreGatorPipeline", out: str) -> None:
        self.pipe, self.out = pipe, out
        self.stop, self.error, self.proc, self.seconds = threading.Event(), None, None, 0.0
        self.thread = threading.Thread(target=self._run, name="diamond-makedb", daemon=True)

    def start(self) -> None:
        log.info("DIAMOND makedb runs in the background during the NRPS/PKS search")
        self.thread.start()

    def _run(self) -> None:
        t0 = time.time()
        try:
            reader = GatorDB.reader(self.pipe.cfg.gatordb)
            try:
                self.pipe._makedb(reader, self.out, stop=self.stop, on_start=self._started)
            finally:
                reader.close()
            self.seconds = time.time() - t0
            log.info("DIAMOND makedb finished in the background in %s", format_seconds(self.seconds))
        except BaseException as e:  # noqa: BLE001 - handed to the main thread by finish()
            self.error = e

    def _started(self, proc) -> None:
        self.proc = proc
        if self.stop.is_set():
            proc.kill()

    def finish(self) -> None:
        self.thread.join()
        if self.error is not None:
            raise self.error

    def cancel(self) -> None:
        self.stop.set()
        if self.proc is not None and self.proc.poll() is None:
            self.proc.kill()
        self.thread.join(timeout=60)
