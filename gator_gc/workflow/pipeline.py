"""GatorPipeline: runs the stages; each is a public method keeping its results on ``self`` (callable one by one)."""
from __future__ import annotations

import logging
import os
import shutil
import sys
from collections import defaultdict
from typing import Dict, List, Optional, Set

from .checkpoint import output_fingerprint, SEARCH, WINDOWS, FULL, Checkpoints, run_fingerprint, search_fingerprint, windows_fingerprint
from ..core.config import KB, NEIGHBORHOOD_MAX, WINDOW_EXT, GatorConfig, strip_ext
from .dedup import DedupResult, Deduplicator
from ..core.exceptions import GatorError
from ..data.fileio import FastaDB, FastaDBWriter, create_directory, find_databases, remove_files
from ..data.gatordb import GatorDB
from ..search.modular import modular_domain_hits
from ..search.hits import WindowFinder, genome_prefilter, group_hits_by_contig
from ..search.hmm_search import CustomHmmSearch, HmmLibrary, pyhmmer_available
from ..core.log import Progress, StageTimer, attach_log_file
from ..output.report import safe_write, gator_parameters_text, gator_results_text
from ..core.models import Hit, WindowSet
from ..search.overlaps import Overlap, QueryOverlapChecker
from ..search.queries import QuerySet
from ..search.antismash import AntismashRules, rule_refs
from ..search.rules import GeneRoles, Rule, absent_names, cds_clauses, restricted_names, rule_names
from ..output.tables import TableWriter
from ..search.tools import Diamond, check_binaries

log = logging.getLogger(__name__)


def _tree_size(path: str) -> int:
    total = 0
    for root, _, files in os.walk(path):
        for f in files:
            try:
                total += os.path.getsize(os.path.join(root, f))
            except OSError:
                pass
    return total


def _human_size(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024:
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} TB"



def _diamond_rows(path: str):
    with open(path) as fh:
        for line in fh:
            if line.strip():
                yield line.rstrip("\n").split("\t")


def expand_diamond_hits(path: str, db, max_targets: int) -> int:
    """Give every copy of a hit protein the same hit (the .dmnd holds one protein of each identical group, searched with
    the whole collection's --dbsize). A -k limit applies after copying, to each query's best hits (E-value, then bit
    score). Rewrites ``path``; returns the hits added. Without -k the table is streamed, never held in memory."""
    subjects, short = set(), False
    for r in _diamond_rows(path):                # pass 1: the hit proteins only
        short = short or len(r) < 6
        if len(r) > 1 and r[1].isdigit():
            subjects.add(int(r[1]))
    copies = db.copies_of(subjects)
    del subjects
    if not copies:
        return 0
    limit = max_targets < 10 ** 15 and not short
    rows = _diamond_rows(path)
    if limit:                                    # per query, in order of first appearance, best first; copies follow their row
        by_query: Dict[str, list] = {}
        for r in rows:
            by_query.setdefault(r[0], []).append(r)
        rows = [r for q in by_query.values() for r in sorted(q, key=lambda r: (float(r[4]), -float(r[5])))]
    written, n_rows, kept = 0, 0, defaultdict(int)
    tmp = path + ".part"
    with open(tmp, "w") as fh:
        for r in rows:
            n_rows += 1
            if len(r) < 2:
                fh.write(r[0] + "\n")
                written += 1
                continue
            subjects = [r[1], *map(str, copies.get(int(r[1]), ()) if r[1].isdigit() else ())]
            if limit:
                subjects = subjects[:max(0, max_targets - kept[r[0]])]
                kept[r[0]] += len(subjects)
            head, tail = r[0] + "\t", "\t" + "\t".join(r[2:]) + "\n" if len(r) > 2 else "\n"
            fh.write("".join(head + subject + tail for subject in subjects))
            written += len(subjects)
    os.replace(tmp, path)
    return written - n_rows


class GatorPipeline:
    def __init__(self, cfg: GatorConfig) -> None:
        self.cfg = cfg
        self.timer = StageTimer()
        self.tables = TableWriter(cfg)
        self.queries = QuerySet()
        self.dmnd_db = ""
        self.db: Optional[GatorDB] = None
        self.library: Optional[HmmLibrary] = None
        self.hmm_roles: Dict[str, str] = {}
        self._ro_file_names: Set[str] = set()       # queries loaded from -ro FILE (all of them optional)
        self.overlaps: List[Overlap] = []
        self.rule: Optional[Rule] = None
        self.req_hits: Dict[str, List[Hit]] = {}
        self.opt_hits: Dict[str, List[Hit]] = {}
        self.final_windows: List[List[Hit]] = []
        self.windows: Optional[WindowSet] = None
        self.proteome: Optional[FastaDB] = None
        self.dedup: Optional[DedupResult] = None
        self._nothing_to_do = False
        self._output_fp: Optional[str] = None
        self._network = None                        # the network, built once for the heatmap and gator_network/

    # ------------------------------------------------------------------ whole run
    def run(self) -> None:
        if not pyhmmer_available():
            raise GatorError("pyhmmer is required (HMM searches run in-process): pip install 'pyhmmer>=0.10'")
        if not (self.cfg.dry_run and self.cfg.query_overlap == "off"):      # a dry run with no overlap check runs no program
            check_binaries(("diamond",))
        with self.timer.stage("prepare"):
            self.prepare()
        ok = False
        try:
            self._run_stages()
            ok = True
        finally:
            if self.db:
                self.db.close()
            if not ok:
                self._report_stop()
            if self._nothing_to_do:
                pass                                              # a finished identical run: leave every saved file as it is
            elif self.cfg.resume and not ok:                   # keep tmp/: the checkpoint needs the window proteins
                log.info("Repeat the same command to continue from the last checkpoint (%s).", self.cfg.checkpoint_dir)
            elif ok and self.cfg.resume and self.proteome is not None:
                self._trim_tmp(keep=self.proteome.path)          # keep only the windows' protein FASTA for later re-runs
                log.info("Kept for re-runs (--resume): %s in %s and %s in %s. Delete both to free the space.",
                         _human_size(_tree_size(self.cfg.checkpoint_dir)), self.cfg.checkpoint_dir,
                         _human_size(_tree_size(self.cfg.tmp_dir)), self.cfg.tmp_dir)
            elif not self.cfg.keep_tmp:
                shutil.rmtree(self.cfg.tmp_dir, ignore_errors=True)

    def _report_stop(self) -> None:
        """One line saying where an unfinished run stopped and what is already done (never raises)."""
        try:
            done = []
            if self.req_hits or self.opt_hits:
                done.append("%d hits located in %d contig(s)" % (
                    sum(len(v) for v in self.req_hits.values()) + sum(len(v) for v in self.opt_hits.values()),
                    len(set(self.req_hits) | set(self.opt_hits))))
            if self.final_windows:
                done.append("%d candidate window(s) found" % len(self.final_windows))
            if self.windows is not None:
                done.append("windows built")
            if self.dedup is not None:
                done.append("deduplication finished")
            saved = getattr(self, "_saved", None)
            log.info("Run stopped during '%s' (stage %d of %d). Finished so far: %s. Last checkpoint: %s.",
                     getattr(self, "_stage", "start-up"), getattr(self, "_stage_no", 0), getattr(self, "_stage_total", 0),
                     "; ".join(done) or "nothing yet", saved or ("none" if self.cfg.resume else "not saved (run without --resume)"))
        except Exception:
            pass

    def _run_stages(self) -> None:
        stages = (("classify queries", self.classify_queries),
                  ("load HMM profiles", self.load_hmms),
                  ("check query overlaps", self.check_query_overlaps),
                  ("search genome database", self.search_genome_database),
                  ("custom HMM search", self.search_custom_hmms),
                  ("find windows", self.find_windows),
                  ("build windows", self.build_windows),
                  ("deduplicate", self.deduplicate),
                  ("write scores", self.write_scores),
                  ("figures", self.make_figures),
                  ("network", self.make_network),
                  ("GenBank files", self.make_genbanks))
        if self.cfg.dry_run:                         # everything up to and including the overlap check, then report
            stages = stages[:3] + (("resolve rule (dry run)", self.dry_run_report),)
        elif self.cfg.stop_after == "windows":       # the window catalogue only: hits, windows.tsv (and -wgbff all)
            stages = stages[:7] + (stages[-1:] if self.cfg.genbanks != "none" else ())
        ck, first = self._open_checkpoints(stages)
        if self._nothing_to_do:
            return
        self.before_search = first <= 3              # run_parameters.txt says "search running" instead of 0 hits
        if not os.path.exists(self.cfg.params_file):  # right away: command line and output folder, rule to follow
            safe_write(self.cfg.params_file, lambda: gator_parameters_text(self, partial=True), "w")
        try:
            for i, (name, stage) in enumerate(stages):
                if i < first:
                    continue
                self._stage, self._stage_no, self._stage_total = name, i + 1, len(stages)
                with self.timer.stage(name, f"{i + 1}/{len(stages)}"):
                    stage()
                if name == "search genome database":
                    self.before_search = False
                if name == "check query overlaps" and not self.cfg.dry_run:
                    self._early_parameters()
                if ck is not None and name in self.CHECKPOINT_STAGES:
                    self._saved = name
                    kind = SEARCH if name in self.SEARCH_STAGES else WINDOWS if name in self.WINDOWS_STAGES else FULL
                    ck.save(i, name, {a: getattr(self, a) for a in self.CHECKPOINT_STATE}, kind,
                            {"known": sorted(self._known_names())} if kind == SEARCH and self.cfg.rule else None)
        except Exception as e:                      # the parameters file records how the run ended, then the CLI reports it
            self.write_results(f"FAILED - {type(e).__name__}: {e}")
            raise
        self.write_results("dry run completed - genome search not run" if self.cfg.dry_run else
                           "completed (windows only: --stop-after windows)" if self.cfg.stop_after == "windows" else "completed")
        if ck is not None and self._output_fp and not self.cfg.dry_run:
            ck.mark_done(self._output_fp)

    # ------------------------------------------------------------------ resume
    CHECKPOINT_STAGES = ("search genome database", "custom HMM search", "build windows", "deduplicate")
    SEARCH_STAGES = ("search genome database", "custom HMM search")      # valid for any later-stage option change
    WINDOWS_STAGES = ("build windows",)                                  # valid for any deduplication/figure option change
    CHECKPOINT_STATE = ("queries", "hmm_roles", "rule", "req_hits", "opt_hits", "final_windows", "windows", "proteome", "dedup")

    def _open_checkpoints(self, stages):
        """(Checkpoints or None, index of the first stage to run). With --resume the latest valid checkpoint is loaded."""
        cfg = self.cfg
        if not cfg.resume or cfg.dry_run:
            return None, 0
        from ..search.hmm_search import stamp

        meta = self.db.meta()
        db_stamp = "-".join([stamp(self.dmnd_db)] + [str(meta.get(k, "")) for k in ("n_cds", "created", "updated")])
        ck = Checkpoints(cfg.checkpoint_dir, run_fingerprint(cfg, db_stamp), search_fingerprint(cfg, db_stamp),
                         windows_fingerprint(cfg, db_stamp))
        level = ck.claim(self._wipe_downstream)
        self._output_fp = output_fingerprint(cfg, db_stamp)
        finished = ck.done_at(self._output_fp)
        if finished and not cfg.force and os.path.isdir(cfg.concatenated_dir):
            log.info("Nothing to do: this run already finished (%s) with exactly these options. Results are in %s. "
                     "Change an option to recompute what depends on it, or add --force to redo the scores and figures.",
                     finished, cfg.output_dir)
            self._nothing_to_do = True
            return ck, len(stages)
        ck.clear_done()
        if level == "dedup":
            log.info("Deduplication options changed since the saved run: its windows are reused, "
                     "everything after them is recomputed")
        elif level == "search":
            log.info("Window/scoring/figure options changed since the saved run: its genome and HMM searches are reused, "
                     "everything after them is recomputed")
        latest = ck.latest()
        if latest is None:
            return ck, 0
        index, name, saved, kind = latest
        if kind == SEARCH and cfg.rule:
            self._ro_fasta_names()                   # the -ro files' queries count as named (classify_queries and
            self.load_hmms()                         # load_hmms note them; the first is skipped by the resume)
            missing = sorted(self._wanted_names() - set(ck.meta(index).get("known", ())))
            if missing:                                  # the new rule needs queries the saved search never ran
                log.info("The rule names %s, which the saved search did not cover: searching again", ", ".join(missing))
                self._wipe_downstream()
                ck.clear()
                ck.claim()
                self.library, self.hmm_roles, self.queries = None, {}, QuerySet()    # loaded again by the stages
                return ck, 0
        self.load_hmms()                              # profiles are cheap to reload; the pickled queries replace the fresh ones
        state = ck.load(index)
        proteome = state.get("proteome")
        if proteome is not None and not os.path.exists(proteome.path):
            log.warning("Checkpoint found, but its working files (%s) are gone; starting from the beginning.", proteome.path)
            ck.clear()
            return ck, 0
        if name == "deduplicate":
            self._wipe_figures()                      # scores and figures are written again: no stale files from other options
        if kind == SEARCH:
            state.pop("rule", None)                   # the rule may have changed: it is resolved again below
        for attr, value in state.items():
            setattr(self, attr, value)
        if kind == SEARCH:
            self.rule = None
            if cfg.rule:
                self._keep_rule_queries(self.resolve_rule().terms | self._optional_names() | self._ro_file_names)
                for p in self.queries.proteins.values():   # roles as loaded in rule mode (-q: all optional), not as
                    p.query_type = "opt"                     # the saved run's rule set them: the new rule sets them below
            self.resolve_roles()
        log.info("Resuming: checkpoint after '%s' (saved %s) restored; skipping %d finished stage(s)", name, saved, index + 1)
        if self.rule is not None:
            self.write_parameters()
        return ck, index + 1

    def _ro_fasta_names(self) -> None:
        """Note the proteins of the -ro FASTA files (all optional), as classify_queries does when it loads them."""
        ro_files = {os.path.realpath(f) for f in self.cfg.rule_optional_files}
        for path in self.cfg.optional_faa:
            if os.path.realpath(path) in ro_files:
                tmp = QuerySet()
                tmp.add_fasta(path, "opt")
                self._ro_file_names |= set(tmp.proteins)

    def _trim_tmp(self, keep: str) -> None:
        tmp = self.cfg.tmp_dir
        for name in os.listdir(tmp) if os.path.isdir(tmp) else ():
            path = os.path.join(tmp, name)
            if os.path.abspath(path) != os.path.abspath(keep):
                shutil.rmtree(path, ignore_errors=True) if os.path.isdir(path) else os.remove(path)

    def _keep_rule_queries(self, terms) -> None:
        """A rule naming fewer queries than the saved search covered: drop the rest (their hits too), as if only the
        named ones had been searched."""
        terms = set(terms)
        before = len(self.queries.proteins)
        self.queries.proteins = {n: p for n, p in self.queries.proteins.items() if n in terms}
        self.hmm_roles = {n: r for n, r in self.hmm_roles.items() if n in terms}
        for attr in ("req_hits", "opt_hits"):
            kept = {}
            for contig, hits in getattr(self, attr).items():
                hits = [h for h in hits if h.query_protein in terms]
                if hits:
                    kept[contig] = hits
            setattr(self, attr, kept)
        log.info("Rule names %d of the %d queries in the saved search; the others are dropped", len(self.queries.proteins), before)

    def _wipe_figures(self) -> None:
        cfg = self.cfg
        for d in (cfg.concatenated_dir, cfg.conservation_plots_dir, cfg.conservation_tables_dir, cfg.neighborhood_plots_dir,
                  cfg.network_dir):
            shutil.rmtree(d, ignore_errors=True)

    def _wipe_downstream(self, level: str = "search") -> None:
        """Remove what a previous run wrote in the stages that will run again, keeping the checkpoints and the log, so old
        and new results never mix. level "dedup": only deduplication, scores and figures (windows are kept);
        "search": everything after the searches."""
        cfg, out = self.cfg, self.cfg.output_dir
        if level == "dedup":
            for d in (cfg.pa_dir, cfg.scores_dir, cfg.concatenated_dir, cfg.conservation_plots_dir, cfg.conservation_tables_dir,
                      cfg.neighborhood_plots_dir, cfg.dedup_dir, cfg.network_dir):
                shutil.rmtree(d, ignore_errors=True)
            if os.path.isdir(cfg.tmp_dir):
                for name in os.listdir(cfg.tmp_dir):             # leave the windows' protein FASTA (the dedup input)
                    if not name.startswith("allvall_proteins"):
                        path = os.path.join(cfg.tmp_dir, name)
                        shutil.rmtree(path, ignore_errors=True) if os.path.isdir(path) else os.remove(path)
            return
        keep = {os.path.basename(cfg.checkpoint_dir), os.path.basename(cfg.log_file)}
        for name in os.listdir(out):
            if name not in keep:
                path = os.path.join(out, name)
                shutil.rmtree(path, ignore_errors=True) if os.path.isdir(path) else os.remove(path)
        os.makedirs(cfg.tmp_dir, exist_ok=True)

    # ------------------------------------------------------------------ stages
    def prepare(self) -> None:
        out = self.cfg.output_dir
        if self.cfg.resume and os.path.isdir(out) and os.listdir(out) and not os.path.isdir(self.cfg.checkpoint_dir):
            raise GatorError(f"{out} already has results but no resume checkpoint (a finished run, or one started without "
                             "--resume), so it cannot be continued. Use a new -o, or delete the directory.")
        create_directory(out, exist_ok=self.cfg.resume)
        if self.cfg.resume:
            os.makedirs(self.cfg.checkpoint_dir, exist_ok=True)      # marks the directory as resumable from the first moment
        attach_log_file(self.cfg.log_file,          # from here on everything is also written to <out>/gator_gc.log;
                        append=self.cfg.resume and os.path.exists(self.cfg.log_file))   # a resume adds to it
        os.makedirs(self.cfg.tmp_dir, exist_ok=True)
        write_settings(self.cfg)
        self.dmnd_db, gatordb = find_databases(self.cfg.db_dir)
        self.db = GatorDB(gatordb)
        self.db.spare_dir = self.cfg.output_dir           # cache files, if the database folder is read-only
        log.info("Database: %s genomes, %s CDS (built %s)", *(self.db.meta().get(k, "?") for k in ("n_genomes", "n_cds", "created")))

    def classify_queries(self) -> None:
        """Load query proteins and flag NRPS/PKS ones against the modular-domain HMMs."""
        cfg, q = self.cfg, self.queries
        for path in cfg.required_faa:
            q.add_fasta(path, "req")
        ro_files = {os.path.realpath(f) for f in cfg.rule_optional_files}
        for path in cfg.optional_faa:
            before = set(q.proteins)
            q.add_fasta(path, "opt")
            if os.path.realpath(path) in ro_files:            # -ro FILE: all its proteins are wanted
                self._ro_file_names |= set(q.proteins) - before
        if cfg.rule:                                 # -q is lazy by design: the rule says which queries matter
            loaded = len(q.proteins)
            dropped = q.keep_only(self._wanted_names())
            log.info("Rule mode: %d of %d query protein(s) are named in -rule or -ro; the other %d are ignored (not searched, "
                     "not scored)", loaded - dropped, loaded, dropped)
        if not q.proteins:
            log.info("No query proteins given (HMM-only run); skipping NRPS/PKS classification")
            return
        merged = os.path.join(cfg.tmp_dir, "all_merged_queries.faa")
        q.write_fasta(merged)
        log.info("Classifying %d query proteins (NRPS/PKS domains)", len(q.proteins))
        q.classify_modular(modular_domain_hits(merged, cfg.evalue, cfg.threads))

    def search_genome_database(self) -> None:
        """Collect genome hits: HMM-based for NRPS/PKS queries, DIAMOND for the other query proteins."""
        cfg, q = self.cfg, self.queries
        if q.has_modular():                       # tiny SQL table instead of parsing a huge domtblout
            q.assign_modular_hits(*self.db.modular_ids())

        nonmodular = os.path.join(cfg.tmp_dir, "non_modular_queries.faa")
        if q.write_fasta(nonmodular, nonmodular_only=True) == 0:
            log.info("No non-modular query proteins. Skipping DIAMOND step.")
            return
        out = os.path.join(cfg.tmp_dir, "dmnd_out.tsv")
        shards = [self.dmnd_db] + [os.path.join(cfg.db_dir, f) for f in self.db.shards()]
        missing = [s for s in shards if not os.path.exists(s)]
        if missing:
            raise GatorError(f"DIAMOND database file(s) listed in the index are missing: {', '.join(missing)}")
        dbsize = self.db.residue_count()                 # E-values for every protein, though the .dmnd holds one of each
        if len(shards) > 1:
            log.info("Searching %d DIAMOND databases (main + %d delta)%s", len(shards), len(shards) - 1,
                     f"; --dbsize {dbsize}" if dbsize else "; total size unknown, E-values of delta hits are computed per shard")
        diamond = Diamond(cfg.threads, cfg.block_size, cfg.max_targets)
        parts = []
        sizes = [max(os.path.getsize(s), 1) for s in shards]       # the ETA follows the shards' sizes (delta shards are small)
        bar = Progress("DIAMOND search", 100 * len(shards), "% of the search", work=sum(sizes))
        try:
            for i, shard in enumerate(shards):
                part = out if len(shards) == 1 else os.path.join(cfg.tmp_dir, f"dmnd_out_{i}.tsv")
                log.info("Running DIAMOND: %s vs %s", nonmodular, shard)

                def on_step(block, done, total, i=i):
                    bar.label = "DIAMOND search" if block == 1 else f"DIAMOND (query block {block})"
                    frac = done / total if total else 0.0
                    frac = frac if block == 1 else min(frac, 0.99)   # the number of query blocks is unknown: later blocks never pass the shard's share
                    bar.set(100 * i + int(100 * frac), work=sum(sizes[:i]) + frac * sizes[i])

                diamond.blastp(nonmodular, shard, part, cfg.query_cover, cfg.identity, cfg.ultra_sensitive,
                               columns=q.DIAMOND_COLUMNS, dbsize=dbsize, on_step=on_step)
                bar.set(100 * (i + 1), work=sum(sizes[:i + 1]))
                parts.append(part)
        finally:
            bar.close(summary=sys.exc_info()[0] is None)
        if len(parts) > 1:                           # protein ids are unique across shards: simple concatenation
            with open(out, "wb") as dst:
                for part in parts:
                    with open(part, "rb") as src:
                        shutil.copyfileobj(src, dst)
                    os.remove(part)
        expand_diamond_hits(out, self.db, cfg.max_targets)
        q.add_diamond_hits(out)

    def load_hmms(self) -> None:
        """Read the HMM profile files given to -rq / -op (idempotent) and register each profile as a query feature
        (hits are filled in by the genome search later). Doing this early lets the rule and roles be resolved up front."""
        cfg = self.cfg
        if self.library is not None or not (cfg.required_hmms or cfg.optional_hmms):
            return
        lib = HmmLibrary()
        wanted = self._wanted_names() if cfg.rule else None        # rule mode: load only the profiles the rule (or -ro) names
        ro_files = {os.path.realpath(f) for f in cfg.rule_optional_files}
        for files, role in ((cfg.required_hmms, "req"), (cfg.optional_hmms, "opt")):
            for f in files:
                before = set(lib.hmms)
                whole = os.path.realpath(f) in ro_files            # -ro FILE: every profile in it
                lib.add_file(f, wanted=None if whole else wanted)
                added = set(lib.hmms) - before
                if whole:
                    self._ro_file_names |= added
                self.hmm_roles.update({n: role for n in added})
        self.library = lib
        for name in lib.hmms:
            self.queries.add_hmm(name, self.hmm_roles[name], source=os.path.basename(lib.source[name]))

    def check_query_overlaps(self) -> None:
        """Warn (or stop, -qo error) about queries that will hit the same genes, before the long genome search."""
        cfg = self.cfg
        merged = os.path.join(cfg.tmp_dir, "all_merged_queries.faa")
        if cfg.query_overlap == "off" or not os.path.exists(merged):
            return
        checker = QueryOverlapChecker(cfg, self.queries, self.library, self.hmm_roles)
        self.overlaps = checker.run(merged)
        checker.report(self.overlaps)
        if self.overlaps:
            checker.write(self.overlaps)
            if cfg.query_overlap == "error":
                raise GatorError(f"{len(self.overlaps)} overlapping query pair(s); see {cfg.overlaps_file}. "
                                 "Remove or re-role the redundant queries, or use -qo warn to continue anyway.")

    def search_custom_hmms(self) -> None:
        """Search the HMM profiles in the genome collection; their hits complete the query features."""
        cfg = self.cfg
        if not (cfg.required_hmms or cfg.optional_hmms):
            return
        self.load_hmms()
        lib, role = self.library, self.hmm_roles
        extra = {}
        asm = self.antismash
        if asm is not None:                          # antiSMASH's bit-score cutoffs and equivalence groups
            mine = {n for n, src in lib.source.items() if src == asm.hmm_file}
            helpers = HmmLibrary()
            related = asm.related(mine)
            if related:
                helpers.add_file(asm.hmm_file, with_aliases=False, wanted=related,
                                 why="related to the rule's profiles, searched only to compare scores")
            extra = {"trusted_files": {asm.hmm_file}, "equivalence": asm.equivalence_groups,
                     "helpers": list(helpers.hmms.values())}
        hits = CustomHmmSearch(cfg).run(lib, cfg.required_hmms + cfg.optional_hmms, self.dmnd_db, db=self.db, **extra)
        shown = 20                                   # a big library (e.g. all of Pfam) would log one line per profile
        for i, name in enumerate(lib.hmms):
            self.queries.set_hmm_hits(name, hits.get(name, {}))
            if i < shown:
                if cfg.rule:                         # rule mode: roles are set by the rule after the search (table below)
                    log.info("HMM %s: %d genome hits", name, len(hits.get(name, ())))
                else:
                    log.info("HMM %s (%s): %d genome hits", name, role[name], len(hits.get(name, ())))
        if len(lib.hmms) > shown:
            rest = list(lib.hmms)[shown:]
            log.info("... and %d more HMM profile(s): %d genome hits in total, %d profile(s) with hits",
                     len(rest), sum(len(hits.get(n, ())) for n in rest), sum(1 for n in rest if hits.get(n)))

    def resolve_rule(self) -> Rule:
        """-rule if given, else AND of every required protein/HMM (the classic behaviour)."""
        q, cfg = self.queries, self.cfg
        if not cfg.rule:
            return Rule.all_of(p.header for p in q.of_type("req"))
        rule = Rule.parse(cfg.rule, self._known_names(), rules=self.antismash)
        both = rule.terms & self._optional_names()
        if both:
            raise GatorError(f"{', '.join(sorted(both))} named in both -rule and -ro: a query is either part of the rule or optional")
        return rule

    def _wanted_names(self) -> Set[str]:
        """Names (as written) of everything rule mode searches: the rule's names (an @rule: its profiles) plus the -ro ones."""
        names = {n for n in rule_names(self.cfg.rule) if not n.startswith("@")}
        if self.antismash is not None:
            names |= self.antismash.profiles(rule_refs(self.cfg.rule))
        return names | set(self.cfg.rule_optional) | self._ro_file_names

    @property
    def antismash(self):
        """The antiSMASH rules (search/antismash.py) when -rule names @rules, else None."""
        if not getattr(self.cfg, "antismash_rules", ""):
            return None
        if getattr(self, "_antismash", None) is None:
            self._antismash = AntismashRules(self.cfg.antismash_rules)
        return self._antismash

    def _optional_names(self) -> Set[str]:
        """Canonical names of the -ro queries (error for unknown names or names already in the rule)."""
        import difflib

        known = self._known_names()
        out: Set[str] = set()
        for word in self.cfg.rule_optional:
            if word not in known:
                hint = difflib.get_close_matches(word, list(known), n=3)
                raise GatorError(f"Unknown name '{word}' in -ro." + (f" Did you mean: {', '.join(hint)}?" if hint else ""))
            out.add(known[word])
        return out

    def _known_names(self) -> Dict[str, str]:
        """Every name a rule may use -> the query it stands for."""
        q = self.queries
        known = {name: name for name in q.proteins}
        known.update(q.aliases())                    # first word of a FASTA header, e.g. 'pigC' for '>pigC prodigiosin synthase'
        if self.library:
            known.update({a: n for a, n in self.library.aliases.items() if n in q.proteins})
        return known

    def resolve_roles(self) -> None:
        """Resolve -rule (or the default AND of required queries), fix every feature's role and print the table."""
        if self.rule is not None:
            return
        self.rule = self.resolve_rule()
        log.info("Window rule: %s", self.rule.pretty(width=100, indent="    "))
        for name, sub in self.rule.subrules.items():
            log.info("  @%s (antiSMASH %s, %s): within %g kb: %s", name, self.antismash.version,
                     self.antismash.get(name).strictness, sub[2] / KB, Rule(sub[3]).pretty(width=100, indent="      "))
        self.queries.apply_rule(set(self.rule.terms))
        self._rule_info()
        rule_mode = bool(self.cfg.rule)
        log.info("Query features and roles:\n%s", "\n".join(self.queries.roles_lines(rule_mode, set(self.cfg.absent_queries))))

    def dry_run_report(self) -> None:
        """-n: everything is resolved and written to the log / run_parameters.txt; the genome search is skipped."""
        self.resolve_roles()
        self.write_parameters()
        log.info("Dry run: queries, rule and roles are resolved (see run_parameters.txt); the genome search was not run.")

    def find_windows(self) -> None:
        self.resolve_roles()
        self.write_parameters()                     # early: the file exists even if no window matches the rule
        for name in sorted(self.rule.terms):
            log.info("  %-30s %d genome hits", name, len(self.queries.proteins[name].hits))
        keep = genome_prefilter(self.queries, self.rule, self.db)      # locate only hits in genomes that could hold a window
        self.req_hits, _ = group_hits_by_contig(self.queries, "req", self.db, self.cfg.threads, keep)
        self.opt_hits, _ = group_hits_by_contig(self.queries, "opt", self.db, self.cfg.threads, keep)
        self.final_windows = WindowFinder(self.cfg.required_distance_kb * KB, self.rule).find(self.req_hits)

    def _early_parameters(self) -> None:
        """The rule and roles are known once the queries are loaded (as in -n): check them and write run_parameters.txt
        before the long search ('find windows' writes it again with the hit counts). A wrong rule (an unknown name, a
        name in both -rule and -ro) stops the run here, seconds in, not after hours of searching."""
        if not self.queries.proteins:               # nothing loaded yet (only in tests with fake stages): check later
            return
        try:
            self.resolve_roles()
        except GatorError as e:
            self.rule = None
            raise GatorError(f"-rule: {e} (checked before the search; nothing was searched)") from e
        self.write_parameters()

    def write_parameters(self) -> None:
        safe_write(self.cfg.params_file, lambda: gator_parameters_text(self), "w")

    def write_results(self, status: str) -> None:
        if not os.path.exists(self.cfg.params_file):
            safe_write(self.cfg.params_file, lambda: gator_parameters_text(self, partial=True), "w")
        safe_write(self.cfg.params_file, lambda: gator_results_text(self, status), "a")

    def build_windows(self) -> None:
        from ..analysis.windows import WindowBuilder

        writer = FastaDBWriter(os.path.join(self.cfg.tmp_dir, "allvall_proteins.faa"))
        try:
            self.windows = WindowBuilder(self.cfg, self.db, self.req_hits, self.opt_hits, writer) \
                .build(self.final_windows)
        finally:
            self.proteome = writer.close()
        write_settings(self.cfg, {"window_protein_residues": writer.residues})   # for gator-gc-neighborhoods' E-values
        all_hits = [h for d in (self.req_hits, self.opt_hits) for lst in d.values() for h in lst]
        self.tables.write_hits(all_hits, self.windows.locus_to_window)
        self.tables.write_windows(self.windows)       # where every window is: for gator-gc-genbanks / -neighborhoods

    def choose_scoring(self) -> str:
        """Distinct windows (distinct protein sets) decide the scoring with --scoring auto: exact (1.x: DIAMOND per window,
        cost and score table growing with the square of this number) up to --diamond-cluster-above, protein families above. A large
        exact run gets a score-table estimate from a sample (from 20,000 distinct windows)."""
        from .estimate import ESTIMATE_FROM, estimate_table

        cfg = self.cfg
        prints = self.proteome.fingerprints()
        n = self.n_distinct = len(set(prints.values()))
        log.info("Windows with distinct protein content: %d of %d (counted before deduplication)", n, len(prints))
        mode = cfg.scoring
        if mode == "auto":
            mode = "families" if cfg.diamond_cluster_above and n > cfg.diamond_cluster_above else "exact"
            if mode == "families":
                log.info("Scoring: protein families (%d windows of distinct protein content > --diamond-cluster-above %d; --scoring exact forces 1.x "
                         "scoring). See docs/scaling.md", n, cfg.diamond_cluster_above)
        self.scoring_mode = mode
        est = None
        if mode == "exact" and n >= ESTIMATE_FROM:
            try:
                est = estimate_table(cfg, self.windows, self.proteome, prints)
            except Exception as e:                       # an estimate must never stop the run
                log.warning("Could not estimate the score-table size: %s", e)
        self.table_estimate = est
        if est:
            log.warning("Large deduplication: %d distinct windows; %s. The time shows in the Deduplication bar's ETA "
                        "after its first minutes.", n, est.text())
        return mode

    def _rule_info(self) -> None:
        """Record what the figures and scores need from the rule (a resumed run restores the rule, not these fields)."""
        if getattr(self, "rule", None) is not None:
            cfg = self.cfg
            cfg.absent_queries, cfg.cds_clauses = absent_names(self.rule), cds_clauses(self.rule)
            cfg.restricted_queries = restricted_names(self.rule)

    def _query_loci(self) -> Set[str]:
        """Genes that are part of the cluster: each centres a positional weight of the focal score. A gene hit only by
        names the rule wants absent, or failing the cds(...) part its hits belong to (LANC_like with Pkinase under
        cds(LANC_like and not Pkinase)), is a plain neighbour (see GeneRoles). Computed once per rule."""
        cached = getattr(self, "_query_loci_of", None)
        if cached is not None and cached[0] is self.rule:
            return cached[1]
        self._rule_info()
        roles = GeneRoles.of(self.cfg)
        names: Dict[str, Set[str]] = defaultdict(set)
        for d in (self.req_hits, self.opt_hits):
            for lst in d.values():
                for h in lst:
                    names[h.locus].add(getattr(h, "query_protein", None))
        rule = self.rule
        if getattr(rule, "sub_only", None):        # names used only inside @rules count only within an @rule that holds
            from ..search.hits import outside_subrules
            for lst in self.req_hits.values():
                for h in outside_subrules(rule, lst):
                    names[h.locus].discard(h.query_protein)
        loci = {locus for locus, n in names.items() if roles.counts(n)}
        self._query_loci_of = (self.rule, loci)
        return loci

    def deduplicate(self) -> None:
        mode = self.choose_scoring()
        remove_files([self.cfg.dedup_gfs, self.cfg.neighbor_pairs])   # never start from (or keep) a partial/old score file
        req_opt = self._query_loci()
        if mode == "families":
            from .family_scoring import FamilyScoring
            self.dedup = FamilyScoring(self.cfg, self.windows, self.proteome, req_opt, self.tables).run()
        else:
            self.dedup = Deduplicator(self.cfg, self.windows, self.proteome, req_opt, self.tables).run()

    def _families(self) -> bool:
        """Protein-family scoring too big to draw: only the best-neighbour pairs and one conservation table."""
        return getattr(self.dedup, "scoring", "exact") == "families" and not getattr(self.dedup, "full", False)

    def write_query_baselines(self) -> dict:
        """concatenated_scores/query_baseline.tsv: the score each unique window gets from its query genes alone, used by
        the network with --gfs-baseline subtract (and by gator-gc-network -b subtract later)."""
        from ..analysis.scoring import FocalScorer, query_baseline
        scorer = FocalScorer(self._query_loci())
        os.makedirs(self.cfg.concatenated_dir, exist_ok=True)
        out = {}
        with open(self.cfg.query_baseline_tsv, "w") as fh:
            fh.write("window\tquery_baseline\n")
            for w in sorted(self.dedup.unique_windows):
                info = self.windows.info.get(w) or self.windows.info.get(w + WINDOW_EXT)
                b = query_baseline(scorer, info.loci) if info is not None else None
                if b is not None:
                    out[strip_ext(w)] = b
                    fh.write(f"{strip_ext(w)}\t{b:.6f}\n")
        return out

    def write_scores(self) -> None:
        self.write_query_baselines()
        if self._families():                           # pairs and conservation were written by the family scoring
            remove_files([self.cfg.concatenated_gfs])
            return
        remove_files([self.cfg.neighbor_pairs])
        self.tables.write_concatenated(self.dedup.unique_windows)
        log.info("Concatenated focal scores written to %s", self.cfg.concatenated_dir)
        self.tables.write_conservation(self.dedup)

    def make_figures(self) -> None:
        cfg, d = self.cfg, self.dedup
        if self._families():
            log.info("Figures: not drawn with protein-family scoring (one per unique window would be %d files). Draw "
                     "chosen windows with gator-gc-neighborhoods %s -w ...", len(d.unique_windows), cfg.output_dir)
            return
        from ..output.plotting import FigureMaker    # imported lazily: heavy plotting stack

        several = len(self.final_windows) != 1 and len(d.unique_windows) != 1
        neighborhoods = several and not cfg.no_neighborhood_figs
        if neighborhoods and len(d.unique_windows) > NEIGHBORHOOD_MAX:
            neighborhoods = False
            log.info("Neighborhood figures: skipped, %d unique windows (more than %d). Make them for the windows you want "
                     "with gator-gc-neighborhoods %s --focal -w window_12 F1 ... (or -w all)", len(d.unique_windows),
                     NEIGHBORHOOD_MAX, cfg.output_dir)
        ranked = scores = None
        if neighborhoods:
            ranked, scores = self.tables.read_concatenated()
            everyone = sorted(w for w in d.unique_windows if w in self.windows.info)
            for focal in everyone:           # every figure shows ALL unique windows; those sharing nothing with the focal go last
                got = ranked.get(focal, [focal])
                seen = set(got)
                ranked[focal] = got + [w for w in everyone if w not in seen]
                scores.setdefault(focal, {}).update({w: 0.0 for w in everyone if w not in seen})
        self._rule_info()
        fm = FigureMaker(cfg, self.windows, d.conservation, d.links, d.hits, ranked, scores, db_path=self.db.path)
        if several and not cfg.no_network:          # built before the figure workers fork, kept for the network stage
            fm.network = self.network()
        fm.render_all(d.unique_windows, heatmap=several, conservation=not cfg.no_conservation_figs,
                      neighborhoods=neighborhoods)


    def make_network(self) -> None:
        """Similarity network of the unique windows (gator_network/): families, files for Cytoscape/Gephi, network.html."""
        cfg = self.cfg
        if cfg.no_network:
            log.info("Network: skipped (--no-network)")
            return
        if not os.path.exists(cfg.concatenated_gfs) and not os.path.exists(cfg.neighbor_pairs):
            log.info("Network: no focal scores (fewer than two unique windows), nothing to draw")
            return
        from .network import run_network
        built, self._network = getattr(self, "_network", None), None   # built by make_figures, if it drew the heatmap
        try:                                       # the results are already written: a network problem must not fail the run
            if isinstance(built, Exception):
                raise built
            run_network(cfg.output_dir, cfg.network_cutoffs, metadata=cfg.network_metadata, out_dir=cfg.network_dir,
                        max_pairs=cfg.network_max_pairs, linkage=cfg.network_linkage, built=built)
        except (ValueError, FileNotFoundError, MemoryError) as e:
            log.warning("Network: skipped: %s. The other results are complete; fix it and run gator-gc-network %s",
                        e or type(e).__name__, cfg.output_dir)

    def network(self):
        """The run's network clustered at the network cutoffs, built on first use and shared by the heatmap's family
        strip and gator_network/ (the exception, if building it failed)."""
        if getattr(self, "_network", None) is None:
            from ..analysis.network import build
            cfg = self.cfg
            try:
                self._network = build(cfg.output_dir, cfg.network_cutoffs, max_pairs=cfg.network_max_pairs,
                                      linkage=cfg.network_linkage, tmp_dir=os.path.join(cfg.network_dir, ".pairs_tmp"))
            except Exception as e:                 # reported by whoever uses it: the heatmap goes on without its strip
                self._network = e
            try:                                   # give back the heap the score reading freed, before workers fork
                import ctypes
                ctypes.CDLL("libc.so.6").malloc_trim(0)
            except (OSError, AttributeError):
                pass
        return self._network

    def make_genbanks(self) -> None:
        """Window GenBank files (-wgbff unique|all), last: the results are complete without them, and
        ``gator-gc-genbanks <results>`` writes them later from any finished run."""
        from ..analysis.windows import write_genbanks

        cfg = self.cfg
        if cfg.genbanks == "none":
            log.info("Window GenBank files: not written (-wgbff unique|all, or later: gator-gc-genbanks %s unique|all)",
                     cfg.output_dir)
            return
        names = list(self.windows.info) if cfg.genbanks == "all" else sorted(self.dedup.unique_windows)
        remove_old_genbanks(cfg.genbanks_dir)
        n = write_genbanks(cfg, self.db, self.windows, names)
        log.info("Window GenBank files (%s): %d written to %s", cfg.genbanks, n, cfg.genbanks_dir)


def remove_old_genbanks(folder: str) -> None:
    """Window .gbff files of an earlier choice (unique/all) would mix with the new ones."""
    if os.path.isdir(folder):
        for f in os.listdir(folder):
            if f.startswith("window_") and f.endswith(WINDOW_EXT):
                os.remove(os.path.join(folder, f))


def write_settings(cfg, extra: Optional[dict] = None) -> None:
    """gator_gc_settings.json: this run's options, machine-readable (run_parameters.txt is for people). The follow-up
    commands (gator-gc-genbanks, gator-gc-neighborhoods) read the database, thresholds and paths from it."""
    import dataclasses
    import json
    data = dataclasses.asdict(cfg)
    try:                                        # a resumed run keeps what an earlier stage recorded
        with open(cfg.settings_json) as fh:
            old = json.load(fh)
        data["window_protein_residues"] = old.get("window_protein_residues")
    except (OSError, ValueError):
        pass
    data.update(extra or {})
    for key in ("db_dir", "output_dir"):
        data[key] = os.path.abspath(data[key])
    for key in ("required_faa", "optional_faa", "required_hmms", "optional_hmms", "genomes"):
        data[key] = [os.path.abspath(p) for p in data.get(key) or []]
    try:
        with open(cfg.settings_json, "w") as fh:
            json.dump(data, fh, indent=1, default=str)
    except OSError as e:
        log.warning("Could not write %s: %s", cfg.settings_json, e)
