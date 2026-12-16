"""gator-gc command line."""
from __future__ import annotations

import argparse
import logging
import multiprocessing
import os
import shlex
import sys
from typing import List, Optional

from . import __version__
from .core.doctor import DoctorAction
from .search.queries import split_query_files
from .core.config import DESCRIPTION, GatorConfig
from .core.exceptions import GatorError
from .core.log import Stopwatch, run_logged, setup_logging
from .search.antismash import rule_refs


def config_from_args(a) -> GatorConfig:
    """Build from the ``argparse.Namespace`` produced by :mod:`gator_gc.cli`.
    -rq / -op / -q accept protein FASTA and HMM files mixed; each file is classified by its content."""
    ro = list(getattr(a, "ro", None) or [])
    ro_files = [os.path.abspath(w) for w in ro if os.path.isfile(w)]  # -ro FILE: every query in that file
    given = {os.path.realpath(p) for p in (a.op or []) + (a.q or [])}
    rq_faa, rq_hmm = split_query_files(a.rq or [])
    op_faa, op_hmm = split_query_files((a.op or []) + (a.q or []) +
                                       [f for f in ro_files if os.path.realpath(f) not in given])   # (also when not in -q)
    asm = getattr(a, "asm", None)                                     # AntismashRules when -rule names @rules
    if asm is not None:
        op_hmm.append(asm.hmm_file)                                   # their profiles, searched with antiSMASH's cutoffs
    return GatorConfig(
        required_faa=rq_faa, optional_faa=op_faa, genomes=a.g or [], dry_run=a.n, genbanks=a.wgbff or "none", db_dir=a.d, output_dir=a.o,
        threads=a.t, ultra_sensitive=a.us, query_cover=a.qc, identity=a.idt,
        block_size=a.bs, max_targets=a.k, evalue=a.e,
        required_distance_kb=a.rd if a.rd is not None else asm.cutoff_kb(rule_refs(a.rule)) if asm is not None else 86,
        window_extension_kb=a.we,
        no_conservation_figs=a.nc, no_neighborhood_figs=a.nn,
        verbose=a.v, keep_tmp=a.keep_tmp, resume=a.resume, force=a.force,
        required_hmms=rq_hmm, optional_hmms=op_hmm, rule=a.rule, antismash_rules=asm.dir if asm is not None else "",
        rule_optional=[w for w in ro if not os.path.isfile(w)], rule_optional_files=ro_files,
        hmm_evalue=a.he, hmm_cutoff=a.hmm_cutoff, query_overlap=a.qo,
        dedup_batch=a.dedup_batch,
        dedup_exact=True,               # identical windows are grouped before aligning (same results)
        score_tables=a.score_tables, dedup_method=a.dedup_method, conservation_plot=a.conservation_plot,
        max_neighbors=a.max_neighbors, max_heatmap=a.max_heatmap, diamond_cluster_above=a.diamond_cluster_above, dedup_cutoff=a.dedup_cutoff, scoring=a.scoring,
        network_neighbors=a.network_neighbors, network_linkage=a.network_linkage, gfs_baseline=a.gfs_baseline, gfs_floor=a.gfs_floor, stop_after=a.stop_after or "",
        no_network=a.no_network, network_cutoffs=tuple(a.network_cutoffs), network_metadata=a.network_metadata,
        network_max_pairs=a.network_max_pairs,
    )


def build_parser() -> argparse.ArgumentParser:
    # Explicit usage: with metavar="" argparse's automatic usage wrapping hits an internal assertion
    # once there are many options, so we never let it build the usage line itself.
    p = argparse.ArgumentParser(
        prog='gator-gc',
        description=DESCRIPTION, formatter_class=argparse.RawTextHelpFormatter,
        usage="gator-gc (-rq FILE [FILE ...] [-op FILE [FILE ...]] | -q FILE [FILE ...] -rule RULE) -d DB_DIR -o OUT_DIR [options]",
    )

    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    p.add_argument("--doctor", action=DoctorAction, nargs=0,
                   help="Check the installation (Python, packages, DIAMOND, bundled HMMs) and exit.")
    g = p.add_argument_group("Input")
    g.add_argument("-rq", type=str, nargs="+", metavar="", required=False,
                   help="Simple mode: required queries (protein FASTA and/or HMM files). A window must contain all of them.")
    g.add_argument("-op", type=str, nargs="+", metavar="", required=False,
                   help="Simple mode: optional queries. Scored and drawn, never define windows.")
    g.add_argument("-q", type=str, nargs="+", metavar="", required=False,
                   help="Rule mode: query files (FASTA and/or HMM) used with -rule. Queries not named in -rule/-ro are ignored.")
    g.add_argument("-g", type=str, nargs="+", metavar="", required=False,
                   help="GenBank locations, only if the files moved since pre-gator-gc (default: paths stored in the database).")
    g.add_argument("-d", type=str, metavar="", required=True,
                   help="pre-gator-gc database directory (.dmnd and .gatordb). Required.")

    a = p.add_argument_group("DIAMOND")
    a.add_argument("-t", type=int, default=multiprocessing.cpu_count(), metavar="",
                   help="Threads (default: all CPUs).")
    a.add_argument("-us", action="store_true", default=False,
                   help="Ultra-sensitive genome search (-qc/-idt then apply only to window comparisons).")
    a.add_argument("-qc", type=float, default=70, metavar="",
                   help="Minimum query cover %% (default: 70).")
    a.add_argument("-idt", type=float, default=35, metavar="",
                   help="Minimum identity %% (default: 35).")
    a.add_argument("-bs", type=float, default=2, metavar="",
                   help="Block size: more memory and disk, faster on big databases (default: 2).")
    a.add_argument("-k", type=int, default=int(1e50), metavar="",
                   help="Maximum target sequences (default: all).")

    h = p.add_argument_group("HMM")
    h.add_argument("-e", type=float, default=1e-4, metavar="",
                   help="E-value for the NRPS/PKS domain search (default: 1e-4).")
    h.add_argument("-he", type=float, default=1e-5, metavar="",
                   help="Domain E-value for custom HMMs (default: 1e-5).")
    h.add_argument("-hc", "--hmm-cutoff", choices=["evalue", "ga", "tc", "nc"], default="evalue", dest="hmm_cutoff",
                   help="What decides an HMM hit: the E-value -he (default), or each profile's own curated bit score\n"
                        "(ga: Pfam's gathering threshold, tc: trusted, nc: noise). Profiles without that cutoff use -he.\n"
                        "Unlike -he, a bit cutoff does not change with the size of the database.")

    w = p.add_argument_group("Windows")
    w.add_argument("-rule", type=str, metavar="", required=False,
                   help="Rule mode: boolean rule (and, or, xor, not, parentheses) over query names, e.g.\n"
                        "  \"GTP_cyclohydroI and PTPS and (QueE or QueC) and not bTGT\"\n"
                        "cds(...) must hold within ONE gene, e.g. \"cds(LANC_like and not Pkinase)\".\n"
                        "@name is an antiSMASH detection rule, e.g. \"PF00589 and (@lanthipeptide-class-i or @deazapurine)\".")
    w.add_argument("--antismash-rules", type=str, default=None, metavar="", dest="antismash_rules",
                   help="Folder with other antiSMASH rules and profiles for @rules (default: the bundled antiSMASH 8;\n"
                        "make one with tools/build_antismash_data.py).")
    w.add_argument("-ro", type=str, nargs="+", metavar="", required=False, dest="ro",
                   help="Rule mode: optional queries (names, space or comma separated, or a query file: all its queries). Scored and\n"
                        "drawn, never define windows.")
    w.add_argument("-rd", type=float, default=None, metavar="",
                   help="Maximum distance (kb) between required genes (default: 86; with @rules the largest CUTOFF of\n"
                        "the @rules named). The genes of an @rule are linked by its own CUTOFF; -rd links the rest\n"
                        "(e.g. PF00067 to the cluster).")
    w.add_argument("-we", type=int, default=10, metavar="",
                   help="Window extension (kb) on each side (default: 10).")
    w.add_argument("-qo", type=str, default="warn", choices=["warn", "error", "off"], metavar="",
                   help="Overlapping queries (same genes): warn (default), error, or off.")

    dd = p.add_argument_group("Deduplication")
    dd.add_argument("--dedup-batch", type=int, default=8, metavar="", dest="dedup_batch",
                    help="Focal windows per DIAMOND call (default: 8).")
    dd.add_argument("--dedup-exact", action="store_true", dest="dedup_exact",
                    help=argparse.SUPPRESS)       # always on now; accepted for older commands
    dd.add_argument("--dedup-method", choices=["iterative", "all-vs-all"], default="iterative", metavar="", dest="dedup_method",
                    help="iterative (default) or all-vs-all (one DIAMOND run; more memory).")
    dd.add_argument("--dedup-cutoff", type=float, default=1.0, metavar="", dest="dedup_cutoff",
                    help="Group windows with focal score >= this (default: 1.0; below 1.0 both directions must reach it).")
    dd.add_argument("--gfs-baseline", choices=["v1", "subtract"], default="v1", metavar="", dest="gfs_baseline",
                    help="Gator focal score: v1 (default, as GATOR-GC 1.x) or subtract (the score above what the query\n"
                         "genes alone give, so a window sharing only the query genes scores 0 at any window length).\n"
                         "Used for deduplication, tables, figures and network; the v1 score is kept in an extra column.")
    dd.add_argument("--scoring", choices=["auto", "exact", "families"], default="auto", metavar="", dest="scoring",
                    help="auto (default): exact up to --diamond-cluster-above windows of distinct protein content, protein\n"
                         "families above. "
                         "exact: DIAMOND per window (1.x). families: protein families, bounded output (docs/scaling.md).")
    dd.add_argument("--diamond-cluster-above", type=int, default=100_000, metavar="", dest="diamond_cluster_above",
                    help="With --scoring auto: protein-family scoring when more windows than this have distinct protein\n"
                         "content, counted before deduplication (default: 100000).")

    o = p.add_argument_group("Output")
    o.add_argument("-o", type=str, metavar="", required=True, help="Output directory. Required.")
    o.add_argument("-cp", "--conservation-plot", choices=["weighted", "unique"], default="weighted", metavar="",
                   dest="conservation_plot",
                   help="Conservation in figures: weighted (all windows, default) or unique (unique windows).")
    o.add_argument("-nc", action="store_true", help="No conservation figures.")
    o.add_argument("-nn", action="store_true", help="No neighborhood figures (later: gator-gc-neighborhoods).")
    o.add_argument("--max-neighbors", type=int, default=300, metavar="", dest="max_neighbors",
                   help="Neighborhood figures: focal window plus its N best neighbors (default: 300; 0 = all).")
    o.add_argument("--max-heatmap", type=int, default=4000, metavar="", dest="max_heatmap",
                   help="Skip the heatmap above this many unique windows (default: 4000).")
    o.add_argument("--score-tables", action="store_true", dest="score_tables",
                   help="Also write per-focal tables (gator_scores/, presence_absence/).")
    o.add_argument("-wgbff", choices=["unique", "all"], default=None, metavar="{unique,all}", dest="wgbff",
                   help="Write window GenBank files (default: none; later: gator-gc-genbanks).")
    o.add_argument("-ng", action="store_true", help=argparse.SUPPRESS)  # old flag; no GenBank files is the default
    o.add_argument("--keep-tmp", action="store_true", dest="keep_tmp",
                   help="Keep <output>/tmp for debugging.")

    n = p.add_argument_group("Network")
    n.add_argument("--no-network", action="store_true", dest="no_network",
                   help="No similarity network (later: gator-gc-network).")
    n.add_argument("--network-cutoffs", type=float, nargs="+", default=[0.3, 0.5, 0.7], metavar="", dest="network_cutoffs",
                   help="Family cutoffs on the average focal score (default: 0.3 0.5 0.7).")
    n.add_argument("--network-max-pairs", type=int, default=50_000_000, metavar="", dest="network_max_pairs",
                   help="Window pairs kept in memory (default: 50M, about 5-8 GB).")
    n.add_argument("--network-linkage", choices=["average", "complete", "single"], default="average", metavar="",
                   dest="network_linkage",
                   help="Families at a cutoff: average (default), complete (every pair >= cutoff) or single linkage.")
    n.add_argument("--network-neighbors", type=int, default=30, metavar="", dest="network_neighbors",
                   help="Family scoring: best neighbours kept per window (default: 30).")
    n.add_argument("--gfs-floor", type=float, default=-1.0, metavar="", dest="gfs_floor",
                   help="Family scoring: lowest pair score kept (default: the lowest --network-cutoffs).")
    n.add_argument("--network-metadata", default=None, metavar="", dest="network_metadata",
                   help="TSV/CSV to colour the network (first column: genome file or window).")

    r = p.add_argument_group("Run control")
    r.add_argument("-n", "--dry-run", action="store_true", dest="n",
                   help="Check queries and rule, write run_parameters.txt, stop before the search.")
    r.add_argument("--stop-after", choices=["windows"], default=None, metavar="windows", dest="stop_after",
                   help="Finish after building the windows: hits and windows.tsv only (no scores, figures, network).")
    r.add_argument("--resume", action="store_true",
                   help="Save checkpoints; repeat the same command to continue. See docs/resume.md.")
    r.add_argument("--force", action="store_true",
                   help="With --resume: redo tables and figures of a finished run.")
    r.add_argument("-v", action="store_true", default=False, help="Verbose (debug) log.")
    return p


def rule_syntax_error(text: str) -> str:
    """The error message for a -rule that cannot be parsed (names are checked later, once the queries are loaded), or ''.
    An option glued to the rule (``'a and b'--resume``, no space after the quote) gets its own hint."""
    import re
    from .search.rules import Rule, RuleSyntaxError
    glued = re.search(r"(?:^|[\s)'\"])(--?[A-Za-z][\w-]*)", text)
    try:
        Rule.parse(text)
    except RuleSyntaxError as e:
        hint = (f" The rule contains '{glued.group(1)}', which looks like an option: is a space missing after the rule's "
                "closing quote?") if glued else ""
        return f"-rule: {e}.{hint}"
    if glued:
        return (f"-rule: the rule contains '{glued.group(1)}', which looks like an option: is a space missing after the "
                "rule's closing quote?")
    return ""


def antismash_rules(args, parser):
    """The antiSMASH rules when -rule names @rules (every one checked now), else None."""
    from .search.antismash import AntismashRules, rule_refs
    from .search.rules import RuleSyntaxError
    refs = rule_refs(args.rule) if args.rule else []
    if not refs:
        return None
    try:
        asm = AntismashRules(args.antismash_rules)
        for name in refs:
            asm.node(name)
        asm.hmm_file
    except (GatorError, RuleSyntaxError) as e:
        parser.error(f"-rule: {e}")
    return asm


def main(argv: Optional[List[str]] = None) -> int:
    return run_logged(lambda: _main(argv), 'gator-gc', 'If the run was started with --resume, repeat the same command to continue.')


def _main(argv: Optional[List[str]] = None) -> int:
    if sys.platform == "darwin":
        multiprocessing.set_start_method("spawn", force=True)
    elif sys.platform == "linux":
        multiprocessing.set_start_method("fork", force=True)

    parser = build_parser()
    args = parser.parse_args(argv)
    simple = bool(args.rq or args.op)
    if args.q and simple:
        parser.error("-q (rule mode) cannot be combined with -rq/-op: put every query file under -q and say which ones "
                     "are required in -rule")
    if args.rule:
        check = rule_syntax_error(args.rule)
        if check:
            parser.error(check)
    args.asm = antismash_rules(args, parser)
    if args.rule and not args.q and args.asm is None:
        parser.error("-rule needs the query files under -q, e.g.  -q all.faa pf.hmm -rule \"a and (b or c)\"")
    if args.ro and not args.rule:
        parser.error("-ro (optional queries) is used together with -q and -rule; without a rule use -op")
    if not 0 < args.dedup_cutoff <= 1:
        parser.error("--dedup-cutoff must be above 0 and at most 1")
    if args.network_neighbors < 1:
        parser.error("--network-neighbors must be at least 1")
    if args.stop_after == "windows" and args.wgbff == "unique":
        parser.error("-wgbff unique needs the deduplication, which --stop-after windows skips: use -wgbff all")
    if args.ng and args.wgbff:
        parser.error("-ng (no GenBank files) and -wgbff (write them) contradict each other: use one")
    if args.ro:
        args.ro = [n for tok in args.ro for n in tok.split(",") if n]
    if args.antismash_rules and args.asm is None:
        parser.error("--antismash-rules is used with @rules in -rule, e.g. -rule \"@deazapurine\"")
    if args.q and not args.rule:
        parser.error("-q is used together with -rule; without a rule use -rq (required) and -op (optional)")
    if not (args.q or args.rq or args.asm is not None):
        parser.error("provide queries: -rq FILES [-op FILES], or -q FILES -rule RULE (protein FASTA and HMM files both work)")
    cfg = config_from_args(args)
    cfg.command_line = shlex.join(["gator-gc"] + (list(argv) if argv is not None else sys.argv[1:]))
    setup_logging(cfg.verbose)
    print(DESCRIPTION)
    clock = Stopwatch()

    from .workflow.pipeline import GatorPipeline  # after logging is configured; keeps `--help` fast

    try:
        GatorPipeline(cfg).run()
    except GatorError as e:
        logging.getLogger("gator_gc").error("%s", e)
        return 1
    except FileExistsError as e:            # the output folder is there from an earlier run
        logging.getLogger("gator_gc").error("%s. Delete it, choose another -o, or add --resume to continue a run "
                                            "that was started with --resume.", e)
        return 1
    except OSError as e:                    # read-only file system, disk full, I/O error, ...
        logging.getLogger("gator_gc").error("File system error: %s. %s", e, "Fix the disk, then repeat the same command (with --resume if the run was started with it).")
        return 1
    logging.getLogger("gator_gc").info("Execution time: %s", clock.report())
    return 0


if __name__ == "__main__":
    sys.exit(main())
