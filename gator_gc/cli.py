"""gator-gc command line"""
from __future__ import annotations

import argparse
import logging
import multiprocessing
import shlex
import sys
from typing import List, Optional

from . import __version__
from .core.doctor import DoctorAction
from .search.queries import split_query_files
from .core.config import DESCRIPTION, GatorConfig
from .core.exceptions import GatorError
from .core.log import Stopwatch, run_logged, setup_logging


def config_from_args(a) -> GatorConfig:
    """Build from the ``argparse.Namespace`` produced by :mod:`gator_gc.cli`.
    -rq / -op / -q accept protein FASTA and HMM files mixed; each file is classified by its content."""
    rq_faa, rq_hmm = split_query_files(a.rq or [])
    op_faa, op_hmm = split_query_files((a.op or []) + (a.q or []))   # -q (rule mode): all start optional, the rule promotes
    return GatorConfig(
        required_faa=rq_faa, optional_faa=op_faa, genomes=a.g or [], dry_run=a.n, genbanks=a.wgbff or "none", db_dir=a.d, output_dir=a.o,
        threads=a.t, ultra_sensitive=a.us, query_cover=a.qc, identity=a.idt,
        block_size=a.bs, max_targets=a.k, evalue=a.e,
        required_distance_kb=a.rd, window_extension_kb=a.we,
        no_conservation_figs=a.nc, no_neighborhood_figs=a.nn,
        verbose=a.v, keep_tmp=a.keep_tmp, resume=a.resume, force=a.force,
        required_hmms=rq_hmm, optional_hmms=op_hmm, rule=a.rule,
        rule_optional=list(getattr(a, "ro", None) or []),
        hmm_evalue=a.he, query_overlap=a.qo,
        dedup_batch=a.dedup_batch, dedup_exact=a.dedup_exact, score_tables=a.score_tables, dedup_method=a.dedup_method, conservation_plot=a.conservation_plot,
        max_neighbors=a.max_neighbors, max_heatmap=a.max_heatmap,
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
    g = p.add_argument_group("Input Options")
    g.add_argument("-rq", type=str, nargs="+", metavar="", required=False,
                   help="SIMPLE MODE. REQUIRED queries: one or more files, protein FASTA and/or HMM profiles (detected\n"
                        "automatically). A window must contain all of them (AND). Cannot be combined with -q / -rule.")
    g.add_argument("-op", type=str, nargs="+", metavar="", required=False,
                   help="SIMPLE MODE. OPTIONAL queries (protein FASTA and/or HMM files): shown on figures and used in\n"
                        "scoring, never part of the window definition.")
    g.add_argument("-q", type=str, nargs="+", metavar="", required=False,
                   help="RULE MODE. All query files (protein FASTA and/or HMM profiles, any number of sequences/profiles\n"
                        "per file), used together with -rule. Only the proteins/profiles named in the rule are used (all required);\n"
                        "the others are ignored, so -q files can be large libraries. Cannot be combined with -rq / -op.")
    g.add_argument("-g", type=str, nargs="+", metavar="", required=False,
                   help="Optional. GenBank locations (directories/wildcards), only needed if the files moved since "
                        "pre-gator-gc indexed them; by default the paths stored in the database are used. "
                        "A relocated copy may be compressed (.gz/.xz) or not.")
    g.add_argument("-d", type=str, metavar="", required=True,
                   help="Directory containing the PRE-GATOR-GC databases (.dmnd and .gatordb files). (Required)")

    a = p.add_argument_group("Diamond Options")
    a.add_argument("-t", type=int, default=multiprocessing.cpu_count(), metavar="",
                   help="Number of CPUs to use for the DIAMOND and HMM searches. (Default: all available CPUs)")
    a.add_argument("-us", action="store_true", default=False,
                   help="Enable ultra-sensitive DIAMOND alignment. This overrides query cover and protein percent "
                        "values only for the window search.(Default: False)")
    a.add_argument("-qc", type=float, default=70, metavar="",
                   help="Minimum percent query cover for diamond search (Default: 70). If ultra sensitive was "
                        "enabled, query cover value is used only for all vs all comparisons")
    a.add_argument("-idt", type=float, default=35, metavar="",
                   help="Minimum percent identity for diamond search. (Default: 35). If ultra sensitive was "
                        "enabled, percent identity value is used only for all vs all comparisons")
    a.add_argument("-bs", type=float, default=2, metavar="",
                   help="DIAMOND block size. It controls DIAMOND memory and disk space. For large datasets, "
                        "increase this but keep an eye on memory and disk (Default: 2)")
    a.add_argument("-k", type=int, default=int(1e50), metavar="",
                   help="Number of target sequences. (Default: 1e50)")

    h = p.add_argument_group("HMM Options")
    h.add_argument("-e", type=float, default=1e-4, metavar="",
                   help="E-value threshold for the NRPS/PKS domain search. (Default: 1e-4)")

    w = p.add_argument_group("GATOR-GC Options")
    w.add_argument("-rd", type=float, default=86, metavar="",
                   help="Maximum distance in kilobases between required genes to define a gator window. "
                        "(Default: 86 kb for bacteria, 174 kb for fungi, 262 kb for plants)")
    w.add_argument("-qo", type=str, default="warn", choices=["warn", "error", "off"], metavar="",
                   help="Before the genome search, check whether query proteins/HMMs overlap (above -qc/-idt, or an HMM\n"
                        "matching a query protein, or NRPS/PKS queries of the same class): such queries hit the same genes.\n"
                        "warn: report them (default); error: report and stop; off: skip the check.")
    w.add_argument("-we", type=int, default=10, metavar="",
                   help="Extension in kilobases from the start and end positions of the gator windows. (Default: 10 kb)")

    c = p.add_argument_group("Window rule and HMM options (HMM queries require pyhmmer)")
    c.add_argument("-rule", type=str, metavar="", required=False,
                   help="Boolean rule a window must satisfy. Names are FASTA header ids (first word is enough) and HMM\n"
                        "names/accessions, combined with\n"
                        "and, or, xor, not and parentheses (any case, may span lines), antiSMASH style, e.g.\n"
                        "  \"GTP_cyclohydroI and PTPS and (QueE or QueC) and not(dpdA1 or bTGT)\"\n"
                        "cds(...) is the same-gene scope: true when ONE gene satisfies everything inside, e.g.\n"
                        "  \"(LanB_N or LanB_C) and cds(LANC_like and not Pkinase) and not YcaO\"\n"
                        "(a LanC gene with no kinase hit; a plain 'not Pkinase' would look at the whole window).\n"
                        "Rule mode only: give the query files with -q. Quote names containing spaces or parentheses.")
    c.add_argument("-ro", type=str, nargs="+", metavar="", required=False, dest="ro",
                   help="Rule mode only: optional queries (names as in -rule), space or comma separated, e.g.  -ro d e   or   -ro d,e\n"
                        "They are searched and scored (GFS) and drawn as optional, but never define or join windows.\n"
                        "Queries named neither in -rule nor here are ignored.")
    c.add_argument("-he", type=float, default=1e-5, metavar="",
                   help="Domain E-value threshold for custom HMMs. (Default: 1e-5)")

    dd = p.add_argument_group("Deduplication Options")
    dd.add_argument("--dedup-batch", type=int, default=8, metavar="", dest="dedup_batch",
                    help="Focal windows aligned per DIAMOND call (same results, fewer calls). 1 = one window per call.\n"
                         "(Default: 8)")
    dd.add_argument("--dedup-exact", action="store_true", dest="dedup_exact",
                    help="Collapse windows with identical protein sequences before aligning anything. Same unique windows;\n"
                         "the per-focal score tables no longer list the collapsed windows (see unq_comp.tsv).")
    dd.add_argument("--dedup-method", choices=["iterative", "all-vs-all"], default="iterative", metavar="", dest="dedup_method",
                    help="iterative (default): rounds of focal windows against a shrinking database.\n"
                         "all-vs-all: one DIAMOND run over all windows, then the rounds run in memory. Fewest DIAMOND calls;\n"
                         "best when most windows are different (needs memory for the distinct alignment pairs).")

    o = p.add_argument_group("Output Options")
    o.add_argument("-o", type=str, metavar="", required=True, help="Directory to save GATOR-GC results.")
    o.add_argument("-cp", "--conservation-plot", choices=["weighted", "unique"], default="weighted", metavar="",
                   dest="conservation_plot",
                   help="Conservation shown in the conservation AND neighborhood figures. weighted (default): share of ALL\n"
                        "windows that carry the gene (each unique window counts once per window it represents). unique: share\n"
                        "of the unique windows. Both are always written to gator_conservation_tables.")
    o.add_argument("-nc", action="store_true", help="Disable creation of GATOR conservation figures.")
    o.add_argument("-nn", action="store_true", help="Disable creation of GATOR neighborhoods figures.")
    o.add_argument("--max-neighbors", type=int, default=0, metavar="", dest="max_neighbors",
                   help="Neighborhood figures: draw the focal window plus its N best-scoring neighbors (default: 0 = all).\n"
                        "The score tables always list every window.")
    o.add_argument("--no-network", action="store_true", dest="no_network",
                   help="Do not build the similarity network (gator_network/: families, Cytoscape/Gephi files, network.html).")
    o.add_argument("--network-cutoffs", type=float, nargs="+", default=[0.3, 0.5, 0.7], metavar="", dest="network_cutoffs",
                   help="Network family cutoffs: windows group while their average Gator focal score is at least the cutoff\n"
                        "(default: 0.3 0.5 0.7). Redo the network with other settings: gator-gc-network <results>.")
    o.add_argument("--network-max-pairs", type=int, default=50_000_000, metavar="", dest="network_max_pairs",
                   help="Pairs of windows the network keeps in memory (default 50,000,000; 100-150 bytes each at the peak,\n"
                        "so about 5-8 GB). Beyond it, the log says which families are approximate. See docs/network.md.")
    o.add_argument("--network-metadata", default=None, metavar="", dest="network_metadata",
                   help="Table (TSV/CSV with header; first column = genome file or window name) to annotate and colour the\n"
                        "network, e.g. taxonomy or source. See docs/network.md.")
    o.add_argument("--max-heatmap", type=int, default=4000, metavar="", dest="max_heatmap",
                   help="Skip the clustered heatmap when there are more unique windows than this (default: 4000). The\n"
                        "interactive clustermap_gfs.html is made up to this size, the static SVG up to 300 windows.")
    o.add_argument("-n", "--dry-run", action="store_true", dest="n",
                   help="Dry run: load the queries, resolve the rule and roles, run the overlap check, write the log and\n"
                        "run_parameters.txt, then stop before the genome search.")
    o.add_argument("-wgbff", choices=["unique", "all"], default=None, metavar="{unique,all}", dest="wgbff",
                   help="Write window GenBank files (windows_genbanks/window_N--<genome>.gbff): 'unique' for the unique\n"
                        "windows after deduplication, 'all' for every window. Default: none (each needs its contig parsed\n"
                        "from the genome file, hours on big runs). Written last; on a finished --resume run, adding or\n"
                        "changing -wgbff writes only these files. gator_hits.tsv is always written.")
    o.add_argument("-ng", action="store_true",
                   help="No window GenBank files: now the default (kept so older commands still work).")
    o.add_argument("--resume", action="store_true",
                   help="Checkpoint after each long stage (genome search, HMM search, windows, deduplication). If the run stops,\n"
                        "repeat the SAME command with --resume (same -o) and it continues from the last checkpoint. The saved search is kept after a\n"
                        "successful run: repeat the command with --resume and a different -rule (naming the same or fewer queries), -rd, -we, dedup or\n"
                        "figure options to skip the searches. Other changes (query files, thresholds, database) need a new -o.")
    o.add_argument("--score-tables", action="store_true", dest="score_tables",
                   help="Also write the per-focal tables: gator_scores/ (each gene's weighted contribution to every window's\n"
                        "focal score) and presence_absence/ (gene x window, 1/0), plus deduplication_data/deduplication_gfs.csv.\n"
                        "Off by default: concatenated_scores/concatenated_gfs.csv and deduplication_data/unq_comp.tsv are always\n"
                        "written. One file per unique window each, so they add up on big runs.")
    o.add_argument("--force", action="store_true",
                   help="With --resume: redo the score tables and figures even when the finished run used exactly the same options\n"
                        "(otherwise 'nothing to do' is reported and the saved results are left alone).")
    o.add_argument("--keep-tmp", action="store_true", dest="keep_tmp",
                   help="Keep the <output>/tmp working directory (intermediate FASTA/DIAMOND files) for debugging.")

    p.add_argument("-v", action="store_true", default=False, help="Enable verbose (DEBUG) output. (Default: False)")
    return p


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
    if args.rule and not args.q:
        parser.error("-rule needs the query files under -q, e.g.  -q all.faa pf.hmm -rule \"a and (b or c)\"")
    if args.ro and not args.rule:
        parser.error("-ro (optional queries) is used together with -q and -rule; without a rule use -op")
    if args.ng and args.wgbff:
        parser.error("-ng (no GenBank files) and -wgbff (write them) contradict each other: use one")
    if args.ro:
        args.ro = [n for tok in args.ro for n in tok.split(",") if n]
    if args.q and not args.rule:
        parser.error("-q is used together with -rule; without a rule use -rq (required) and -op (optional)")
    if not (args.q or args.rq):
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
