"""pre-gator-gc command line."""
from __future__ import annotations

import argparse
import logging
import multiprocessing
import shlex
import sys
from typing import List, Optional

from . import __version__
from .core.doctor import DoctorAction
from .core.config import DESCRIPTION
from .core.exceptions import GatorError
from .core.log import Stopwatch, run_logged, setup_logging
from .workflow.pre_pipeline import PreConfig, PreGatorPipeline


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog='pre-gator-gc',
        description=DESCRIPTION, formatter_class=argparse.RawTextHelpFormatter,
        usage="pre-gator-gc -g GENOMES [GENOMES ...] -o OUT_DIR [--update] [options]\n       pre-gator-gc -o OUT_DIR --merge-shards")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    p.add_argument("--doctor", action=DoctorAction, nargs=0,
                   help="Check the installation (Python, packages, DIAMOND, bundled HMMs) and exit.")
    i = p.add_argument_group("Input Options")
    i.add_argument("-g", type=str, nargs="+", metavar="", default=[],
                   help="Directories containing GenBank files (*.gbff/*.gbk/*.gb, optionally compressed as .gz or .xz; "
                        "read on the fly, never decompressed to disk). Several may be given; "
                        "directories can be specified with or without wildcards.")
    i.add_argument("-b", type=int, metavar="", default=0,
                   help="Genome files between commits to the database (default: 1000). A stop loses at most this many "
                        "genomes of work; memory does not depend on it.")
    h = p.add_argument_group("HMM Options")
    h.add_argument("-e", type=float, default=1e-4, metavar="", help="E-value threshold for the modular-domain search (default: 1e-4).")
    h.add_argument("-t", type=int, default=multiprocessing.cpu_count(), metavar="",
                   help="CPU threads for parsing genomes and searching (default: all available).")
    o = p.add_argument_group("Output Options")
    o.add_argument("-o", type=str, metavar="", required=True,
                   help="Directory for the gator databases (<name>.dmnd and <name>.gatordb).")
    o.add_argument("--keep-faa", action="store_true", dest="keep_faa",
                   help="Write and keep the protein FASTA. Default: no FASTA is written; the proteins are streamed from the\n"
                        ".gatordb into the NRPS/PKS search and piped into diamond makedb.")
    o.add_argument("--skip-compound", action="store_true", dest="skip_compound",
                   help="Leave spliced (join) CDS out of the protein database, as pre-gator-gc 1.0 did. "
                        "Default: include them when they have a /translation (eukaryotes).")
    o.add_argument("--no-protein-dedup", action="store_false", dest="dedup",
                   help="Search every protein. Default: identical protein sequences are found while indexing and only one of\n"
                        "each is searched (NRPS/PKS, custom HMMs, DIAMOND); the others get the same hits. Same results, less work.")
    o.add_argument("--resume", action="store_true",
                   help="Make a long build restartable: every batch of genomes is committed to the database durably. If the run\n"
                        "stops, repeat the SAME command with --resume and it continues with the genomes not yet indexed.\n"
                        "(Slightly slower than a normal build; the protein FASTA is then streamed from the database at the end.)")
    u = p.add_argument_group("Incremental updates")
    u.add_argument("--update", action="store_true",
                   help="Add the genomes in -g to the existing database in -o without rebuilding it. Their proteins go into a small\n"
                        "delta DIAMOND database (<name>.deltaNNN.dmnd); the .gatordb is extended in one transaction (all or nothing).\n"
                        "Genomes already in the database are skipped. gator-gc searches the main and delta databases together.")
    u.add_argument("--merge-shards", action="store_true", dest="merge_shards",
                   help="Fold all delta databases back into the main .dmnd (alone: pre-gator-gc -o OUT --merge-shards; or with --update).\n"
                        "Worth doing now and then: each delta shard adds one DIAMOND run per search.")
    p.add_argument("-v", action="store_true", default=False, help="Enable verbose (DEBUG) output.")
    return p


def main(argv: Optional[List[str]] = None) -> int:
    return run_logged(lambda: _main(argv), 'pre-gator-gc', 'If the build was started with --resume, repeat the same command to continue.')


def _main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    a = parser.parse_args(argv)
    if not a.g and not a.merge_shards:
        parser.error("-g is required (except with --merge-shards)")
    if a.update and not a.g:
        parser.error("--update needs -g with the new genomes")
    setup_logging(a.v)
    print(DESCRIPTION)
    clock = Stopwatch()
    cfg = PreConfig(genomes=a.g, output_dir=a.o, batch_size=a.b, evalue=a.e, threads=a.t,
                    keep_faa=a.keep_faa, skip_compound=a.skip_compound, dedup=a.dedup, update=a.update, resume=a.resume, merge_shards=a.merge_shards, verbose=a.v,
                    command_line=shlex.join(["pre-gator-gc"] + (list(argv) if argv is not None else sys.argv[1:])))
    try:
        PreGatorPipeline(cfg).run()
    except GatorError as e:
        logging.getLogger("gator_gc").error("%s", e)
        return 1
    except FileExistsError as e:            # the output folder is there from an earlier build
        logging.getLogger("gator_gc").error("%s. Delete it, choose another -o, or add --resume to continue a build "
                                            "that was started with --resume.", e)
        return 1
    except OSError as e:                    # read-only file system, disk full, I/O error, ...
        logging.getLogger("gator_gc").error("File system error: %s. %s", e, "Fix the disk, then repeat the same command (with --resume if the build was started with it).")
        return 1
    logging.getLogger("gator_gc").info("Execution time: %s", clock.report())
    return 0


if __name__ == "__main__":
    sys.exit(main())
