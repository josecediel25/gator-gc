#!/usr/bin/env python3
"""Where does the pyhmmer search lose time? Times, on a real .gatordb, how blocks are read, parsed and searched.

    python tools/bench_parse.py gatordb2/gatordb2.gatordb --threads 1 8 32 --tmpdir /dev/shm

For every thread count it runs the same blocks (about 16 M residues each, ids taken from the start of the database) with
  parse=bytesio   FASTA text -> pyhmmer SequenceFile(BytesIO)   (what gator-gc 2.0 does now)
  parse=tmpfile   the same text written to a temporary file and parsed from its path (C code only)
  parse=textseq   one TextSequence(...).digitize() per protein  (the previous way)
and prints seconds of wall time per block set. With --search it also times the HMM search of one block with one thread:
raw pyhmmer.hmmsearch, and gator-gc's own _search_block (raw search plus its Python statistics).
A developer tool: it only reads the database and writes nothing but temporary files.
"""
from __future__ import annotations

import argparse
import io
import os
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gatordb")
    ap.add_argument("--threads", type=int, nargs="+", default=[1, 8, 32])
    ap.add_argument("--blocks-per-thread", type=int, default=3)
    ap.add_argument("--residues", type=int, default=16_000_000, help="residues per block (16000000)")
    ap.add_argument("--tmpdir", default=None, help="where the tmpfile method writes (default: the system temp dir; /dev/shm is RAM)")
    ap.add_argument("--search", action="store_true", help="also time the search of one block (one thread)")
    ap.add_argument("--dump-block", metavar="FASTA", help="write the first block here, to time `hmmsearch --cpu 1` on the same proteins")
    a = ap.parse_args()
    try:
        from pyhmmer.easel import Alphabet, DigitalSequenceBlock, SequenceFile, TextSequence
    except ImportError:
        sys.exit("pyhmmer is not installed in this environment")
    from gator_gc.data.gatordb import GatorDB

    db = GatorDB(a.gatordb)
    total, residues = db.protein_count(), db.residue_count() or db.protein_count() * 350
    step = max(1, int(a.residues / max(residues / max(total, 1), 1.0)))
    ranges = list(db.protein_id_ranges(0, step))
    abc = Alphabet.amino()
    turns = {k: threading.BoundedSemaphore(k) for k in (1, 2, 4)}

    def parse_bytesio(text: bytes, n: int):
        with SequenceFile(io.BytesIO(text), format="fasta", digital=True, alphabet=abc) as sf:
            return sf.read_block(sequences=n)

    def parse_tmpfile(text: bytes, n: int):
        fd, path = tempfile.mkstemp(suffix=".faa", dir=a.tmpdir)
        try:
            with os.fdopen(fd, "wb") as fh:
                fh.write(text)
            with SequenceFile(path, format="fasta", digital=True, alphabet=abc) as sf:
                return sf.read_block(sequences=n)
        finally:
            os.unlink(path)

    def parse_textseq(text: bytes, n: int):
        lines = text.decode().split("\n")
        seqs = [TextSequence(name=lines[i][1:].encode(), sequence=lines[i + 1]).digitize(abc) for i in range(0, 2 * n, 2)]
        return DigitalSequenceBlock(abc, seqs)

    def parse_none(text: bytes, n: int):
        return [None] * n                                   # no parsing: how long does reading alone take?

    methods = {"readonly": parse_none, "bytesio": parse_bytesio, "tmpfile": parse_tmpfile, "textseq": parse_textseq,
               "bytesio+1": parse_bytesio, "bytesio+2": parse_bytesio, "bytesio+4": parse_bytesio}
    print(f"{total} proteins, {residues} residues; blocks of {step} ids (~{a.residues / 1e6:.0f} M residues); {len(ranges)} blocks available")
    print(f"{'threads':>7} {'blocks':>6} " + " ".join(f"{m:>14}" for m in methods) + "   (wall seconds; reading is included, same for all)")
    for t in a.threads:
        use = ranges[: max(1, min(len(ranges), t * a.blocks_per_thread))]
        row = []
        for name, parse in methods.items():
            def one(r, parse=parse, name=name):
                if "+" in name:                             # at most 1, 2 or 4 threads read and parse at the same time
                    with turns[int(name.split("+")[1])]:
                        n, text = db.fasta_chunk(*r)
                        block = parse(text, n)
                else:
                    n, text = db.fasta_chunk(*r)
                    block = parse(text, n)
                if len(block) != n:
                    raise SystemExit(f"{name}: parsed {len(block)} of {n}")
                return n
            t0 = time.perf_counter()
            with ThreadPoolExecutor(t) as pool:
                list(pool.map(one, use))
            row.append(time.perf_counter() - t0)
        print(f"{t:>7} {len(use):>6} " + " ".join(f"{x:>14.2f}" for x in row))

    if a.search:
        import pyhmmer
        from gator_gc.search import hmm_search as hs
        from gator_gc.search.modular import modular_domains_hmmdb

        lib = hs.HmmLibrary()
        lib.add_file(modular_domains_hmmdb(), with_aliases=False)
        hmms = list(lib.hmms.values())
        n, text = db.fasta_chunk(*ranges[0])
        block = parse_tmpfile(text, n)
        t0 = time.perf_counter()
        hits = sum(len(top) for top in pyhmmer.hmmsearch(hmms, block, cpus=1, Z=total))
        raw = time.perf_counter() - t0
        t0 = time.perf_counter()
        hs._search_block(hs._threshold_groups(hmms, 1e-4, "evalue"), block, total)
        ours = time.perf_counter() - t0
        t0 = time.perf_counter()
        hits_e = sum(len(top) for top in pyhmmer.hmmsearch(hmms, block, cpus=1, Z=total, E=1e-4, domE=1e-4))
        strict = time.perf_counter() - t0
        print(f"search of one block ({n} proteins, 1 thread, {len(hmms)} profiles): raw pyhmmer {raw:.2f} s ({hits} hits), "
              f"gator-gc _search_block {ours:.2f} s, raw pyhmmer reporting only E<=1e-4 {strict:.2f} s ({hits_e} hits)")
    if a.dump_block:
        n, text = db.fasta_chunk(*ranges[0])
        with open(a.dump_block, "wb") as fh:
            fh.write(text)
        print(f"wrote {a.dump_block} ({n} proteins). Compare: time hmmsearch --cpu 1 --noali -E 1e-4 --domtblout /dev/null "
              "<modular_domains.hmmdb> " + a.dump_block)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
