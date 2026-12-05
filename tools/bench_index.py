#!/usr/bin/env python3
"""How fast can pre-gator-gc store proteins? Replays the storing step of a finished .gatordb into new databases.

    python tools/bench_index.py db_dedup/db_dedup.gatordb --tmpdir /mnt/samsung_8tb_2/bench

Indexing has many parser processes but ONE writer (SQLite allows one), so the writer often limits a build. This copies the
genomes, contigs and proteins of an existing database into fresh databases with different settings and times only the
writing (the data is read into memory first; fingerprints are precomputed, as the parser processes do in a real build):

  page size 4 KB (now) / 16 KB / 64 KB, normal build vs --resume build (durable commits), with and without fingerprints,
  then the grouping of identical proteins and the final indexes.

Use --tmpdir on the disk where you build databases (it needs about 2x the size of the source database). Files are deleted.
"""
import argparse
import os
import sqlite3
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from gator_gc.data.gatordb import _SCHEMA, GatorDB, fingerprint  # noqa: E402
from gator_gc.data.protein_groups import FingerprintFiles  # noqa: E402


def load(source):
    con = sqlite3.connect(f"file:{os.path.abspath(source)}?mode=ro", uri=True)
    genomes = []
    contigs = {}
    for cid, gid, name, length, off, nb in con.execute("SELECT id, genome_id, name, length, byte_offset, nbytes FROM contig ORDER BY id"):
        contigs.setdefault(gid, []).append([cid, name, length, off, nb, []])
    by_id = {c[0]: c for cs in contigs.values() for c in cs}
    for row in con.execute("SELECT contig_id, start_pos, end_pos, strand, locus, product, translation FROM cds ORDER BY id"):
        by_id[row[0]][5].append(row[1:])
    for gid, name, path, size in con.execute("SELECT id, name, path, size FROM genome ORDER BY id"):
        genomes.append((name, path, size, contigs.get(gid, [])))
    con.close()
    return genomes


def make_db(path, page, durable):
    db = GatorDB.__new__(GatorDB)
    db.path, db._next_id, db._single_tx, db._dup = path, 1, False, False
    db.con = sqlite3.connect(path)
    db.con.execute(f"PRAGMA page_size={page}")
    if durable:
        db._durable_pragmas()
    else:
        db.con.execute("PRAGMA journal_mode=OFF")
        db.con.execute("PRAGMA synchronous=OFF")
    db.con.execute("PRAGMA temp_store=MEMORY")
    db.con.execute("PRAGMA cache_size=-262144")
    db.con.executescript(_SCHEMA)
    return db


def run(genomes, fps, path, page, durable, with_fp, batch):
    if os.path.exists(path):
        os.remove(path)
    db = make_db(path, page, durable)
    files = FingerprintFiles(path + ".fingerprints", fresh=True) if with_fp else None
    t0 = time.perf_counter()
    k = 0
    for gi, (name, gpath, size, contigs) in enumerate(genomes):
        gid = db.add_genome(name, gpath, size)
        for ci, (_, cname, length, off, nb, cds) in enumerate(contigs):
            cid = db.add_contig(gid, cname, length, off, nb)
            ids = db.add_cds(cid, cds)
            if files is not None:
                for i, (f, n) in zip(ids, fps[gi][ci]):
                    if f is not None:
                        files.add(i, f, n)
        k += 1
        if k >= batch:
            db.commit()
            k = 0
    db.commit()
    t_store = time.perf_counter() - t0
    t0 = time.perf_counter()
    if files is not None:
        db.deduplicate(files, workers=os.cpu_count() or 1)
        db.commit()
        files.remove()
    t_group = time.perf_counter() - t0
    t0 = time.perf_counter()
    db.finalize()
    t_final = time.perf_counter() - t0
    size = os.path.getsize(path) / 1e6
    os.remove(path)
    return t_store, t_group, t_final, size


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gatordb", help="a finished .gatordb to copy (for example the 1,000-genome test)")
    ap.add_argument("--tmpdir", default=".", help="where the test databases are written")
    ap.add_argument("-b", type=int, default=1000, help="genomes per commit (pre-gator-gc -b; default 1000)")
    ap.add_argument("--pages", type=int, nargs="+", default=[4096, 16384, 65536])
    a = ap.parse_args()
    os.makedirs(a.tmpdir, exist_ok=True)
    t0 = time.perf_counter()
    genomes = load(a.gatordb)
    n_cds = sum(len(c[5]) for g in genomes for c in g[3])
    print(f"read {len(genomes)} genomes, {n_cds} CDS into memory in {time.perf_counter() - t0:.1f} s", flush=True)
    fps = [[[(fingerprint(r[5]), len(r[5])) if r[5] else (None, 0) for r in c[5]] for c in g[3]] for g in genomes]
    path = os.path.join(a.tmpdir, "bench_index.gatordb")
    print(f"{'build':10s} {'page':>6s} {'fingerprints':>12s} {'store s':>8s} {'group s':>8s} {'indexes s':>9s} {'MB':>7s}", flush=True)
    cases = [(False, p, True) for p in a.pages] + [(True, p, True) for p in a.pages] + [(False, a.pages[0], False)]
    for durable, page, with_fp in cases:
        st, gr, fi, mb = run(genomes, fps, path, page, durable, with_fp, a.b)
        print(f"{'--resume' if durable else 'normal':10s} {page:>6d} {'yes' if with_fp else 'no':>12s} {st:8.1f} {gr:8.1f} {fi:9.1f} {mb:7.0f}",
              flush=True)
    print("store = the single writer during indexing; group = finding identical proteins; indexes = the final step")
    return 0


if __name__ == "__main__":
    sys.exit(main())
