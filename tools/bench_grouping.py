#!/usr/bin/env python3
"""How long does grouping identical proteins take at a given size? Synthetic fingerprints, no genomes needed.

    python tools/bench_grouping.py -n 300000000 --tmpdir /mnt/samsung_8tb_2/bench -w 44

Runs pre-gator-gc's own code on ``-n`` synthetic proteins (``--copies`` of them copies of earlier ones):
  record   fingerprints appended to the hash-split files, one protein at a time (what the single writer pays while indexing)
  group    each file grouped in memory on -w processes, then copies and group sizes loaded into SQLite in id order
``--compare-sqlite`` also runs the previous method (one SQLite GROUP BY) and checks that both find the same groups; it is
about 15x slower. Disk: about 60 bytes per protein in --tmpdir, deleted at the end.
"""
import argparse
import os
import sqlite3
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from gator_gc.data.gatordb import GatorDB  # noqa: E402
from gator_gc.data.protein_groups import FingerprintFiles  # noqa: E402

CHUNK = 5_000_000
M = np.uint64(0xFFFFFFFFFFFFFFFF)


def mix(x):
    """splitmix64: a fast, well-spread 64-bit hash (stands in for the blake2b fingerprint)."""
    x = (x + np.uint64(0x9E3779B97F4A7C15)) & M
    x = ((x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)) & M
    x = ((x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)) & M
    return x ^ (x >> np.uint64(31))


def chunks(n, copies, seed=7):
    """(ids, 16-byte fingerprints as bytes, lengths) in id order; the first n*(1-copies) ids are distinct."""
    distinct = max(1, int(n * (1 - copies)))
    rng = np.random.default_rng(seed)
    for lo in range(1, n + 1, CHUNK):
        ids = np.arange(lo, min(lo + CHUNK, n + 1), dtype=np.int64)
        group = np.where(ids <= distinct, ids, rng.integers(1, distinct + 1, size=len(ids))).astype(np.uint64)
        with np.errstate(over="ignore"):
            fp = np.empty((len(ids), 2), dtype=">u8")
            fp[:, 0], fp[:, 1] = mix(group), mix(group ^ np.uint64(0x5DEECE66D))
        raw = fp.tobytes()
        yield ids.tolist(), [raw[i:i + 16] for i in range(0, len(raw), 16)], (100 + group % np.uint64(500)).astype(int).tolist()


def summary(con):
    n, s_id, s_rep = con.execute("SELECT COUNT(*), TOTAL(id), TOTAL(rep) FROM dup").fetchone()
    g, s_c = con.execute("SELECT COUNT(*), TOTAL(copies) FROM rep_copies").fetchone()
    return int(n), int(s_id), int(s_rep), int(g), int(s_c)


def run_now(n, copies, tmpdir, workers):
    path = os.path.join(tmpdir, "now.gatordb")
    for p in (path, path + "-journal"):
        if os.path.exists(p):
            os.remove(p)
    db = GatorDB(path, create=True)
    db.con.execute("INSERT INTO cds VALUES (?, 0, 0, 0, 1, '', '', NULL)", (n,))      # the highest id, as after indexing
    files = FingerprintFiles(os.path.join(tmpdir, "now.fingerprints"), fresh=True)
    record = 0.0
    for ids, fps, lens in chunks(n, copies):
        t0 = time.perf_counter()
        for i, fp, ln in zip(ids, fps, lens):
            files.add(i, fp, ln)
        record += time.perf_counter() - t0
    t0 = time.perf_counter()
    files.flush()
    record += time.perf_counter() - t0
    t0 = time.perf_counter()
    n_dup, _ = db.deduplicate(files, workers)
    db.commit()
    grouping = time.perf_counter() - t0
    files.remove()
    result = summary(db.con)
    db.con.close()
    os.remove(path)
    return record, grouping, n_dup, result


def run_sqlite(n, copies, tmpdir):
    """The previous method, for comparison: a fingerprint table and one GROUP BY."""
    path = os.path.join(tmpdir, "sqlite.gatordb")
    if os.path.exists(path):
        os.remove(path)
    con = sqlite3.connect(path)
    for pragma in ("page_size=65536", "journal_mode=OFF", "synchronous=OFF", "cache_size=-262144", "temp_store=FILE"):
        con.execute(f"PRAGMA {pragma}")
    con.execute("CREATE TABLE fp_tmp(id INTEGER PRIMARY KEY, fp BLOB NOT NULL, len INTEGER NOT NULL)")
    t0 = time.perf_counter()
    for ids, fps, lens in chunks(n, copies):
        con.executemany("INSERT INTO fp_tmp VALUES (?,?,?)", zip(ids, fps, lens))
    con.commit()
    record = time.perf_counter() - t0
    t0 = time.perf_counter()
    con.execute("CREATE TABLE _grp AS SELECT fp, MIN(id) AS rep, COUNT(*) AS n FROM fp_tmp GROUP BY fp HAVING COUNT(*) > 1")
    con.execute("CREATE INDEX _grp_fp ON _grp(fp)")
    con.execute("CREATE TABLE dup(id INTEGER PRIMARY KEY, rep INTEGER NOT NULL)")
    con.execute("CREATE TABLE rep_copies(rep INTEGER PRIMARY KEY, copies INTEGER NOT NULL)")
    con.execute("INSERT INTO dup SELECT f.id, g.rep FROM fp_tmp f JOIN _grp g ON g.fp = f.fp WHERE f.id != g.rep ORDER BY f.id")
    con.execute("INSERT INTO rep_copies SELECT rep, n FROM _grp ORDER BY rep")
    con.execute("CREATE INDEX dup_rep ON dup(rep)")
    con.commit()
    grouping = time.perf_counter() - t0
    result = summary(con)
    con.close()
    os.remove(path)
    return record, grouping, result


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-n", type=int, default=100_000_000, help="number of proteins (default 100M)")
    ap.add_argument("--copies", type=float, default=0.36, help="share of copies (default 0.36, as in your test)")
    ap.add_argument("--tmpdir", default=".")
    ap.add_argument("-w", "--workers", type=int, default=os.cpu_count())
    ap.add_argument("--compare-sqlite", action="store_true", help="also run the previous method (slow) and compare the groups")
    a = ap.parse_args()
    os.makedirs(a.tmpdir, exist_ok=True)
    print(f"{a.n:,} proteins, {a.copies:.0%} copies", flush=True)
    rec, grp, n_dup, now = run_now(a.n, a.copies, a.tmpdir, a.workers)
    print(f"  pre-gator-gc ({a.workers} processes): record {rec:8.1f} s   group + load {grp:8.1f} s   total {rec + grp:8.1f} s", flush=True)
    print(f"  copies found: {n_dup:,} in {now[3]:,} groups", flush=True)
    if a.compare_sqlite:
        rec, grp, old = run_sqlite(a.n, a.copies, a.tmpdir)
        print(f"  previous (SQLite GROUP BY):   record {rec:8.1f} s   group + load {grp:8.1f} s   total {rec + grp:8.1f} s")
        print("  same groups: " + ("YES" if old == now else f"NO {old} vs {now}"))
        return 0 if old == now else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
