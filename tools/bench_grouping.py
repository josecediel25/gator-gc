#!/usr/bin/env python3
"""How does grouping identical proteins scale? Synthetic fingerprints, no genomes needed.

    python tools/bench_grouping.py -n 200000000 --tmpdir /mnt/samsung_8tb_2/bench -w 44

Makes ``-n`` protein fingerprints (``--copies`` of them copies of earlier proteins) and groups them twice:

  sqlite     what pre-gator-gc does now: a fingerprint table, then one SQLite GROUP BY (with and without SQLite's sorter
             threads, see --sqlite-threads)
  split      the alternative: fingerprints appended to 256 files by their first byte, each file grouped in memory with
             numpy on -w processes, the copies loaded into SQLite in id order

Both must find the same groups (checked). Times are printed per phase. Run it at two or three sizes (e.g. 100M, 300M,
1B) to see how each method grows. Note: while the data fits in RAM the operating system caches it, so a test smaller
than your memory cannot show the slowdown of random disk reads that a 7-billion-protein build would hit.
Disk: about 60 bytes per protein in --tmpdir; deleted at the end.
"""
import argparse
import os
import shutil
import sqlite3
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

CHUNK = 5_000_000
REC = np.dtype([("hi", "<u8"), ("lo", "<u8"), ("id", "<i8"), ("len", "<i4")])
M = np.uint64(0xFFFFFFFFFFFFFFFF)


def mix(x):
    """splitmix64: a fast, well-spread 64-bit hash (stands in for the blake2b fingerprint)."""
    x = (x + np.uint64(0x9E3779B97F4A7C15)) & M
    x = ((x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)) & M
    x = ((x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)) & M
    return x ^ (x >> np.uint64(31))


def chunks(n, copies, seed=7):
    """(ids, fp_hi, fp_lo, length) in id order; the first n*(1-copies) ids are distinct, the rest copy a random earlier one."""
    distinct = max(1, int(n * (1 - copies)))
    rng = np.random.default_rng(seed)
    for lo in range(1, n + 1, CHUNK):
        ids = np.arange(lo, min(lo + CHUNK, n + 1), dtype=np.int64)
        group = np.where(ids <= distinct, ids, rng.integers(1, distinct + 1, size=len(ids))).astype(np.uint64)
        with np.errstate(over="ignore"):
            yield ids, mix(group), mix(group ^ np.uint64(0x5DEECE66D)), (100 + group % np.uint64(500)).astype(np.int32)


def summary(con):
    n, s_id, s_rep = con.execute("SELECT COUNT(*), TOTAL(id), TOTAL(rep) FROM dup").fetchone()
    g, s_c = con.execute("SELECT COUNT(*), TOTAL(copies) FROM rep_copies").fetchone()
    return int(n), int(s_id), int(s_rep), int(g), int(s_c)


def new_db(path):
    if os.path.exists(path):
        os.remove(path)
    con = sqlite3.connect(path)
    con.execute("PRAGMA page_size=65536")
    con.execute("PRAGMA journal_mode=OFF")
    con.execute("PRAGMA synchronous=OFF")
    con.execute("PRAGMA cache_size=-262144")
    con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    return con


# ---------------------------------------------------------------------------------------------------- current method
def run_sqlite(n, copies, tmpdir, threads):
    from gator_gc.data.gatordb import GatorDB
    path = os.path.join(tmpdir, "sqlite.gatordb")
    con = new_db(path)
    db = GatorDB.__new__(GatorDB)
    db.path, db.con, db._next_id, db._single_tx, db._dup = path, con, 1, False, False
    db.start_fingerprints()
    t0 = time.perf_counter()
    for ids, hi, lo, ln in chunks(n, copies):
        fp = np.empty((len(ids), 2), dtype=">u8")
        fp[:, 0], fp[:, 1] = hi, lo
        raw = fp.tobytes()
        db.add_fingerprints(zip(ids.tolist(), (raw[i:i + 16] for i in range(0, len(raw), 16)), ln.tolist()))
    con.commit()
    t_write = time.perf_counter() - t0
    spill = db._spill_to_disk

    def spill_with_threads():
        spill()
        con.execute(f"PRAGMA threads={threads}")
    db._spill_to_disk = spill_with_threads
    t0 = time.perf_counter()
    db.deduplicate()
    con.commit()
    t_group = time.perf_counter() - t0
    result = summary(con)
    con.close()
    os.remove(path)
    return t_write, t_group, result


# ---------------------------------------------------------------------------------------------------- split method
def group_part(args):
    """One fingerprint file: sort in memory, return (copy ids, their representative) and (representative, group size)."""
    path, = args
    a = np.fromfile(path, dtype=REC)
    os.remove(path)
    if len(a) == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64), np.empty(0, np.int64), np.empty(0, np.int64)
    a = a[np.lexsort((a["id"], a["lo"], a["hi"]))]
    new = np.empty(len(a), bool)
    new[0] = True
    new[1:] = (a["hi"][1:] != a["hi"][:-1]) | (a["lo"][1:] != a["lo"][:-1])
    start = np.maximum.accumulate(np.where(new, np.arange(len(a)), 0))
    rep = a["id"][start]
    copy = ~new
    sizes = np.diff(np.append(np.flatnonzero(new), len(a)))
    reps = a["id"][new]
    keep = sizes > 1
    return a["id"][copy], rep[copy], reps[keep], sizes[keep]


def run_split(n, copies, tmpdir, workers, parts=256, buckets=64):
    d = os.path.join(tmpdir, "split")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    t0 = time.perf_counter()
    files = [open(os.path.join(d, f"fp{p:03d}.bin"), "wb") for p in range(parts)]
    for ids, hi, lo, ln in chunks(n, copies):
        rec = np.empty(len(ids), dtype=REC)
        rec["hi"], rec["lo"], rec["id"], rec["len"] = hi, lo, ids, ln
        part = (hi >> np.uint64(56)).astype(np.int64) % parts
        order = np.argsort(part, kind="stable")
        rec, part = rec[order], part[order]
        cuts = np.searchsorted(part, np.arange(parts + 1))
        for p in range(parts):
            if cuts[p + 1] > cuts[p]:
                rec[cuts[p]:cuts[p + 1]].tofile(files[p])
    for f in files:
        f.close()
    t_write = time.perf_counter() - t0

    t0 = time.perf_counter()
    span = n // buckets + 1
    dup_files = [open(os.path.join(d, f"dup{b:03d}.bin"), "wb") for b in range(buckets)]
    rep_files = [open(os.path.join(d, f"rep{b:03d}.bin"), "wb") for b in range(buckets)]
    with Pool(workers) as pool:
        for cid, crep, reps, sizes in pool.imap_unordered(group_part, [(os.path.join(d, f"fp{p:03d}.bin"),) for p in range(parts)]):
            for arr_a, arr_b, out in ((cid, crep, dup_files), (reps, sizes, rep_files)):
                pairs = np.stack([arr_a, arr_b], axis=1)
                b = pairs[:, 0] // span
                order = np.argsort(b, kind="stable")
                pairs, b = pairs[order], b[order]
                cuts = np.searchsorted(b, np.arange(buckets + 1))
                for k in range(buckets):
                    if cuts[k + 1] > cuts[k]:
                        pairs[cuts[k]:cuts[k + 1]].tofile(out[k])
    for f in dup_files + rep_files:
        f.close()
    t_group = time.perf_counter() - t0

    t0 = time.perf_counter()
    path = os.path.join(tmpdir, "split.gatordb")
    con = new_db(path)
    con.execute("CREATE TABLE dup(id INTEGER PRIMARY KEY, rep INTEGER NOT NULL)")
    con.execute("CREATE TABLE rep_copies(rep INTEGER PRIMARY KEY, copies INTEGER NOT NULL)")
    for name, table in (("dup", "dup"), ("rep", "rep_copies")):
        for k in range(buckets):
            f = os.path.join(d, f"{name}{k:03d}.bin")
            pairs = np.fromfile(f, dtype=np.int64).reshape(-1, 2)
            os.remove(f)
            pairs = pairs[np.argsort(pairs[:, 0], kind="stable")]
            con.executemany(f"INSERT INTO {table} VALUES (?,?)", pairs.tolist())
    con.execute("CREATE INDEX dup_rep ON dup(rep)")
    con.commit()
    t_load = time.perf_counter() - t0
    result = summary(con)
    con.close()
    os.remove(path)
    shutil.rmtree(d, ignore_errors=True)
    return t_write, t_group, t_load, result


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-n", type=int, default=100_000_000, help="number of proteins (default 100M)")
    ap.add_argument("--copies", type=float, default=0.36, help="share of copies (default 0.36, as in your test)")
    ap.add_argument("--tmpdir", default=".")
    ap.add_argument("-w", "--workers", type=int, default=os.cpu_count())
    ap.add_argument("--sqlite-threads", type=int, nargs="+", default=[0, 8], help="SQLite sorter threads to try (0 = as before)")
    ap.add_argument("--skip-sqlite", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.tmpdir, exist_ok=True)
    print(f"{a.n:,} proteins, {a.copies:.0%} copies", flush=True)
    results = {}
    if not a.skip_sqlite:
        for th in a.sqlite_threads:
            w, g, r = run_sqlite(a.n, a.copies, a.tmpdir, th)
            results[f"sqlite threads={th}"] = r
            print(f"  sqlite (sorter threads {th}): write {w:8.1f} s   group {g:8.1f} s   total {w + g:8.1f} s", flush=True)
    w, g, ld, r = run_split(a.n, a.copies, a.tmpdir, a.workers)
    results["split"] = r
    print(f"  split  ({a.workers} processes):  write {w:8.1f} s   group {g:8.1f} s   load {ld:8.1f} s   total {w + g + ld:8.1f} s")
    print(f"  copies found: {r[0]:,} in {r[3]:,} groups")
    same = len(set(results.values())) == 1
    print("  same groups with every method: " + ("YES" if same else f"NO {results}"))
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())
