"""pyhmmer searches: blocks, E-values, the parallel runner and the hit cache."""
import os
import sys
import tempfile

import numpy as np

from gator_gc.core.config import GatorConfig
from gator_gc.search.hmm_search import HmmHitCache, count_records


def test_hmm_cache_roundtrip_and_counts():
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "x.hmm"); open(f, "w").write("HMMER3/f fake")
        c = HmmHitCache(os.path.join(d, "cache"))
        k1 = c.key("digestA", "evalue", 1e-5, "stamp1")                    # one entry per profile
        assert c.load(k1) is None
        c.save(k1, {"11": (1e-30, 88.5), "2": (2.5e-6, 41.0)}, {"11": ((4, 84, 20.5), (100, 180, 31.25))})
        assert c.load(k1) == ({"11": (1e-30, 88.5), "2": (2.5e-6, 41.0)}, {"11": ((4, 84, 20.5), (100, 180, 31.25))})
        assert c.key("digestA", "tc", 1e-5, "stamp1") != k1 and c.key("digestA", "evalue", 1e-5, "stamp2") != k1
        assert c.key("digestB", "evalue", 1e-5, "stamp1") != k1           # an edited profile is searched again
        c.save(k1, {}); assert c.load(k1) == ({}, {})                      # no hits: cached too
        fa = os.path.join(d, "a.faa"); open(fa, "w").write(">a\nMK\n>b\nMK\n")
        assert count_records(fa) == 2


def test_hmm_search_streams_from_the_database_in_parallel_blocks():
    import threading
    from concurrent.futures import ThreadPoolExecutor
    import gator_gc.search.hmm_search as hm
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "x.gatordb")
        db = GatorDB(path, create=True)
        g = db.add_genome("G", "g.gbk", 1); c = db.add_contig(g, "c1", 100, 0, 10)
        db.add_cds(c, [(1, 9, 1, "t%d" % i, "p", "M" * (10 + i)) for i in range(25)])
        db.add_cds(c, [(1, 9, 1, "e", "p", "")])                                   # no protein: never streamed
        db.finalize(n_cds=25)
        db = GatorDB(path)
        assert db.protein_count() == 25
        assert [i for i, _ in db.iter_proteins()] == list(range(1, 26))
        assert list(db.protein_id_ranges(1, 10)) == [(1, 11), (11, 21), (21, 26)]       # protein ids only (26 has no protein)
        n, text = db.fasta_chunk(1, 4)
        assert n == 3 and text == b">1\n" + b"M" * 10 + b"\n>2\n" + b"M" * 11 + b"\n>3\n" + b"M" * 12 + b"\n"
        assert db.fasta_chunk(26, 27) == (0, b"")                                      # no protein in the range
        assert b"".join(db.fasta_chunks(1, step=7)).count(b">") == 25                 # the DIAMOND pipe sees every protein once
        assert b"".join(db.fasta_chunks(1, step=7)) == b"".join(db.fasta_chunk(lo, lo + 1)[1] for lo in range(1, 27))
        orig_digital, orig_size = hm._digital_block, hm._block_size
        hm._digital_block = lambda text, n: (n, text)                                 # no pyhmmer here: the "block" is what would be parsed
        hm._block_size = lambda residues, cpus: 100                                   # about 5 proteins of ~22 residues per block
        try:
            blocks = list(hm._db_blocks(db, 1, 25, 25 * 22, 2))
            assert len(blocks) > 1 and blocks[0].lo == 1 and blocks[-1].hi == 26 and all(b.text is None for b in blocks)
            got = [mk() for mk in blocks]                                             # (as the worker threads call them)
            assert sum(n for n, _ in got) == 25 and [b.n for b in blocks] == [n for n, _ in got]
            assert b"".join(t for _, t in got) == b"".join(db.fasta_chunks(1))
            with ThreadPoolExecutor(8) as pool:                                       # own read-only connections: safe from any thread
                again = list(pool.map(lambda b: b(), list(hm._db_blocks(db, 1, 25, 25 * 22, 2))))
            assert again == got
        finally:
            hm._digital_block, hm._block_size = orig_digital, orig_size

        # parallel runner: ordered results, several threads used, bounded in-flight work, errors propagate
        orig_search = hm._search_block
        active, peak, lock = [0], [0], threading.Lock()

        def fake(groups, block, total):
            with lock:
                active[0] += 1; peak[0] = max(peak[0], active[0])
            import time; time.sleep(0.01)
            with lock:
                active[0] -= 1
            return [("H", str(block))]
        hm._search_block = fake
        try:
            out = list(hm._search_parallel([], [(lambda i=i: i) for i in range(20)], 99, 4))
            assert out == [("H", str(i)) for i in range(20)] and 1 < peak[0] <= 5
            hm._search_block = lambda groups, block, total: (_ for _ in ()).throw(RuntimeError("boom"))
            try:
                list(hm._search_parallel([], [(lambda: 1)], 1, 2))
            except RuntimeError as e:
                assert "boom" in str(e)
            else:
                raise AssertionError("worker error swallowed")
        finally:
            hm._search_block = orig_search

        # CustomHmmSearch: proteins are streamed from the database; hits are cached in <db_dir>/hmm_cache
        cfg = GatorConfig(db_dir=d, output_dir=os.path.join(d, "out"), threads=2)
        dmnd = os.path.join(d, "x.dmnd"); open(dmnd, "w").write("x")
        hmmf = os.path.join(d, "a.hmm"); open(hmmf, "w").write("HMMER3/f fake")
        lib = type("L", (), {"hmms": {"PF1": object()}, "source": {"PF1": hmmf}})()
        used = {}
        orig_db = hm.search_db
        hm.search_db = lambda hmms, database, e, cut, cpus: used.update(db=database) or iter(
            [("PF1", "3", 1e-20, 90.0), ("PF1", "5", 3e-7, 55.5)])
        try:
            res = hm.CustomHmmSearch(cfg).run(lib, [hmmf], dmnd, db=db)
            assert res == {"PF1": {"3": (1e-20, 90.0), "5": (3e-7, 55.5)}} and used["db"] is db
            res = hm.CustomHmmSearch(cfg).run(lib, [hmmf], dmnd, db=db)       # second run: cache, no search
            assert res == {"PF1": {"3": (1e-20, 90.0), "5": (3e-7, 55.5)}}
        finally:
            hm.search_db = orig_db
        db.close()


def test_hmm_evalue_filter_is_reproducible_for_any_block_partition():
    """Conditional domain E-value = p-value x domZ with domZ counted over the WHOLE search, so the hit list must not
    depend on how the proteins were split into blocks."""
    import types
    import gator_gc.search.hmm_search as hm
    Z = 1000
    def mk(name, i_evalue, score=30.0):
        aln = types.SimpleNamespace(hmm_from=1, hmm_to=50, hmm_length=100)
        dom = types.SimpleNamespace(i_evalue=i_evalue, score=score, reported=True, alignment=aln)
        return types.SimpleNamespace(name=name.encode(), evalue=i_evalue, domains=[dom], reported=True)
    # p-values: A 1e-6, B 5e-6, C 1e-9, D 2e-3 ; 4 reported sequences -> domZ = 4 ; cutoff 1e-5
    hits = {"A": mk("A", 1e-3), "B": mk("B", 5e-3), "C": mk("C", 1e-6), "D": mk("D", 2.0)}
    class Top(list):
        query = types.SimpleNamespace(name=b"PF1")
    fake = types.ModuleType("pyhmmer")
    fake.hmmsearch = lambda group, block, cpus=1, Z=0, **o: [Top([hits[n] for n in block])]
    saved = sys.modules.get("pyhmmer"); sys.modules["pyhmmer"] = fake
    try:
        groups = hm._threshold_groups([object()], 1e-5, "evalue")
        def run(parts):
            items = hm._search_parallel(groups, [(lambda b=b: b) for b in parts], Z, 3)
            return sorted(h[:2] for h in hm._resolve(items, 1e-5))
        one = run([["A", "B", "C", "D"]])
        assert one == [("PF1", "A"), ("PF1", "C")]            # A: 1e-6 x 4 = 4e-6 passes; B: 2e-5 fails; D fails
        assert run([["A", "B"], ["C", "D"]]) == one and run([["A"], ["B"], ["C"], ["D"]]) == one and run([["D", "C"], ["B", "A"]]) == one
    finally:
        if saved is None: sys.modules.pop("pyhmmer", None)
        else: sys.modules["pyhmmer"] = saved


def test_block_size_splits_small_databases_across_all_threads():
    import gator_gc.search.hmm_search as hm
    assert hm._block_size(12_000_000, 88) == hm.MIN_BLOCK_RESIDUES                # 10 genomes: ~48 blocks, not 1
    assert 12_000_000 / hm._block_size(12_000_000, 88) > 40
    assert hm._block_size(10 ** 12, 8) == hm.CHUNK_RESIDUES                       # huge databases keep the big blocks
    assert hm._block_size(100_000_000, 8) == 3_125_000                            # 4 blocks per thread in between


def test_search_block_returns_statistics_with_a_fake_pyhmmer():
    import types
    import gator_gc.search.hmm_search as hm
    aln = types.SimpleNamespace(hmm_from=1, hmm_to=80, hmm_length=100, target_from=5, target_to=84)
    hit = types.SimpleNamespace(name=b"123", evalue=4e-9, domains=[types.SimpleNamespace(score=20, reported=True, alignment=aln)])
    class Top(list):
        query = types.SimpleNamespace(name=b"PF1")
    fake = types.ModuleType("pyhmmer")
    fake.hmmsearch = lambda group, block, cpus=1, Z=0, **opts: [Top([hit])]
    saved = sys.modules.get("pyhmmer")
    sys.modules["pyhmmer"] = fake
    try:
        assert hm._search_block([({"domE": 1e-5}, [object()])], object(), 10) == [("PF1", "123", 4e-9, 80.0,
                                                                                    ((4, 84, 20.0),))]
    finally:
        if saved is None: sys.modules.pop("pyhmmer", None)
        else: sys.modules["pyhmmer"] = saved


def test_search_parallel_emits_a_marker_after_each_finished_block_in_block_order():
    import time
    import gator_gc.search.hmm_search as hs

    class Block:                                                     # same attributes as hmm_search._Block, without pyhmmer
        def __init__(self, i): self.i, self.last_id, self.n = i, i * 10 + 9, 10
        def __call__(self): return self

    def slow_search(groups, block, total):                          # early blocks take longest: results must still come in order
        time.sleep(0.03 * (5 - block.i) if block.i < 5 else 0)
        return [("rec", block.i, k) for k in range(2)]
    saved = hs._search_block; hs._search_block = slow_search
    try:
        items = list(hs._search_parallel([], (Block(i) for i in range(6)), 100, 3, markers=True))
        plain = list(hs._search_parallel([], (Block(i) for i in range(6)), 100, 3))
    finally:
        hs._search_block = saved
    expected = []
    for i in range(6):
        expected += [("rec", i, 0), ("rec", i, 1), (hs._MARK, i * 10 + 9, 10)]
    assert items == expected, items                                   # every block's records, then its marker, blocks in order
    assert plain == [x for x in expected if x[0] != hs._MARK]         # without markers the output is what it always was


def test_iter_hits_db_gives_the_same_hits_for_any_block_size_and_reports_progress():
    import gator_gc.search.hmm_search as hm
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "x.gatordb")
        db = GatorDB(path, create=True)
        g = db.add_genome("G", "g.gbk", 1); c = db.add_contig(g, "c1", 100, 0, 10)
        db.add_cds(c, [(1, 9, 1, "t%d" % i, "p", "M" * 20 + "K" * i) for i in range(40)])     # 40 distinct proteins
        db.finalize(n_cds=40, n_residues=800 + sum(range(40)))
        db = GatorDB(path)
        saved = (hm._digital_block, hm._search_block, hm._block_size, hm._threshold_groups)
        hm._digital_block = lambda text, n: text.count(b">") and [int(x[1:]) for x in text.split() if x.startswith(b">")]
        hm._threshold_groups = lambda hmms, evalue, cutoff: [({}, hmms)]
        hm._search_block = lambda groups, block, total: [("PF1", str(i), 1e-9, 90.0) for i in block if i % 7 == 0]
        try:
            runs = []
            for size in (40, 100, 10_000):                                            # about 2, 5 or 40 proteins per block
                hm._block_size = lambda residues, cpus, size=size: size
                runs.append(sorted(hm.iter_hits_db(["h"], db, 1e-5, "ga", 3), key=lambda t: int(t[1])))
            assert runs[0] == runs[1] == runs[2] == [("PF1", str(i), 1e-9, 90.0) for i in (7, 14, 21, 28, 35)]
        finally:
            hm._digital_block, hm._search_block, hm._block_size, hm._threshold_groups = saved
        db.close()


def test_digital_block_parses_database_fasta_with_real_pyhmmer():
    __import__("pytest").importorskip("pyhmmer")
    import gator_gc.search.hmm_search as hm
    n, text = 3, b">10\nMKVLA\n>11\nMAAAW\n>12\nMQ*\n"
    block = hm._digital_block(text, n)
    assert [hm._s(s.name) for s in block] == ["10", "11", "12"]                    # (a str or bytes, depending on the pyhmmer version)
    assert [hm._s(s.textize().sequence)[:5] for s in block][:2] == ["MKVLA", "MAAAW"]
    assert len(hm._digital_block(b"", 0)) == 0
    try:
        hm._digital_block(text, 5)
        raise AssertionError("a short parse must not pass silently")
    except hm.GatorError:
        pass


def test_blocks_are_read_and_parsed_one_at_a_time_while_the_searches_run_in_parallel():
    import threading, time
    from concurrent.futures import ThreadPoolExecutor
    import gator_gc.search.hmm_search as hm

    class Db:
        reads_from_other_threads = True
        def fasta_chunk(self, lo, hi, own=True):
            with lock:
                state["now"] += 1; state["peak"] = max(state["peak"], state["now"])
            time.sleep(0.01)
            with lock:
                state["now"] -= 1
            return 1, b">1\nM\n"
        def copies_in(self, lo, hi, own=True):
            return {}
    state, lock = {"now": 0, "peak": 0}, threading.Lock()
    saved = hm._digital_block; hm._digital_block = lambda text, n: n
    try:
        with ThreadPoolExecutor(16) as pool:
            assert list(pool.map(lambda i: hm._DbBlock(Db(), i, i + 1)(), range(32))) == [1] * 32
    finally:
        hm._digital_block = saved
    assert state["peak"] == hm.FEED_THREADS == 1


def test_a_slow_block_does_not_stop_the_other_workers():
    import threading
    import gator_gc.search.hmm_search as hm

    class Block:
        lazy = True
        def __init__(self, i): self.i, self.last_id, self.n = i, i, 1
        def __call__(self): return self.i
    done, lock, gate, seen = [], threading.Lock(), threading.Event(), {}

    def search(groups, block, total):
        if block == 0:
            seen["others_finished_first"] = gate.wait(5)   # block 0 is slow: it only continues when 12 other blocks are finished
        else:
            with lock:
                done.append(block)
                if len(done) >= 12:
                    gate.set()
        return [("rec", block)]
    saved = hm._search_block; hm._search_block = search
    try:
        out = list(hm._search_parallel([], (Block(i) for i in range(30)), 30, 3))
    finally:
        hm._search_block = saved
    assert out == [("rec", i) for i in range(30)]          # still in block order
    assert seen["others_finished_first"]                    # 12 blocks were searched while block 0 was still running (3 workers)


def test_equivalence_filter_keeps_the_best_of_overlapping_related_profiles():
    from gator_gc.search.hmm_search import equivalence_filter
    groups = [frozenset({"PKS_KS", "t2ks", "hyb_KS"})]
    doms = {"p1": {"PKS_KS": ((0, 400, 300.0),), "t2ks": ((10, 410, 350.0),), "LANC_like": ((500, 800, 90.0),)},
            "p2": {"PKS_KS": ((0, 400, 300.0),), "t2ks": ((390, 700, 350.0),)},          # 10 residues overlap: both kept
            "p3": {"PKS_KS": ((0, 400, 300.0), (600, 900, 200.0)), "hyb_KS": ((620, 880, 250.0),)}}
    assert equivalence_filter(doms, groups) == {("PKS_KS", "p1")}      # p3: PKS_KS keeps its first domain


def test_custom_search_applies_antismash_groups_and_hides_helper_profiles(tmp_path):
    import types
    import gator_gc.search.hmm_search as hm
    cfg = GatorConfig(db_dir=str(tmp_path), output_dir=str(tmp_path / "out"), threads=1)
    dmnd = tmp_path / "x.dmnd"; dmnd.write_text("x")
    asm = tmp_path / "antismash.hmm"; asm.write_text("HMMER3/f fake")
    lib = type("L", (), {"hmms": {"PKS_KS": types.SimpleNamespace(name=b"PKS_KS")}, "source": {"PKS_KS": str(asm)}})()
    helper = types.SimpleNamespace(name=b"t2ks")
    seen = {}

    def fake(hmms, database, e, cut, cpus, trusted=frozenset()):
        seen.update(profiles=[h.name for h in hmms], trusted=set(trusted))
        return iter([("PKS_KS", "1", 1e-50, 90.0, ((0, 400, 300.0),)), ("t2ks", "1", 1e-60, 95.0, ((5, 405, 350.0),)),
                     ("PKS_KS", "2", 1e-40, 80.0, ((0, 400, 280.0),))])
    orig, hm.search_db = hm.search_db, fake
    try:
        res = hm.CustomHmmSearch(cfg).run(lib, [str(asm)], str(dmnd), db=None, trusted_files={str(asm)},
                                          equivalence=[frozenset({"PKS_KS", "t2ks"})], helpers=[helper])
    finally:
        hm.search_db = orig
    assert seen == {"profiles": [b"PKS_KS", b"t2ks"], "trusted": {"PKS_KS", "t2ks"}}
    assert res == {"PKS_KS": {"2": (1e-40, 80.0)}}                    # protein 1: t2ks scores better; t2ks not returned


def test_adding_a_profile_searches_only_that_profile_and_groups_still_apply(tmp_path):
    import types
    import gator_gc.search.hmm_search as hm
    cfg = GatorConfig(db_dir=str(tmp_path), output_dir=str(tmp_path / "out"), threads=1)
    dmnd = tmp_path / "x.dmnd"; dmnd.write_text("x")
    asm = tmp_path / "antismash.hmm"; asm.write_text("HMMER3/f fake")
    prof = {n: types.SimpleNamespace(name=n.encode()) for n in ("PKS_KS", "LANC_like", "t2ks")}
    rows = {"PKS_KS": ("1", 1e-50, 90.0, ((0, 400, 300.0),)), "t2ks": ("1", 1e-60, 95.0, ((5, 405, 350.0),)),
            "LANC_like": ("2", 1e-20, 70.0, ((0, 300, 80.0),))}
    searched = []

    def fake(hmms, database, e, cut, cpus, trusted=frozenset()):
        names = [h.name.decode() for h in hmms]
        searched.append(sorted(names))
        return iter([(n, *rows[n]) for n in names])

    def run(names):
        lib = type("L", (), {"hmms": {n: prof[n] for n in names}, "source": {n: str(asm) for n in names}})()
        return hm.CustomHmmSearch(cfg).run(lib, [str(asm)], str(dmnd), db=None, trusted_files={str(asm)},
                                           equivalence=[frozenset({"PKS_KS", "t2ks"})], helpers=[prof["t2ks"]])
    orig, hm.search_db = hm.search_db, fake
    try:
        first = run(["PKS_KS"])
        second = run(["PKS_KS", "LANC_like"])                      # one profile added
    finally:
        hm.search_db = orig
    assert searched == [["PKS_KS", "t2ks"], ["LANC_like"]]          # the second run searched only the new profile
    assert first == {} and second == {"LANC_like": {"2": (1e-20, 70.0)}}   # PKS_KS hit dropped (t2ks better) both times


def test_db_blocks_hold_equal_numbers_of_proteins_where_new_proteins_thin_out():
    """Protein ids are those of each sequence's first CDS: later genomes mostly repeat earlier proteins, so blocks of equal
    id span held very unequal work. Blocks are cut by protein count instead."""
    import gator_gc.search.hmm_search as hm
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "x.gatordb")
        db = GatorDB(path, create=True)
        g = db.add_genome("G", "g.gbk", 1); c = db.add_contig(g, "c1", 100, 0, 10)
        seqs = ["M" + "K" * i for i in range(40)] + ["M" + "K" * (i % 40) for i in range(200)]   # 40 distinct, then copies only
        seqs[100] = "MW" * 5                                                                    # one new protein far behind
        db.add_cds(c, [(1, 9, 1, "t%d" % i, "p", s) for i, s in enumerate(seqs)])
        db.finalize(n_cds=len(seqs))
        db = GatorDB(path)
        n, res = db.con.execute("SELECT COUNT(*), SUM(LENGTH(translation)) FROM protein").fetchone()
        assert n == 41
        saved = hm._block_size
        hm._block_size = lambda residues, cpus: -(-10 * res // n)                  # 10 proteins per block
        try:
            blocks = list(hm._db_blocks(db, 0, n, res, 2))
        finally:
            hm._block_size = saved
        counts = [db.fasta_chunk(b.lo, b.hi)[0] for b in blocks]
        assert counts == [10, 10, 10, 10, 1], counts
        assert blocks[0].lo == 1 and blocks[-1].hi == 102 and all(a.hi == b.lo for a, b in zip(blocks, blocks[1:]))
        db.close()


def test_progress_tally_credits_running_blocks_and_the_bar_is_fed_while_waiting():
    import time
    import gator_gc.search.hmm_search as hm
    t = hm._Tally()
    t.start("a", 100); t.start("b", 100)
    assert t.estimate() == 0                                         # no speed measured yet: nothing in flight is credited
    time.sleep(0.05); t.finish("a")
    assert t.done == 100 and 150 <= t.estimate() <= 199                # b ran as long as a: about as far, at most 99%

    class Block:
        lazy = True
        def __init__(self, i): self.i, self.residues = i, 10
        def __call__(self): return self.i
    saved = hm._search_block
    hm._search_block = lambda groups, block, total: time.sleep(0.4) or [("rec", block)]
    ticks, tally = [], hm._Tally()
    try:
        out = list(hm._search_parallel([], (Block(i) for i in range(4)), 4, 2, tally=tally,
                                       tick=lambda: ticks.append(tally.estimate())))
    finally:
        hm._search_block = saved
    assert out == [("rec", i) for i in range(4)] and tally.done == 40
    assert len(ticks) >= 4 and ticks == sorted(ticks) and ticks[-1] == 40


def test_hmm_hits_as_arrays_give_the_same_hits_statistics_cache_and_gator_hits_rows(tmp_path):
    """Hits are kept as arrays (HmmHits) from the search to the windows: everything must equal the per-hit dicts and sets
    used before (copies of identical proteins, E-value rounding, NaN cover, cache text, gator_hits.tsv rows)."""
    import math
    import pickle
    import gator_gc.search.hmm_search as hm
    from gator_gc.core.models import Hit
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.output.tables import TableWriter
    import gator_gc.search.hits as hits_mod
    from gator_gc.search.hits import group_hits_by_contig
    from gator_gc.search.queries import HmmHits, QuerySet

    seqs = ["M" + "ACDEFGHIKL"[i % 7] * (5 + i % 7) for i in range(119)] + ["MWWQQ"]    # 7 sequences x ~17 + 1 unique
    path = str(tmp_path / "g.gatordb")
    db = GatorDB(path, create=True)
    g = db.add_genome("G", "g.gbk", 1)
    for k in range(3):
        c = db.add_contig(g, f"c{k}", 10_000, 0, 10)
        db.add_cds(c, [(i * 100, i * 100 + 90, 1, f"t{k}_{i}", "p", s) for i, s in enumerate(seqs[k * 40:(k + 1) * 40])])
    db.create_rep_index(); db.count_copies()
    db.finalize(n_cds=120, n_residues=sum(map(len, seqs)))
    db = GatorDB(path)
    reps = [r for (r,) in db.con.execute("SELECT id FROM protein ORDER BY id")]
    rows = [("PF1", str(r), 1.234567891e-7 * (n + 1) ** 9, float("nan") if n == 2 else 12.5 * n) for n, r in enumerate(reps)]
    rows += [("PF2", str(reps[1]), 3e-40, 99.0, ((0, 50, 80.5),)), ("PF3", "120", 1e-5, 10.0)]   # 120: no copies
    copies = db.copies_of(int(r[1]) for r in rows)
    old: dict = {}                                                       # what the search returned before (dicts of str ids)
    for name, p, e, c, *rest in rows:
        for q in [int(p), *copies.get(int(p), ())]:
            old.setdefault(name, {})[str(q)] = (float(f"{e:.6g}"), c)
    new, doms = hm.hit_arrays(rows, db)
    assert set(new) == {"PF1", "PF2", "PF3"} and len(new["PF1"]) == 120 and len(new["PF3"]) == 1
    for name in old:
        assert list(new[name]) == sorted(old[name], key=int)
        for p, (e, c) in old[name].items():
            e2, c2 = new[name][p]
            assert e2 == e and (c2 == c or (math.isnan(c) and math.isnan(c2)))
    assert doms == {"PF2": {p: ((0, 50, 80.5),) for p in old["PF2"]}}

    # cache: the same text as the old writer (rows in text order of the ids), and read back the same
    cache = hm.HmmHitCache(str(tmp_path / "cache"))
    for name in old:
        cache.save(name, new[name], doms.get(name))
        d = doms.get(name, {})
        text = "#protein\tevalue\tprofile_cover_pct\tdomains (start_end_score;...)\n" + "".join(
            f"{p}\t{e:.6g}\t{c:.2f}\t{';'.join(f'{a}_{b}_{s!r}' for a, b, s in d.get(p, ()))}\n"
            for p, (e, c) in sorted(old[name].items()))
        assert open(cache._path(name)).read() == text
        hits, back = cache.load(name)
        assert back == d and list(hits) == list(new[name])
        assert np.array_equal(hits.evalue, new[name].evalue) and np.array_equal(hits.cover, new[name].cover, equal_nan=True)
    assert cache.load("none") is None
    cache.save("empty", HmmHits()); assert len(cache.load("empty")[0]) == 0

    # queries and located hits: arrays vs the old dict input; gator_hits.tsv rows identical
    out = {}
    for kind, src in (("arrays", new), ("dicts", old)):
        q = QuerySet()
        for name in ("PF1", "PF2", "PF3"):
            q.add_hmm(name, "opt" if name == "PF3" else "req")
            q.set_hmm_hits(name, src[name])
        q = pickle.loads(pickle.dumps(q))                                # (checkpoints)
        assert q.proteins["PF1"].hits == {int(p) for p in old["PF1"]} and len(q.proteins["PF1"].hits) == len(old["PF1"])
        assert dict(q.proteins["PF1"].stats) == {int(p): (None, None if c != c else c, e, None) for p, (e, c) in old["PF1"].items()}
        by = {t: group_hits_by_contig(q, t, db)[0] for t in ("req", "opt")}
        for t, got in by.items():                                        # the per-hit loop used before
            want: dict = {}
            for f in q.of_type(t):
                info = db.cds_lookup(sorted(f.hits))
                for sid in sorted(f.hits):
                    g, c, a, b, tag = info[sid]
                    st = f.stats.get(sid)
                    want.setdefault(f"{g}|-|{c}", []).append(Hit(f.header, t, False, False, a, b, f"{tag}|_|{g}", f"{g}|-|{c}",
                                                                  st[0], st[1], st[2]))
            assert list(got.items()) == list(want.items())
        saved, hits_mod.LOCATE_CHUNK = hits_mod.LOCATE_CHUNK, 7                # located a slice at a time: same order
        try:
            assert {t: group_hits_by_contig(q, t, db)[0] for t in ("req", "opt")} == by
            assert [list(d) for d in by.values()] == [list(group_hits_by_contig(q, t, db)[0]) for t in ("req", "opt")]
        finally:
            hits_mod.LOCATE_CHUNK = saved
        cfg = GatorConfig(db_dir=str(tmp_path), output_dir=str(tmp_path / kind))
        TableWriter(cfg).write_hits([h for d in by.values() for lst in d.values() for h in lst], {})
        out[kind] = (by, open(cfg.hits_tsv).read())
    assert out["arrays"] == out["dicts"] and out["arrays"][1].count("\n") == 1 + sum(map(len, old.values()))


def test_text_order_sorts_ids_as_strings():
    import random
    import gator_gc.search.hmm_search as hm
    ids = np.array(sorted({random.randrange(0, 10 ** random.randrange(1, 12)) for _ in range(3000)} | {1, 10, 100, 9, 0}))
    assert [str(i) for i in ids[hm._text_order(ids)]] == sorted(map(str, ids.tolist()))


def test_a_slow_block_does_not_stall_the_other_workers_and_results_stay_in_block_order():
    import time
    import gator_gc.search.hmm_search as hs

    class Block:
        lazy = True
        def __init__(self, i): self.i, self.last_id, self.n = i, i, 1
        def __call__(self): return self

    ran = []

    def search(groups, block, total):                     # block 0 is 100x slower than the others
        time.sleep(1.0 if block.i == 0 else 0.01)
        ran.append(block.i)
        return [("rec", block.i)]
    saved = hs._search_block; hs._search_block = search
    try:
        t0 = time.time()
        items = list(hs._search_parallel([], (Block(i) for i in range(400)), 100, 4, markers=True))
        took = time.time() - t0
    finally:
        hs._search_block = saved
    assert [x[1] for x in items if x[0] == "rec"] == list(range(400))        # handed over in block order
    assert ran.index(0) > 100                  # the others ran while block 0 was searched (the old code: at most 16)
    assert took < 2.5, took                    # 1 worker on block 0, 3 on the other 399 (~1.3 s); stalled it took ~2 s+
