"""Identical proteins: grouped while indexing, one of each searched, hits copied - with the same results as searching all."""
import os
import sys
import tempfile
import types

from helpers import GBK, _fake_pre_env

SEQS = ["MKVWLLA", "MSTNPKPQRW", "MKVWLLA", "MAAAGGG", "", "MSTNPKPQRW", "MKVWLLA", "MWWWQQQ"]


def _db(path, seqs, grouped):
    """A database whose proteins are ``seqs`` (ids 1..n, empty = no protein), with or without grouping."""
    from gator_gc.data.gatordb import GatorDB, fingerprint
    from gator_gc.data.protein_groups import FingerprintFiles
    db = GatorDB(path, create=True)
    g = db.add_genome("G", "g.gbk", 1)
    c = db.add_contig(g, "c1", 1000, 0, 10)
    ids = db.add_cds(c, [(1, 9, 1, f"t{i}", "p", s) for i, s in enumerate(seqs)])
    if grouped:
        files = FingerprintFiles(path + ".fp", fresh=True)
        for i, s in zip(ids, seqs):
            if s:
                files.add(i, fingerprint(s), len(s))
        db.deduplicate(files, workers=1)
        files.remove()
    db.finalize(n_cds=sum(1 for s in seqs if s), n_residues=sum(len(s) for s in seqs))
    return GatorDB(path)


def test_identical_proteins_are_grouped_and_only_one_of_each_is_read():
    with tempfile.TemporaryDirectory() as d:
        db = _db(os.path.join(d, "g.gatordb"), SEQS, grouped=True)
        assert db.dedup_active()
        assert dict(db.con.execute("SELECT id, rep FROM dup")) == {3: 1, 6: 2, 7: 1}
        assert dict(db.con.execute("SELECT rep, copies FROM rep_copies")) == {1: 3, 2: 2}
        assert db.con.execute("SELECT COUNT(*) FROM sqlite_master WHERE name IN ('fp_tmp', '_grp')").fetchone()[0] == 0
        assert not os.path.exists(os.path.join(d, "g.gatordb.fp"))
        assert db.searched_stats() == (4, sum(map(len, SEQS)) - 2 * 7 - 10)      # 7 proteins, 3 copies
        n, text = db.fasta_chunk(1, 9)
        assert n == 4 and [line for line in text.split(b"\n") if line.startswith(b">")] == [b">1", b">2", b">4", b">8"]
        assert b"".join(db.fasta_chunks(1, step=3)) == text                         # what diamond makedb receives
        assert [i for i, _ in db.iter_proteins(representatives=True)] == [1, 2, 4, 8]
        assert [i for i, _ in db.iter_proteins()] == [1, 2, 3, 4, 6, 7, 8]          # (everything is still stored)
        assert db.copies_in(1, 9) == {1: 3, 2: 2} and db.copies_in(2, 9) == {2: 2}
        assert db.copies_of([1, 2, 4, 8]) == {1: [3, 7], 2: [6]}

        plain = _db(os.path.join(d, "p.gatordb"), SEQS, grouped=False)              # a database built without grouping
        assert not plain.dedup_active() and plain.copies_of([1]) == {} and plain.copies_in(1, 9) == {}
        assert plain.fasta_chunk(1, 9)[0] == 7 and plain.searched_stats()[0] == 7


class _Dom:
    def __init__(self, i_evalue, score):
        self.i_evalue, self.score, self.reported = i_evalue, score, True
        self.alignment = types.SimpleNamespace(hmm_from=1, hmm_to=40, hmm_length=50)


def _fake_pyhmmer(seqs_by_id, z_holder):
    """A deterministic stand-in for pyhmmer.hmmsearch: a protein is reported by a profile when it contains the profile's
    letter; its domain p-value depends only on its sequence (as with HMMER)."""
    def hmmsearch(group, block, cpus=1, Z=None, **opts):
        z_holder.append(Z)
        for hmm in group:
            hits = []
            for name, seq in block:
                if hmm.letter in seq:
                    p = hmm.p_of(seq)
                    hits.append(types.SimpleNamespace(name=name, evalue=p * Z, reported=True, score=50.0,
                                                      domains=[_Dom(p * Z, 50.0)]))
            yield types.SimpleNamespace(query=types.SimpleNamespace(name=hmm.name.encode()), __iter__=None, hits=hits)
    mod = types.ModuleType("pyhmmer")
    mod.hmmsearch = lambda group, block, **kw: [_Top(t.query, t.hits) for t in hmmsearch(group, block, **kw)]
    return mod


class _Top(list):
    def __init__(self, query, hits):
        super().__init__(hits)
        self.query = query


def _patched_search(hs, evalue, border_count):
    """Profiles for the test: 'PF_W' reports every protein with a W. Its p-values: 1e-9 for proteins starting 'MKV' (always
    pass) and, for the others, a value that passes only if fewer than ``border_count`` sequences were reported - so a
    count that forgets the copies changes the answer."""
    border = evalue / (border_count - 0.5)
    hmm = types.SimpleNamespace(name="PKS_KS", letter="W", p_of=lambda s: 1e-9 if s.startswith("MKV") else border)
    saved = (hs._digital_block, hs._block_size, hs.HmmLibrary, sys.modules.get("pyhmmer"))
    hs._digital_block = lambda text, n: [(x.split(b"\n")[0].decode(), x.split(b"\n")[1].decode()) for x in text.split(b">")[1:]]
    hs._block_size = lambda residues, cpus: 12                                    # ~1-2 proteins per block: many blocks

    class Lib:
        hmms = {"PKS_KS": hmm}
        def add_file(self, *a, **k): pass
    hs.HmmLibrary = Lib
    zs = []
    sys.modules["pyhmmer"] = _fake_pyhmmer(None, zs)

    def restore():
        hs._digital_block, hs._block_size, hs.HmmLibrary, old = saved
        if old is None:
            sys.modules.pop("pyhmmer", None)
        else:
            sys.modules["pyhmmer"] = old
    return hmm, zs, restore


def test_hmm_searches_on_a_grouped_database_give_the_same_hits_as_searching_every_protein():
    import gator_gc.search.hmm_search as hs
    from gator_gc.search.modular import modular_protein_hits
    seqs = ["MKVWLL", "MQWAAA", "MKVWLL", "MQWAAA", "MQWAAA", "MPPPPP", "MRWRRR", "MKVWLL"]   # W in 7 of 8; 4 distinct with W
    evalue = 1e-3
    hmm, zs, restore = _patched_search(hs, evalue, border_count=7)              # border hits pass with a count < 7, fail with 7
    try:
        with tempfile.TemporaryDirectory() as d:
            grouped = _db(os.path.join(d, "g.gatordb"), seqs, grouped=True)
            plain = _db(os.path.join(d, "p.gatordb"), seqs, grouped=False)
            for cpus in (1, 3):
                a = sorted(hs.iter_hits_db([hmm], grouped, evalue, "evalue", cpus), key=lambda t: int(t[1]))
                b = sorted(hs.iter_hits_db([hmm], plain, evalue, "evalue", cpus), key=lambda t: int(t[1]))
                assert a == b, (a, b)
                assert [int(t[1]) for t in a] == [1, 3, 8]                      # the 'MKV' proteins, copies included; borders fail
                assert set(zs) == {8}                                            # Z = every protein, in both databases
                ga = modular_protein_hits(grouped, 0, 8, 48, evalue, cpus, searched=grouped.searched_stats()[0])
                pa = modular_protein_hits(plain, 0, 8, 48, evalue, cpus)
                assert ga == pa and sorted(map(int, ga)) == [1, 3, 8], (ga, pa)

            # the guard: with weights ignored, the border proteins would wrongly pass on the grouped database
            saved_copies = grouped.copies_in
            grouped.copies_in = lambda lo, hi, own=True: {}
            try:
                wrong = {int(t[1]) for t in hs.iter_hits_db([hmm], grouped, evalue, "evalue", 2)}
            finally:
                grouped.copies_in = saved_copies
            assert wrong != {1, 3, 8}
    finally:
        restore()


def test_diamond_hits_are_copied_to_identical_proteins_and_k_is_applied_afterwards():
    from gator_gc.workflow.pipeline import expand_diamond_hits
    with tempfile.TemporaryDirectory() as d:
        db = _db(os.path.join(d, "g.gatordb"), SEQS, grouped=True)               # 1 = 3 = 7, 2 = 6
        tsv = os.path.join(d, "hits.tsv")
        rows = ["qA\t1\t90.0\t95.0\t1e-50\t300", "qA\t2\t50.0\t80.0\t1e-10\t100", "qA\t4\t40.0\t60.0\t1e-5\t60", "qB\t8\t99.0\t99.0\t1e-60\t400"]
        open(tsv, "w").write("\n".join(rows) + "\n")
        assert expand_diamond_hits(tsv, db, 10 ** 50) == 3
        got = [line.split("\t")[:2] for line in open(tsv).read().split("\n") if line]
        assert got == [["qA", "1"], ["qA", "3"], ["qA", "7"], ["qA", "2"], ["qA", "6"], ["qA", "4"], ["qB", "8"]]
        assert open(tsv).read().count("\t1e-50\t300") == 3                       # copies carry the same statistics

        open(tsv, "w").write("\n".join(rows) + "\n")
        expand_diamond_hits(tsv, db, 2)                                          # -k 2: the 2 best per query, after copying
        got = [line.split("\t")[:2] for line in open(tsv).read().split("\n") if line]
        assert [g for g in got if g[0] == "qA"] == [["qA", "1"], ["qA", "3"]] and ["qB", "8"] in got


def _genomes(d, n, same_gene_twice=False):
    gd = os.path.join(d, "g")
    os.makedirs(gd, exist_ok=True)
    for i in range(n):
        text = GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1")
        if same_gene_twice and i == 0:                                           # two identical genes in one genome
            text = text.replace('/translation="MSTNPKPQRK"', '/translation="MKKLLPTAAAGLLLLAAQPAMAMKKLLPTAAAGLLLL"')
        open(os.path.join(gd, f"g{i}.gbk"), "w").write(text)
    return gd


def test_pre_gator_builds_and_updates_a_grouped_database_with_the_same_answers_as_without():
    import gator_gc.search.modular as md
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    from gator_gc.search.modular import modular_protein_hits as real_hits
    pp.modular_protein_hits = real_hits
    saved_classify = md.classify_modular_proteins

    def classify(db, first_id, total, residues, hmmdb, evalue, cpus, checkpoint=None, searched=None):
        out = {}
        for chunk in db.fasta_chunks(first_id):                                  # what the real search reads
            for rec in chunk.split(b">")[1:]:
                pid, seq = rec.decode().split("\n")[:2]
                if seq.startswith("MSTNP"):
                    out[pid] = {"PKS-KS", "PKS-AT"}
        return out
    md.classify_modular_proteins = classify
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = _genomes(d, 3, same_gene_twice=True)
            for name, kw in (("on", {}), ("off", {"dedup": False}), ("res", {"resume": True})):
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=os.path.join(d, name), threads=1, **kw)).run()
            on, off, res = (GatorDB(os.path.join(d, n, f"{n}.gatordb")) for n in ("on", "off", "res"))
            modular = lambda db: sorted(r[0] for r in db.con.execute("SELECT protein FROM modular"))
            assert modular(on) == modular(off) == modular(res) == [4, 6]          # every MSTNP protein, copies included
            assert on.dedup_active() and res.dedup_active() and not off.dedup_active()
            assert open(os.path.join(d, "on", "on.dmnd")).read().count(">") == 2   # one of each distinct protein
            assert open(os.path.join(d, "off", "off.dmnd")).read().count(">") == 6
            assert on.searched_stats()[0] == 2 and off.searched_stats()[0] == 6
            assert "stage_dedup" in res.meta() and res.meta().get("build_dedup") == "files" and "fp_sizes" not in res.meta()
            assert not [f for n in ("on", "res") for f in os.listdir(os.path.join(d, n)) if f.endswith(".fingerprints")]
            params = open(os.path.join(d, "off", "pre_gator_gc_parameters.txt")).read()
            assert "off (--no-protein-dedup)" in params
            for db in (on, off, res):
                db.close()

            # --update: the new genomes are grouped among themselves; their copies get the same domains
            more = os.path.join(d, "more")
            os.makedirs(more)
            for i in (7, 8):
                open(os.path.join(more, f"g{i}.gbk"), "w").write(
                    GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            for name in ("on", "off"):
                pp.PreGatorPipeline(pp.PreConfig(genomes=[more], output_dir=os.path.join(d, name), threads=1, update=True)).run()
            on, off = (GatorDB(os.path.join(d, n, f"{n}.gatordb")) for n in ("on", "off"))
            assert modular(on) == modular(off) == [4, 6, 8, 10]
            delta = [f for f in made if "delta" in f and f.startswith("on.")][-1]
            assert open(os.path.join(d, "on", delta)).read().count(">") == 2       # 4 new proteins, 2 distinct
            assert not off.dedup_active()                                        # a database built without grouping stays so
            for db in (on, off):
                db.close()
    finally:
        md.classify_modular_proteins = saved_classify
        restore()


def test_blocks_hold_the_requested_number_of_residues_whatever_the_share_of_copies():
    import gator_gc.search.hmm_search as hs
    seqs = ["M" * 10] * 50 + [f"MK{i:04d}".replace("0", "A").replace("1", "C").replace("2", "D").replace("3", "E")
                              .replace("4", "F").replace("5", "G").replace("6", "H").replace("7", "I").replace("8", "K")
                              .replace("9", "L") for i in range(50)]           # 50 copies of one protein, then 50 distinct ones
    with tempfile.TemporaryDirectory() as d:
        db = _db(os.path.join(d, "g.gatordb"), seqs, grouped=True)
        n, res = db.searched_stats()
        assert n == 51
        saved = hs._block_size
        hs._block_size = lambda residues, cpus: 60                               # ~10 proteins per block
        try:
            blocks = list(hs._db_blocks(db, 51, 50, 300, 2))                    # only the new ids, as an --update does
            per_block = [db.fasta_chunk(b.lo, b.hi)[0] for b in blocks]
        finally:
            hs._block_size = saved
        assert sum(per_block) == 50 and max(per_block) <= 12 and len(blocks) >= 4, per_block


def test_a_database_without_grouping_is_searched_from_threads_on_first_use():
    """Regression: the 'is it grouped?' check must not run on a search thread (SQLite connections belong to one thread)."""
    import gator_gc.search.hmm_search as hs
    from gator_gc.search.modular import modular_protein_hits
    seqs = ["MKVWLL", "MQWAAA", "MKVWLL", "MPPPPP"]
    hmm, zs, restore = _patched_search(hs, 1e-3, border_count=10)
    try:
        with tempfile.TemporaryDirectory() as d:
            for grouped in (False, True):
                db = _db(os.path.join(d, f"{grouped}.gatordb"), seqs, grouped=grouped)   # fresh: nothing asked yet
                got = modular_protein_hits(db, 0, 4, 24, 1e-3, 3)                       # the first question comes from threads
                assert sorted(map(int, got)) == [1, 2, 3], got
                db.close()
    finally:
        restore()


def _expected_groups(rows):
    """Plain-dictionary grouping: (sorted copy -> representative pairs, representative -> group size, copy residues)."""
    by_seq = {}
    for pid, seq in rows:
        by_seq.setdefault(seq, []).append(pid)
    dups, reps, res = [], {}, 0
    for seq, ids in by_seq.items():
        ids.sort()
        if len(ids) > 1:
            reps[ids[0]] = len(ids)
            dups += [[i, ids[0]] for i in ids[1:]]
            res += len(seq) * (len(ids) - 1)
    return sorted(dups), reps, res


def _grouped(rows, folder, workers):
    from gator_gc.data.gatordb import fingerprint
    from gator_gc.data.protein_groups import FingerprintFiles, group_files, iter_loaded
    files = FingerprintFiles(folder, fresh=True)
    for pid, seq in rows:
        files.add(pid, fingerprint(seq), len(seq))
    files.flush()
    n, res = group_files(files, min(p for p, _ in rows), max(p for p, _ in rows), workers)
    dups = [r for batch in iter_loaded(files, "dup") for r in batch]
    reps = {r[0]: r[1] for batch in iter_loaded(files, "rep") for r in batch}
    files.remove()
    return n, res, dups, reps


def test_split_grouping_matches_a_plain_dictionary():
    import random
    import gator_gc.data.protein_groups as pg
    rng = random.Random(3)
    pool = ["".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(rng.randint(5, 40))) for _ in range(400)]
    rows, pid = [], 1000
    for _ in range(3000):
        pid += rng.randint(1, 3)                                                 # ids with gaps (CDS without a protein)
        rows.append((pid, rng.choice(pool)))
    dups, reps, res = _expected_groups(rows)
    with tempfile.TemporaryDirectory() as d:
        saved = (pg.FLUSH_ROWS, pg.BUCKETS, pg.LOAD_ROWS)
        pg.FLUSH_ROWS, pg.BUCKETS, pg.LOAD_ROWS = 97, 7, 50                        # many flushes, buckets and batches
        try:
            got = _grouped(rows, os.path.join(d, "a"), workers=1)
        finally:
            pg.FLUSH_ROWS, pg.BUCKETS, pg.LOAD_ROWS = saved
        assert got[2] == dups and got[3] == reps and got[:2] == (len(dups), res)
        assert [r[0] for r in got[2]] == sorted(r[0] for r in got[2])          # loaded in id order
        assert _grouped(rows, os.path.join(d, "b"), workers=2)[1:] == (res, dups, reps)   # several processes: same answer


def test_fingerprint_files_go_back_to_the_last_commit():
    from gator_gc.data.gatordb import fingerprint
    from gator_gc.data.protein_groups import REC, FingerprintFiles
    with tempfile.TemporaryDirectory() as d:
        f = FingerprintFiles(os.path.join(d, "fp"), fresh=True)
        count = lambda: sum(size for size in f.sizes()) // REC.itemsize
        for i in range(10):
            f.add(i + 1, fingerprint(f"M{i}"), 2)
        f.flush()
        committed = f.sizes()
        for i in range(10, 15):
            f.add(i + 1, fingerprint(f"M{i}"), 2)
        f.flush()
        assert count() == 15
        again = FingerprintFiles(os.path.join(d, "fp"), fresh=False)          # (what a resumed build opens)
        again.truncate(committed)
        assert count() == 10
        again.truncate(None)                                                   # nothing was committed
        assert count() == 0


def test_an_interrupted_grouped_build_resumes_with_exactly_the_committed_fingerprints():
    import gator_gc.data.protein_groups as pg
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    pp.modular_protein_hits = lambda *a, **k: {}
    saved_flush = pg.FLUSH_ROWS
    pg.FLUSH_ROWS = 1                                    # every fingerprint reaches the files at once, committed or not
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = _genomes(d, 4, same_gene_twice=True)
            mk = lambda out: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=os.path.join(d, out), threads=1,
                                                             batch_size=2, resume=True))
            mk("clean").run()
            real, calls = pp.index_genome, []

            def flaky(task):
                calls.append(task)
                if len(calls) == 4:                      # g2 is stored (not committed) when g3 fails
                    raise KeyboardInterrupt("simulated crash")
                return real(task)
            pp.index_genome = flaky
            try:
                mk("crash").run()
                raise AssertionError("expected the simulated crash")
            except KeyboardInterrupt:
                pass
            pp.index_genome = real
            assert os.path.isdir(os.path.join(d, "crash", "crash.fingerprints"))
            mk("crash").run()                                                    # resume
            groups = lambda n: (sorted(GatorDB(os.path.join(d, n, f"{n}.gatordb")).con.execute("SELECT id, rep FROM dup")),
                                sorted(GatorDB(os.path.join(d, n, f"{n}.gatordb")).con.execute("SELECT rep, copies FROM rep_copies")))
            assert groups("crash") == groups("clean") and groups("clean")[0]
            assert not os.path.exists(os.path.join(d, "crash", "crash.fingerprints"))
    finally:
        pg.FLUSH_ROWS = saved_flush
        restore()


def test_fingerprints_that_differ_only_in_their_second_half_are_different_proteins():
    import numpy as np
    from gator_gc.data.protein_groups import REC, group_file
    with tempfile.TemporaryDirectory() as d:
        a = np.zeros(4, dtype=REC)
        a["hi"] = 7                                                            # same first 8 bytes for all four
        a["lo"] = [1, 2, 1, 2]                                                 # two different sequences, twice each
        a["id"] = [10, 11, 12, 13]
        a["len"] = 5
        path = os.path.join(d, "fp.bin")
        a.tofile(path)
        dups, reps, res = group_file(path)
        assert sorted(dups.tolist()) == [[12, 10], [13, 11]] and sorted(reps.tolist()) == [[10, 2], [11, 2]] and res == 10
