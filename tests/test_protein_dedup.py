"""Identical proteins: grouped while indexing, one of each searched, hits copied - with the same results as searching all."""
import os
import sqlite3
import sys
import tempfile
import types

from helpers import GBK, _fake_pre_env

SEQS = ["MKVWLLA", "MSTNPKPQRW", "MKVWLLA", "MAAAGGG", "", "MSTNPKPQRW", "MKVWLLA", "MWWWQQQ"]


def _db(path, seqs, grouped=True):
    """A database whose CDS have the proteins ``seqs`` (ids 1..n, empty = no protein): identical sequences are stored once."""
    from gator_gc.data.gatordb import GatorDB
    db = GatorDB(path, create=True)
    g = db.add_genome("G", "g.gbk", 1)
    c = db.add_contig(g, "c1", 1000, 0, 10)
    db.add_cds(c, [(1, 9, 1, f"t{i}", "p", s) for i, s in enumerate(seqs)])
    db.create_rep_index()
    db.count_copies()                                                            # as pre-gator-gc does after indexing
    db.finalize(n_cds=sum(1 for s in seqs if s), n_residues=sum(len(s) for s in seqs))
    return GatorDB(path)


def test_identical_proteins_are_stored_once_and_only_one_of_each_is_read():
    with tempfile.TemporaryDirectory() as d:
        db = _db(os.path.join(d, "g.gatordb"), SEQS)
        assert dict(db.con.execute("SELECT id, rep FROM cds")) == {1: 1, 2: 2, 3: 1, 4: 4, 5: None, 6: 2, 7: 1, 8: 8}
        assert dict(db.con.execute("SELECT id, copies FROM protein")) == {1: 3, 2: 2, 4: 1, 8: 1}
        assert db.con.execute("SELECT COUNT(*) FROM product").fetchone()[0] == 1          # 'p' stored once
        assert db.searched_stats() == (4, 7 + 10 + 7 + 7)
        n, text = db.fasta_chunk(1, 9)
        assert n == 4 and [line for line in text.split(b"\n") if line.startswith(b">")] == [b">1", b">2", b">4", b">8"]
        assert b"".join(db.fasta_chunks(1, step=3)) == text                         # what diamond makedb receives
        assert [i for i, _ in db.iter_proteins()] == [1, 2, 4, 8]
        assert db.copies_in(1, 9) == {1: 3, 2: 2} and db.copies_in(2, 9) == {2: 2}
        assert db.copies_of([1, 2, 4, 8]) == {1: [3, 7], 2: [6]}
        assert db.translations([3, 5, 6]) == {3: "MKVWLLA", 6: "MSTNPKPQRW"}       # a copy reads its protein's sequence
        rows = db.cds_in_range(1, 0, 100)
        assert [r.translation for r in rows][:3] == ["MKVWLLA", "MSTNPKPQRW", "MKVWLLA"] and rows[0].product == "p"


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
            grouped = _db(os.path.join(d, "g.gatordb"), seqs)
            for cpus in (1, 3):
                a = sorted(hs.iter_hits_db([hmm], grouped, evalue, "evalue", cpus), key=lambda t: int(t[1]))
                assert [int(t[1]) for t in a] == [1, 3, 8]                      # the 'MKV' proteins, copies included; borders fail
                assert set(zs) == {8}                                            # Z = every protein (as if all were searched)
                ga = modular_protein_hits(grouped, 0, 8, 48, evalue, cpus, searched=grouped.searched_stats()[0])
                assert sorted(map(int, ga)) == [1], ga                            # distinct proteins only (copies: in SQL)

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
        db = _db(os.path.join(d, "g.gatordb"), SEQS)                             # 1 = 3 = 7, 2 = 6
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


def test_pre_gator_builds_and_updates_storing_each_sequence_once():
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
    totals = []
    md.classify_modular_proteins = lambda db, first_id, total, *a, **k: (totals.append((first_id, total)), classify(db, first_id, total, *a, **k))[1]
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = _genomes(d, 3, same_gene_twice=True)
            for name, kw in (("on", {}), ("res", {"resume": True})):
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=os.path.join(d, name), threads=1, **kw)).run()
            on, res = (GatorDB(os.path.join(d, n, f"{n}.gatordb")) for n in ("on", "res"))
            for n in ("on", "res"):                          # the files searches read are made by the build
                assert all(os.path.exists(os.path.join(d, n, f"{n}.{x}.npz")) for x in ("genome_ranges", "protein_cuts"))
            modular = lambda db: sorted(r[0] for r in db.con.execute("SELECT protein FROM modular"))
            assert modular(on) == modular(res) == [4, 6]                         # every MSTNP CDS, copies included
            assert open(os.path.join(d, "on", "on.dmnd")).read().count(">") == 2   # one of each distinct protein
            assert on.searched_stats()[0] == 2 and res.searched_stats()[0] == 2
            m = on.meta()
            assert (m["n_cds"], m["n_proteins"], m["n_dup"]) == ("6", "2", "4")
            assert "stage_indexed" in res.meta() and "build_n_proteins" not in res.meta()     # running totals removed
            for db in (on, res):
                db.close()

            # --update with genomes whose proteins are all stored already: their CDS point to the stored proteins and
            # get their NRPS/PKS flags; nothing new is searched, no delta database is made
            more = os.path.join(d, "more")
            os.makedirs(more)
            for i in (7, 8):
                open(os.path.join(more, f"g{i}.gbk"), "w").write(
                    GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            pp.PreGatorPipeline(pp.PreConfig(genomes=[more], output_dir=os.path.join(d, "on"), threads=1, update=True)).run()
            on = GatorDB(os.path.join(d, "on", "on.gatordb"))
            assert modular(on) == [4, 6, 8, 10]
            import numpy as np
            with np.load(os.path.join(d, "on", "on.protein_cuts.npz")) as z:     # updated with the database
                assert int(z["n"]) == int(on.meta()["n_proteins"]) and str(z["key"]) == on.meta()["created"]
            assert on.shards() == [] and not [f for f in made if "delta" in f and f.startswith("on.")]
            assert (on.meta()["n_cds"], on.meta()["n_proteins"]) == ("10", "2")
            on.close()

            # --update with a new NRPS/PKS-like protein (twice): searched with the E-value size of the whole database
            # (as a rebuild would), its copy gets the flags too
            new = os.path.join(d, "new")
            os.makedirs(new)
            for i in (9, 10):
                open(os.path.join(new, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1")
                    .replace("WP_0002.1", f"WP_{i}.1").replace('/translation="MSTNPKPQRK"', '/translation="MSTNPWWWWW"'))
            del totals[:]
            pp.PreGatorPipeline(pp.PreConfig(genomes=[new], output_dir=os.path.join(d, "on"), threads=1, update=True)).run()
            on = GatorDB(os.path.join(d, "on", "on.gatordb"))
            assert totals == [(11, 14)], totals                                  # 10 CDS before + 4 new
            assert modular(on) == [4, 6, 8, 10, 12, 14]
            assert dict(on.con.execute("SELECT id, copies FROM protein WHERE id >= 11")) == {12: 2}
            on.close()
    finally:
        md.classify_modular_proteins = saved_classify
        restore()


def test_modular_flags_reach_the_copies_in_sql_in_a_build_and_an_update():
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "g.gatordb"), create=True)
        c = db.add_contig(db.add_genome("G", "g.gbk", 1), "c1", 1000, 0, 10)
        db.add_cds(c, [(1, 9, 1, f"t{i}", "p", s) for i, s in enumerate(SEQS)])           # 1 = 3 = 7, 2 = 6
        db.create_rep_index()
        db.add_modular([(1, True, False), (2, False, True)])
        assert db.modular_for_copies() == 3
        rows = lambda: dict((p, (n, k)) for p, n, k in db.con.execute("SELECT * FROM modular"))
        assert rows() == {1: (1, 0), 3: (1, 0), 7: (1, 0), 2: (0, 1), 6: (0, 1)}
        first = db._next_id                                                       # an update: only the new CDS
        db.add_cds(c, [(20, 29, 1, "u1", "p", "MKVWLLA"), (30, 39, 1, "u2", "p", "MNEW"), (40, 49, 1, "u3", "p", "MNEW")])
        db.add_modular([(first + 1, True, True)])
        assert db.modular_for_copies(first) == 2
        assert {p: v for p, v in rows().items() if p >= first} == {first: (1, 0), first + 1: (1, 1), first + 2: (1, 1)}
        db.close()


def test_blocks_hold_the_requested_number_of_residues_whatever_the_share_of_copies():
    import gator_gc.search.hmm_search as hs
    seqs = ["M" * 10] * 50 + [f"MK{i:04d}".replace("0", "A").replace("1", "C").replace("2", "D").replace("3", "E")
                              .replace("4", "F").replace("5", "G").replace("6", "H").replace("7", "I").replace("8", "K")
                              .replace("9", "L") for i in range(50)]           # 50 copies of one protein, then 50 distinct ones
    with tempfile.TemporaryDirectory() as d:
        db = _db(os.path.join(d, "g.gatordb"), seqs)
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
            for grouped in (True,):
                db = _db(os.path.join(d, f"{grouped}.gatordb"), seqs)                   # fresh: nothing asked yet
                got = modular_protein_hits(db, 0, 4, 24, 1e-3, 3)                       # the first question comes from threads
                assert sorted(map(int, got)) == [1, 2], got
                db.close()
    finally:
        restore()


def test_an_interrupted_build_resumes_with_the_stored_proteins_and_their_copy_counts():
    """A resumed build finds the proteins committed before the stop (protein_fp); copies are counted once at the end."""
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "r.gatordb")
        db = GatorDB(path, create=True, durable=True)
        g = db.add_genome("G", "g.gbk", 1); c = db.add_contig(g, "c1", 100, 0, 10)
        db.add_cds(c, [(1, 9, 1, "a", "p", "MKV"), (1, 9, 1, "b", "q", "MKV")])
        db.commit(); db.close()                                                # stop after one committed batch
        db = GatorDB.open_resume(path)
        g = db.add_genome("H", "h.gbk", 1); c = db.add_contig(g, "c2", 100, 0, 10)
        db.add_cds(c, [(1, 9, 1, "c", "p", "MKV"), (1, 9, 1, "e", "r", "MWW")])
        db.create_rep_index()
        db.count_copies()
        db.finalize(n_cds=4)
        r = GatorDB(path)
        assert dict(r.con.execute("SELECT id, copies FROM protein")) == {1: 3, 4: 1}
        assert dict(r.con.execute("SELECT id, rep FROM cds")) == {1: 1, 2: 1, 3: 1, 4: 4}
        assert sorted(n for (n,) in r.con.execute("SELECT name FROM product")) == ["p", "q", "r"]   # 'p' reused
        assert r.copies_of([1]) == {1: [2, 3]}


def test_counting_copies_sets_the_counts_whatever_was_stored_before():
    """count_copies replaces the counts (a build resumed from one that counted while indexing ends with the right ones)."""
    with tempfile.TemporaryDirectory() as d:
        db = _db(os.path.join(d, "g.gatordb"), SEQS)
        w = sqlite3.connect(db.path)
        w.execute("UPDATE protein SET copies = copies + 5 WHERE id IN (1, 2)")             # counts left by earlier code
        w.commit()
        w.execute("CREATE INDEX IF NOT EXISTS cds_rep ON cds(rep) WHERE rep IS NOT NULL AND rep != id")
        db.con = w
        db.count_copies()
        db.count_copies()                                                          # repeating it changes nothing
        assert dict(w.execute("SELECT id, copies FROM protein")) == {1: 3, 2: 2, 4: 1, 8: 1}


def test_a_build_cuts_search_blocks_from_cut_points_kept_in_memory():
    """Before the database is finished (no saved file yet), the NRPS/PKS search cuts blocks from cut points computed once
    in memory: the same blocks as walking the rows, without the walk."""
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.search.hmm_search import _id_ranges
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "b.gatordb"), create=True)
        g = db.add_genome("G", "g.gbk", 1)
        c = db.add_contig(g, "c1", 10_000, 0, 10)
        db.add_cds(c, [(1, 9, 1, f"t{i}", "p", "M" + "ACDEFGHIKL"[i % 10] * (5 + i % 7) + str(i % 13).replace("1", "K"))
                       for i in range(400)])
        db.commit()
        walked = list(_id_ranges(db, 0, 7))                      # no cut points yet: one OFFSET step per block
        ids, step = db.protein_cuts()
        assert db._cut_state is not None and not os.path.exists(db.cuts_cache_path())     # in memory only
        assert list(_id_ranges(db, 0, 7)) == walked
        db.close()
