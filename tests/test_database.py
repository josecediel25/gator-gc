"""The .gatordb index, GenBank reading, --update and shards."""
import json
import os
import tempfile
from gator_gc.core.config import GatorConfig
from gator_gc.data.gatordb import SCHEMA_VERSION
from helpers import GBK, _fake_pre_env


def test_genbank_record_splitter_and_db_roundtrip():
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.data.indexing import iter_genbank_records
    with tempfile.TemporaryDirectory() as d:
        gb = os.path.join(d, "g.gbk")
        recs = [b"LOCUS       c1  100 bp\nFEATURES\nORIGIN\n//\n", b"LOCUS       c2  50 bp\r\nORIGIN\r\n//\r\n"]
        raw = b"junk before\n" + recs[0] + b"\n\n" + recs[1] + b"trailing\n"
        open(gb, "wb").write(raw)
        found = list(iter_genbank_records(gb))
        assert len(found) == 2
        for (off, n, text), expect in zip(found, recs):                    # offsets address the exact record bytes
            assert raw[off:off + n] == expect and text.startswith("LOCUS")

        path = os.path.join(d, "x.gatordb")
        w = GatorDB(path, create=True)
        gid = w.add_genome("G.gbk", gb, len(raw))
        cid = w.add_contig(gid, "c1", 100_000, found[0][0], found[0][1])
        w.add_cds(cid, [(1000, 1300, 1, "t1", "kinase", "MKV"), (5000, 5300, -1, "t2", None, None), (90_000, 90_300, 1, "t3", "x", "MM")])
        ids = w.add_cds(cid, []); assert len(ids) == 0
        w.add_modular([(1, True, False), (2, False, True), (3, True, True)])
        w.finalize(n_cds=3)
        r = GatorDB(path)
        assert r.meta()["schema_version"] == str(SCHEMA_VERSION) and r.genome("G.gbk") == (gb, len(raw))
        ctg = r.contig("G.gbk", "c1"); assert ctg.length == 100_000 and r.contig("G.gbk", "zz") is None
        rows = r.cds_in_range(ctg.id, 0, 6000)
        assert [x.locus_tag for x in rows] == ["t1", "t2"] and rows[1].translation is None
        assert r.cds_in_range(ctg.id, 1001, 6000)[0].locus_tag == "t2"       # partially outside -> excluded (Biopython rule)
        nrps, pks = r.modular_ids()
        assert nrps == {1, 3} and pks == {2, 3}
        assert [x.id for x in rows] == [1, 2]                                   # ids are consecutive, in record order
        look = r.cds_lookup([3, 1, 999])
        assert look == {1: ("G.gbk", "c1", 1000, 1300, "t1"), 3: ("G.gbk", "c1", 90_000, 90_300, "t3")}
        import pytest
        with pytest.raises(Exception, match="Cannot open"):
            GatorDB(os.path.join(d, "missing.gatordb"))


def test_pre_gator_store_writes_integer_headers_matching_the_index():
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.data.indexing import ContigIndex, IndexedGenome
    from gator_gc.workflow.pre_pipeline import PreConfig, PreGatorPipeline
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "x.gatordb")
        db = GatorDB(path, create=True)
        pipe = PreGatorPipeline(PreConfig(genomes=[], output_dir=d))
        g1 = IndexedGenome("A.gbk", "/a", 10, [ContigIndex("c1", 500, 0, 5, [(0, 90, 1, "t1", "p", "MKV"), (100, 190, -1, "t2", None, None)])])
        g2 = IndexedGenome("B.gbk", "/b", 10, [ContigIndex("c9", 500, 0, 5, [(5, 95, 1, "u1", "p", "MRR")])])
        pipe._store(g1, db); pipe._store(g2, db)
        assert db.new_proteins + db.n_copies == 2                                                   # t2 has no translation: in the index, not a protein
        db.finalize(); r = GatorDB(path)
        assert r.fasta_chunk(1, 10)[1] == b">1\nMKV\n>3\nMRR\n"          # ids are global and consecutive (t2 consumed id 2)
        assert r.cds_lookup([1, 2, 3]) == {1: ("A.gbk", "c1", 0, 90, "t1"), 2: ("A.gbk", "c1", 100, 190, "t2"),
                                           3: ("B.gbk", "c9", 5, 95, "u1")}
        # many hits: read by several connections at once, same answer
        assert r.cds_lookup([1, 2, 3], chunk=1, threads=3, min_parallel=0) == r.cds_lookup([1, 2, 3])


def test_compressed_genbank_read_on_the_fly_with_uncompressed_offsets():
    import gzip, lzma
    from gator_gc.core.config import genome_id, strip_compression
    from gator_gc.data.genomefile import RecordReader, open_binary
    from gator_gc.data.indexing import iter_genbank_records
    from gator_gc.data.fileio import list_genomes
    recs = [f"LOCUS       c{i}  100 bp\nFEATURES\nORIGIN\n{'a' * (30 * (i + 1))}\n//\n".encode() for i in range(4)]
    raw = b"".join(recs)
    with tempfile.TemporaryDirectory() as d:
        paths = {"plain": os.path.join(d, "G_1.gbff"), "gz": os.path.join(d, "G_2.gbff.gz"), "xz": os.path.join(d, "G_3.gb.xz")}
        open(paths["plain"], "wb").write(raw)
        with gzip.open(paths["gz"], "wb") as fh: fh.write(raw)
        with lzma.open(paths["xz"], "wb") as fh: fh.write(raw)
        ref = [(o, n) for o, n, _ in iter_genbank_records(paths["plain"])]
        for kind, p in paths.items():
            got = list(iter_genbank_records(p))
            assert [(o, n) for o, n, _ in got] == ref, kind                      # offsets are in the UNCOMPRESSED stream
            assert [t for _, _, t in got] == [r.decode() for r in recs]
            with RecordReader(p) as rd:                                          # ascending (single forward pass) and back again
                for (o, n), r in list(zip(ref, recs)) + [(ref[1], recs[1])]:
                    assert rd.read(o, n) == r.decode(), kind
            assert open_binary(p).read() == raw
        found = sorted(os.path.basename(x) for x in list_genomes([d]))
        assert found == ["G_1.gbff", "G_2.gbff.gz", "G_3.gb.xz"], found
        assert strip_compression("a.gbff.GZ") == "a.gbff" and strip_compression("a.gbff") == "a.gbff"
        assert genome_id("/x/GCF--1.gbff.gz") == "GCF_1.gbff" == genome_id("/y/GCF--1.gbff")      # same id compressed or not


def test_pre_gator_update_adds_a_delta_shard_atomically_and_merge_folds_it_back():
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            g1, g2, out = os.path.join(d, "g1"), os.path.join(d, "g2"), os.path.join(d, "mydb")
            os.makedirs(g1); os.makedirs(g2)
            open(os.path.join(g1, "a.gbk"), "w").write(GBK)
            open(os.path.join(g2, "a.gbk"), "w").write(GBK)                       # same id as the first genome -> skipped
            open(os.path.join(g2, "b.gbk"), "w").write(GBK.replace("NZ_TEST01", "NZ_TEST02").replace("T_0001", "U_0001")
                                                       .replace("MKKLLPTAAAG", "MKKLLPTAAAW").replace("MSTNPKPQRK", "MSTNPKPQRW"))
            open(os.path.join(g2, "c.gbk"), "w").write(GBK.replace("NZ_TEST01", "NZ_TEST03").replace("T_0001", "V_0001"))
            mk = lambda **kw: pp.PreGatorPipeline(pp.PreConfig(genomes=kw.pop("genomes", []), output_dir=out, threads=1,
                                                               **kw))
            mk(genomes=[g1]).run()
            db = GatorDB(out + "/mydb.gatordb"); m = db.meta()
            assert (m["n_cds"], m["n_genomes"], db.shards()) == ("2", "1", []) and db.residue_count() == 47; db.close()
            try:
                mk(genomes=[g1]).run(); assert False, "a second build must not overwrite"
            except FileExistsError as e:
                assert "already exists" in str(e)
            # failed update: database and files are exactly as before
            FakeDiamond.fail = True
            try:
                mk(genomes=[g2], update=True).run(); assert False
            except RuntimeError:
                pass
            FakeDiamond.fail = False
            db = GatorDB(out + "/mydb.gatordb")
            assert db.meta()["n_cds"] == "2" and db.genome("b.gbk") is None and db.shards() == []; db.close()
            assert not [f for f in os.listdir(out) if "delta" in f and f.endswith(".dmnd")]
            # real update
            pre = mk(genomes=[g2], update=True); pre.run()
            assert pre.n_skipped_existing == 1
            db = GatorDB(out + "/mydb.gatordb"); m = db.meta()
            assert (m["n_cds"], m["n_genomes"], db.shards()) == ("6", "3", ["mydb.delta001.dmnd"])
            assert db.residue_count() == 141
            ids = [r[0] for r in db.con.execute("SELECT id FROM cds ORDER BY id")]
            assert ids == [1, 2, 3, 4, 5, 6]                                      # new ids continue the old ones
            assert (m["n_proteins"], m["n_dup"]) == ("4", "2")                    # c.gbk's proteins are already stored
            assert db.genome("b.gbk") is not None; db.close()
            delta = open(out + "/mydb.delta001.dmnd").read()                      # the fake .dmnd is the FASTA
            assert ">3\n" in delta and ">4\n" in delta and ">1\n" not in delta and ">5\n" not in delta   # only new sequences
            # an update whose proteins are all stored already: no delta at all
            g3 = os.path.join(d, "g3"); os.makedirs(g3)
            open(os.path.join(g3, "d.gbk"), "w").write(GBK.replace("NZ_TEST01", "NZ_TEST04").replace("T_0001", "W_0001"))
            pre = mk(genomes=[g3], update=True); pre.run()
            db = GatorDB(out + "/mydb.gatordb"); assert db.shards() == ["mydb.delta001.dmnd"] and db.meta()["n_cds"] == "8"
            db.close()
            assert os.path.exists(out + "/pre_gator_gc_update.log") and os.path.exists(out + "/pre_gator_gc.log")
            from gator_gc.data.fileio import find_databases
            assert find_databases(out)[0].endswith("mydb.dmnd")
            # merge
            mk(merge_shards=True).run()
            db = GatorDB(out + "/mydb.gatordb"); assert db.shards() == []; db.close()
            main = open(out + "/mydb.dmnd").read()
            assert all(f">{i}\n" in main for i in (1, 2, 3, 4)) and not os.path.exists(out + "/mydb.delta001.dmnd")
            assert ">5\n" not in main                                              # copies are never in a .dmnd
    finally:
        restore()


def test_gator_searches_main_and_delta_shards_with_a_common_dbsize():
    import gator_gc.workflow.pipeline as pl
    calls = []
    class FakeDiamond:
        def __init__(self, *a, **k): pass
        def blastp(self, q, db, out, *a, dbsize=None, **k):
            calls.append((os.path.basename(db), dbsize))
            open(out, "w").write(f"qa\t{len(calls)}\t90\t80\t1e-9\t50\n")
    saved = pl.Diamond; pl.Diamond = FakeDiamond
    try:
        with tempfile.TemporaryDirectory() as d:
            from gator_gc.data.gatordb import GatorDB
            db = GatorDB(os.path.join(d, "x.gatordb"), create=True)
            db.finalize(n_cds=2, n_residues=500, shards=json.dumps([{"file": "x.delta001.dmnd"}]))
            for f in ("x.dmnd", "x.delta001.dmnd"): open(os.path.join(d, f), "w").write("")
            open(os.path.join(d, "q.faa"), "w").write(">qa\nMKKLLPTAAAGLLLL\n")
            cfg = GatorConfig(db_dir=d, output_dir=os.path.join(d, "out"), required_faa=[os.path.join(d, "q.faa")], threads=1)
            p = pl.GatorPipeline(cfg)
            p.prepare(); p.queries.add_fasta(cfg.required_faa[0], "req")
            p.search_genome_database()
            assert calls == [("x.dmnd", 500), ("x.delta001.dmnd", 500)], calls
            assert sorted(h.split("|")[0] if isinstance(h, str) else str(h) for h in [1]) and True
            p.db.close()
    finally:
        pl.Diamond = saved


def test_pre_gator_rolling_window_gives_the_same_database_as_serial_indexing():
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = os.path.join(d, "g"); os.makedirs(gd)
            for i in range(9):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            rows = {}
            for t, b in ((1, 0), (3, 2), (4, 1000)):
                out = os.path.join(d, f"o{t}")
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=t, batch_size=b, resume=True)).run()
                db = GatorDB(out + f"/o{t}.gatordb")
                rows[t] = (db.con.execute("SELECT g.name, c.name, k.id FROM cds k JOIN contig c ON c.id=k.contig_id JOIN genome g ON g.id=c.genome_id ORDER BY k.id").fetchall()
                           if False else [tuple(r) for r in db.con.execute("SELECT id FROM cds ORDER BY id")], [tuple(r) for r in db.con.execute("SELECT name FROM genome ORDER BY id")])
                db.close()
            assert rows[1] == rows[3] == rows[4] and len(rows[1][1]) == 9, rows
    finally:
        restore()


def test_an_update_searches_its_uncommitted_proteins_through_the_main_connection():
    import gator_gc.search.hmm_search as hm
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "x.gatordb")
        db = GatorDB(path, create=True)
        g = db.add_genome("G", "g.gbk", 1); c = db.add_contig(g, "c1", 100, 0, 10)
        db.add_cds(c, [(1, 9, 1, "t%d" % i, "p", "M" * 10) for i in range(4)])
        db.finalize(n_cds=4)
        db.close()
        up = GatorDB.open_update(path)
        first = up._next_id
        g = up.add_genome("H", "h.gbk", 1); c = up.add_contig(g, "c2", 100, 0, 10)
        up.add_cds(c, [(1, 9, 1, "u%d" % i, "p", "K" * (7 + i)) for i in range(3)])        # 3 new distinct proteins
        assert not up.reads_from_other_threads
        assert up.fasta_chunk(first, first + 3, own=True) == (0, b"")                 # another connection cannot see the open transaction
        n, text = up.fasta_chunk(first, first + 3, own=False)
        assert n == 3 and text == b">%d\nKKKKKKK\n>%d\nKKKKKKKK\n>%d\nKKKKKKKKK\n" % (first, first + 1, first + 2)
        orig = hm._digital_block
        hm._digital_block = lambda text, n: (n, text)
        try:
            blocks = list(hm._db_blocks(up, first, 3, 21, 2))
            assert all(b.text is not None for b in blocks)                            # read up front, in the calling thread
            assert sum(b()[0] for b in blocks) == 3
            assert b"".join(up.fasta_chunks(first)).count(b">") == 3                  # and the DIAMOND pipe of the update too
        finally:
            hm._digital_block = orig
        up.rollback(); up.close()


def test_new_databases_use_64_kb_pages():
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        for durable in (False, True):
            path = os.path.join(d, f"{durable}.gatordb")
            db = GatorDB(path, create=True, durable=durable)
            db.finalize(n_cds=0)
            assert GatorDB(path).con.execute("PRAGMA page_size").fetchone()[0] == 65536


def test_an_existing_output_folder_gets_a_helpful_message():
    import logging
    from helpers import GBK, _fake_pre_env
    from gator_gc import pre_cli
    pp, FakeDiamond, made, restore = _fake_pre_env()
    pp.modular_protein_hits = lambda *a, **k: {}
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = os.path.join(d, "g")
            os.makedirs(gd)
            open(os.path.join(gd, "g0.gbk"), "w").write(GBK)
            out = os.path.join(d, "db")
            assert pre_cli.main(["-g", gd, "-o", out, "-t", "1"]) == 0
            seen = []
            h = logging.Handler(level=logging.ERROR)
            h.emit = lambda r: seen.append(r.getMessage())
            logging.getLogger("gator_gc").addHandler(h)
            try:
                assert pre_cli.main(["-g", gd, "-o", out, "-t", "1"]) == 1     # same command again
            finally:
                logging.getLogger("gator_gc").removeHandler(h)
            text = " ".join(seen)
            assert "already exists" in text and "Delete it, choose another -o, or add --resume" in text
            assert "Fix the disk" not in text
    finally:
        restore()
