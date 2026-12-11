"""Window finding, hit statistics and writing windows."""
import csv
import os
import sys
import tempfile
from gator_gc.core.config import GatorConfig, strip_ext
from gator_gc.data.fileio import FastaDBWriter
from gator_gc.search.hits import WindowFinder
from gator_gc.core.models import CDSMeta, Hit, WindowInfo, WindowSet
from gator_gc.search.rules import Rule
from gator_gc.search.queries import QuerySet
from helpers import _RecordingWriter


def test_fastadb_roundtrip():
    with tempfile.TemporaryDirectory() as d:
        w = FastaDBWriter(os.path.join(d, "db.faa"))
        for win in ("window_1--A.gbff", "window_2--B.gbff", "window_3--C.gbff"):
            for i in range(2):
                w.write(win, f"{win[7]}|{i}", "MKV" * (i + 1))
        db = w.close()
        sub = db.subset({"window_2--B"}, os.path.join(d, "sub.faa"))
        assert set(sub.index) == {"window_1--A", "window_3--C"}
        faa = sub.extract_window("window_3--C", d)
        txt = open(faa).read()
        assert txt.count(">") == 2 and ">3|0" in txt and ">3|1" in txt and ">2|" not in txt


def test_window_finder():
    mk = lambda p, s, e: Hit(p, "req", False, False, s, e, f"{p}{s}|_|g.gbk", "g.gbk|-|c1")
    hits = {"g.gbk|-|c1": [mk("a", 0, 100), mk("b", 200, 300), mk("a", 900_000, 900_100)]}
    wins = WindowFinder(10_000, Rule.all_of(["a", "b"])).find(hits)
    assert len(wins) == 1 and {h.query_protein for h in wins[0]} == {"a", "b"}


def test_window_builder_from_index_without_genbank_parsing():
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.analysis.windows import WindowBuilder
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "out"); os.makedirs(out)
        w = GatorDB(os.path.join(d, "x.gatordb"), create=True)
        gid = w.add_genome("G.gbk", "/nowhere/G.gbk", 1)
        cid = w.add_contig(gid, "c1", 50_000, 0, 1)
        w.add_cds(cid, [(100, 400, 1, "t0", "near_edge", "MA"), (5000, 5300, 1, "t1", "kinase", "MK"),
                        (6000, 6300, -1, "t2", None, "MR"), (9000, 9300, 1, "t3", "far", "MW"),
                        (30_000, 30_300, 1, "t4", "outside", "MQ")])
        w.finalize(); db = GatorDB(os.path.join(d, "x.gatordb"))
        cfg = GatorConfig(db_dir="x", output_dir=out, threads=1, window_extension_kb=1)
        hit = Hit("qA", "req", False, False, 5000, 5300, "t1|_|G.gbk", "G.gbk|-|c1")
        hit2 = Hit("qB", "req", False, False, 6000, 6300, "t2|_|G.gbk", "G.gbk|-|c1")
        writer = FastaDBWriter(os.path.join(d, "p.faa"))
        ws = WindowBuilder(cfg, db, {"G.gbk|-|c1": [hit, hit2]}, {}, writer).build([[hit, hit2]])
        proteome = writer.close()
        (name, info), = ws.info.items()
        assert name.startswith("window_1--G")
        assert info.record_length == 6300 + 1000 - 4000                     # [5000-1000, 6300+1000)
        assert [c.locus for c in info.cds] == ["t1|_|G.gbk", "t2|_|G.gbk"]   # t0 / t3 / t4 outside the window
        assert info.cds[0].start == 1000 and info.cds[0].gator_query == "req" and info.cds[0].gator_hit == "qA"
        assert info.cds[1].product == "no_annotation" and info.cds[1].strand == -1
        assert not info.cds[0].contig_edge
        assert ws.locus_to_window == {"t1|_|G.gbk": 1, "t2|_|G.gbk": 1}
        assert list(proteome.index) == [strip_ext(name)]
        text = open(proteome.extract_window(strip_ext(name), d)).read()
        assert ">1|2\nMK" in text and ">1|3\nMR" in text                       # '<window>|<cds id>', no long names
        assert [c.cds_id for c in info.cds] == [2, 3] and info.id_to_locus == {2: "t1|_|G.gbk", 3: "t2|_|G.gbk"}


def test_group_hits_resolves_integer_ids_via_index():
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.search.hits import group_hits_by_contig
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "x.gatordb")
        w = GatorDB(p, create=True)
        g1, g2 = w.add_genome("A.gbk", "/a", 1), w.add_genome("B.gbk", "/b", 1)
        c1, c2 = w.add_contig(g1, "ctgA", 1000, 0, 1), w.add_contig(g2, "ctgB", 1000, 0, 1)
        ia = w.add_cds(c1, [(10, 100, 1, "a1", "p", "MK"), (200, 300, -1, "a2", "p", "MR")])
        ib = w.add_cds(c2, [(5, 50, 1, "b1", "p", "MW")])
        w.finalize(); db = GatorDB(p)
        q = QuerySet()
        q.proteins["qry"] = __import__("gator_gc.search.queries", fromlist=["QueryProtein"]).QueryProtein("qry", "req", "M")
        q.proteins["qry"].hits = {ib[0], ia[1], ia[0]}
        by_contig, proteins = group_hits_by_contig(q, "req", db)
        assert proteins == {"qry"} and set(by_contig) == {"A.gbk|-|ctgA", "B.gbk|-|ctgB"}
        h = by_contig["A.gbk|-|ctgA"]
        assert [(x.start_position, x.end_position, x.locus) for x in h] == [(10, 100, "a1|_|A.gbk"), (200, 300, "a2|_|A.gbk")]
        q.proteins["qry"].hits = {12345}
        try:
            group_hits_by_contig(q, "req", db)
        except Exception as e:
            assert "not in the database index" in str(e)
        else:
            raise SystemExit("unknown id accepted")
        nf = os.path.join(d, "dm.tsv"); open(nf, "w").write("qry\t7\nqry\t9\n")
        q2 = QuerySet(); q2.proteins["qry"] = __import__("gator_gc.search.queries", fromlist=["QueryProtein"]).QueryProtein("qry", "req", "M")
        assert q2.add_diamond_hits(nf) == 2 and q2.proteins["qry"].hits == {7, 9}
        open(nf, "w").write("qry\tlocus|_|old|-|1|-|2|-|c\n")
        try:
            q2.add_diamond_hits(nf)
        except Exception as e:
            assert "older" in str(e)
        else:
            raise SystemExit("old-format id accepted")


def test_allvsall_parser_compact_headers_presence_and_links():
    from gator_gc.search.homology import AllVsAllParser
    mk = lambda loc, s, e, i: CDSMeta(s, e, 1, loc, "prod", "req", False, False, "q", False, i)
    ws = WindowSet()
    ws.info["window_1--A.gbff"] = WindowInfo("window_1--A.gbff", 1000, [mk("a1", 0, 90, 11), mk("a2", 100, 190, 12)])
    ws.info["window_2--B.gbff"] = WindowInfo("window_2--B.gbff", 800, [mk("b1", 10, 100, 21)])
    p = AllVsAllParser(ws, collect_links=False)
    assert p.columns == ("qseqid", "sseqid")
    with tempfile.TemporaryDirectory() as d:
        t = os.path.join(d, "t.tsv")
        open(t, "w").write("1|11\t1|11\n1|11\t2|21\n1|12\t1|12\n9|1\t1|11\n1|999\t2|21\nbad\t1|11\n")
        r = p.parse(t)
        pa = r.presence["window_1--A.gbff"]
        assert pa.loci == ["a1", "a2"]
        assert pa.matrix.tolist() == [[1.0, 1.0], [1.0, 0.0]]                 # a1 in A and B; a2 only in A; junk ignored
        pl = AllVsAllParser(ws, collect_links=True)
        assert pl.columns == ("qseqid", "sseqid", "qstart", "qend", "sstart", "send", "bitscore", "pident")
        open(t, "w").write("1|11\t2|21\t5\t40\t3\t38\t77.5\t91.2\n1|11\t2|21\n")     # short line skipped
        r = pl.parse(t)
        (item,) = r.links["window_1--A.gbff"]["window_2--B.gbff"]
        assert (item.query_aa_start, item.query_aa_end, item.hit_aa_start, item.hit_aa_end, item.bit_score, item.identity) == (5, 40, 3, 38, 77.5, 91.2)
        assert item.locus_query == "a1" and item.hit_start == 10 and r.hits == {"a1": {"b1"}}


def test_hmm_hits_must_be_integer_ids_and_stage_timer():
    from gator_gc.core.log import StageTimer
    q = QuerySet()
    q.add_hmm("PF1", "req", ["5", "7"])
    assert q.proteins["PF1"].hits == {5, 7}
    try:
        q.add_hmm("PF2", "req", ["locus|_|g|-|1|-|2|-|c"])
    except Exception as e:
        assert "integer database ids" in str(e)
    else:
        raise SystemExit("non-integer HMM hit accepted")
    t = StageTimer()
    with t.stage("a"): pass
    with t.stage("a"): pass
    assert list(t.durations) == ["a"] and "a" in t.summary()


def test_builder_makes_one_write_call_per_genome_and_keeps_window_numbers():
    import gator_gc.analysis.windows as W
    from gator_gc.data.gatordb import GatorDB
    calls = []

    class FakeWriter:
        def __init__(self, cfg, db): pass
        def write_genome(self, gid, items):
            calls.append((gid, [(c, ctg.byte_offset, [s.number for s in specs]) for c, ctg, specs in items]))

    real = W.GenbankWindowWriter
    W.GenbankWindowWriter = FakeWriter
    try:
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out"); os.makedirs(out)
            w = GatorDB(os.path.join(d, "x.gatordb"), create=True)
            gid = w.add_genome("G.gbff", "/g.gbff.gz", 1)
            w.add_contig(gid, "cB", 5000, 0, 100)           # first in the file ...
            w.add_contig(gid, "cA", 5000, 900, 100)         # ... but alphabetically first
            for cname in ("cA", "cB"):
                cid = w.con.execute("SELECT id FROM contig WHERE name=?", (cname,)).fetchone()[0]
                w.add_cds(cid, [(1000, 1300, 1, f"{cname}1", "p", "MK")])
            w.finalize(); db = GatorDB(os.path.join(d, "x.gatordb"))
            cfg = GatorConfig(db_dir="x", output_dir=out, threads=1, window_extension_kb=1)
            hits = [[Hit("q", "req", False, False, 1000, 1300, f"{c}1|_|G.gbff", f"G.gbff|-|{c}")] for c in ("cB", "cA")]
            writer = FastaDBWriter(os.path.join(d, "p.faa"))
            ws = W.WindowBuilder(cfg, db, {}, {}, writer).build(hits)
            writer.close()
            assert calls == []                                                                         # building writes no GenBank
            assert W.write_genbanks(cfg, db, ws, list(ws.info)) == 2
            assert [(i.name.split("--")[0]) for i in ws.info.values()] == ["window_1", "window_2"]     # numbering: contig name order
            (gname, items), = calls
            assert gname == "G.gbff" and len(calls) == 1                                               # one call per genome
            assert [(c, o, n) for c, o, n in items] == [("cA", 900, [1]), ("cB", 0, [2])]              # numbers follow contig name order
    finally:
        W.GenbankWindowWriter = real


def test_windows_are_written_by_several_processes_with_the_same_numbering_and_errors_surface():
    import types
    import gator_gc.analysis.windows as W
    from gator_gc.core.exceptions import GenomeProcessingError
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.data.indexing import iter_genbank_records
    stub = types.ModuleType("Bio"); stub.SeqIO = types.ModuleType("Bio.SeqIO")           # write_genome only imports it
    saved_bio, real = sys.modules.get("Bio"), W.GenbankWindowWriter
    sys.modules["Bio"], W.GenbankWindowWriter = stub, _RecordingWriter
    try:
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "out"); os.makedirs(out)
            w = GatorDB(os.path.join(d, "x.gatordb"), create=True)
            hits = []
            for i in range(6):
                path = os.path.join(d, f"G{i}.gbff")
                open(path, "w").write(f"LOCUS       c{i}  5000 bp\nORIGIN\n{'a' * 50}\n//\n")
                (off, n, _), = list(iter_genbank_records(path))
                gid = w.add_genome(f"G{i}.gbff", path, os.path.getsize(path))
                cid = w.add_contig(gid, f"c{i}", 5000, off, n)
                w.add_cds(cid, [(1000, 1300, 1, f"c{i}1", "p", "MK")])
                hits.append([Hit("q", "req", False, False, 1000, 1300, f"c{i}1|_|G{i}.gbff", f"G{i}.gbff|-|c{i}")])
            w.finalize(); db = GatorDB(os.path.join(d, "x.gatordb"))
            cfg = GatorConfig(db_dir="x", output_dir=out, threads=3, window_extension_kb=1)
            writer = FastaDBWriter(os.path.join(d, "p.faa"))
            ws = W.WindowBuilder(cfg, db, {}, {}, writer).build(hits)
            writer.close()
            W.write_genbanks(cfg, db, ws, list(ws.info))
            files = sorted(os.listdir(cfg.genbanks_dir))
            assert files == [f"window_{n}--G{n - 1}.gbff" for n in range(1, 7)], files        # every window, numbered in genome order
            first = open(os.path.join(cfg.genbanks_dir, files[0])).read().split("\n")
            assert first[0] == "c0" and int(first[2]) != os.getpid()                           # written by a worker process
            assert {open(os.path.join(cfg.genbanks_dir, f)).read().split("\n")[2] for f in files} != {str(os.getpid())}
            # a worker's error reaches the caller (the genome file changed since indexing)
            open(os.path.join(d, "G3.gbff"), "a").write("extra")
            try:
                W.write_genbanks(cfg, db, ws, list(ws.info)); assert False
            except GenomeProcessingError as e:
                assert "changed since it was indexed" in str(e)
    finally:
        W.GenbankWindowWriter = real
        if saved_bio is None: sys.modules.pop("Bio", None)
        else: sys.modules["Bio"] = saved_bio


def test_real_writer_reads_gz_records_in_ascending_offset_order():
    import gzip, sys, types
    import gator_gc.analysis.windows as W
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.data.indexing import iter_genbank_records
    recs = [f"LOCUS       c{i}  100 bp\nORIGIN\n{'a' * 50}\n//\n".encode() for i in range(3)]
    with tempfile.TemporaryDirectory() as d:
        gz = os.path.join(d, "G.gbff.gz")
        with gzip.open(gz, "wb") as fh:
            fh.write(b"".join(recs))
        spans = [(o, n) for o, n, _ in iter_genbank_records(gz)]
        w = GatorDB(os.path.join(d, "x.gatordb"), create=True)
        gid = w.add_genome("G.gbff", gz, os.path.getsize(gz))               # size = compressed size on disk
        for i, (o, n) in enumerate(spans):
            w.add_contig(gid, f"c{i}", 100, o, n)
        w.finalize()
        db = GatorDB(os.path.join(d, "x.gatordb"))
        cfg = GatorConfig(db_dir="x", output_dir=d, threads=1)

        seen = []
        writer = W.GenbankWindowWriter(cfg, db)
        writer._write_contig = lambda SeqIO, path, g, contig, text, specs: seen.append((contig, text))
        stub = types.ModuleType("Bio")                                      # write_genome only does `from Bio import SeqIO`;
        stub.SeqIO = types.ModuleType("Bio.SeqIO")                          # real parsing is replaced above, so no Biopython needed
        saved = sys.modules.get("Bio")
        sys.modules["Bio"] = stub
        try:
            items = [(f"c{i}", db.contig("G.gbff", f"c{i}"), []) for i in (2, 0, 1)]     # deliberately not in file order
            writer.write_genome("G.gbff", items)
        finally:
            if saved is None:
                sys.modules.pop("Bio", None)
            else:
                sys.modules["Bio"] = saved
        assert [c for c, _ in seen] == ["c0", "c1", "c2"]                    # sorted by byte offset: one forward pass
        assert all(t == r.decode() for (_, t), r in zip(seen, recs))

        # a relocated, decompressed copy is accepted (its size differs; the contig-id check guards the content)
        plain = os.path.join(d, "copy", "G.gbff")
        os.makedirs(os.path.dirname(plain))
        open(plain, "wb").write(b"".join(recs))
        relocated = W.GenbankWindowWriter(GatorConfig(db_dir="x", output_dir=d, genomes=[plain]), db)
        assert relocated._path("G.gbff") == plain

        # a file that grew on disk after indexing is refused
        assert W.GenbankWindowWriter(cfg, db)._path("G.gbff") == gz
        open(gz, "ab").write(b"x")
        try:
            W.GenbankWindowWriter(cfg, db)._path("G.gbff")
        except Exception as e:
            assert "changed since it was indexed" in str(e)
        else:
            raise SystemExit("stale compressed file accepted")


def test_window_finder_with_boolean_rules():
    def mk(p, s):
        return Hit(p, "req", False, False, s, s + 100, f"{p}{s}|_|g.gbk", "g.gbk|-|c1")
    hits = lambda: {"g.gbk|-|c1": [mk("a", 0), mk("b", 500), mk("c", 500_000), mk("a", 1_000_000)]}
    gap = 20_000
    assert len(WindowFinder(gap, Rule.parse("a AND b")).find(hits())) == 1
    assert len(WindowFinder(gap, Rule.parse("a OR c")).find(hits())) == 3       # 3 clusters satisfy it
    xor = WindowFinder(gap, Rule.parse("a XOR b")).find(hits())                 # a+b together fail; lone a ok
    assert len(xor) == 1 and {h.query_protein for h in xor[0]} == {"a"}
    notb = WindowFinder(gap, Rule.parse("a AND NOT b")).find(hits())
    assert len(notb) == 1 and notb[0][0].start_position == 1_000_000


def test_fasta_db_fingerprints_and_multi_window_extraction():
    with tempfile.TemporaryDirectory() as d:
        w = FastaDBWriter(os.path.join(d, "db.faa"))
        for win, seqs in (("window_1--A", ["MKV", "MKL"]), ("window_2--B", ["MKL", "MKV"]), ("window_3--C", ["MKV", "MMM"])):
            for i, s in enumerate(seqs):
                w.write(win + ".gbff", f"{win[7]}|{i}", s)
        db = w.close()
        fp = db.fingerprints()
        assert fp["window_1--A"] == fp["window_2--B"] != fp["window_3--C"]          # order does not matter
        out = os.path.join(d, "q.faa")
        assert db.extract_windows(["window_3--C", "nope", "window_1--A"], out) == ["window_3--C", "window_1--A"]
        assert open(out).read().count(">") == 4


def test_hit_statistics_identity_cover_evalue_for_protein_and_hmm_hits():
    import types
    import gator_gc.search.hmm_search as hm
    from gator_gc.search.hits import group_hits_by_contig
    from gator_gc.search.queries import QueryProtein
    from gator_gc.output.tables import TableWriter

    # ---- DIAMOND: best bit score per (query, subject) wins; plain 2-column tables still work
    q = QuerySet()
    q.proteins["qry"] = QueryProtein("qry", "req", "MKV")
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "t.tsv")
        open(f, "w").write("qry\t7\t55.5\t80.0\t1e-30\t120\nqry\t7\t60.1\t90.0\t1e-40\t150\nqry\t9\t40.0\t71.0\t2e-9\t60\n")
        assert q.add_diamond_hits(f) == 3
        assert q.proteins["qry"].stats == {7: (60.1, 90.0, 1e-40, 150.0), 9: (40.0, 71.0, 2e-9, 60.0)}
        open(f, "w").write("qry\t11\n")
        q.add_diamond_hits(f)
        assert 11 in q.proteins["qry"].hits and 11 not in q.proteins["qry"].stats

    # ---- HMM hits: sequence E-value and % of the profile covered; identity is not applicable
    q.add_hmm("PF1", "req", {"7": (1e-25, 88.0), "9": (3e-5, float("nan"))})
    assert q.proteins["PF1"].hits == {7, 9} and q.proteins["PF1"].stats[7] == (None, 88.0, 1e-25, None)
    assert q.proteins["PF1"].stats[9][1] is None
    q.add_hmm("PF2", "opt", ["5"])
    assert q.proteins["PF2"].hits == {5} and q.proteins["PF2"].stats == {}

    # ---- pyhmmer objects -> statistics (fake hit objects; real pyhmmer is not installed here)
    aln = lambda a, b, n: types.SimpleNamespace(hmm_from=a, hmm_to=b, hmm_length=n)
    dom = lambda score, a, b, n, rep=True: types.SimpleNamespace(score=score, reported=rep, alignment=aln(a, b, n))
    hit = types.SimpleNamespace(evalue=2e-12, domains=[dom(10, 1, 50, 200), dom(30, 11, 110, 200), dom(99, 1, 200, 200, False)])
    assert hm._hmm_stats(hit) == (2e-12, 50.0)                         # best REPORTED domain: 100 of 200 profile positions
    bad = types.SimpleNamespace(evalue=1e-3, domains=[types.SimpleNamespace(score=5, reported=True)])
    ev, cov = hm._hmm_stats(bad)
    assert ev == 1e-3 and cov != cov                                     # no alignment info -> NaN, never a crash

    # ---- the table: protein and HMM hits, NA where a statistic does not apply (NRPS/PKS-class hits)
    class FakeDB:
        def cds_lookup(self, ids, **kw):
            return {i: (f"G{i}.gbk", "c1", 100 * i, 100 * i + 50, f"tag{i}") for i in ids}
    q.proteins["nrps"] = QueryProtein("nrps", "req", "MK", is_nrps=True); q.proteins["nrps"].hits = {3}
    by_contig, _ = group_hits_by_contig(q, "req", FakeDB())
    hits = [h for lst in by_contig.values() for h in lst]
    with tempfile.TemporaryDirectory() as d:
        cfg = GatorConfig(db_dir="x", output_dir=d)
        TableWriter(cfg).write_hits(hits, {})
        rows = list(csv.DictReader(open(cfg.hits_tsv), delimiter="\t"))
    assert list(rows[0])[-4:] == ["identity_pct", "query_cover_pct", "evalue", "window"]
    by = {(r["query_protein"], r["locus"].split("|")[0]): r for r in rows}
    p = by[("qry", "tag7")]
    assert (p["identity_pct"], p["query_cover_pct"], p["evalue"]) == ("60.1", "90.0", "1e-40")
    h = by[("PF1", "tag7")]
    assert (h["identity_pct"], h["query_cover_pct"], h["evalue"]) == ("NA", "88.0", "1e-25")
    assert by[("PF1", "tag9")]["query_cover_pct"] == "NA" and by[("PF1", "tag9")]["evalue"] == "3e-05"
    n = by[("nrps", "tag3")]
    assert (n["identity_pct"], n["query_cover_pct"], n["evalue"]) == ("NA", "NA", "NA")


def test_rule_mode_ignores_proteins_the_rule_does_not_name():
    import gator_gc.workflow.pipeline as pl
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "q.faa")
        open(f, "w").write(">a first protein\nMKKLLPTAAAG\n>b\nMKKLLPTAAAG\n>c\nMSTNPKPQRK\n>d other\nMAAAAAA\n")
        cfg = GatorConfig(db_dir=d, output_dir=os.path.join(d, "out"), optional_faa=[f], rule="a and c", threads=1)
        os.makedirs(cfg.tmp_dir)
        saved = pl.modular_domain_hits; pl.modular_domain_hits = lambda *a, **k: {}
        try:
            p = pl.GatorPipeline(cfg); p.classify_queries()
        finally:
            pl.modular_domain_hits = saved
        assert sorted(p.queries.proteins) == ["a_first_protein", "c"]                 # b and d_other were dropped
        assert "d_other" not in open(os.path.join(cfg.tmp_dir, "all_merged_queries.faa")).read()
        rule = p.resolve_rule()
        assert rule.terms == {"a_first_protein", "c"}


def test_protein_hit_by_two_queries_keeps_both_names():
    from types import SimpleNamespace as NS
    from gator_gc.analysis.windows import WindowBuilder
    hit = lambda q: NS(query_type="req", is_nrps=False, is_pks=False, query_protein=q)
    per_locus = [{"L1": [hit("AMP-binding"), hit("PP-binding")], "L2": [hit("PKS_KS")]}, {}]       # the contig's req, opt hits
    assert WindowBuilder._annotate(per_locus, "L1") == ("req", False, False, "AMP-binding, PP-binding")
    assert WindowBuilder._annotate(per_locus, "L2")[3] == "PKS_KS" and WindowBuilder._annotate(per_locus, "L3") == (None, False, False, None)


def test_window_rows_read_ahead_on_threads_give_identical_windows():
    """Many windows: the database rows are read by several connections in batches; numbering, CDS and the protein
    FASTA must be exactly those of reading one window at a time."""
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.analysis.windows import WindowBuilder
    with tempfile.TemporaryDirectory() as d:
        w = GatorDB(os.path.join(d, "x.gatordb"), create=True)
        jobs, hits_by = [], {}
        for g in range(30):
            gid = w.add_genome(f"G{g}.gbk", f"/nowhere/G{g}.gbk", 1)
            for c in range(3):
                cid = w.add_contig(gid, f"c{c}", 90_000, 0, 1)
                w.add_cds(cid, [(k * 1000, k * 1000 + 600, 1 if k % 2 else -1, f"t{g}_{c}_{k}", f"p{k}", "MK" + "A" * (k % 7))
                                for k in range(80)])
                for start in (5000, 60_000):
                    h = Hit("qA", "req", False, False, start, start + 600, f"t{g}_{c}_{start // 1000}|_|G{g}.gbk", f"G{g}.gbk|-|c{c}")
                    hits_by.setdefault(h.genome_contig_id, []).append(h)
                    jobs.append([h])
        w.finalize()
        db = GatorDB(os.path.join(d, "x.gatordb"))
        out = {}
        for threads in (1, 4):
            o = os.path.join(d, f"out{threads}")
            os.makedirs(o)
            cfg = GatorConfig(db_dir="x", output_dir=o, threads=threads, window_extension_kb=3)
            writer = FastaDBWriter(os.path.join(o, "p.faa"))
            b = WindowBuilder(cfg, db, hits_by, {}, writer)
            b.BATCH = 7                                                    # many batches, two in flight
            ws = b.build([list(j) for j in jobs])
            writer.close()
            out[threads] = ({k: (v.record_length, [(c.locus, c.start, c.end, c.strand, c.product) for c in v.cds])
                             for k, v in ws.info.items()}, dict(ws.locus_to_window), open(os.path.join(o, "p.faa")).read())
        assert len(out[1][0]) == 180 and out[1] == out[4]
