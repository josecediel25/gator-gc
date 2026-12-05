"""Smoke tests for the logic that needs no external binaries / Biopython.
Run:  python tests/test_core.py   (or pytest)"""
import csv
import json
import os
import sys
import sqlite3
import tempfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from gator_gc.core.config import GatorConfig, strip_ext
from gator_gc.workflow.dedup import Deduplicator
from gator_gc.data.fileio import FastaDBWriter
from gator_gc.search.hits import WindowFinder
from gator_gc.core.models import CDSMeta, Hit, PresenceAbsence, WindowInfo, WindowSet
from gator_gc.search.rules import Rule, RuleSyntaxError
from gator_gc.search.queries import QuerySet
from gator_gc.search.hmm_search import HmmHitCache, count_records
from gator_gc.analysis.scoring import FocalScorer
from gator_gc.output.tables import TableWriter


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


def test_cds_scope_requires_one_gene_to_satisfy_the_whole_expression():
    from gator_gc.core.exceptions import NoValidWindowsError
    rule = Rule.parse("(LanB_N or LanB_C) and cds(LANC_like and not Pkinase) and not YcaO")
    assert rule.has_cds and Rule.parse(str(rule)).node == rule.node          # printed form re-parses to the same rule
    assert str(rule) == "(LanB_N or LanB_C) and cds(LANC_like and not(Pkinase)) and not(YcaO)"

    def hit(name, locus, start):
        return Hit(name, "req", False, False, start, start + 100, f"{locus}|_|g.gbk", "g.gbk|-|c1")

    def windows(*hits):
        return WindowFinder(10_000, rule).find({"g.gbk|-|c1": list(hits)}) if hits else []

    # LanC on its own gene, kinase on another gene: the cds() condition holds
    assert len(windows(hit("LanB_N", "g1", 0), hit("LANC_like", "g2", 200), hit("Pkinase", "g3", 400))) == 1
    # kinase fused into the LanC gene (same locus): LanKC-like, rejected although both names are in the window
    try:
        windows(hit("LanB_N", "g1", 0), hit("LANC_like", "g2", 200), hit("Pkinase", "g2", 200))
        assert False
    except NoValidWindowsError:
        pass
    # two LanC genes, only one fused to a kinase: the clean one is enough
    assert len(windows(hit("LanB_C", "g1", 0), hit("LANC_like", "g2", 200), hit("Pkinase", "g2", 200),
                       hit("LANC_like", "g3", 400))) == 1
    # YcaO outside cds() still looks at the whole window
    try:
        windows(hit("LanB_N", "g1", 0), hit("LANC_like", "g2", 200), hit("YcaO", "g4", 600))
        assert False
    except NoValidWindowsError:
        pass


def test_cds_syntax_rules():
    from gator_gc.search.rules import RuleSyntaxError, rule_names
    assert rule_names("CDS(a and b) or c") == {"a", "b", "c"}                 # cds is a keyword, not a name
    assert Rule.parse("cds and b").terms == {"cds", "b"}                       # ...unless it is not followed by "("
    assert not Rule.parse("a and b").has_cds
    for bad in ("cds(a and cds(b))", "cds(a", "cds()"):
        try:
            Rule.parse(bad); assert False, bad
        except RuleSyntaxError:
            pass
    try:
        Rule.parse("cds(a)").evaluate({"a"}); assert False                    # per-gene data is required
    except ValueError:
        pass
    r = Rule.parse("cds(a and b) xor c")
    assert r.evaluate({"a", "b"}, [{"a", "b"}]) and not r.evaluate({"a", "b"}, [{"a"}, {"b"}])


def test_window_finder():
    mk = lambda p, s, e: Hit(p, "req", False, False, s, e, f"{p}{s}|_|g.gbk", "g.gbk|-|c1")
    hits = {"g.gbk|-|c1": [mk("a", 0, 100), mk("b", 200, 300), mk("a", 900_000, 900_100)]}
    wins = WindowFinder(10_000, Rule.all_of(["a", "b"])).find(hits)
    assert len(wins) == 1 and {h.query_protein for h in wins[0]} == {"a", "b"}


def test_scoring_matches_scipy_formula():
    from scipy.stats import norm
    loci = [f"l{i}" for i in range(12)]
    req_opt = {"l2", "l7"}
    rng = np.random.default_rng(1)
    pa = PresenceAbsence("w.gbff", loci, (rng.random((12, 6)) > 0.4).astype(float))
    new = FocalScorer(req_opt).score(pa)
    n = len(loci) + 1
    arrays = []
    for l in req_opt:
        pos = loci.index(l) + 1
        p = norm.pdf(np.arange(1, n), loc=pos, scale=(n * 15) / 200)
        arrays.append(p / p.max())
    w = np.max(np.array(arrays), axis=0)
    old_sums = (pa.matrix * w[:, None]).sum(axis=0)
    assert np.allclose(new.sums, old_sums)
    assert np.isclose(new.gfs.max(), 1.0)


_ids = iter(range(1, 10_000))


def _cds(locus, start):
    return CDSMeta(start, start + 90, 1, locus, "prod", "req", False, False, "q", False, next(_ids))


def test_dedup_loop_with_fake_diamond():
    import gator_gc.workflow.dedup as dedup_mod

    class FakeDiamond:
        def __init__(self, *a, **k): pass
        def makedb(self, fasta, db):
            open(db, "wb").write(open(fasta, "rb").read()); return db
        def blastp(self, query, db, out, *a, **k):
            def read(p):
                recs, h = [], None
                for line in open(p):
                    line = line.strip()
                    if line.startswith(">"): h = line[1:]
                    elif h: recs.append((h, line)); h = None
                return recs
            with open(out, "w") as fh:
                for qh, qs in read(query):
                    for hh, hs in read(db):
                        if qs == hs:
                            fh.write("\t".join([qh, hh, "100", "30", "0", "0", "1", "30", "1", "30", "0", "50"]) + "\n")

    dedup_mod.Diamond = FakeDiamond
    fam = {"A": ["g1", "g2", "g3"], "B": ["g1", "g2", "g3"], "C": ["g1", "g9", "g3"], "D": ["g7"]}
    sizes = {"A": 3000, "B": 2000, "C": 2500, "D": 500}
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "out")
        os.makedirs(os.path.join(out, "tmp"))
        cfg = GatorConfig(required_faa=["x"], genomes=[], db_dir="x", output_dir=out, threads=1, no_neighborhood_figs=True)
        ws, writer = WindowSet(), FastaDBWriter(os.path.join(out, "tmp", "db.faa"))
        req_opt = set()
        for n, (k, genes) in enumerate(fam.items(), 1):
            name = f"window_{n}--{k}.gbff"
            cds = [_cds(f"{k.lower()}{i}", i * 100) for i in range(len(genes))]
            req_opt.add(cds[0].locus)
            ws.info[name] = WindowInfo(name, sizes[k], cds)
            for c, g in zip(cds, genes):
                writer.write(name, f"{n}|{c.cds_id}", g)
        res = Deduplicator(cfg, ws, writer.close(), req_opt, TableWriter(cfg)).run()
        assert res.unique_windows == {"window_1--A.gbff", "window_3--C.gbff", "window_4--D.gbff"}, res.unique_windows
        rows = list(csv.reader(open(cfg.dedup_gfs)))
        assert rows[0] == ["Gator Focal Window", "Gator Window", "Gator Focal Score"]
        assert any(r[0] == "window_1--A.gbff" and r[1] == "window_2--B.gbff" and float(r[2]) == 1.0 for r in rows[1:])
        assert abs(res.conservation["window_1--A"]["a0"] - 1.0) < 1e-9 or res.conservation["window_1--A"]["a0"] > 0.5
        TableWriter(cfg).write_concatenated(res.unique_windows)
        ranked, scores = TableWriter(cfg).read_concatenated()
        assert ranked["window_1--A.gbff"][0] == "window_1--A.gbff"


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
        assert r.meta()["schema_version"] == "2" and r.genome("G.gbk") == (gb, len(raw))
        ctg = r.contig("G.gbk", "c1"); assert ctg.length == 100_000 and r.contig("G.gbk", "zz") is None
        rows = r.cds_in_range(ctg.id, 0, 6000)
        assert [x.locus_tag for x in rows] == ["t1", "t2"] and rows[1].translation is None
        assert r.cds_in_range(ctg.id, 1001, 6000)[0].locus_tag == "t2"       # partially outside -> excluded (Biopython rule)
        nrps, pks = r.modular_ids()
        assert nrps == {1, 3} and pks == {2, 3}
        assert [x.id for x in rows] == [1, 2]                                   # ids are consecutive, in record order
        look = r.cds_lookup([3, 1, 999])
        assert look == {1: ("G.gbk", "c1", 1000, 1300, "t1"), 3: ("G.gbk", "c1", 90_000, 90_300, "t3")}
        try:
            w2 = sqlite_open_bad = GatorDB(os.path.join(d, "missing.gatordb"))
        except Exception as e:
            assert "Cannot open" in str(e)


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
        cfg = GatorConfig(db_dir="x", output_dir=out, threads=1, window_extension_kb=1, no_genbanks=True)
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


def test_pre_gator_store_writes_integer_headers_matching_the_index():
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.data.indexing import ContigIndex, IndexedGenome
    from gator_gc.workflow.pre_pipeline import PreConfig, PreGatorPipeline
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "x.gatordb")
        db = GatorDB(path, create=True)
        pipe = PreGatorPipeline(PreConfig(genomes=[], output_dir=d))
        faa_path = os.path.join(d, "p.faa")
        with open(faa_path, "w") as faa:
            g1 = IndexedGenome("A.gbk", "/a", 10, [ContigIndex("c1", 500, 0, 5, [(0, 90, 1, "t1", "p", "MKV"), (100, 190, -1, "t2", None, None)])])
            g2 = IndexedGenome("B.gbk", "/b", 10, [ContigIndex("c9", 500, 0, 5, [(5, 95, 1, "u1", "p", "MRR")])])
            n = pipe._store(g1, db, faa) + pipe._store(g2, db, faa)
        assert n == 2                                                   # t2 has no translation: in the index, not in the FASTA
        db.finalize(); r = GatorDB(path)
        assert open(faa_path).read() == ">1\nMKV\n>3\nMRR\n"           # ids are global and consecutive (t2 consumed id 2)
        assert r.cds_lookup([1, 2, 3]) == {1: ("A.gbk", "c1", 0, 90, "t1"), 2: ("A.gbk", "c1", 100, 190, "t2"),
                                           3: ("B.gbk", "c9", 5, 95, "u1")}


def test_log_file_replays_buffered_records_and_records_debug_even_when_console_is_quiet():
    import logging
    from gator_gc.core.log import attach_log_file, setup_logging
    setup_logging(verbose=False)
    root = logging.getLogger()
    lg = logging.getLogger("gator_gc.test")
    lg.info("before attach"); lg.debug("debug before attach")
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "run.log")
        attach_log_file(path)
        lg.info("after attach"); lg.debug("debug after attach")
        logging.getLogger("matplotlib").debug("font chatter")                 # third-party debug noise is silenced
        console = [h for h in root.handlers if type(h).__name__ == "ConsoleHandler"]
        assert len(console) == 1 and console[0].level == logging.INFO         # console still follows -v (off here)
        assert not any(type(h).__name__ == "_BufferHandler" for h in root.handlers)
        text = open(path).read()
        order = [text.index(m) for m in ("before attach", "debug before attach", "after attach", "debug after attach")]
        assert order == sorted(order) and "font chatter" not in text and "| INFO " in text and "| DEBUG " in text
        for h in list(root.handlers):
            if isinstance(h, logging.FileHandler):
                h.close(); root.removeHandler(h)


def test_run_parameters_report_contains_rule_queries_hmms_window_settings_and_results():
    from types import SimpleNamespace
    from gator_gc.workflow.pipeline import GatorPipeline
    from gator_gc.search.queries import QueryProtein
    from gator_gc.output.report import gator_parameters_text, gator_results_text, safe_write
    with tempfile.TemporaryDirectory() as d:
        hmm = os.path.join(d, "pf.hmm"); open(hmm, "w").write("HMMER3/f fake")
        cfg = GatorConfig(db_dir="/db", output_dir=os.path.join(d, "out"), required_faa=["q.faa"], required_hmms=[hmm],
                          rule="PF1 AND NOT kr", window_extension_kb=12, required_distance_kb=50,
                          identity=40, no_neighborhood_figs=True, command_line="gator-gc -rq q.faa pf.hmm")
        p = GatorPipeline(cfg)
        p.queries.proteins["kr"] = QueryProtein("kr", "req", "MKVL" * 5); p.queries.proteins["kr"].hits = {1, 2, 3}
        p.queries.proteins["extra"] = QueryProtein("extra", "opt", "MM"); p.queries.proteins["extra"].is_nrps = True
        p.queries.add_hmm("PF1", "req", ["7", "8"])
        p.rule = Rule.parse("PF1 AND NOT kr")
        p.library = SimpleNamespace(source={"PF1": hmm}, accession={"PF1": "PF00001.1"})
        p.dmnd_db = "/db/x.dmnd"
        import re
        text = gator_parameters_text(p)
        squash = lambda t: re.sub(r" +", " ", t)
        for needle in ("gator-gc -rq q.faa pf.hmm", "PF1 AND NOT kr", "PF1 AND NOT kr", "Rule (normalized) : PF1 and not(kr)", "Window extension (-we) : 12 kb",
                       "Max distance (-rd) : 50 kb", "PF1: 2 database proteins", "kr: 3 database proteins",
                       "PF00001.1", "sha256", "Domain E-value (-he) : 1e-05", "Identity (-idt) : 40 %", "Neighborhood figures : off (-nn)",
                       "Max targets (-k) : unlimited"):
            assert needle in squash(text), needle
        assert [l for l in text.splitlines() if l.strip().startswith("kr ")][0].split()[1:4] == ["protein", "req", "yes"]
        assert [l for l in text.splitlines() if l.strip().startswith("extra")][0].split()[-2] == "NRPS"
        os.makedirs(cfg.output_dir)
        p.final_windows = [[Hit("kr", "req", False, False, 0, 9, "t|_|G.gbk", "G.gbk|-|c1")]]
        res = gator_results_text(p, "completed")
        assert "Windows found" in res and "Genomes with windows" in res and "completed" in res
        safe_write(cfg.params_file, lambda: text, "w"); safe_write(cfg.params_file, lambda: res, "a")
        assert open(cfg.params_file).read().rstrip().endswith(cfg.log_file)
        safe_write(os.path.join(d, "no_such_dir", "x.txt"), lambda: "x")           # must not raise


def test_pre_gator_report():
    import re
    from gator_gc.workflow.pre_pipeline import PreConfig, PreGatorPipeline
    from gator_gc.output.report import pre_parameters_text, pre_results_text
    with tempfile.TemporaryDirectory() as d:
        pipe = PreGatorPipeline(PreConfig(genomes=["genomes/"], output_dir=os.path.join(d, "mydb"), skip_compound=True,
                                          command_line="pre-gator-gc -g genomes/ -o mydb --skip-compound"))
        pipe.failed = ["bad.gbk"]; pipe.n_cds = 12; pipe.n_modular = 3; pipe.n_indexed = 9
        t = pre_parameters_text(pipe, ["a", "b"]) + pre_results_text(pipe, "completed")
        for needle in ("pre-gator-gc -g genomes/ -o mydb --skip-compound", "Genome files found : 2", "no (--skip-compound)",
                       "Genomes indexed", "skipped", "bad.gbk", "NRPS/PKS proteins", "pre_gator_gc.log"):
            assert needle in re.sub(r" +", " ", t), needle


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
            assert [(i.name.split("--")[0]) for i in ws.info.values()] == ["window_1", "window_2"]     # numbering: contig name order
            (gname, items), = calls
            assert gname == "G.gbff" and len(calls) == 1                                               # one call per genome
            assert [(c, o, n) for c, o, n in items] == [("cA", 900, [1]), ("cB", 0, [2])]              # numbers follow contig name order
    finally:
        W.GenbankWindowWriter = real


class _RecordingWriter(__import__("gator_gc.analysis.windows", fromlist=["x"]).GenbankWindowWriter):
    """Module-level (so it can be sent to worker processes): writes a tiny file per window instead of using Biopython."""
    def _write_contig(self, SeqIO, path, gid, contig, text, specs):
        for spec in specs:
            with open(os.path.join(self.cfg.genbanks_dir, f"window_{spec.number}--{gid}"), "w") as fh:
                fh.write(f"{contig}\n{len(text)}\n{os.getpid()}\n")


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
            files = sorted(os.listdir(cfg.genbanks_dir))
            assert files == [f"window_{n}--G{n - 1}.gbff" for n in range(1, 7)], files        # every window, numbered in genome order
            first = open(os.path.join(cfg.genbanks_dir, files[0])).read().split("\n")
            assert first[0] == "c0" and int(first[2]) != os.getpid()                           # written by a worker process
            assert {open(os.path.join(cfg.genbanks_dir, f)).read().split("\n")[2] for f in files} != {str(os.getpid())}
            # a worker's error reaches the caller (the genome file changed since indexing)
            open(os.path.join(d, "G3.gbff"), "a").write("extra")
            try:
                W.WindowBuilder(cfg, db, {}, {}, FastaDBWriter(os.path.join(d, "p2.faa"))).build(hits); assert False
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


def test_query_overlap_checker_pairs_modes_report_and_tsv():
    import csv as _csv, logging
    import gator_gc.search.overlaps as ov
    from gator_gc.core.exceptions import GatorError
    from gator_gc.workflow.pipeline import GatorPipeline
    from gator_gc.search.queries import QueryProtein
    calls = {"blastp": 0, "columns": None}
    ROWS = ["a\ta\t100\t100\t100\t500", "a\tb\t78.2\t92\t88\t200", "b\ta\t78.0\t88\t92\t190",
            "d\tc\t60\t70\t80\t150", "n1\tn2\t55\t60\t60\t120"]

    class FakeDiamond:
        def __init__(self, *a): pass
        def makedb(self, fasta, db): return db
        def blastp(self, q, db, out, qc, idt, us=False, columns=None):
            calls["blastp"] += 1; calls["columns"] = columns
            open(out, "w").write("\n".join(ROWS) + "\n")

    def make(mode):
        d = tempfile.mkdtemp()
        cfg = GatorConfig(db_dir="x", output_dir=os.path.join(d, "out"), threads=1, query_overlap=mode)
        os.makedirs(cfg.tmp_dir)
        p = GatorPipeline(cfg)
        for name, role in (("a", "req"), ("b", "req"), ("c", "opt"), ("d", "opt"), ("n1", "req"), ("n2", "opt"), ("h", "req")):
            p.queries.proteins[name] = QueryProtein(name, role, "MK")
        p.queries.proteins["n1"].is_nrps = p.queries.proteins["n2"].is_nrps = True
        p.queries.proteins["h"].is_nrps = p.queries.proteins["h"].is_pks = True
        merged = os.path.join(cfg.tmp_dir, "all_merged_queries.faa"); open(merged, "w").write(">a\nMK\n")
        return p, cfg

    ov_diamond, ov.Diamond = ov.Diamond, FakeDiamond
    records = []
    class Grab(logging.Handler):
        def emit(self, r): records.append(r.getMessage())
    handler = Grab(); logging.getLogger("gator_gc.search.overlaps").addHandler(handler)
    try:
        p, cfg = make("warn")
        p.check_query_overlaps()
        by = {(o.a, o.b): o for o in p.overlaps}
        assert set(by) == {("a", "b"), ("c", "d"), ("n1", "n2"), ("h", "n1"), ("h", "n2")}, set(by)
        ab = by[("a", "b")]
        assert ab.kind == "protein-protein" and (ab.identity, ab.cover_a, ab.cover_b, ab.bitscore) == (78.2, 92, 88, 200)   # best row
        cd = by[("c", "d")]
        assert (cd.cover_a, cd.cover_b, cd.role_a, cd.role_b) == (80, 70, "opt", "opt")                                  # row was d->c: swapped
        n12 = by[("n1", "n2")]
        assert n12.kind == "same modular class + protein-protein" and n12.identity == 55                                  # one merged entry
        assert by[("h", "n1")].kind == "modular subset"
        assert calls["columns"] == ("qseqid", "sseqid", "pident", "qcovhsp", "scovhsp", "bitscore")
        assert all(o.both_required for o in p.overlaps[:2]) and not p.overlaps[-1].both_required                          # worst first
        text = "\n".join(records)
        assert "5 query pair(s) are likely to hit the same genes" in text and "pure-AND rule" in text and "a <-> b" in text
        rows = list(_csv.reader(open(cfg.overlaps_file), delimiter="\t"))
        assert rows[0][:5] == ["query_a", "query_b", "kind", "role_a", "role_b"] and len(rows) == 6

        p, cfg = make("error")
        try:
            p.check_query_overlaps()
        except GatorError as e:
            assert "overlapping query pair" in str(e) and os.path.exists(cfg.overlaps_file)
        else:
            raise SystemExit("error mode did not stop")

        before = calls["blastp"]
        p, cfg = make("off"); p.check_query_overlaps()
        assert p.overlaps == [] and calls["blastp"] == before and not os.path.exists(cfg.overlaps_file)

        # HMM-protein overlap (pyhmmer search replaced by a stub); duplicate and non-query hits are ignored
        import gator_gc.search.hmm_search as hm
        real_iter = hm.iter_hits
        hm.iter_hits = lambda hmms, fasta, e, cut, cpus: iter([("PF1", "a"), ("PF1", "a"), ("PF1", "ghost")])
        try:
            p, cfg = make("warn")
            p.library, p.hmm_roles = type("L", (), {"hmms": {"PF1": object()}})(), {"PF1": "req"}
            ROWS[:] = []
            p.check_query_overlaps()
            (o,) = [x for x in p.overlaps if x.kind == "hmm-protein"]
            assert (o.a, o.b, o.role_a, o.role_b) == ("PF1", "a", "req", "req") and o.both_required
        finally:
            hm.iter_hits = real_iter

        # a single protein query makes no DIAMOND call; an HMM-only run (no merged FASTA) skips the check
        p, cfg = make("warn"); ROWS[:] = []
        for k in ("b", "c", "d", "n1", "n2", "h"): del p.queries.proteins[k]
        before = calls["blastp"]; p.check_query_overlaps()
        assert calls["blastp"] == before and p.overlaps == []
        os.remove(os.path.join(cfg.tmp_dir, "all_merged_queries.faa")); p.check_query_overlaps()
    finally:
        ov.Diamond = ov_diamond
        logging.getLogger("gator_gc.search.overlaps").removeHandler(handler)


def test_rule_truth_tables_and_precedence():
    r = Rule.parse("a AND b OR c")                      # (a AND b) OR c
    assert r.evaluate({"c"}) and r.evaluate({"a", "b"}) and not r.evaluate({"a"})
    r = Rule.parse("a XOR b")
    assert r.evaluate({"a"}) and r.evaluate({"b"}) and not r.evaluate({"a", "b"}) and not r.evaluate(set())
    r = Rule.parse("a AND NOT (b OR c)")
    assert r.evaluate({"a"}) and not r.evaluate({"a", "c"}) and not r.evaluate({"b"})
    r = Rule.parse('"my prot (1)" and x')               # quoting + case-insensitive operators
    assert r.terms == {"my prot (1)", "x"} and r.is_conjunction
    assert Rule.parse("a AND b AND c").is_conjunction and not Rule.parse("a OR b").is_conjunction
    assert Rule.parse("a XOR b XOR c").evaluate({"a", "b", "c"})        # parity
    assert str(Rule.parse("a AND b OR c")) == "(a and b) or c"


def test_rule_is_displayed_readably_and_reparses_to_the_same_rule():
    import itertools
    shown = {
        "pigC AND pigG AND pigI": "pigC and pigG and pigI",                 # flat chain, no nesting parentheses
        "pigC AND (pigG AND pigI)": "pigC and pigG and pigI",
        "a OR b OR c": "a or b or c",
        "a AND (b OR c)": "a and (b or c)",                                 # parentheses only where operators are mixed
        "a AND b OR c AND d": "(a and b) or (c and d)",
        "NOT a": "not(a)", "NOT (a OR b)": "not(a or b)", "a XOR NOT b": "a xor not(b)",
        "NOT NOT a": "not(not(a))", "not a and b": "not(a) and b",
        '"my prot (1)" and x': '"my prot (1)" and x',                       # names that need quotes keep them
    }
    for text, expected in shown.items():
        assert str(Rule.parse(text)) == expected, (text, str(Rule.parse(text)))
    assert str(Rule.all_of(["pigC", "pigG", "pigI"])) == "pigC and pigG and pigI"      # the default rule
    # property: displaying then re-parsing never changes the truth table
    for text in list(shown) + ["(a OR b) AND (c XOR d) AND NOT e", "a XOR b XOR c", "NOT (a AND b) OR c AND d XOR e"]:
        r = Rule.parse(text); r2 = Rule.parse(str(r))
        names = sorted(r.terms)
        for bits in itertools.product([False, True], repeat=len(names)):
            present = {n for n, b in zip(names, bits) if b}
            assert r.evaluate(present) == r2.evaluate(present), (text, present)


def test_antismash_style_rule_input_display_and_wrapping():
    text = """GTP_cyclohydroI and PTPS and (QueE or QueC) and
               not(dpdA1 or bTGT)"""                                          # multi-line, no space in not(
    r = Rule.parse(text)
    one = "GTP_cyclohydroI and PTPS and (QueE or QueC) and not(dpdA1 or bTGT)"
    assert str(r) == one and r.pretty(width=100) == one                       # short enough: one line
    assert r.evaluate({"GTP_cyclohydroI", "PTPS", "QueE"}) and r.evaluate({"GTP_cyclohydroI", "PTPS", "QueC"})
    assert not r.evaluate({"GTP_cyclohydroI", "PTPS", "QueC", "bTGT"}) and not r.evaluate({"GTP_cyclohydroI", "PTPS"})
    wrapped = r.pretty(width=48, indent="    ")
    lines = wrapped.split("\n")
    assert len(lines) >= 2 and all(l.endswith(" and") for l in lines[:-1]) and all(l.startswith("    ") for l in lines[1:])
    assert all(len(l) <= 48 for l in lines)
    assert " ".join(l.strip() for l in lines) == one                          # wrapping only inserts line breaks
    assert str(Rule.parse(wrapped)) == one                                    # and the wrapped text parses back
    assert Rule.parse("a or b").pretty(width=3, indent="  ") == "a or\n  b"    # too long -> breaks after the operator
    assert Rule.parse("a or b").pretty(width=6) == "a or b"                   # exactly fits -> stays on one line
    assert Rule.parse("not(a)").pretty(width=1) == "not(a)"                   # non-chain rules are never split


def test_rule_errors_and_aliases():
    known = {"PF00668": "Condensation", "Condensation": "Condensation", "q1": "q1"}
    assert Rule.parse("PF00668 AND q1", known).terms == {"Condensation", "q1"}
    for bad in ("", "a AND", "(a OR b", "a b", "a )", "AND a"):
        try:
            Rule.parse(bad); raise SystemExit(f"should have failed: {bad!r}")
        except RuleSyntaxError:
            pass
    try:
        Rule.parse("PF0066 AND q1", known)
    except RuleSyntaxError as e:
        assert "PF00668" in str(e)                      # suggestion
    else:
        raise SystemExit("unknown name accepted")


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


def test_queryset_hmm_features_and_rule_roles():
    q = QuerySet()
    q.proteins["q1"] = __import__("gator_gc.search.queries", fromlist=["QueryProtein"]).QueryProtein("q1", "req", "MKV")
    q.add_hmm("PF1", "req", ["41"])
    q.add_hmm("PF2", "opt", [])
    with tempfile.TemporaryDirectory() as d:
        n = q.write_fasta(os.path.join(d, "q.faa"))
        assert n == 1 and "PF1" not in open(os.path.join(d, "q.faa")).read()   # HMM features never hit FASTA/DIAMOND
    q.apply_rule({"PF1", "PF2"})
    assert q.proteins["q1"].query_type == "opt" and q.proteins["PF2"].query_type == "req"
    try:
        q.add_hmm("q1", "req", [])
    except Exception as e:
        assert "both" in str(e)
    else:
        raise SystemExit("name collision accepted")


def test_hmm_cache_roundtrip_and_counts():
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "x.hmm"); open(f, "w").write("HMMER3/f fake")
        c = HmmHitCache(os.path.join(d, "cache"))
        k1 = c.key(f, "evalue", 1e-5, "stamp1")
        assert c.load(k1) is None
        c.save(k1, {"PF1": {"p1": (1e-30, 88.5), "p2": (2.5e-6, 41.0)}})
        assert c.load(k1) == {"PF1": {"p1": (1e-30, 88.5), "p2": (2.5e-6, 41.0)}}
        assert c.key(f, "ga", 1e-5, "stamp1") != k1 and c.key(f, "evalue", 1e-5, "stamp2") != k1
        open(f, "w").write("changed"); assert c.key(f, "evalue", 1e-5, "stamp1") != k1
        fa = os.path.join(d, "a.faa"); open(fa, "w").write(">a\nMK\n>b\nMK\n")
        assert count_records(fa) == 2


def test_query_files_are_autodetected_and_parsed_from_the_command_line():
    from gator_gc.search.queries import sniff_query_file, split_query_files
    from gator_gc.cli import build_parser, config_from_args
    from gator_gc.core.exceptions import GatorError
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "a.faa"); open(fa, "w").write("\n>pigC prodigiosin synthase\nMKV\n")
        hm = os.path.join(d, "b.txt"); open(hm, "w").write("HMMER3/f [fake]\n")
        bad = os.path.join(d, "c.dat"); open(bad, "w").write("hello\n")
        empty = os.path.join(d, "e.faa"); open(empty, "w").write("")
        assert sniff_query_file(fa) == "fasta" and sniff_query_file(hm) == "hmm"      # by content, not extension
        assert split_query_files([fa, hm]) == ([fa], [hm])
        for p in (bad, empty, os.path.join(d, "missing")):
            try:
                sniff_query_file(p)
            except GatorError:
                pass
            else:
                raise SystemExit("bad query file accepted: " + p)
        a = build_parser().parse_args(["-rq", fa, hm, "-op", hm, "-d", "db", "-o", "out", "-n"])
        cfg = config_from_args(a)
        assert cfg.required_faa == [fa] and cfg.optional_faa == []
        assert cfg.required_hmms == [hm] and cfg.optional_hmms == [hm] and cfg.dry_run


def test_first_word_aliases_and_roles_table():
    q = QuerySet()
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "q.faa")
        open(fa, "w").write(">pigC prodigiosin synthase\nMKV\n>pigG other thing\nMKL\n>pigG second\nMKI\n")
        q.add_fasta(fa, "req")
    q.add_hmm("PF1", "opt", source="x.hmm")
    al = q.aliases()
    assert al.get("pigC") == "pigC_prodigiosin_synthase" and "pigG" not in al        # ambiguous alias dropped
    q.apply_rule({"PF1", "pigC_prodigiosin_synthase"})
    text = "\n".join(q.roles_lines())
    assert "x.hmm" in text and "q.faa" in text and "not in -rule" in text and "by -rule" in text


def test_dry_run_stops_before_the_genome_search_and_writes_params():
    from gator_gc.workflow.pipeline import GatorPipeline
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "out"); os.makedirs(out)
        fa = os.path.join(d, "q.faa"); open(fa, "w").write(">a first\nMKV\n>b second\nMKL\n")
        cfg = GatorConfig(db_dir="/db", output_dir=out, required_faa=[fa], rule="a and b", dry_run=True,
                          query_overlap="off", no_neighborhood_figs=True, threads=1)
        p = GatorPipeline(cfg)
        called = []
        for name in ("classify_queries", "search_genome_database", "search_custom_hmms", "find_windows", "build_windows",
                     "deduplicate", "write_scores", "make_figures"):
            setattr(p, name, lambda n=name: called.append(n))
        import gator_gc.workflow.pipeline as pl
        pl.pyhmmer_available = lambda: True                           # sandbox has no pyhmmer
        p.prepare = lambda: None
        p.classify_queries = lambda: (called.append("classify_queries"), p.queries.add_fasta(fa, "req"))
        p.run()
        assert called == ["classify_queries"], called                  # nothing after the overlap check ran
        text = open(cfg.params_file).read()
        assert "dry run" in text.lower() and "not searched" in text and "a and b" in text


def test_rule_mode_uses_q_and_is_exclusive_with_rq_op():
    from gator_gc.cli import main, build_parser, config_from_args
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "all.faa"); open(fa, "w").write(">a x\nMKV\n>b y\nMKL\n")
        hm = os.path.join(d, "p.hmm"); open(hm, "w").write("HMMER3/f fake\n")
        base = ["-d", "db", "-o", os.path.join(d, "out")]
        for bad in (["-q", fa, "-rq", fa, "-rule", "a"], ["-q", fa, "-op", fa, "-rule", "a"], ["-rq", fa, "-rule", "a"],
                    ["-q", fa], []):
            try:
                main(bad + base)
            except SystemExit as e:
                assert e.code == 2, bad
            else:
                raise AssertionError("accepted: %s" % bad)
        cfg = config_from_args(build_parser().parse_args(["-q", fa, hm, "-rule", "a and not p"] + base))
        assert cfg.required_faa == [] and cfg.optional_faa == [fa] and cfg.optional_hmms == [hm] and cfg.rule
        q = QuerySet()
        q.add_fasta(fa, "opt"); q.add_hmm("p", "opt", source="p.hmm")
        q.apply_rule({"a", "p"})
        text = "\n".join(q.roles_lines(rule_mode=True))
        assert "required (in -rule)" in text and "by -rule" not in text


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
        assert list(db.protein_id_ranges(1, 10)) == [(1, 11), (11, 21), (21, 27)]       # id 26 is the protein-less row: still covered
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
            assert len(blocks) > 1 and blocks[0].lo == 1 and blocks[-1].hi == 27 and all(b.text is None for b in blocks)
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
        orig_db = hm.iter_hits_db
        hm.iter_hits_db = lambda hmms, database, e, cut, cpus: used.update(db=database) or iter(
            [("PF1", "3", 1e-20, 90.0), ("PF1", "5", 3e-7, 55.5)])
        try:
            res = hm.CustomHmmSearch(cfg).run(lib, [hmmf], dmnd, db=db)
            assert res == {"PF1": {"3": (1e-20, 90.0), "5": (3e-7, 55.5)}} and used["db"] is db
            res = hm.CustomHmmSearch(cfg).run(lib, [hmmf], dmnd, db=db)       # second run: cache, no search
            assert res == {"PF1": {"3": (1e-20, 90.0), "5": (3e-7, 55.5)}}
        finally:
            hm.iter_hits_db = orig_db
        db.close()


def _strict_pygenomeviz_stub():
    """A stand-in for pygenomeviz 1.x with the documented, keyword-only signatures: any 0.x argument raises TypeError."""
    import types
    calls = []

    class FeatureTrack:
        def __init__(self, name): self.name = name
        def add_feature(self, start, end, strand=1, *, plotstyle="arrow", arrow_shaft_ratio=0.5, extra_tooltip=None,
                        annotation=False, label="", text_kws=None, **kwargs):
            assert isinstance(label, str) and set(kwargs) <= {"fc", "ec", "lw"}, kwargs
            assert plotstyle == "bigarrow", plotstyle                      # centred on the line for both strands
            assert label == "" or (text_kws["hpos"] == "left" and text_kws["vpos"] == "top"), text_kws
            calls.append(("feature", self.name, label, {**kwargs, **({"extra_tooltip": extra_tooltip} if extra_tooltip else {})}))
        def add_features(self, features, *, plotstyle="arrow", arrow_shaft_ratio=0.5, label_type=None, label_handler=None,
                         annotation=False, extra_tooltip=None, ignore_outside_range=False, text_kws=None, **kwargs):
            assert plotstyle == "bigarrow" and set(kwargs) <= {"fc", "ec", "lw"}, kwargs
            q = features.qualifiers
            label = q[label_type][0] if label_type else ""
            assert label == "" or (text_kws["hpos"] == "left" and text_kws["vpos"] == "top"), text_kws
            calls.append(("feature", self.name, label, {**kwargs, "extra_tooltip": extra_tooltip, "qualifiers": q,
                                                         "location": (int(features.location.start), int(features.location.end))}))
        def add_sublabel(self, text=None, *, size=12, pos="bottom-left", ymargin=0.2, rotation=0, **kwargs):
            calls.append(("sublabel", text))

    class GenomeViz:
        def __init__(self, *, fig_width=15, fig_track_height=1.0, track_align_type="left", feature_track_ratio=0.25,
                     link_track_ratio=1.0, theme="light", show_axis=False):
            self.tracks, self.colorbar = [], None
        def add_feature_track(self, name, segments, *, space=0.02, offset=None, labelsize=20, labelmargin=0.01,
                              align_label=True, label_kws=None, line_kws=None):
            self.tracks.append(name); return FeatureTrack(name)
        def add_link(self, target1, target2, color="grey", inverted_color=None, alpha=0.8, v=None, vmin=0, vmax=100,
                     size=1.0, curve=False, filter_length=0, ignore_outside_range=False, v_tooltip=None, **kwargs):
            assert target1[0] in self.tracks and target2[0] in self.tracks
            calls.append(("link", target1, target2))
        def set_scale_bar(self, *, ymargin=1.0, labelsize=15, scale_size_label=None): calls.append(("scale_bar",))
        def set_colorbar(self, colors=None, *, alpha=0.8, vmin=0, vmax=100, bar_height=0.2, bar_width=0.01, bar_left=1.02,
                         bar_bottom=0, bar_label="", bar_labelsize=15, tick_labelsize=10):
            self.colorbar = colors; calls.append(("colorbar", colors))
        def savefig_html(self, path, **kwargs):
            assert self.colorbar is not None, "set_colorbar must be called before savefig_html"
            open(path, "w").write("<html><head></head><body></body></html>")
        def plotfig(self, *a, **k): raise AssertionError("figures are HTML only: plotfig/SVG must not be called")
    mod = types.ModuleType("pygenomeviz"); mod.GenomeViz = GenomeViz
    return mod, calls


def test_figures_use_the_pygenomeviz_1x_api_and_font_fallback():
    import importlib
    from gator_gc.core.models import CDSMeta, Homology, WindowInfo, WindowSet
    stub, calls = _strict_pygenomeviz_stub()
    import types
    saved = {k: sys.modules.get(k) for k in ("pygenomeviz", "gator_gc.output.plotting", "Bio", "Bio.SeqFeature")}
    bio, seqf = types.ModuleType("Bio"), types.ModuleType("Bio.SeqFeature")          # Biopython is not installed in the test sandbox
    class SimpleLocation:
        def __init__(self, start, end, strand=None): self.start, self.end, self.strand = start, end, strand
    class SeqFeature:
        def __init__(self, location, type="", qualifiers=None): self.location, self.type, self.qualifiers = location, type, qualifiers
    seqf.SeqFeature, seqf.SimpleLocation, bio.SeqFeature = SeqFeature, SimpleLocation, seqf
    sys.modules.update({"Bio": bio, "Bio.SeqFeature": seqf})
    sys.modules["pygenomeviz"] = stub; sys.modules.pop("gator_gc.output.plotting", None)
    try:
        plotting = importlib.import_module("gator_gc.output.plotting")
        import matplotlib
        assert matplotlib.rcParams["font.family"] == ["sans-serif"] and "Arial" in matplotlib.rcParams["font.sans-serif"]
        mk = lambda n, q: CDSMeta(10 * n, 10 * n + 8, 1, f"l{n}", "prod", q, False, False, "h" if q else None, False, n)
        wa = WindowInfo("window_1--A.gbff", 100, [mk(1, "req"), mk(2, None), mk(3, "opt")])
        wb = WindowInfo("window_2--B.gbff", 100, [mk(4, "req"), mk(5, None)])
        ws = WindowSet(info={wa.name: wa, wb.name: wb})
        with tempfile.TemporaryDirectory() as d:
            cfg = GatorConfig(db_dir="x", output_dir=d, threads=1)
            hom = Homology(wa.track_name, wb.track_name, "l1", False, False, 10, 18, 1, 1, 3, 40, 48, 1, 1, 3, 100, 100, 50.0)
            fm = plotting.FigureMaker(cfg, ws, {wa.name: {"l1": 1.0}}, links={wa.name: {wb.name: [hom]}},
                                      hits={"l1": {"l4"}}, ranked={wa.name: [wa.name, wb.name]})
            fm.render_all({wa.name}, heatmap=False, conservation=True, neighborhoods=True)
            assert os.path.exists(os.path.join(cfg.conservation_plots_dir, "window_1--A.html"))
            assert os.path.exists(os.path.join(cfg.neighborhood_plots_dir, "window_1--A_neighborhoods.html"))
            assert not [f for r, _, fs in os.walk(d) for f in fs if f.endswith(".svg")]
        kinds = [c[0] for c in calls]
        assert "link" in kinds and "colorbar" in kinds and "sublabel" in kinds and kinds.count("scale_bar") == 2
        assert plotting.FigureMaker._blend("#008423", 0) == "#ffffff" and plotting.FigureMaker._blend("#008423", 1) == "#008423"
        html = os.path.join(tempfile.mkdtemp(), "f.html"); open(html, "w").write("<html><head></head><body></body></html>")
        plotting.FigureMaker._widen_tooltips(html); plotting.FigureMaker._widen_tooltips(html)
        text = open(html).read(); assert text.count("gator-tooltip-fix") == 1 and "max-width:none" in text and "</style></head>" in text
        FM = plotting.FigureMaker
        gv_calls_ok = not any(c[0] == "feature" and c[1] in (" ", "  ") for c in calls)      # spacer tracks stay empty
        ab = lambda w, n: FM._bar_ratio(w, n, 0.5) * 0.5 * n                                           # absolute bar height, inches
        assert ab(1, 3) < ab(2, 2) < ab(5, 5) < ab(10, 10) and FM._bar_ratio(2, 2, 0.5) <= 0.9        # grows with the windows
        assert gv_calls_ok
        from gator_gc.data.gatordb import GatorDB
        dbp = os.path.join(tempfile.mkdtemp(), "t.gatordb"); gdb = GatorDB(dbp, create=True)
        gid = gdb.add_genome("g", "p", 1); cid = gdb.add_contig(gid, "c", 100, 0, 1)
        gdb.add_cds(cid, [(i, i + 9, 1, f"l{i}", "prod", f"SEQ{i}") for i in range(1, 6)]); gdb.finalize(n_cds=5)
        fm2 = plotting.FigureMaker(GatorConfig(db_dir="x", output_dir="y"), ws, {}, db_path=dbp)
        seqs = fm2._sequences([(wa.track_name, wa.cds)])
        assert seqs[f"{wa.track_name}|l1"].startswith(">l1 prod") and seqs[f"{wa.track_name}|l1"].endswith("SEQ1\n")
        open(html, "w").write("<html><head></head><body></body></html>"); text = ""
        plotting.FigureMaker._widen_tooltips(html, seqs); text = open(html).read()
        assert "gator-copy" in text and "SEQ1" in text and "tabulator-field" in text
        assert any(c[0] == "feature" and c[2] == "" for c in calls)         # unlabeled features get "" (never None)
        feats = [c for c in calls if c[0] == "feature" and "qualifiers" in c[3]]
        assert feats and all({"protein_id", "product"} <= set(c[3]["qualifiers"]) for c in feats)
        assert len([c for c in feats if c[1] == wa.track_name]) == 3 * 2            # one feature per gene (3 genes, 2 figures): no white duplicates
        assert any("Contig edge" in c[3]["extra_tooltip"] for c in feats) is False   # no edge genes in this fixture
        tips = [c[3]["extra_tooltip"] for c in calls if c[0] == "feature" and "extra_tooltip" in c[3]]
        assert tips and all("Role" in t and not ({"Locus tag", "Product", "Position"} & set(t)) for t in tips)
    finally:
        for k, v in saved.items():
            if v is None: sys.modules.pop(k, None)
            else: sys.modules[k] = v


def test_figures_at_scale_neighbor_cap_and_heatmap_limit():
    import importlib
    from gator_gc.core.models import CDSMeta, WindowInfo, WindowSet
    stub, calls = _strict_pygenomeviz_stub()
    saved = {k: sys.modules.get(k) for k in ("pygenomeviz", "gator_gc.output.plotting")}
    sys.modules["pygenomeviz"] = stub; sys.modules.pop("gator_gc.output.plotting", None)
    try:
        plotting = importlib.import_module("gator_gc.output.plotting")
        mk = lambda n: CDSMeta(10 * n, 10 * n + 8, 1, f"l{n}", "p", None, False, False, None, False, n)
        wins = [WindowInfo(f"window_{i}--G{i}.gbff", 100, [mk(i)]) for i in (1, 2, 3)]
        ws = WindowSet(info={w.name: w for w in wins})
        with tempfile.TemporaryDirectory() as d:
            cfg = GatorConfig(db_dir="x", output_dir=d, threads=1, max_neighbors=1, max_heatmap=2)
            fm = plotting.FigureMaker(cfg, ws, {}, ranked={wins[0].name: [w.name for w in wins]})
            fm.neighborhood_plots({wins[0].name})
            tracks = {c[1] for c in calls if c[0] == "feature"}
            assert tracks == {wins[0].track_name, wins[1].track_name}, tracks     # focal + 1 neighbor, not the third
            csv = os.path.join(d, "c.csv")
            rows = ["Gator Window,Gator Focal Window,Gator Focal Score"] + [f"w{i}.gbff,w{j}.gbff,0.5" for i in range(3) for j in range(3)]
            open(csv, "w").write("\n".join(rows))
            fm.clustermap(csv, os.path.join(d, "h.svg"))
            assert not os.path.exists(os.path.join(d, "h.svg"))                    # 3 windows > --max-heatmap 2
    finally:
        for k, v in saved.items():
            if v is None: sys.modules.pop(k, None)
            else: sys.modules[k] = v


def test_dedup_modes_give_the_same_unique_windows_and_tables():
    import gator_gc.workflow.dedup as dedup_mod

    class FakeDiamond:
        calls = 0
        def __init__(self, *a, **k): pass
        def makedb(self, fasta, db):
            open(db, "wb").write(open(fasta, "rb").read()); return db
        def blastp(self, query, db, out, *a, **k):
            FakeDiamond.calls += 1
            def read(p):
                recs, h = [], None
                for line in open(p):
                    line = line.strip()
                    if line.startswith(">"): h = line[1:]
                    elif h: recs.append((h, line)); h = None
                return recs
            target = read(db)
            with open(out, "w") as fh:
                for qh, qs in read(query):
                    for hh, hs in target:
                        if qs == hs:
                            fh.write("\t".join([qh, hh, "100", "30", "0", "0", "1", "30", "1", "30", "0", "50"]) + "\n")

    saved = dedup_mod.Diamond
    dedup_mod.Diamond = FakeDiamond
    fam = {"A": ["g1", "g2", "g3"], "B": ["g1", "g2", "g3"], "C": ["g1", "g9", "g3"], "D": ["g7"],
           "E": ["g1", "g2"], "F": ["g3", "g2", "g1"], "G": ["g5", "g6"], "H": ["g1", "g2", "g3", "g4"]}
    sizes = {"A": 3000, "B": 2000, "C": 2500, "D": 500, "E": 1000, "F": 1500, "G": 800, "H": 3500}

    def run(**kw):
        FakeDiamond.calls = 0
        d = tempfile.mkdtemp()
        out = os.path.join(d, "out"); os.makedirs(os.path.join(out, "tmp"))
        kw.setdefault("no_neighborhood_figs", True)
        cfg = GatorConfig(required_faa=["x"], genomes=[], db_dir="x", output_dir=out, threads=1, **kw)
        ws, writer = WindowSet(), FastaDBWriter(os.path.join(out, "tmp", "db.faa"))
        req_opt = set()
        for n, (k, genes) in enumerate(fam.items(), 1):
            name = f"window_{n}--{k}.gbff"
            cds = [_cds(f"{k.lower()}{i}", i * 100) for i in range(len(genes))]
            req_opt.update(c.locus for c in cds[:2])
            ws.info[name] = WindowInfo(name, sizes[k], cds)
            for c, g in zip(cds, genes):
                writer.write(name, f"{n}|{c.cds_id}", g)
        res = Deduplicator(cfg, ws, writer.close(), req_opt, TableWriter(cfg)).run()
        res.raw = open(cfg.unq_comp_tsv).read().splitlines()                  # in written order (first line per window)
        res.cfg = cfg
        comp = sorted(res.raw)
        rows = [tuple(r) for r in list(csv.reader(open(cfg.dedup_gfs)))[1:]]
        return res, comp, rows, FakeDiamond.calls

    try:
        base, comp0, rows0, calls0 = run(dedup_batch=1)
        assert base.unique_windows and len(rows0) > 3
        for kw in (dict(dedup_batch=8), dict(dedup_batch=3), dict(dedup_batch=2, dedup_method="iterative")):
            res, comp, rows, calls = run(**kw)
            assert res.unique_windows == base.unique_windows and comp == comp0 and rows == rows0, kw
            assert res.conservation == base.conservation, kw
        _, _, _, calls8 = run(dedup_batch=8)
        assert calls8 < calls0                                              # fewer DIAMOND calls

        res, comp, rows, calls = run(dedup_method="all-vs-all")             # one run over the collection
        assert res.unique_windows == base.unique_windows and comp == comp0 and rows == rows0 and calls == 1
        assert res.conservation == base.conservation

        res, comp, rows, _ = run(dedup_exact=True)                          # B and F have the same proteins as A
        assert res.unique_windows == base.unique_windows and comp == comp0
        collapsed = {"window_2--B.gbff", "window_6--F.gbff"}
        assert not collapsed & {r[1] for r in rows} and not collapsed & {r[0] for r in rows}
        assert [r for r in rows0 if r[1] not in collapsed] == rows
        res, comp, rows, _ = run(dedup_exact=True, dedup_method="all-vs-all")
        assert res.unique_windows == base.unique_windows and comp == comp0

        # conservation: independent calculation, identical in every mode (also with --dedup-exact)
        letters = {f"window_{n}--{k}": k for n, k in enumerate(fam, 1)}
        first = {}
        for line in base.raw:
            win, focal = line.split("\t")
            first.setdefault(win, focal)                                    # first line = the real assignment
        weight = {u: sum(1 for f in first.values() if f == u) for u in {w[:-5] for w in base.unique_windows}}
        assert sum(weight.values()) == len(fam) and weight["window_1--A"] == 3  # A represents A, B and F
        def expect(u):
            genes = fam[letters[u]]
            valid = [v for v in weight if set(genes) & set(fam[letters[v]])]
            uniq = {f"{letters[u].lower()}{i}": sum(g in fam[letters[v]] for v in valid) / len(valid) for i, g in enumerate(genes)}
            wtd = {f"{letters[u].lower()}{i}": sum(weight[v] for v in valid if g in fam[letters[v]]) / sum(weight[v] for v in valid)
                   for i, g in enumerate(genes)}
            return uniq, wtd, (len(valid), sum(weight[v] for v in valid))
        for kw in (dict(dedup_batch=1), dict(dedup_method="all-vs-all"), dict(dedup_exact=True),
                   dict(dedup_exact=True, dedup_method="all-vs-all")):
            res = run(**kw)[0]
            assert set(res.conservation_unique) == set(weight), kw
            for u in weight:
                uniq, wtd, n = expect(u)
                assert {k: round(v, 9) for k, v in res.conservation_unique[u].items()} == {k: round(v, 9) for k, v in uniq.items()}, (kw, u)
                assert {k: round(v, 9) for k, v in res.conservation_weighted[u].items()} == {k: round(v, 9) for k, v in wtd.items()}, (kw, u)
                assert res.conservation_n[u] == n, (kw, u)
            assert res.conservation is res.conservation_weighted
        res = run(conservation_plot="unique")[0]
        assert res.conservation is res.conservation_unique
        TableWriter(res.cfg).write_conservation(res)
        table = list(csv.reader(open(os.path.join(res.cfg.conservation_tables_dir, "window_1--A_percentages.csv"))))
        assert table[0] == ["Locus", "Conservation % (unique windows)", "Conservation % (all windows, weighted)",
                            "Unique windows compared", "Windows represented"] and len(table) == 4
        assert all("|_|" not in row[0] for row in table[1:])                       # locus tag only, no genome suffix

        full, *_ = run(no_neighborhood_figs=False, dedup_batch=1)             # links for the neighborhood figures
        avs, *_ = run(no_neighborhood_figs=False, dedup_method="all-vs-all")
        uniq = {w[:-5] for w in base.unique_windows}
        pairs = 0
        for f in uniq:
            for h in uniq:
                a = full.links.get(f + ".gbff", {}).get(h + ".gbff")
                b = avs.links.get(f + ".gbff", {}).get(h + ".gbff")
                assert a == b, (f, h)
                pairs += bool(a)
        assert pairs > 0
    finally:
        dedup_mod.Diamond = saved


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
        def cds_lookup(self, ids):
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


def test_neighborhood_figures_list_every_unique_window():
    import gator_gc.workflow.pipeline as pl
    from gator_gc.output.tables import TableWriter
    with tempfile.TemporaryDirectory() as d:
        cfg = GatorConfig(db_dir=d, output_dir=d, threads=1)
        os.makedirs(cfg.concatenated_dir)
        open(cfg.concatenated_gfs, "w").write("Gator Focal Window,Gator Window,Gator Focal Score\nA.win,A.win,1.0\nA.win,B.win,0.5\n")
        ranked, scores = TableWriter(cfg).read_concatenated()
        assert ranked == {"A.win": ["A.win", "B.win"]}                      # C shares nothing with A: not in the table
        class W: info = {n: 1 for n in ("A.win", "B.win", "C.win")}
        class D: unique_windows = {"A.win", "B.win", "C.win"}; conservation = links = hits = None
        p = pl.GatorPipeline.__new__(pl.GatorPipeline)
        p.cfg, p.windows, p.dedup, p.tables, p.final_windows = cfg, W, D, TableWriter(cfg), [1, 2, 3]
        got = {}
        class FM:
            def __init__(s, cfg, w, c, l, h, ranked, scores, db_path=None): got.update(ranked)
            def render_all(s, *a, **k): pass
        import types
        fake = types.ModuleType("gator_gc.output.plotting"); fake.FigureMaker = FM
        saved = sys.modules.get("gator_gc.output.plotting"); sys.modules["gator_gc.output.plotting"] = fake
        p.db = type("X", (), {"path": ""})()
        try:
            p.make_figures()
        finally:
            if saved is None: del sys.modules["gator_gc.output.plotting"]
            else: sys.modules["gator_gc.output.plotting"] = saved
        assert got["A.win"] == ["A.win", "B.win", "C.win"] and got["C.win"][0] == "C.win" and len(got["C.win"]) == 3


def test_protein_hit_by_two_queries_keeps_both_names():
    from types import SimpleNamespace as NS
    from gator_gc.analysis.windows import WindowBuilder
    hit = lambda q: NS(query_type="req", is_nrps=False, is_pks=False, query_protein=q)
    wb = WindowBuilder.__new__(WindowBuilder)
    wb._hit_index = [{"c": {"L1": [hit("AMP-binding"), hit("PP-binding")], "L2": [hit("PKS_KS")]}}, {}]
    assert wb._annotate("c", "L1") == ("req", False, False, "AMP-binding, PP-binding")
    assert wb._annotate("c", "L2")[3] == "PKS_KS" and wb._annotate("c", "L3") == (None, False, False, None)


def test_parse_marks_reports_the_bad_line():
    from gator_gc.search.homology import AllVsAllParser
    from gator_gc.core.exceptions import GatorError
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "t.tsv")
        open(f, "w").write("1|5\t2|6\ngarbage line\n")
        p = AllVsAllParser.__new__(AllVsAllParser)
        p.win_names = ["a"]; p.windows = type("W", (), {"info": {}})()
        p._key_index = lambda: (np.array([1]), np.array([0]), np.array([0]))
        try:
            p.parse_marks(f)
            raise AssertionError("expected GatorError")
        except GatorError as e:
            assert "t.tsv:2:" in str(e)


def test_search_fingerprint_ignores_rule_logic_and_window_options_but_not_names():
    from gator_gc.workflow.checkpoint import search_fingerprint, run_fingerprint
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "q.faa"); open(f, "w").write(">a\nMKK\n>b\nMKK\n>c\nMKK\n")
        mk = lambda **k: GatorConfig(db_dir=d, output_dir=os.path.join(d, "o"), optional_faa=[f], **k)
        base = search_fingerprint(mk(rule="a and b"), "s")
        assert search_fingerprint(mk(rule="b or a"), "s") == base                       # same names, other logic
        assert search_fingerprint(mk(rule="a and b", required_distance_kb=20, window_extension_kb=3,
                                     dedup_method="all-vs-all", no_neighborhood_figs=True), "s") == base
        assert search_fingerprint(mk(rule="a and c"), "s") == base                       # names are checked against the saved search
        assert search_fingerprint(mk(rule="a and b", identity=50), "s") != base          # other threshold -> other search
        assert run_fingerprint(mk(rule="b or a"), "s") != run_fingerprint(mk(rule="a and b"), "s")


def test_big_hmm_file_with_a_rule_loads_and_searches_only_the_named_profiles():
    import types
    import gator_gc.search.hmm_search as hm
    from gator_gc.search.rules import rule_names
    assert rule_names('GTP_cyclohydroI and PTPS and (QueE or "PF00501") and not(bTGT)') == {"GTP_cyclohydroI", "PTPS", "QueE", "PF00501", "bTGT"}
    profiles = [types.SimpleNamespace(name=f"fam{i}".encode(), accession=f"PF{i:05d}.7".encode()) for i in range(25000)]
    class HMMFile:
        def __init__(self, path): pass
        def __enter__(self): return self
        def __exit__(self, *a): pass
        def __iter__(self): return iter(profiles)
    fake = types.ModuleType("pyhmmer"); fake.plan7 = types.SimpleNamespace(HMMFile=HMMFile)
    saved = sys.modules.get("pyhmmer"); sys.modules["pyhmmer"] = fake
    try:
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "Pfam-A.hmm"); open(f, "w").write("x")
            lib = hm.HmmLibrary(); lib.add_file(f, wanted={"fam3", "PF00010", "PF00020.7"})
            assert sorted(lib.hmms) == ["fam10", "fam20", "fam3"] and lib.aliases["PF00010"] == "fam10"
            lib2 = hm.HmmLibrary(); lib2.add_file(f, wanted={"nothing_here"})                 # no profile of this file is used: fine
            assert not lib2.hmms
            full = hm.HmmLibrary(); full.add_file(f); assert len(full.hmms) == 25000          # without a rule everything loads
            c = hm.HmmHitCache(d)                                                             # a different subset never reuses a cache file
            assert c.key(f, "evalue", 1e-5, "s", ["fam3"]) != c.key(f, "evalue", 1e-5, "s", ["fam3", "fam10"])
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
    aln = types.SimpleNamespace(hmm_from=1, hmm_to=80, hmm_length=100)
    hit = types.SimpleNamespace(name=b"123", evalue=4e-9, domains=[types.SimpleNamespace(score=20, reported=True, alignment=aln)])
    top = types.SimpleNamespace(query=types.SimpleNamespace(name=b"PF1"), __iter__=None)
    class Top(list):
        query = types.SimpleNamespace(name=b"PF1")
    fake = types.ModuleType("pyhmmer")
    fake.hmmsearch = lambda group, block, cpus=1, Z=0, **opts: [Top([hit])]
    saved = sys.modules.get("pyhmmer")
    sys.modules["pyhmmer"] = fake
    try:
        assert hm._search_block([({"domE": 1e-5}, [object()])], object(), 10) == [("PF1", "123", 4e-9, 80.0)]
    finally:
        if saved is None: sys.modules.pop("pyhmmer", None)
        else: sys.modules["pyhmmer"] = saved


GBK = """LOCUS       NZ_TEST01              300 bp    DNA     linear   BCT 01-JAN-2020
DEFINITION  test.
ACCESSION   NZ_TEST01
VERSION     NZ_TEST01.1
FEATURES             Location/Qualifiers
     source          1..300
                     /organism="Test bug"
     gene            1..90
                     /locus_tag="T_0001"
     CDS             1..90
                     /locus_tag="T_0001"
                     /product="hypothetical
                     protein"
                     /translation="MKKLLPTAAAGLLLLAAQPAMA
                     MKKLLPTAAAGLLLL"
     CDS             complement(<120..>200)
                     /protein_id="WP_0002.1"
                     /product="a ""quoted"" thing"
                     /translation="MSTNPKPQRK"
     CDS             250..270
                     /note="no tag"
                     /translation="MAAAAAA"
ORIGIN
        1 acgtacgtac
//
"""
GBK_JOIN = GBK.replace("complement(<120..>200)", "join(120..150,160..200)")




def _fake_pre_env():
    """Patch pre-gator-gc's external pieces (DIAMOND, pyhmmer) so the build/update logic runs end to end."""
    import gator_gc.workflow.pre_pipeline as pp
    made = []

    class FakeDiamond:
        def __init__(self, *a, **k): pass
        def makedb(self, fasta, db):
            if getattr(FakeDiamond, "fail", False):
                raise RuntimeError("makedb boom")
            open(db, "wb").write(open(fasta, "rb").read()); made.append(os.path.basename(db)); return db
        def makedb_stream(self, proteins, db):
            if getattr(FakeDiamond, "fail", False):
                raise RuntimeError("makedb boom")
            if getattr(FakeDiamond, "no_pipe", False):
                from gator_gc.core.exceptions import ExternalToolError
                raise ExternalToolError("no stdin\nsecond line")
            open(db, "wb").write(b"".join(proteins)); made.append(os.path.basename(db)); return db
    from fakes import fake_index_genome
    saved = (pp.Diamond, pp.check_binaries, pp.pyhmmer_available, pp.modular_protein_hits, pp.modular_domains_hmmdb, pp.index_genome)
    pp.index_genome = fake_index_genome
    pp.Diamond, pp.check_binaries, pp.pyhmmer_available = FakeDiamond, lambda *a: None, lambda: True
    pp.modular_protein_hits = lambda *a, **k: {}
    pp.modular_domains_hmmdb = lambda: __file__          # the real HMM database ships in gator_gc/flat (not in the test tree)
    def restore():
        pp.Diamond, pp.check_binaries, pp.pyhmmer_available, pp.modular_protein_hits, pp.modular_domains_hmmdb, pp.index_genome = saved
    return pp, FakeDiamond, made, restore


def test_pre_gator_update_adds_a_delta_shard_atomically_and_merge_folds_it_back():
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            g1, g2, out = os.path.join(d, "g1"), os.path.join(d, "g2"), os.path.join(d, "mydb")
            os.makedirs(g1); os.makedirs(g2)
            open(os.path.join(g1, "a.gbk"), "w").write(GBK)
            open(os.path.join(g2, "a.gbk"), "w").write(GBK)                       # same id as the first genome -> skipped
            open(os.path.join(g2, "b.gbk"), "w").write(GBK.replace("NZ_TEST01", "NZ_TEST02").replace("T_0001", "U_0001"))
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
            assert (m["n_cds"], m["n_genomes"], db.shards()) == ("4", "2", ["mydb.delta001.dmnd"])
            assert db.residue_count() == 94
            ids = [r[0] for r in db.con.execute("SELECT id FROM cds ORDER BY id")]
            assert ids == [1, 2, 3, 4]                                            # new ids continue the old ones
            assert db.genome("b.gbk") is not None; db.close()
            delta = open(out + "/mydb.delta001.dmnd").read()                      # the fake .dmnd is the FASTA
            assert ">3\n" in delta and ">4\n" in delta and ">1\n" not in delta
            assert os.path.exists(out + "/pre_gator_gc_update.log") and os.path.exists(out + "/pre_gator_gc.log")
            from gator_gc.data.fileio import find_databases
            assert find_databases(out)[0].endswith("mydb.dmnd")
            # merge
            mk(merge_shards=True).run()
            db = GatorDB(out + "/mydb.gatordb"); assert db.shards() == []; db.close()
            main = open(out + "/mydb.dmnd").read()
            assert all(f">{i}\n" in main for i in (1, 2, 3, 4)) and not os.path.exists(out + "/mydb.delta001.dmnd")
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


def test_resume_skips_finished_stages_and_ignores_stale_checkpoints():
    import gator_gc.workflow.pipeline as pl
    from gator_gc.core.exceptions import GatorError
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.core.models import WindowInfo, WindowSet
    from gator_gc.data.fileio import FastaDB
    from gator_gc.search.rules import Rule
    pl.check_binaries = lambda *a: None; pl.pyhmmer_available = lambda: True
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "x.gatordb"), create=True); db.finalize(n_cds=1)
        open(os.path.join(d, "x.dmnd"), "w").write("")
        qf = os.path.join(d, "q.faa"); open(qf, "w").write(">a\nMKK\n")
        out = os.path.join(d, "out")

        def make(fail_dedup, **kw):
            cfg = GatorConfig(db_dir=d, output_dir=out, required_faa=[qf], resume=True, threads=1, **kw)
            p = pl.GatorPipeline(cfg); ran = []
            def stage(name, fn=None):
                def f():
                    ran.append(name)
                    if fn: fn()
                return f
            def search():
                p.queries.add_fasta(qf, "req")
            def build():
                p.rule = Rule.parse("a", {"a": "a"})                     # a real Rule must survive pickling
                p.windows = WindowSet(info={"w": WindowInfo("window_1--g.gbff", 10, [])})
                p.proteome = FastaDB(os.path.join(cfg.tmp_dir, "p.faa"), {})
                open(p.proteome.path, "w").write("")
            def dedup():
                if fail_dedup: raise RuntimeError("crash in dedup")
                p.dedup = "done"
            for n, f in (("classify_queries", None), ("load_hmms", None), ("check_query_overlaps", None),
                         ("search_genome_database", search), ("search_custom_hmms", None), ("find_windows", None),
                         ("build_windows", build), ("deduplicate", dedup), ("write_scores", None), ("make_figures", None)):
                setattr(p, n, stage(n, f))
            p.load_hmms = lambda: None
            p.write_parameters = lambda: None; p.write_results = lambda s: None
            return p, ran

        p1, ran1 = make(True)
        try: p1.run(); assert False
        except RuntimeError: pass
        assert os.path.isdir(os.path.join(out, "checkpoint")) and os.path.isdir(os.path.join(out, "tmp"))   # kept for resume
        p2, ran2 = make(False); p2.run()
        assert ran2 == ["deduplicate", "write_scores", "make_figures"], ran2          # everything before dedup was skipped
        assert "a" in p2.queries.proteins and p2.rule is not None and p2.dedup == "done"
        assert os.listdir(os.path.join(out, "tmp")) == ["p.faa"]                      # only the windows' protein FASTA is kept
        assert sorted(f for f in os.listdir(os.path.join(out, "checkpoint")) if f.endswith(".pkl")) == \
            ["stage_04.pkl", "stage_06.pkl", "stage_07.pkl"]                          # search, windows and dedup are kept
        # a finished run repeated with exactly the same options has nothing to do (output folders present); --force redoes it
        assert os.path.exists(os.path.join(out, "checkpoint", "done.json"))
        os.makedirs(p2.cfg.scores_dir, exist_ok=True); os.makedirs(p2.cfg.concatenated_dir, exist_ok=True)
        p2c, ran2c = make(False); p2c.run()
        assert ran2c == [] and p2c._nothing_to_do and os.path.exists(os.path.join(out, "tmp", "p.faa")), ran2c
        p2d, ran2d = make(False, no_conservation_figs=True); p2d.run()               # a figure option changed: figures are redone
        assert ran2d == ["write_scores", "make_figures"], ran2d      # (the deduplication checkpoint is reused)
        p2e, ran2e = make(False, no_conservation_figs=True, force=True); p2e.run()   # --force: redone even though identical
        assert ran2e == ["write_scores", "make_figures"], ran2e      # (the deduplication checkpoint is reused)
        os.makedirs(p2.cfg.scores_dir, exist_ok=True); os.makedirs(p2.cfg.concatenated_dir, exist_ok=True)   # (the fake stages write nothing)
        p2f, ran2f = make(False, no_conservation_figs=True); p2f.run(); assert ran2f == []   # and it is marked finished again
        # only the search is kept: changing window/dedup/figure options (not the search) reuses it and recomputes the rest
        open(os.path.join(out, "stale_window_output.txt"), "w").write("old")
        p2b, ran2b = make(False, required_distance_kb=50.0); p2b.run()
        assert ran2b == ["find_windows", "build_windows", "deduplicate", "write_scores", "make_figures"], ran2b
        assert "a" in p2b.queries.proteins and p2b.rule is not None and not os.path.exists(os.path.join(out, "stale_window_output.txt"))
        # a changed search parameter or query invalidates checkpoints
        import shutil; shutil.rmtree(out)
        p3, _ = make(True)
        try: p3.run()
        except RuntimeError: pass
        p4, _ = make(False, identity=50.0)
        try: p4.run(); assert False
        except GatorError as e: assert "different queries" in str(e)
        # a directory with results but no checkpoint (a run started without --resume) is never continued into
        shutil.rmtree(out); os.makedirs(out); open(os.path.join(out, "gator_hits.tsv"), "w").write("x")
        p6, _ = make(False)
        try: p6.run(); assert False
        except GatorError as e: assert "no resume checkpoint" in str(e)


def test_resume_with_a_smaller_rule_filters_the_saved_search_and_a_bigger_one_searches_again():
    import gator_gc.workflow.pipeline as pl
    from types import SimpleNamespace as NS
    pl.check_binaries = lambda *a: None; pl.pyhmmer_available = lambda: True
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "x.gatordb"), create=True); db.finalize(n_cds=1)
        open(os.path.join(d, "x.dmnd"), "w").write("")
        qf = os.path.join(d, "q.faa"); open(qf, "w").write(">a\nMKK\n>b\nMKK\n>c\nMKK\n>d\nMKK\n")
        out = os.path.join(d, "out")

        def make(rule, searched):
            cfg = GatorConfig(db_dir=d, output_dir=out, optional_faa=[qf], rule=rule, resume=True, threads=1)
            p = pl.GatorPipeline(cfg); ran = []
            def search():
                for n in searched: pass
                p.queries.add_fasta(qf, "opt")
                p.queries.keep_only(set(searched))
                p.queries.apply_rule(set(searched))
                p.req_hits = {"c1": [NS(query_protein=n) for n in searched]}
            for n in ("classify_queries", "check_query_overlaps", "search_custom_hmms", "find_windows", "build_windows",
                      "deduplicate", "write_scores", "make_figures"):
                setattr(p, n, (lambda n: lambda: ran.append(n))(n))
            p.search_genome_database = lambda: (ran.append("search_genome_database"), search())
            p.load_hmms = lambda: None
            p.write_parameters = lambda: None; p.write_results = lambda s_: None
            return p, ran

        p1, ran1 = make("a or b or c", ["a", "b", "c"]); p1.run()
        assert "search_genome_database" in ran1
        p2, ran2 = make("a and b", ["a", "b"]); p2.run()                        # a subset of the saved names
        assert "search_genome_database" not in ran2 and ran2[0] == "find_windows", ran2
        assert sorted(p2.queries.proteins) == ["a", "b"]
        assert sorted(h.query_protein for h in p2.req_hits["c1"]) == ["a", "b"]
        p3, ran3 = make("a and d", ["a", "d"]); p3.run()                         # d was never searched
        assert "search_genome_database" in ran3 and sorted(p3.queries.proteins) == ["a", "d"]


def test_ro_names_are_kept_as_optional_and_validated():
    import gator_gc.workflow.pipeline as pl
    from gator_gc.core.exceptions import GatorError
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "q.faa")
        open(f, "w").write(">a x\nMKKLLPTAAAG\n>b\nMSTNPKPQRK\n>c\nMAAAAAA\n>d\nMGGGGGG\n")
        def make(ro):
            cfg = GatorConfig(db_dir=d, output_dir=os.path.join(d, "o" + str(len(ro))), optional_faa=[f], rule="a and b",
                              rule_optional=ro, threads=1)
            os.makedirs(cfg.tmp_dir, exist_ok=True)
            p = pl.GatorPipeline(cfg)
            saved = pl.modular_domain_hits; pl.modular_domain_hits = lambda *a, **k: {}
            try: p.classify_queries()
            finally: pl.modular_domain_hits = saved
            return p
        p = make(["c"])
        assert sorted(p.queries.proteins) == ["a_x", "b", "c"]                       # d is ignored, c is kept
        p.resolve_roles()
        assert p.queries.proteins["c"].query_type == "opt" and p.queries.proteins["a_x"].query_type == "req"
        for bad, msg in ((["zzz"], "Unknown name"), (["a"], "both -rule and -ro")):
            try: make(bad).resolve_roles(); assert False
            except GatorError as e: assert msg in str(e), str(e)


def test_resume_keeps_everything_so_a_tweak_restarts_at_the_earliest_stage_it_affects():
    import gator_gc.workflow.pipeline as pl
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.core.models import WindowInfo, WindowSet
    from gator_gc.data.fileio import FastaDB
    from gator_gc.search.rules import Rule
    pl.check_binaries = lambda *a: None; pl.pyhmmer_available = lambda: True
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "x.gatordb"), create=True); db.finalize(n_cds=1)
        open(os.path.join(d, "x.dmnd"), "w").write("")
        qf = os.path.join(d, "q.faa"); open(qf, "w").write(">a\nMKK\n")
        out = os.path.join(d, "out")

        def make(**kw):
            cfg = GatorConfig(db_dir=d, output_dir=out, required_faa=[qf], resume=True, threads=1, **kw)
            p = pl.GatorPipeline(cfg); ran = []
            def build():
                p.rule = Rule.parse("a", {"a": "a"})
                p.windows = WindowSet(info={"w": WindowInfo("window_1--g.gbff", 10, [])})
                p.proteome = FastaDB(os.path.join(cfg.tmp_dir, "allvall_proteins.faa"), {})
                open(p.proteome.path, "w").write(">1|1\nMKK\n")
                os.makedirs(cfg.genbanks_dir, exist_ok=True); open(cfg.hits_tsv, "w").write("windows")
            def dedup():
                os.makedirs(cfg.dedup_dir, exist_ok=True); open(cfg.unq_comp_tsv, "w").write(cfg.dedup_method)
                open(os.path.join(cfg.tmp_dir, "scratch.tsv"), "w").write("x")
                p.dedup = cfg.dedup_method
            fns = {"search_genome_database": lambda: p.queries.add_fasta(qf, "req"), "build_windows": build, "deduplicate": dedup}
            for n in ("classify_queries", "check_query_overlaps", "search_genome_database", "search_custom_hmms", "find_windows",
                      "build_windows", "deduplicate", "write_scores", "make_figures"):
                setattr(p, n, (lambda n: lambda: (ran.append(n), fns.get(n, lambda: None)()))(n))
            p.load_hmms = lambda: None
            p.write_parameters = lambda: None; p.write_results = lambda s_: None
            return p, ran

        make()[0].run()
        pk = lambda: sorted(f for f in os.listdir(os.path.join(out, "checkpoint")) if f.endswith(".pkl"))
        assert pk() == ["stage_04.pkl", "stage_06.pkl", "stage_07.pkl"], pk()          # search, windows and dedup are all kept
        assert os.listdir(os.path.join(out, "tmp")) == ["allvall_proteins.faa"]
        p2, ran2 = make(dedup_method="all-vs-all"); p2.run()
        assert ran2 == ["deduplicate", "write_scores", "make_figures"], ran2        # windows and search were not redone
        assert open(os.path.join(out, "deduplication_data", "unq_comp.tsv")).read() == "all-vs-all"
        assert open(os.path.join(out, "windows_genbanks", "gator_hits.tsv")).read() == "windows"
        os.makedirs(os.path.join(out, "concatenated_scores"), exist_ok=True)
        open(os.path.join(out, "concatenated_scores", "stale.svg"), "w").write("old")
        p3, ran3 = make(dedup_method="all-vs-all", max_neighbors=5); p3.run()        # a figure option: dedup is not redone either
        assert ran3 == ["write_scores", "make_figures"], ran3
        assert not os.path.exists(os.path.join(out, "concatenated_scores", "stale.svg"))
        p4, ran4 = make(dedup_method="all-vs-all", required_distance_kb=20.0); p4.run()   # a window option: windows are rebuilt
        assert ran4[0] == "find_windows" and "build_windows" in ran4 and "search_genome_database" not in ran4, ran4


def test_pre_gator_resume_continues_an_interrupted_build():
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.core.exceptions import GatorError
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd, out = os.path.join(d, "g"), os.path.join(d, "mydb")
            os.makedirs(gd)
            for i in range(4):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            mk = lambda resume=True: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=2, resume=resume))
            # crash while indexing the second batch
            real, calls = pp.index_genome, []
            def flaky(task):
                calls.append(task[1])
                if len(calls) == 3: raise KeyboardInterrupt("simulated crash")
                return real(task)
            pp.index_genome = flaky
            import logging
            recs = []; h = logging.Handler(); h.emit = lambda r: recs.append(r.getMessage())
            lgr = logging.getLogger("gator_gc.workflow.pre_pipeline"); lgr.addHandler(h); lgr.setLevel(logging.DEBUG)
            try: mk().run(); assert False
            except KeyboardInterrupt: pass
            finally: lgr.removeHandler(h)
            assert any("Build stopped during indexing genomes: 2 of 4 genome files indexed" in r and "2 still to do" in r for r in recs), recs
            pp.index_genome = real
            assert GatorDB.build_state(out + "/mydb.gatordb").get("schema_version") is None        # unfinished
            assert not os.path.exists(out + "/mydb.dmnd")
            try: mk(resume=False).run(); assert False
            except (GatorError, FileExistsError) as e: assert "resume" in str(e).lower() or "exists" in str(e).lower()
            seen = []
            pp.index_genome = lambda t: (seen.append(t[1]), real(t))[1]
            mk().run()
            pp.index_genome = real
            assert seen == ["g2.gbk", "g3.gbk"], seen                                       # g0, g1 were committed in batch 1
            db = GatorDB(out + "/mydb.gatordb"); m = db.meta()
            assert (m["n_cds"], m["n_genomes"]) == ("8", "4") and db.residue_count() == 4 * 47
            assert [r[0] for r in db.con.execute("SELECT id FROM cds ORDER BY id")] == list(range(1, 9)); db.close()
            assert os.path.exists(out + "/mydb.dmnd") and not os.path.exists(out + "/mydb.part.dmnd")
    finally:
        restore()


def test_pre_gator_resume_uses_saved_totals_and_never_scans_the_proteins():
    import logging
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    real_stats = GatorDB.protein_stats
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = os.path.join(d, "g"); os.makedirs(gd)
            for i in range(4):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))

            def interrupted(name):                                     # crash while indexing the second batch (2 genomes committed)
                out = os.path.join(d, name)
                real, calls = pp.index_genome, []
                def flaky(task):
                    calls.append(task[1])
                    if len(calls) == 3: raise KeyboardInterrupt("simulated crash")
                    return real(task)
                pp.index_genome = flaky
                try: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=2, resume=True)).run(); assert False
                except KeyboardInterrupt: pass
                finally: pp.index_genome = real
                return out, os.path.join(out, f"{name}.gatordb")

            def resume(out, name):
                msgs = []
                h = logging.Handler(); h.emit = lambda r: msgs.append(r.getMessage())
                lgr = logging.getLogger("gator_gc.workflow.pre_pipeline"); lgr.addHandler(h); lgr.setLevel(logging.DEBUG)
                try: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=2, resume=True)).run()
                finally: lgr.removeHandler(h)
                return msgs

            # 1. totals are committed with each batch: they match the committed genomes (2 genomes x 2 proteins x 47 residues)
            out, path = interrupted("a")
            st = GatorDB.build_state(path)
            assert (st["build_n_cds"], st["build_n_residues"]) == ("4", "94"), st
            # 2. resuming never scans the proteins
            def no_scan(self, first_id=0): raise AssertionError("protein_stats must not run on a resumed build")
            GatorDB.protein_stats = no_scan
            try:
                msgs = resume(out, "a")
            finally:
                GatorDB.protein_stats = real_stats
            assert any(m.startswith("Indexing complete: 4 genome files, 8 proteins (188 residues)") for m in msgs), msgs
            assert not any("Counting the proteins" in m for m in msgs)
            db = GatorDB(path); m = db.meta()
            assert (m["n_cds"], m["n_genomes"], m["n_residues"]) == ("8", "4", "188")
            assert not any(k.startswith("build_n_") for k in m), m                          # helper keys are gone once finished
            db.close()
            # 3. a build interrupted by an older version has no saved totals: they are counted once, with a message
            out, path = interrupted("b")
            con = sqlite3.connect(path); con.execute("DELETE FROM meta WHERE key LIKE 'build_n_%'"); con.commit(); con.close()
            msgs = resume(out, "b")
            assert any(m.startswith("Counting the proteins stored so far") for m in msgs) and any(m.startswith("Counted 4 proteins (94 residues)") for m in msgs), msgs
            db = GatorDB(path); m = db.meta(); db.close()
            assert (m["n_cds"], m["n_residues"]) == ("8", "188")
    finally:
        GatorDB.protein_stats = real_stats
        restore()


def _fake_modular_search(hs):
    """Stand-in for pyhmmer (not installed in the test sandbox): replaces the library loader and the block searcher with
    deterministic fakes that emit the same record types as the real one. Reported sequences: every protein whose id is a
    multiple of 5 (so 10 of ids 1..50 per profile "PKS_KS"); its domain p-value is 1e-6 when the id is a multiple of 10 and
    1e-5 otherwise. With evalue 5e-5 and the true count of 10, only multiples of 10 pass; with a wrong (smaller) count, the
    others would pass too - so a resume that loses the saved counts gives a different answer."""
    class Lib:
        hmms = {"PKS_KS": object()}
        def add_file(self, *a, **k): pass
    saved = (hs.HmmLibrary, hs._search_parallel, hs._block_size)
    hs.HmmLibrary = Lib
    hs._block_size = lambda residues, cpus: 50                                   # 5 proteins of 10 residues per block
    ctl = {"blocks": [], "die_after": None, "die_mid_block": None}

    def fake(groups, blocks, total, cpus, markers=False):
        n = 0
        for b in blocks:
            ids = list(range(b.lo, b.hi))
            if ctl["die_mid_block"] == n:                                        # dies after part of a block's records
                yield (hs._COUNT, "PKS_KS", 99)
                raise KeyboardInterrupt("simulated Ctrl-C")
            ctl["blocks"].append(ids)
            rep = [i for i in ids if i % 5 == 0]
            yield (hs._COUNT, "PKS_KS", len(rep))
            for i in rep:
                yield (hs._RAW, "PKS_KS", str(i), 1e-9, (((1e-6 if i % 10 == 0 else 1e-5), 80.0, 90.0),))
            yield (hs._MARK, b.last_id, len(ids))
            n += 1
            if ctl["die_after"] == n:
                raise KeyboardInterrupt("simulated Ctrl-C")
    hs._search_parallel = fake

    def restore():
        hs.HmmLibrary, hs._search_parallel, hs._block_size = saved
    return ctl, restore


def test_nrps_pks_search_resumes_from_its_checkpoint_and_gives_the_same_hits():
    import gator_gc.search.hmm_search as hs
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.search.modular import ModularCheckpoint
    ctl, restore = _fake_modular_search(hs)
    saved_every = hs.CHECKPOINT_SECONDS; hs.CHECKPOINT_SECONDS = 0.0              # save after every block
    proteins = [(i, "M" * 10) for i in range(1, 51)]
    try:
        with tempfile.TemporaryDirectory() as d:
            class FakeDb:                                                       # 50 proteins, ids 1..50
                reads_from_other_threads = True
                def protein_id_ranges(self, first_id, step):
                    for lo in range(max(first_id, 1), 51, step): yield lo, min(lo + step, 51)
            run = lambda ck, start=1: hs.classify_modular_proteins(FakeDb(), start, 50, 500, "x.hmmdb", 5e-5, 2, ck)
            reference = run(None)
            assert sorted(reference, key=int) == [str(i) for i in range(10, 51, 10)] and set(map(frozenset, reference.values())) == {frozenset({"PKS-KS"})}

            db = GatorDB(os.path.join(d, "a.gatordb"), create=True, durable=True)
            ck = ModularCheckpoint(db, "fp1")
            ctl["blocks"].clear(); ctl["die_after"] = 4                           # Ctrl-C after 4 of 10 blocks (ids 1..20)
            try: run(ck); assert False
            except KeyboardInterrupt: pass
            ck = ModularCheckpoint(db, "fp1")                                     # a new process: state read back from the file
            assert (ck.done_id, ck.n_done, ck.counts) == (20, 20, {"PKS_KS": 4})
            ctl["blocks"].clear(); ctl["die_after"] = None
            resumed = run(ck, start=ck.done_id + 1)
            assert [b[0] for b in ctl["blocks"]] == [21, 26, 31, 36, 41, 46], ctl["blocks"]        # only the unfinished part was searched
            assert resumed == reference, (resumed, reference)                     # same hits as one uninterrupted search
            ck.clear(); db.commit()
            assert db.con.execute("SELECT COUNT(*) FROM sqlite_master WHERE name='modular_raw'").fetchone()[0] == 0
            assert db.con.execute("SELECT COUNT(*) FROM meta WHERE key='modular_ck'").fetchone()[0] == 0

            # a Ctrl-C in the middle of a block must not leave half a block in the saved state (nothing counted twice)
            ck = ModularCheckpoint(db, "fp1"); ctl["die_mid_block"] = 3
            try: run(ck); assert False
            except KeyboardInterrupt: pass
            ctl["die_mid_block"] = None
            ck = ModularCheckpoint(db, "fp1")
            assert (ck.done_id, ck.counts) == (15, {"PKS_KS": 3}), (ck.done_id, ck.counts)       # 3 whole blocks; the 99 of the cut block is not there
            assert run(ck, start=ck.done_id + 1) == reference

            # progress saved for other settings is discarded, not trusted
            other = ModularCheckpoint(db, "fp2")
            assert (other.done_id, other.n_done) == (0, 0) and other.counts == {}
            db.close()
    finally:
        hs.CHECKPOINT_SECONDS = saved_every
        restore()


def test_pre_gator_resumes_the_nrps_pks_search_where_it_stopped():
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd, out = os.path.join(d, "g"), os.path.join(d, "mydb")
            os.makedirs(gd)
            for i in range(4):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            mk = lambda: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=2, resume=True))
            calls = []

            def search(db, first_id, total, residues, evalue, threads, checkpoint=None):
                ids = [i for i, _ in db.iter_proteins(first_id)]; calls.append((ids, checkpoint.n_done if checkpoint else None))
                half = ids[: len(ids) // 2]
                if len(calls) == 1:                                              # first run: searches half of the proteins, then is stopped
                    checkpoint.save([("PKS_KS", i, 1e-9) for i in half[:1]], {"PKS_KS": len(half)}, half[-1], len(half))
                    raise KeyboardInterrupt("simulated Ctrl-C")
                assert checkpoint.done_id == calls[0][0][len(calls[0][0]) // 2 - 1]          # continues after the saved protein
                done = {str(p) for _, p, _ in checkpoint.iter_raw()}
                return {p: {"PKS-KS", "PKS-AT"} for p in done}                 # (and the saved raw hits are still there)
            pp.modular_protein_hits = search
            try: mk().run(); assert False
            except KeyboardInterrupt: pass
            st = GatorDB.build_state(out + "/mydb.gatordb")
            assert "modular_ck" in st and "stage_modular" not in st               # saved, not finished
            mk().run()
            (first_ids, _), (second_ids, n_done_before) = calls
            assert second_ids == first_ids[len(first_ids) // 2:] and n_done_before == len(first_ids) // 2, calls   # only the rest was searched
            db = GatorDB(out + "/mydb.gatordb"); m = db.meta()
            assert "modular_ck" not in m and "stage_modular" in m and db.con.execute("SELECT COUNT(*) FROM modular").fetchone()[0] == 1
            assert db.con.execute("SELECT COUNT(*) FROM sqlite_master WHERE name='modular_raw'").fetchone()[0] == 0   # cleaned up
            db.close()
    finally:
        restore()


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


def test_no_protein_fasta_is_written_unless_asked_or_the_pipe_fails():
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = os.path.join(d, "g"); os.makedirs(gd)
            for i in range(2):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            run = lambda name, **kw: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=os.path.join(d, name), threads=1, **kw)).run()
            faas = lambda name: [f for f in os.listdir(os.path.join(d, name)) if f.endswith(".faa")]
            run("a")                                                    # default: piped, no FASTA file at any time
            assert os.path.exists(d + "/a/a.dmnd") and faas("a") == []
            assert open(d + "/a/a.dmnd").read().count(">") == 4          # the pipe carried every protein
            run("b", keep_faa=True)                                     # --keep-faa: the file is written and kept
            assert faas("b") == ["b.faa"] and os.path.exists(d + "/b/b.dmnd")
            FakeDiamond.no_pipe = True
            try:
                run("c")                                                # stdin makedb unavailable: temporary FASTA, then removed
            finally:
                FakeDiamond.no_pipe = False
            assert os.path.exists(d + "/c/c.dmnd") and faas("c") == []
    finally:
        restore()


def test_makedb_stream_pipes_proteins_to_diamond_and_reports_failures():
    import stat
    from gator_gc.search.tools import Diamond
    from gator_gc.core.exceptions import ExternalToolError
    with tempfile.TemporaryDirectory() as d:
        exe = os.path.join(d, "diamond")
        open(exe, "w").write("#!/bin/sh\nout=\nwhile [ $# -gt 0 ]; do [ \"$1\" = --db ] && out=$2; shift; done\n"
                             "if [ -n \"$FAIL\" ]; then echo 'bad input' >&2; exit 3; fi\ncat > \"$out\"\n")
        os.chmod(exe, os.stat(exe).st_mode | stat.S_IEXEC)
        old = os.environ.get("PATH", ""); os.environ["PATH"] = d + os.pathsep + old
        try:
            out = os.path.join(d, "x.dmnd")
            Diamond(1, 2, 0).makedb_stream(iter([b">1\nMKV\n", b">2\nMLL\n"]), out)
            assert open(out).read() == ">1\nMKV\n>2\nMLL\n"
            os.environ["FAIL"] = "1"
            try: Diamond(1, 2, 0).makedb_stream(iter([b">1\nMKV\n"]), out); assert False
            except ExternalToolError as e: assert "exit 3" in str(e) and "bad input" in str(e)
        finally:
            os.environ["PATH"] = old; os.environ.pop("FAIL", None)


def test_progress_bar_redraws_on_a_terminal_and_the_log_follows_along():
    import io, logging
    from gator_gc.core import log as lg
    from gator_gc.core.log import ConsoleHandler, Progress

    class Tty(io.StringIO):
        def isatty(self): return True
        encoding = "utf-8"

    records = []
    h = logging.Handler(); h.emit = lambda r: records.append(r)
    root = logging.getLogger("gator_gc.core.log"); root.addHandler(h); root.setLevel(logging.DEBUG)
    msgs = lambda: [r.getMessage() for r in records]
    try:
        out = Tty()
        with Progress("Indexing genomes", 10, "genome files", stream=out) as bar:
            for _ in range(3): bar.update()
            bar.draw(force=True)                                                         # (redraws are throttled to 10 per second)
            assert Progress.active is bar and "3/10" in out.getvalue() and "30%" in out.getvalue() and "\r" in out.getvalue()
            for _ in range(7): bar.update()
        assert Progress.active is None and out.getvalue().endswith("\r\033[K")           # the bar line is cleared at the end
        m = msgs()                                                                      # start, every 10% crossed, completion
        assert m[0] == "Indexing genomes: started, 10 genome files to do" and len(m) == 11, m
        assert m[1].startswith("Indexing genomes: 1/10 genome files (10.0%)") and m[-1].startswith("Indexing genomes: complete, 10/10 genome files in "), m
        assert all(getattr(r, "file_only", False) for r in records[:-1])                # with a live bar: log file only ...
        assert not getattr(records[-1], "file_only", False)                             # ... except the completion line (on screen too)
        console = ConsoleHandler(io.StringIO()); console.stream = io.StringIO()
        console.emit(records[1]); assert console.stream.getvalue() == ""                # the console handler skips file_only lines
        console.setFormatter(logging.Formatter("%(message)s")); console.emit(records[-1]); assert "complete" in console.stream.getvalue()
        records.clear()
        quiet = io.StringIO()                                                           # not a terminal: no bar, the same lines on the console too
        with Progress("Figures", 20, "figures", stream=quiet) as bar:
            for _ in range(20): bar.update()
        assert quiet.getvalue() == "" and len(records) == 11 and "complete, 20/20" in msgs()[-1], msgs()   # start + 9 steps of 10% + done
        assert not any(getattr(r, "file_only", False) for r in records)
        records.clear()
        # time-based lines: a slow loop (few % per step) still reports every LOG_EVERY_SECONDS
        saved = lg.LOG_EVERY_SECONDS; lg.LOG_EVERY_SECONDS = 0.0
        try:
            with Progress("NRPS/PKS domain search", 1000, "proteins", stream=Tty()) as bar:
                bar.update(1); bar.update(1); bar.update(0)                              # no new progress -> no repeated line
        finally:
            lg.LOG_EVERY_SECONDS = saved
        assert [m.split(" (")[0] for m in msgs()[1:-1]] == ["NRPS/PKS domain search: 1/1000 proteins", "NRPS/PKS domain search: 2/1000 proteins"], msgs()
        records.clear()
        with Progress("Empty", 0, "x", stream=Tty()) as bar: bar.update(0)               # nothing to do: silent
        assert records == []
        # a log message during the bar erases it first and draws it again afterwards
        out = Tty(); bar = Progress("Work", 4, "items", stream=out); bar.update(2)
        console = ConsoleHandler(out); console.setFormatter(logging.Formatter("%(message)s"))
        console.emit(logging.LogRecord("x", logging.INFO, "", 0, "Skipping a.gbk", None, None))
        text = out.getvalue()
        assert "\r\033[KSkipping a.gbk\n" in text and "2/4" in text[text.index("Skipping"):]       # erased, message, bar again
        bar.close(summary=False)
    finally:
        root.removeHandler(h)


def test_stage_timer_logs_start_and_finish():
    import logging
    from gator_gc.core.log import StageTimer
    got = []
    h = logging.Handler(); h.emit = lambda r: got.append(r.getMessage())
    L = logging.getLogger("gator_gc.core.log"); L.addHandler(h); L.setLevel(logging.DEBUG)
    try:
        t = StageTimer()
        with t.stage("index genomes", "1/3"): pass
        try:
            with t.stage("boom"): raise RuntimeError("x")
        except RuntimeError:
            pass
    finally:
        L.removeHandler(h)
    assert got[0] == "[1/3] Starting: index genomes" and got[1].startswith("[1/3] Finished: index genomes in "), got
    assert got[2] == "Starting: boom" and len(got) == 3                                # a stage that raised has no "Finished" line
    assert set(t.durations) == {"index genomes", "boom"}


def test_pa_and_gfs_tables_keep_only_the_locus_tag_in_their_headers():
    from types import SimpleNamespace as NS
    from gator_gc.output.tables import TableWriter
    with tempfile.TemporaryDirectory() as d:
        cfg = GatorConfig(db_dir=d, output_dir=d, threads=1)
        tw = TableWriter(cfg)
        pa = NS(focal="window_5--g2.gbff", loci=["H1X69_07175|_|g2.gbff", "H1X69_07180|_|g2.gbff"], matrix=np.array([[1.0, 1.0], [1.0, 0.0]]))
        score = NS(gfs=np.array([1.0, 0.5]), weighted=np.array([[1.0, 1.0], [1.0, 0.0]]))
        names = ["window_5--g2.gbff", "window_2--g1.gbff"]
        tw.write_presence_absence(pa, names); tw.write_gfs(pa, score, names)
        pa_line = open(os.path.join(cfg.pa_dir, "window_5--g2.csv")).readline().strip()
        gfs = open(os.path.join(cfg.scores_dir, "window_5--g2_GFS.csv")).read().splitlines()
        assert pa_line == "Gator Windows/Focal Loci,H1X69_07175,H1X69_07180"
        assert gfs[0] == "Gator Windows/Focal Loci,H1X69_07175,H1X69_07180,Gator Focal Score"
        assert gfs[1] == "window_5--g2.gbff,1.0,1.0,1.0" and gfs[2] == "window_2--g1.gbff,1.0,0.0,0.5"     # focal = file name


def test_resume_refuses_a_build_that_was_started_without_it():
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.core.exceptions import GatorError
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd, out = os.path.join(d, "g"), os.path.join(d, "mydb")
            os.makedirs(gd); os.makedirs(out)
            open(os.path.join(gd, "a.gbk"), "w").write(GBK)
            db = GatorDB(out + "/mydb.gatordb", create=True); db.add_genome("a.gbk", "p", 1); db.commit(); db.close()   # a normal (non-durable) build, stopped
            try:
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, resume=True)).run(); assert False
            except GatorError as e:
                assert "without --resume" in str(e)
            try:
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1)).run(); assert False
            except GatorError as e:
                assert "unfinished" in str(e)
    finally:
        restore()


def test_progress_starts_at_resumed_count_and_log_records_why_a_run_ended():
    import io, logging, os, signal, tempfile
    from gator_gc.core import log as lg

    class Tty(io.StringIO):
        def isatty(self): return True
        encoding = "utf-8"

    out = Tty(); bar = lg.Progress("Indexing genomes", 200, "genome files", stream=out, initial=100)
    assert "100/200" in out.getvalue() and " 50%" in out.getvalue() and "ETA" not in out.getvalue()     # starts where the last session ended
    bar.update(10); bar.draw(force=True)
    assert "110/200" in out.getvalue(); bar.close(summary=False)
    quiet = io.StringIO(); recs = []
    h = logging.Handler(); h.emit = lambda r: recs.append(r.getMessage())
    L = logging.getLogger("gator_gc.core.log"); L.addHandler(h); L.setLevel(logging.DEBUG)
    try:
        with lg.Progress("X", 10, "u", stream=quiet, initial=5) as b:
            for _ in range(5): b.update()
        assert recs[0] == "X: started, 5 u to do (5 of 10 were done before this session)", recs
        assert recs[1].startswith("X: 6/10 u (60.0%)") and not any("(50.0%)" in r for r in recs), recs      # no lines for the 5 already done
    finally:
        L.removeHandler(h)

    d = tempfile.mkdtemp(); path = os.path.join(d, "run.log"); root = logging.getLogger(); saved = list(root.handlers)
    def run(fn):
        lg.attach_log_file(path, append=os.path.exists(path))
        try:
            return lg.run_logged(fn, "tool", "Resume me.")
        finally:
            for x in list(root.handlers):
                if x not in saved: x.close(); root.removeHandler(x)
    def boom(): raise RuntimeError("pool died")
    def intr(): raise KeyboardInterrupt
    def term(): os.kill(os.getpid(), signal.SIGTERM)
    try:
        assert run(boom) == 1 and run(intr) == 130 and run(term) == 143 and run(lambda: 0) == 0
        text = open(path).read()
        assert "CRITICAL" in text and "RuntimeError: pool died" in text and "Traceback" in text
        assert "interrupted by the user" in text and "terminated by signal SIGTERM" in text and "Resume me." in text
        open(path, "a").write("2026-01-01 | INFO    | Indexing genomes: 10/100\n")      # a run killed by SIGKILL leaves no ending
        run(lambda: 0)
        assert "left no closing message" in open(path).read()
    finally:
        signal.signal(signal.SIGTERM, signal.SIG_DFL)


def test_gator_gc_reports_where_an_unfinished_run_stopped():
    import logging
    from gator_gc.workflow.pipeline import GatorPipeline
    pl = object.__new__(GatorPipeline)
    pl.cfg = GatorConfig(db_dir="x", output_dir="y", resume=True); pl.req_hits = {"A": [1, 2, 3]}; pl.opt_hits = {}; pl.final_windows = [[1], [2]]
    pl.windows = None; pl.dedup = None; pl._stage, pl._stage_no, pl._stage_total, pl._saved = "build windows", 7, 10, "custom HMM search"
    recs = []; h = logging.Handler(); h.emit = lambda r: recs.append(r.getMessage())
    L = logging.getLogger("gator_gc.workflow.pipeline"); L.addHandler(h); L.setLevel(logging.DEBUG)
    try:
        pl._report_stop()
    finally:
        L.removeHandler(h)
    m = recs[0]
    assert "during 'build windows' (stage 7 of 10)" in m and "1 query(ies) with hits (3 genome hits)" in m \
        and "2 candidate window(s)" in m and "Last checkpoint: custom HMM search" in m, m


def test_pre_gator_stop_message_counts_only_committed_genomes():
    import logging
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd, out = os.path.join(d, "g"), os.path.join(d, "mydb")
            os.makedirs(gd)
            for i in range(4):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            real, calls = pp.index_genome, []
            def flaky(task):
                calls.append(task[1])
                if len(calls) == 3: raise KeyboardInterrupt
                return real(task)
            pp.index_genome = flaky
            recs = []; h = logging.Handler(); h.emit = lambda r: recs.append(r.getMessage())
            L = logging.getLogger("gator_gc.workflow.pre_pipeline"); L.addHandler(h); L.setLevel(logging.DEBUG)
            try:
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=4, resume=True)).run(); assert False
            except KeyboardInterrupt: pass
            finally:
                L.removeHandler(h); pp.index_genome = real
            assert any("0 of 4 genome files indexed" in r for r in recs) and any("2 genome(s) of the unfinished batch" in r for r in recs), recs
            seen = []
            pp.index_genome = lambda t: (seen.append(t[1]), real(t))[1]
            pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=4, resume=True)).run()
            assert len(seen) == 4, seen
    finally:
        restore()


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


def test_diamond_progress_lines_drive_a_step_callback():
    import stat
    from gator_gc.search.tools import Diamond, parse_diamond_step
    from gator_gc.core.exceptions import ExternalToolError
    assert parse_diamond_step("Processing query block 1, reference block 1/1, shape 2/2, index chunk 3/4.") == (1, 6, 8)
    assert parse_diamond_step("Processing query block 2, reference block 1/3, shape 1/2, index chunk 1/4.") == (2, 0, 24)
    assert parse_diamond_step("Building reference seed array...  [0.013s]") is None
    with tempfile.TemporaryDirectory() as d:
        script = os.path.join(d, "diamond")
        open(script, "w").write("#!/bin/sh\nif [ -n \"$FAKE_FAIL\" ]; then echo 'Error: bad database' >&2; exit 3; fi\n"
                                "for s in 1 2; do for c in 1 2; do\n"
                                "echo \"Processing query block 1, reference block 1/1, shape $s/2, index chunk $c/2.\" >&2\n"
                                "echo 'Building reference seed array...  [0.013s]' >&2\ndone; done\n: > \"$7\"\n")
        os.chmod(script, os.stat(script).st_mode | stat.S_IXUSR)
        old = os.environ["PATH"]; os.environ["PATH"] = d + os.pathsep + old
        try:
            seen = []
            Diamond(1, 2.0, 25).blastp("q.faa", "db.dmnd", os.path.join(d, "out.tsv"), 50, 30, on_step=lambda *a: seen.append(a))
            assert seen == [(1, 0, 4), (1, 1, 4), (1, 2, 4), (1, 3, 4)], seen
            os.environ["FAKE_FAIL"] = "1"
            try:
                Diamond(1, 2.0, 25).blastp("q.faa", "db.dmnd", os.path.join(d, "out.tsv"), 50, 30, on_step=lambda *a: None); assert False
            except ExternalToolError as e:
                assert "exit 3" in str(e) and "bad database" in str(e)
        finally:
            os.environ["PATH"] = old; os.environ.pop("FAKE_FAIL", None)


def test_ctrl_c_stops_worker_pools_quickly_and_workers_ignore_sigint():
    import signal, time
    from gator_gc.core.procs import close_pool, make_pool
    pool = make_pool(2)
    futs = [pool.submit(time.sleep, 30) for _ in range(6)]
    deadline = time.time() + 30                                   # "spawn" (macOS) starts workers slowly: wait until both run a task
    while sum(f.running() for f in futs) < 2 and time.time() < deadline:
        time.sleep(0.05)
    time.sleep(0.2)
    procs = list(pool._processes.values())
    for p in procs: os.kill(p.pid, signal.SIGINT)                 # what a terminal Ctrl-C does to the whole process group
    time.sleep(0.3)
    assert all(p.is_alive() for p in procs)                       # workers ignore it: no traceback, no stuck lock
    t0 = time.time(); close_pool(pool, failed=True)
    elapsed = time.time() - t0
    def gone(p):                                                  # is_alive() can say True for a child that the pool's own manager
        deadline = time.time() + 5                                # thread has already reaped (ECHILD race): ask the OS instead
        while time.time() < deadline:
            try:
                os.kill(p.pid, 0)
            except ProcessLookupError:
                return True
            time.sleep(0.02)
        return not p.is_alive()
    assert elapsed < 5 and all(gone(p) for p in procs)
    ok = make_pool(2); assert ok.submit(pow, 2, 5).result() == 32; close_pool(ok, failed=False)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn(); print("PASS", name)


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
        up.add_cds(c, [(1, 9, 1, "u%d" % i, "p", "K" * 7) for i in range(3)])
        assert not up.reads_from_other_threads
        assert up.fasta_chunk(first, first + 3, own=True) == (0, b"")                 # another connection cannot see the open transaction
        n, text = up.fasta_chunk(first, first + 3, own=False)
        assert n == 3 and text == (b">%d\nKKKKKKK\n" * 3) % (first, first + 1, first + 2)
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


def test_iter_hits_db_gives_the_same_hits_for_any_block_size_and_reports_progress():
    import gator_gc.search.hmm_search as hm
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "x.gatordb")
        db = GatorDB(path, create=True)
        g = db.add_genome("G", "g.gbk", 1); c = db.add_contig(g, "c1", 100, 0, 10)
        db.add_cds(c, [(1, 9, 1, "t%d" % i, "p", "M" * 20) for i in range(40)])
        db.finalize(n_cds=40, n_residues=800)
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
    pyhmmer = __import__("pytest").importorskip("pyhmmer")
    import gator_gc.search.hmm_search as hm
    n, text = 3, b">10\nMKVLA\n>11\nMAAAW\n>12\nMQ*\n"
    block = hm._digital_block(text, n)
    assert [s.name for s in block] == [b"10", b"11", b"12"]
    assert [s.textize().sequence[:5] for s in block][:2] == ["MKVLA", "MAAAW"]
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
