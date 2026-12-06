"""Focal scores, deduplication and the score tables."""
import csv
import os
import tempfile
import numpy as np
from gator_gc.core.config import GatorConfig
from gator_gc.workflow.dedup import Deduplicator
from gator_gc.data.fileio import FastaDBWriter
from gator_gc.core.models import PresenceAbsence, WindowInfo, WindowSet
from gator_gc.analysis.scoring import FocalScorer
from gator_gc.output.tables import TableWriter
from helpers import _cds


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
            # plain genes (no query hit): this test checks the DIAMOND side; the scoring weights come from req_opt
            cds = [_cds(f"{k.lower()}{i}", i * 100)._replace(gator_query=None, gator_hit=None) for i in range(len(genes))]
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
                            "Unique windows compared", "Windows represented", "Matched by"] and len(table) == 4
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


def test_conservation_counts_query_genes_by_their_query_but_scores_stay_diamond():
    """Two windows: the required gene is hit by the same HMM in both but the proteins differ (DIAMOND does not link
    them); the neighbour is identical. Conservation: the required gene is in 100% of windows (by query hit). Focal
    scores and deduplication: unchanged, DIAMOND for every gene, so the two windows stay distinct with GFS < 1."""
    import gator_gc.workflow.dedup as dedup_mod
    from gator_gc.core.models import CDSMeta

    class FakeDiamond:                                   # links identical sequences only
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

    saved = dedup_mod.Diamond
    dedup_mod.Diamond = FakeDiamond
    try:
        d = tempfile.mkdtemp()
        out = os.path.join(d, "out"); os.makedirs(os.path.join(out, "tmp"))
        cfg = GatorConfig(required_faa=["x"], genomes=[], db_dir="x", output_dir=out, threads=1, no_neighborhood_figs=True)
        ws, writer = WindowSet(), FastaDBWriter(os.path.join(out, "tmp", "db.faa"))
        req = set()
        for n, (k, req_seq) in enumerate((("A", "MKKLLVAAG"), ("B", "MRRWWYTTP")), 1):
            name = f"window_{n}--{k}.gbff"
            q = CDSMeta(0, 90, 1, f"{k}_q|_|{k}", "GTP cyclohydrolase I", "req", False, False, "GTP_cyclohydroI", False, 10 * n)
            nb = CDSMeta(200, 290, 1, f"{k}_n|_|{k}", "neighbour", None, False, False, None, False, 10 * n + 1)
            ws.info[name] = WindowInfo(name, 1000 + n, [q, nb])
            writer.write(name, f"{n}|{q.cds_id}", req_seq)
            writer.write(name, f"{n}|{nb.cds_id}", "MSSSNNNQQ")
            req.add(q.locus)
        res = dedup_mod.Deduplicator(cfg, ws, writer.close(), req, TableWriter(cfg)).run()
        rows = list(csv.reader(open(cfg.dedup_gfs)))[1:]
        TableWriter(cfg).write_conservation(res)
        table = list(csv.reader(open(os.path.join(cfg.conservation_tables_dir, "window_1--A_percentages.csv"))))
    finally:
        dedup_mod.Diamond = saved
    assert len(res.unique_windows) == 2                                          # not duplicates
    cons = res.conservation_unique["window_1--A"]
    assert cons["A_q|_|A"] == 1.0 and cons["A_n|_|A"] == 1.0                    # required gene: 100% by query hit
    gfs_ab = [float(r[2]) for r in rows if r[0].startswith("window_1--A") and r[1].startswith("window_2--B")]
    assert gfs_ab and gfs_ab[0] < 1.0                                            # scores: DIAMOND for every gene
    assert table[0][-1] == "Matched by" and {r[0]: r[-1] for r in table[1:]} == {"A_q": "query/HMM hit", "A_n": "DIAMOND"}



def test_per_focal_tables_only_with_score_tables():
    """Default: only concatenated scores and unq_comp.tsv (the source of the concatenated scores lives in tmp/, or in
    checkpoint/ with --resume). --score-tables adds gator_scores/, presence_absence/ and deduplication_gfs.csv."""
    import gator_gc.workflow.dedup as dedup_mod
    from gator_gc.core.models import CDSMeta
    from gator_gc.workflow.dedup import Deduplicator

    class FakeDiamond:
        def __init__(self, *a, **k): pass
        def makedb(self, fasta, db):
            open(db, "wb").write(open(fasta, "rb").read()); return db
        def blastp(self, query, db, out, *a, **k):              # every protein matches every protein
            heads = lambda p: [line[1:].strip() for line in open(p) if line.startswith(">")]   # noqa: E731
            with open(out, "w") as fh:
                for h in heads(query):
                    for g in heads(db):
                        fh.write("\t".join([h, g, "100", "30", "0", "0", "1", "30", "1", "30", "0", "50"]) + "\n")

    saved = dedup_mod.Diamond
    dedup_mod.Diamond = FakeDiamond
    try:
        for flags, kept in ((dict(), False), (dict(score_tables=True), True), (dict(resume=True), False)):
            d = tempfile.mkdtemp()
            out = os.path.join(d, "out"); os.makedirs(os.path.join(out, "tmp"))
            cfg = GatorConfig(required_faa=["x"], genomes=[], db_dir="x", output_dir=out, threads=1,
                              no_neighborhood_figs=True, **flags)
            ws, writer = WindowSet(), FastaDBWriter(os.path.join(out, "tmp", "db.faa"))
            for n, k in enumerate("AB", 1):
                name = f"window_{n}--{k}.gbff"
                q = CDSMeta(0, 90, 1, f"{k}_q|_|{k}", "p", "req", False, False, "q", False, 10 * n)
                ws.info[name] = WindowInfo(name, 1000 + n, [q])
                writer.write(name, f"{n}|{q.cds_id}", "MKKLLV" + k)
            tw = TableWriter(cfg)
            res = Deduplicator(cfg, ws, writer.close(), {"A_q|_|A", "B_q|_|B"}, tw).run()
            tw.write_concatenated(res.unique_windows)
            assert os.path.exists(cfg.concatenated_gfs) and os.path.exists(cfg.unq_comp_tsv), flags
            assert os.path.isdir(cfg.scores_dir) == kept and os.path.isdir(cfg.pa_dir) == kept, flags
            where = "deduplication_data" if kept else "checkpoint" if flags.get("resume") else "tmp"
            assert os.path.basename(os.path.dirname(cfg.dedup_gfs)) == where and os.path.exists(cfg.dedup_gfs), flags
    finally:
        dedup_mod.Diamond = saved
