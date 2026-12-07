"""Protein-family scoring: scores equal the 1.x formula on family presence, the prefix filter never misses a window that
can reach the cutoff, neighbours are bounded, and the network reads the pairs."""
import os
import random
import tempfile

import numpy as np

from gator_gc.analysis.scoring import FocalScorer
from gator_gc.core.config import GatorConfig
from gator_gc.core.models import PresenceAbsence, WindowInfo, WindowSet
from gator_gc.data.fileio import FastaDBWriter
from gator_gc.output.tables import TableWriter
from gator_gc.workflow import family_scoring as fs
from helpers import _cds


class ClusterByFamily:
    """DIAMOND stand-in. cluster: proteins '<family>X<variant>' cluster by family. makedb/blastp (the figure links):
    proteins of the same family hit each other, in the link parser's columns."""
    def makedb(self, fasta, db):
        return fasta

    def blastp(self, query, db, out, *a, columns=None, **k):
        def read(p):
            lines = open(p).read().split("\n")
            return [(h[1:], s) for h, s in zip(lines[0::2], lines[1::2]) if h]
        target = read(db)
        with open(out, "w") as fh:
            for qh, qs in read(query):
                for th, ts in target:
                    if qs.split("X")[0] == ts.split("X")[0]:
                        row = {"qseqid": qh, "sseqid": th, "qstart": 1, "qend": 9, "sstart": 1, "send": 9, "bitscore": 50,
                               "pident": 100.0 if qs == ts else 60.0}
                        fh.write("\t".join(str(row[c]) for c in columns) + "\n")

    def cluster(self, fasta, out, *a, **k):
        reps = {}
        with open(fasta) as fh, open(out, "w") as o:
            lines = fh.read().split("\n")
            for h, s in zip(lines[0::2], lines[1::2]):
                if not h:
                    continue
                famname = s.split("X")[0]
                rep = reps.setdefault(famname, h[1:])
                o.write(f"{rep}\t{h[1:]}\n")
        return out


def _windows(d, n=60, seed=1, pool=25):
    rng = random.Random(seed)
    os.makedirs(os.path.join(d, "tmp"), exist_ok=True)
    ws, writer, req = WindowSet(), FastaDBWriter(os.path.join(d, "tmp", "p.faa")), set()
    base = [[f"M{rng.randrange(pool)}" for _ in range(rng.randint(4, 12))] for _ in range(8)]   # 8 "operons"
    for k in range(1, n + 1):
        genes = list(rng.choice(base))
        if rng.random() < 0.5:                                         # variation: a gene swapped or added
            genes[rng.randrange(len(genes))] = f"M{rng.randrange(pool)}"
        if rng.random() < 0.3:
            genes.insert(rng.randrange(len(genes) + 1), f"M{rng.randrange(pool)}")
        q = rng.randrange(len(genes) + 1)
        genes.insert(q, "MQ")                                           # the query gene, in every window
        name = f"window_{k}--g{k}.gbff"
        cds = [_cds(f"w{k}l{i}", i * 100)._replace(gator_query=None, gator_hit=None) for i in range(len(genes))]
        req.add(cds[q].locus)
        ws.info[name] = WindowInfo(name, 1000 + rng.randrange(5000), cds)
        for c, g in zip(cds, genes):
            writer.write(name[:-5], f"{k}|{c.cds_id}", f"{g}X{rng.randrange(3)}")   # 3 sequence variants per family
    return ws, writer.close(), req


def _cfg(d, **kw):
    os.makedirs(os.path.join(d, "out", "tmp"), exist_ok=True)
    return GatorConfig(required_faa=["x"], genomes=[], db_dir="x", output_dir=os.path.join(d, "out"), threads=1,
                       scoring="families", **kw)


def _family_presence(ws, proteome):
    """Brute force: window -> list of the family of each locus (None: no protein)."""
    fams = {}
    with open(proteome.path) as fh:
        lines = fh.read().split("\n")
    by_id = {int(h.split("|")[1]): s.split("X")[0] for h, s in zip(lines[0::2], lines[1::2]) if h}
    for name, info in ws.info.items():
        fams[name] = [by_id.get(c.cds_id) for c in info.cds]
    return fams


def test_family_scores_equal_the_1x_formula_on_family_presence():
    with tempfile.TemporaryDirectory() as d:
        ws, prot, req = _windows(d)
        cfg = _cfg(d)
        f = fs.FamilyScoring(cfg, ws, prot, req, TableWriter(cfg), diamond=ClusterByFamily())
        V, W = f._matrices()
        B = V.copy(); B.data[:] = 1
        fams = _family_presence(ws, prot)
        names = f.names
        scorer = FocalScorer(req)
        for i in range(0, len(names), 7):
            pa = PresenceAbsence(names[i], ws.info[names[i]].loci,
                                 np.array([[1.0 if fa is not None and fa in fams[w] else 0.0 for w in names]
                                           for fa in fams[names[i]]]))
            want = scorer.score(pa).gfs
            fwd, rev = f._scores(V, B, W, i, np.arange(len(names)))
            assert np.allclose(fwd, want)                                  # same formula, family presence
            for j in range(0, len(names), 5):
                pj = PresenceAbsence(names[j], ws.info[names[j]].loci,
                                     np.array([[1.0 if fa in fams[names[i]] else 0.0] for fa in fams[names[j]]]))
                w = scorer.weights(pj.loci)
                assert np.isclose(rev[j], (pj.matrix[:, 0] * w).sum() / w.sum())


def test_prefix_filter_gives_the_same_groups_as_checking_every_window():
    for cut in (1.0, 0.95, 0.8, 0.6):
        with tempfile.TemporaryDirectory() as d:
            ws, prot, req = _windows(d, n=80, seed=7, pool=12)
            cfg = _cfg(d, dedup_cutoff=cut)
            fast = fs.FamilyScoring(cfg, ws, prot, req, TableWriter(cfg), diamond=ClusterByFamily())
            fast.run()
            got = sorted(open(cfg.unq_comp_tsv).read().splitlines())
        with tempfile.TemporaryDirectory() as d:
            ws, prot, req = _windows(d, n=80, seed=7, pool=12)
            cfg = _cfg(d, dedup_cutoff=cut)
            saved = fs.FamilyScoring.__dict__["_dedup_candidates"]
            fs.FamilyScoring._dedup_candidates = staticmethod(
                lambda V, Bc, df, missing, W, j, c, alive: np.flatnonzero(alive))   # every remaining window
            try:
                fs.FamilyScoring(cfg, ws, prot, req, TableWriter(cfg), diamond=ClusterByFamily()).run()
            finally:
                fs.FamilyScoring._dedup_candidates = saved
            want = sorted(open(cfg.unq_comp_tsv).read().splitlines())
        assert got == want, cut


def test_lower_cutoff_groups_more_and_both_directions_are_required():
    counts = []
    for cut in (1.0, 0.9, 0.7):
        with tempfile.TemporaryDirectory() as d:
            ws, prot, req = _windows(d, n=80, seed=3)
            cfg = _cfg(d, dedup_cutoff=cut)
            f = fs.FamilyScoring(cfg, ws, prot, req, TableWriter(cfg), diamond=ClusterByFamily())
            res = f.run()
            counts.append(len(res.unique_windows))
            V, W = f._matrices(); B = V.copy(); B.data[:] = 1
            idx = {n[:-5]: i for i, n in enumerate(f.names)}
            for line in open(cfg.unq_comp_tsv).read().splitlines():
                w, rep = (x.replace(".gbff", "") for x in line.split("\t")[:2])
                if w != rep and w in idx and rep in idx:
                    fwd, rev = f._scores(V, B, W, idx[rep], np.array([idx[w]]))
                    assert fwd[0] >= cut - 1e-9 and rev[0] >= cut - 1e-9, (cut, w, rep, fwd, rev)
    assert counts[0] >= counts[1] >= counts[2] and counts[0] > counts[2]


def test_neighbours_are_bounded_above_the_floor_and_the_network_reads_them():
    from gator_gc.workflow.network import run_network
    with tempfile.TemporaryDirectory() as d:
        ws, prot, req = _windows(d, n=120, seed=5)
        cfg = _cfg(d, network_neighbors=4, gfs_floor=0.35, max_heatmap=10)     # too big to draw: the large-run outputs
        res = fs.FamilyScoring(cfg, ws, prot, req, TableWriter(cfg), diamond=ClusterByFamily()).run()
        assert res.scoring == "families"
        names, a, b, gab, gba = fs.load_neighbor_pairs(cfg.neighbor_pairs)
        assert len(names) == len(res.unique_windows) and (a < b).all()
        assert ((gab + gba) / 2 >= 0.35 - 1e-6).all()
        assert len(a) <= 4 * len(names)                                 # at most k pairs per window, whatever the data
        assert len(set(zip(a.tolist(), b.tolist()))) == len(a)
        table = open(os.path.join(cfg.conservation_tables_dir, "conservation_all_unique_windows.csv")).read()
        assert "protein family" in table
        s = run_network(cfg.output_dir, (0.4, 0.6))
        assert s["windows"] == len(names)
        page = open(os.path.join(cfg.output_dir, "gator_network", "network.html")).read()
        assert "best neighbours only" in page and "grouped windows" in page and 'id="nodeS"' in page
        import re, shutil, subprocess
        if shutil.which("node"):                                        # the page's JavaScript is valid
            js = os.path.join(d, "net.js")
            open(js, "w").write("\n".join(re.findall(r"<script>(.*?)</script>", page, re.S)))
            r = subprocess.run(["node", "--check", js], capture_output=True, text=True)
            assert r.returncode == 0, r.stderr


def test_pipeline_runs_family_scoring_above_diamond_cluster_above_and_skips_per_window_outputs():
    import collections
    import gator_gc.workflow.pipeline as pl
    with tempfile.TemporaryDirectory() as d:
        ws, prot, req = _windows(d, n=60, seed=9)
        cfg = GatorConfig(required_faa=["x"], genomes=[], db_dir="x", output_dir=os.path.join(d, "out"), threads=1,
                          diamond_cluster_above=10, network_cutoffs=[0.4, 0.6], max_heatmap=10)
        os.makedirs(cfg.tmp_dir, exist_ok=True)
        p = pl.GatorPipeline(cfg)
        p.windows, p.proteome, p.final_windows = ws, prot, list(ws.info)
        Hit = collections.namedtuple("Hit", "locus")
        p.req_hits, p.opt_hits = {"c": [Hit(l) for l in req]}, {}
        saved = fs.Diamond
        fs.Diamond = lambda *a: ClusterByFamily()
        try:
            p.deduplicate()
        finally:
            fs.Diamond = saved
        assert p.scoring_mode == "families" and p.dedup.scoring == "families"
        p.write_scores(); p.make_figures(); p.make_network()
        assert os.path.exists(cfg.neighbor_pairs) and not os.path.exists(cfg.concatenated_gfs)
        assert os.path.exists(os.path.join(cfg.network_dir, "network.html"))
        assert not os.path.exists(os.path.join(cfg.output_dir, "gator_neighborhoods_plots"))


def test_family_neighbours_are_ranked_on_scores_above_the_shared_query_genes():
    with tempfile.TemporaryDirectory() as d:
        ws, prot, req = _windows(d, n=100, seed=11)
        cfg = _cfg(d, network_neighbors=5, gfs_floor=0.2, gfs_baseline="subtract")
        fs.FamilyScoring(cfg, ws, prot, req, TableWriter(cfg), diamond=ClusterByFamily()).run()
        z = np.load(cfg.neighbor_pairs)
        assert len(z["a"]) and ((z["gab"] + z["gba"]) / 2 >= 0.2 - 1e-6).all()   # ranked and cut on the run's score
        assert (z["gab"] <= z["gab_v1"] + 1e-6).all() and (z["gba"] <= z["gba_v1"] + 1e-6).all()   # v1 kept apart


def test_family_scores_above_the_shared_query_genes_match_brute_force():
    from gator_gc.analysis.scoring import above_baseline
    with tempfile.TemporaryDirectory() as d:
        ws, prot, req = _windows(d, n=40, seed=13)
        cfg = _cfg(d, gfs_baseline="subtract")
        f = fs.FamilyScoring(cfg, ws, prot, req, TableWriter(cfg), diamond=ClusterByFamily())
        V, W = f._matrices()
        B = V.copy(); B.data[:] = 1
        fams = _family_presence(ws, prot)
        scorer = FocalScorer(req)
        names = f.names
        for i in range(0, len(names), 6):
            loci = ws.info[names[i]].loci
            w = scorer.weights(loci)
            q = np.array([l in req for l in loci])
            fwd, rev, fwd1, rev1 = f._scores(V, B, W, i, np.arange(len(names)), f.Vq)
            for j in range(len(names)):
                present = np.array([fa is not None and fa in fams[names[j]] for fa in fams[names[i]]])
                g, b = (w * present).sum() / w.sum(), (w * present * q).sum() / w.sum()
                assert np.isclose(fwd1[j], g) and np.isclose(fwd[j], above_baseline([g], [b])[0])


def test_small_family_runs_write_all_scores_conservation_tables_and_figure_links():
    import collections
    import gator_gc.workflow.pipeline as pl
    with tempfile.TemporaryDirectory() as d:
        ws, prot, req = _windows(d, n=40, seed=17)
        cfg = GatorConfig(required_faa=["x"], genomes=[], db_dir="x", output_dir=os.path.join(d, "out"), threads=1,
                          scoring="families", network_cutoffs=[0.4, 0.6])
        os.makedirs(cfg.tmp_dir, exist_ok=True)
        p = pl.GatorPipeline(cfg)
        p.windows, p.proteome, p.final_windows = ws, prot, list(ws.info)
        Hit = collections.namedtuple("Hit", "locus")
        p.req_hits, p.opt_hits = {"c": [Hit(l) for l in req]}, {}
        saved = fs.Diamond
        fs.Diamond = lambda *a: ClusterByFamily()
        try:
            p.deduplicate()
        finally:
            fs.Diamond = saved
        res = p.dedup
        assert res.scoring == "families" and res.full and not p._families()
        n = len(res.unique_windows)
        assert set(res.conservation_unique) == {u[:-5] for u in res.unique_windows}           # every unique window
        assert any(res.links.values())                                                     # links between tracks
        p.write_scores()
        rows = open(cfg.concatenated_gfs).read().splitlines()[1:]
        focals = {r.split(",")[0] for r in rows}
        assert len(focals) == n and len(os.listdir(cfg.conservation_tables_dir)) == n
