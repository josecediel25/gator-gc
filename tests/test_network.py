"""Similarity network: reading results, families, labels, benchmark, files, page, gator-gc stage and gator-gc-network."""
import json
import os
import re
import tempfile
import xml.etree.ElementTree as ET

import numpy as np


def _results(d, gfs, copies=None, queries=None, figures=()):
    """A minimal gator-gc results folder. gfs: {(focal, window): score} with window names (no .gbff)."""
    os.makedirs(os.path.join(d, "concatenated_scores"))
    os.makedirs(os.path.join(d, "deduplication_data"))
    os.makedirs(os.path.join(d, "windows_genbanks"))
    os.makedirs(os.path.join(d, "gator_neighborhoods_plots"))
    with open(os.path.join(d, "concatenated_scores", "concatenated_gfs.csv"), "w") as fh:
        fh.write("Gator Focal Window,Gator Window,Gator Focal Score\n")
        for (a, b), s in gfs.items():
            fh.write(f"{a}.gbff,{b}.gbff,{s}\n")
    with open(os.path.join(d, "deduplication_data", "unq_comp.tsv"), "w") as fh:
        for rep, dups in (copies or {}).items():
            fh.write(f"{rep}\t{rep}\n")
            for x in dups:
                fh.write(f"{x}\t{rep}\n")
    with open(os.path.join(d, "windows_genbanks", "gator_hits.tsv"), "w") as fh:
        fh.write("query_protein\tquery_type\twindow\n")
        for w, qs in (queries or {}).items():
            for q, t in qs.items():
                fh.write(f"{q}\t{t}\t{w.split('--')[0].split('_')[1]}\n")
    for w in figures:
        open(os.path.join(d, "gator_neighborhoods_plots", f"{w}_neighborhoods.html"), "w").write("<html></html>")
    return d


A, B, C, D = "window_1--gA", "window_2--gB", "window_3--gC", "window_4--gD"


def _four(d):
    # A and B: one family (0.9 / 0.8); C close to them only at low cutoffs; D unrelated
    s = {(x, x): 1.0 for x in (A, B, C, D)}
    s.update({(A, B): 0.9, (B, A): 0.8, (A, C): 0.5, (C, A): 0.3, (B, C): 0.45, (C, B): 0.35, (A, D): 0.05, (D, A): 0.0})
    return _results(d, s, copies={A: ["window_5--gA2", "window_6--gA3"]},
                    queries={A: {"pigC": "req", "pigG": "req"}, B: {"pigC": "req", "pigG": "req", "pigE": "opt"},
                             C: {"pigC": "req"}}, figures=[A, B])


def _sim(net, x, y, field="sim"):
    i, j = sorted((net.windows.index(x), net.windows.index(y)))
    k = np.flatnonzero((net.a == i) & (net.b == j))
    return float(getattr(net, field)[k[0]]) if len(k) else 0.0


def test_scores_become_one_similarity_per_pair():
    from gator_gc.analysis.network import load_results
    with tempfile.TemporaryDirectory() as d:
        _four(d)
        mean, low, high = (load_results(d, s) for s in ("mean", "min", "max"))
        everything = load_results(d, "mean", min_cutoff=0.01)
    assert mean.windows == [A, B, C, D]                                           # by window number
    assert np.isclose(_sim(mean, A, B), 0.85) and np.isclose(_sim(low, A, B), 0.8) and np.isclose(_sim(high, A, B), 0.9)
    assert np.isclose(_sim(mean, A, B, "gab"), 0.9) and np.isclose(_sim(mean, A, B, "gba"), 0.8)   # directed scores kept
    assert (mean.a < mean.b).all() and len(mean.sim) == 3                         # A-B, A-C, B-C; D links nothing >= 0.3
    assert _sim(mean, A, D) == 0.0 and np.isclose(_sim(everything, A, D), 0.025)  # A-D (mean of 0.05 and 0) only below
    assert mean.copies == {A: ["window_5--gA2", "window_6--gA3"]} and mean.size(0) == 3
    assert mean.queries[B] == {"pigC": "req", "pigG": "req", "pigE": "opt"}


def test_families_labels_and_representatives_follow_the_cutoff():
    from gator_gc.analysis.network import average_linkage, describe, families_at, load_results
    with tempfile.TemporaryDirectory() as d:
        _four(d)
        net = load_results(d)
    merges = average_linkage(net.n, net.a, net.b, net.sim, 0.3)
    at = {c: families_at(merges, net.n, c) for c in (0.3, 0.6, 0.9)}
    ia, ib, ic, idd = (net.windows.index(x) for x in (A, B, C, D))
    assert at[0.3][ia] == at[0.3][ib] == at[0.3][ic] != at[0.3][idd]             # average(A-C, B-C) = 0.4 >= 0.3
    assert at[0.6][ia] == at[0.6][ib] != at[0.6][ic]                              # C leaves; A+B stay (0.85)
    assert len(set(at[0.9])) == 4                                                 # nothing reaches 0.9 on average
    assert at[0.6][ia] == 0                                                       # biggest family first
    fams = describe(net, at[0.6])
    f = fams[0]
    assert sorted(f.members) == sorted([ia, ib]) and f.core == ["pigC", "pigG"] and f.variable == ["pigE"]
    assert f.label == "F1: pigC + pigG" and f.windows_with_copies == 4 and np.isclose(f.mean_similarity, 0.85)
    assert f.representative in (ia, ib) and f.unique_windows == 2


def test_sparse_average_linkage_is_exactly_scipy():
    """Same families as scipy's average linkage on the full matrix, at every cutoff >= the lowest one."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    from gator_gc.analysis.network import average_linkage, families_at
    rng = np.random.default_rng(3)
    for _ in range(40):
        n = int(rng.integers(2, 80))
        lab = rng.integers(0, int(rng.integers(1, 6)), n)
        sim = rng.random((n, n)) * 0.35 + (lab[:, None] == lab[None, :]) * rng.random((n, n)) * 0.6
        sim[rng.random((n, n)) < 0.4] = 0                                           # missing pairs
        sim = np.triu(sim, 1)
        sim = sim + sim.T
        np.fill_diagonal(sim, 1)
        d = 1 - sim
        np.fill_diagonal(d, 0)
        tree = linkage(squareform(d, checks=False), "average")
        a, b = np.nonzero(np.triu(sim > 0, 1))
        merges = average_linkage(n, a, b, sim[a, b], 0.3)
        for c in (0.3, 0.45, 0.6):
            ref, got = fcluster(tree, t=1 - c + 1e-9, criterion="distance"), families_at(merges, n, c)
            pairs = {(int(x), int(y)) for x, y in zip(ref, got)}
            assert len(pairs) == len(set(ref)) == len(set(got.tolist()))        # same partition, renamed


def test_complete_and_single_linkage_are_exactly_scipy_and_complete_keeps_every_pair_above_the_cutoff():
    from types import SimpleNamespace
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    from gator_gc.analysis.network import cluster, families_at
    rng = np.random.default_rng(5)
    for method in ("complete", "single"):
        for _ in range(40):
            n = int(rng.integers(2, 70))
            lab = rng.integers(0, int(rng.integers(1, 6)), n)
            sim = rng.random((n, n)) * 0.35 + (lab[:, None] == lab[None, :]) * rng.random((n, n)) * 0.6
            sim[rng.random((n, n)) < 0.3] = 0                                       # missing pairs
            sim = np.triu(sim, 1)
            sim = sim + sim.T
            np.fill_diagonal(sim, 1)
            d = 1 - sim
            np.fill_diagonal(d, 0)
            tree = linkage(squareform(d, checks=False), method)
            a, b = np.nonzero(np.triu(sim > 0, 1))
            net = SimpleNamespace(n=n, a=a, b=b, sim=sim[a, b], strong=lambda c, s=sim[a, b]: np.flatnonzero(s >= c - 1e-9))
            merges = cluster(net, 0.3, method=method)
            for c in (0.3, 0.45, 0.6):
                ref, got = fcluster(tree, t=1 - c + 1e-9, criterion="distance"), families_at(merges, n, c)
                pairs = {(int(x), int(y)) for x, y in zip(ref, got)}
                assert len(pairs) == len(set(ref)) == len(set(got.tolist())), (method, n, c)
                if method == "complete":                                            # the guarantee
                    for f in set(got.tolist()):
                        idx = np.flatnonzero(got == f)
                        sub = sim[np.ix_(idx, idx)]
                        assert (sub[np.triu_indices(len(idx), 1)] >= c - 1e-9).all()


def test_big_files_go_through_disk_partitions_with_the_same_pairs():
    from gator_gc.analysis.network import load_results
    rng = np.random.default_rng(0)
    names = [f"window_{k}--g{k}" for k in range(1, 61)]
    s = {(x, x): 1.0 for x in names}
    for x in names:
        for y in names:
            if x != y and rng.random() < 0.5:
                s[(x, y)] = round(float(rng.random()), 4)
    with tempfile.TemporaryDirectory() as d:
        _results(d, s)
        mem = load_results(d, min_cutoff=0.2)
        disk = load_results(d, min_cutoff=0.2, part_bytes=2000, tmp_dir=os.path.join(d, "tmp"))
        assert not os.path.exists(os.path.join(d, "tmp"))                         # partitions removed
    for k in ("a", "b", "sim", "gab", "gba"):
        assert np.array_equal(getattr(mem, k), getattr(disk, k))


def test_memory_budget_is_logged_and_still_gives_families(caplog):
    import logging
    from gator_gc.workflow.network import run_network
    with tempfile.TemporaryDirectory() as d, caplog.at_level(logging.WARNING):
        _four(d)
        s = run_network(d, [0.3, 0.6], max_pairs=1)                                # far too small: approximate, not failed
        assert s["exact_from"] > 0.3 and "approximate" in caplog.text
        assert os.path.exists(os.path.join(d, "gator_network", "network.html"))


def test_big_runs_draw_one_node_per_family():
    from gator_gc.workflow.network import run_network
    with tempfile.TemporaryDirectory() as d:
        _four(d)
        s = run_network(d, [0.3, 0.6], page_nodes=2)                               # 4 windows > 2: reduced view
        out = os.path.join(d, "gator_network")
        html = open(os.path.join(out, "network.html")).read()
        data = json.loads(re.search(r"const D = (\{.*?\});\n", html, re.S).group(1))
        nodes = open(os.path.join(out, "nodes.tsv")).read().splitlines()
    assert s["view"]["level"] == 0.3 and s["view"]["groups"] == 2 and s["view"]["hidden"] == 0
    assert len(data["nodes"]) == 2 and data["view"]["windows"] == 4
    big = max(data["nodes"], key=lambda x: x["c"])
    assert big["c"] == 5                                                           # A (+2 copies), B, C
    assert len(nodes) == 5                                                         # the tables still list every window


def test_benchmark_scores():
    from gator_gc.analysis.network import benchmark
    perfect = benchmark([0, 0, 1, 1, 2], ["x", "x", "y", "y", "z"])
    assert perfect["ARI"] == 1.0 and perfect["V_measure"] == 1.0 and perfect["purity"] == 1.0
    merged = benchmark([0, 0, 0, 0], ["x", "x", "y", "y"])                       # one family for two labels
    assert merged["ARI"] == 0.0 and merged["completeness"] == 1.0 and merged["homogeneity"] == 0.0 and merged["purity"] == 0.5
    split = benchmark([0, 1, 2, 3], ["x", "x", "y", "y"])                         # every window its own family
    assert split["homogeneity"] == 1.0 and split["completeness"] == 0.5
    assert benchmark([0, 0, 1], ["x", "", "y"])["windows"] == 2                   # unlabelled windows are left out
    # by hand: contingency [[2, 1], [0, 2]]: pairs together in both = 2, rows 4, columns 4, all 10 -> expected 1.6,
    # ARI = (2 - 1.6) / (4 - 1.6)
    assert np.isclose(benchmark([0, 0, 0, 1, 1], ["a", "a", "b", "b", "b"])["ARI"], round(0.4 / 2.4, 4))


def test_run_network_writes_files_page_and_benchmark():
    from gator_gc.workflow.network import run_network
    with tempfile.TemporaryDirectory() as d:
        _four(d)
        meta = os.path.join(d, "meta.tsv")
        with open(meta, "w") as fh:                                                # genomes, with and without extension
            fh.write("genome\tgenus\tfamily\ngA.gbff\tSerratia\tpig\ngB\tSerratia\tpig\ngC\tHahella\tpig\n"
                     "gD\tStreptomyces\tother\ngA2\tSerratia\tpig\ngA3\tSerratia\tpig\n")
        s = run_network(d, [0.6, 0.3], metadata=meta, label_by="genus", truth="family")
        out = os.path.join(d, "gator_network")
        files = sorted(os.listdir(out))
        assert files == ["benchmark.tsv", "edges.tsv", "families_0.3.tsv", "families_0.6.tsv", "gator_gc_style.xml",
                         "network.html", "network_0.3.cyjs", "network_0.3.graphml", "network_0.6.cyjs",
                         "network_0.6.graphml", "nodes.tsv"]
        assert s["families"] == {0.3: 1, 0.6: 1} and s["singletons"] == {0.3: 1, 0.6: 2} and s["best"] == 0.3
        bench = open(os.path.join(out, "benchmark.tsv")).read().splitlines()
        assert bench[0].startswith("cutoff\twindows") and bench[1].startswith("0.3\t6\t")      # 6 windows: copies count
        fam6 = open(os.path.join(out, "families_0.6.tsv")).read().splitlines()
        assert "F1: pigC + pigG [Serratia]" in fam6[1] and "\t2\t4\t" in fam6[1]
        nodes = open(os.path.join(out, "nodes.tsv")).read().splitlines()
        assert nodes[0].split("\t")[:6] == ["window", "genome", "mibig", "grouped", "grouped_windows", "queries"] and "genus" in nodes[0]
        row_a = next(r.split("\t") for r in nodes if r.startswith(A))
        assert row_a[2] == "no" and row_a[3] == "3" and row_a[4] == "window_5--gA2,window_6--gA3"
        edges = open(os.path.join(out, "edges.tsv")).read().splitlines()
        assert len(edges) - 1 == 3                                                 # A-B, A-C, B-C reach 0.3; D links nothing
        g = ET.parse(os.path.join(out, "network_0.6.graphml")).getroot()
        ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
        assert len(g.findall(".//g:node", ns)) == 4 and len(g.findall(".//g:edge", ns)) == 1
        cy = json.load(open(os.path.join(out, "network_0.6.cyjs")))                # Cytoscape: annotated, laid out
        node_a = next(n for n in cy["elements"]["nodes"] if n["data"]["id"] == A)
        assert node_a["data"]["grouped"] == 3 and node_a["data"]["meta_genus"] == "Serratia" and "x" in node_a["position"]
        assert node_a["data"]["color"].startswith("#") and node_a["data"]["family_label"].startswith("F1: ")
        assert len(cy["elements"]["edges"]) == 1 and cy["elements"]["edges"][0]["data"]["within_family"] is True
        style = ET.parse(os.path.join(out, "gator_gc_style.xml")).getroot()
        assert {m.get("attributeName") for m in style.iter("passthroughMapping")} >= {"color", "size", "display_label"}
        html = open(os.path.join(out, "network.html")).read()
        data = json.loads(re.search(r"const D = (\{.*?\});\n", html, re.S).group(1))
        assert data["cutoffs"] == [0.3, 0.6] and data["start"] == 0 and len(data["nodes"]) == 4
        assert data["nodes"][0]["l"] == "../gator_neighborhoods_plots/window_1--gA_neighborhoods.html"
        assert data["nodes"][0]["lm"] == 1
        # no figure for C yet (-nn, or above 1,000 unique windows): linked anyway, with how to make it
        assert data["nodes"][2]["l"] == "../gator_neighborhoods_plots/window_3--gC_neighborhoods.html"
        assert data["nodes"][2]["lm"] == 0 and "--focal -w" in html and data["results"]
        assert data["meta"] == ["genus", "family"] and data["bench"][0]["best"] is True
        # colour by query: grouped by role, plus each role's combinations (only those present)
        roles = {t for n in data["nodes"] for t in n["q"].values()}
        assert set(data["qreq"]) | set(data["qopt"]) == set(data["queries"]) and ("req" not in roles or data["qreq"])
        assert 'value="qs:${role}:' in html and "function combos(" in html and "Families (click to highlight)" in html
        assert 'id="svg"' in html and "function exportSVG" in html                 # SVG export button
        assert all(f'id="{k}"' in html for k in ("nodeW", "nodeC", "repW", "repC", "edgeW", "edgeA", "edgeMode", "edgeC"))
        assert all(f'id="{k}"' in html for k in ("famExport", "famImport", "famReset")) and "function applyEdits" in html
        assert "http" not in re.sub(r"https?://graphml[^\"]*|xmlns=\"[^\"]*\"", "", html)   # works offline


def test_gator_gc_network_command_and_errors():
    from gator_gc import network_cli
    with tempfile.TemporaryDirectory() as d:
        _four(d)
        out = os.path.join(d, "net2")
        assert network_cli.main([d, "-c", "0.4", "-s", "min", "-o", out]) == 0
        assert os.path.exists(os.path.join(out, "network_0.4.graphml"))
        assert network_cli.main([d, "--truth", "family"]) == 1                    # no metadata: a clear error
        assert network_cli.main([os.path.join(d, "nothing")]) == 1
        assert network_cli.main([d, "-c", "1.5"]) == 1


def test_gator_gc_runs_the_network_stage_last():
    import types
    from gator_gc.core.config import GatorConfig
    from gator_gc.workflow import pipeline
    with tempfile.TemporaryDirectory() as d:
        _four(d)
        cfg = GatorConfig(db_dir="x", output_dir=d)
        p = types.SimpleNamespace(cfg=cfg)
        pipeline.GatorPipeline.make_network(p)
        assert os.path.exists(os.path.join(d, "gator_network", "network.html"))
        cfg2 = GatorConfig(db_dir="x", output_dir=os.path.join(d, "other"), no_network=True)
        pipeline.GatorPipeline.make_network(types.SimpleNamespace(cfg=cfg2))
        assert not os.path.exists(os.path.join(d, "other", "gator_network"))
        from gator_gc.analysis import network as wn
        keep = wn.load_results

        def no_memory(*a, **k):
            raise MemoryError
        wn.load_results = no_memory                                               # a network problem: skipped, not failed
        try:
            pipeline.GatorPipeline.make_network(types.SimpleNamespace(cfg=GatorConfig(db_dir="x", output_dir=d)))
        finally:
            wn.load_results = keep
    src = open(pipeline.__file__).read()
    assert src.index('("figures", self.make_figures)') < src.index('("network", self.make_network)')


def _block_net(sim, groups=None):
    from gator_gc.analysis.network import Network
    a, b = np.nonzero(np.triu(sim > 0, 1))
    return Network([f"window_{k + 1}--g" for k in range(len(sim))], a.astype(np.int32), b.astype(np.int32),
                   sim[a, b].astype(np.float32), sim[a, b].astype(np.float32), sim[a, b].astype(np.float32))


def test_layouts_keep_families_apart_put_related_ones_close_and_are_reproducible():
    from gator_gc.analysis.network_layout import layouts
    # four families of 4: A and B are related (0.35 across), C and D are unrelated to anything
    n = 16
    sim = np.full((n, n), 0.02)
    groups = np.repeat(np.arange(4), 4)
    for g in range(4):
        sim[g * 4:(g + 1) * 4, g * 4:(g + 1) * 4] = 0.9
    sim[0:4, 4:8] = sim[4:8, 0:4] = 0.35
    np.fill_diagonal(sim, 1)
    net = _block_net(sim, groups)
    (p1, rows1), (p2, rows2) = layouts(net, groups, 0.3), layouts(net, groups, 0.3)
    assert np.allclose(p1, p2) and np.allclose(rows1, rows2)                       # reproducible
    for p in (p1, rows1):
        c = np.array([p[groups == g].mean(axis=0) for g in range(4)])
        r = np.array([max(np.linalg.norm(p[groups == g] - c[g], axis=1).max(), 0.6) for g in range(4)])
        for x in range(4):
            for y in range(x + 1, 4):
                assert np.linalg.norm(c[x] - c[y]) >= r[x] + r[y]                 # no two families overlap
    c = np.array([p1[groups == g].mean(axis=0) for g in range(4)])
    d = lambda x, y: np.linalg.norm(c[x] - c[y])                                   # noqa: E731
    assert d(0, 1) < min(d(0, 2), d(0, 3), d(1, 2), d(1, 3))                       # related families sit together
    fast, _ = layouts(net, groups, 0.3, fast=True)                                 # spirals: also apart
    assert np.isfinite(fast).all()


def test_linkage_option_changes_the_families_and_is_shown_on_the_page():
    import re
    import shutil
    import subprocess
    from gator_gc.network_cli import main
    # A-B 0.9, B-C 0.9, A-C 0.1: single joins all three, average joins them at 0.3 (mean (0.9+0.9+0.1)/3 = 0.63),
    # complete keeps C apart at 0.3 (its pair with A is 0.1)
    s = {(x, x): 1.0 for x in (A, B, C, D)}
    for (x, y), v in {(A, B): 0.9, (B, C): 0.9, (A, C): 0.1}.items():
        s[(x, y)] = s[(y, x)] = v
    out = {}
    for method in ("average", "complete", "single"):
        with tempfile.TemporaryDirectory() as d:
            _results(d, s)
            assert main([d, "-c", "0.3", "-l", method]) == 0
            fam = open(os.path.join(d, "gator_network", "families_0.3.tsv")).read().splitlines()
            out[method] = sorted(int(r.split("\t")[2]) for r in fam[1:])
            page = open(os.path.join(d, "gator_network", "network.html")).read()
            assert f'"linkage":"{method}"' in page
            if shutil.which("node"):
                js = os.path.join(d, "p.js")
                open(js, "w").write("\n".join(re.findall(r"<script>(.*?)</script>", page, re.S)))
                assert subprocess.run(["node", "--check", js], capture_output=True).returncode == 0
    assert out["average"] == [1, 3] and out["single"] == [1, 3] and out["complete"] == [1, 1, 2]


def test_force_layout_keeps_unrelated_families_and_singletons_in_a_compact_block_beside_the_related_ones():
    from gator_gc.analysis import network_layout as L
    G = 70                                                             # 10 related families, then 60 singletons
    radius = np.r_[np.linspace(4, 1.2, 10), np.full(60, 0.6)]
    labels = np.arange(G)
    pairs = [(f, f + 1) for f in range(9)]
    net = type("N", (), {})()
    net.a = np.array([p[0] for p in pairs]); net.b = np.array([p[1] for p in pairs])
    net.sim = np.full(len(pairs), 0.4)
    net.strong = lambda c: np.arange(len(pairs))
    pos = L.arrange_force(net, labels, np.zeros((G, 2)), radius, 0.3, seed=2, iterations=100)
    core, rest = pos[:10], pos[10:]
    assert rest[:, 0].min() > (core[:, 0] + radius[:10]).max()        # the block is beside the related families
    span = lambda p: (p[:, 0].max() - p[:, 0].min()) * (p[:, 1].max() - p[:, 1].min())
    assert span(rest) < 4 * span(core)                                 # compact, not a long arc
    d = np.sqrt(((pos[:, None] - pos[None]) ** 2).sum(-1)); np.fill_diagonal(d, 1e9)
    assert (d >= radius[:, None] + radius[None] - 1e-6).all()         # nothing overlaps


def test_mibig_reference_windows_are_marked_for_their_own_shape():
    from gator_gc.analysis.network import is_mibig
    assert is_mibig("window_3--BGC0000042") and is_mibig("window_3--BGC0000042.gbk")
    assert not is_mibig("window_3--GCF_000001.1") and not is_mibig("window_3--genome_BGC1")
    with tempfile.TemporaryDirectory() as d:
        a, b = "window_1--BGC0000042", "window_2--GCF_1"
        _results(d, {(a, a): 1.0, (b, b): 1.0, (a, b): 0.8, (b, a): 0.8})
        from gator_gc.workflow.network import run_network
        run_network(d, (0.3,))
        page = open(os.path.join(d, "gator_network", "network.html")).read()
        assert 'id="refShape"' in page and '"k":1' in page
        rows = open(os.path.join(d, "gator_network", "nodes.tsv")).read().splitlines()
        assert rows[1].split("\t")[2] == "yes" and rows[2].split("\t")[2] == "no"
        cy = json.load(open(os.path.join(d, "gator_network", "network_0.3.cyjs")))
        shapes = {n["data"]["name"]: n["data"]["shape"] for n in cy["elements"]["nodes"]}
        assert shapes == {a: "TRIANGLE", b: "ELLIPSE"}


def test_benchmark_scores_equal_scikit_learn():
    import pytest
    metrics = pytest.importorskip("sklearn.metrics")
    from gator_gc.analysis.network import benchmark
    rng = np.random.default_rng(7)
    for _ in range(200):
        n = int(rng.integers(2, 60))
        pred, truth = rng.integers(0, rng.integers(1, 12), n), [f"L{x}" for x in rng.integers(0, rng.integers(1, 9), n)]
        got = benchmark(list(pred), truth)
        h, c, v = metrics.homogeneity_completeness_v_measure(truth, pred)
        for key, want in (("ARI", metrics.adjusted_rand_score(truth, pred)), ("homogeneity", h), ("completeness", c),
                          ("V_measure", v)):
            assert abs(got[key] - want) < 1e-3, (key, got[key], want)     # benchmark rounds to 4 decimals


def test_grouped_windows_are_counted_once_like_the_run():
    from gator_gc.analysis.network import load_results
    with tempfile.TemporaryDirectory() as d:
        a, b = "window_1--A", "window_2--B"
        _results(d, {(a, b): 0.5, (b, a): 0.5}, {a: ["window_3--C", "window_4--D"], b: ["window_5--E"]})
        with open(os.path.join(d, "deduplication_data", "unq_comp.tsv"), "a") as fh:   # the run's "also matched" rows
            fh.write("window_3--C\twindow_2--B\n")          # a grouped window that a later focal also matched
            fh.write("window_2--B\twindow_1--A\n")          # a unique window matched by another focal
        net = load_results(d)
        assert sorted(map(sorted, net.copies.values())) == [["window_3--C", "window_4--D"], ["window_5--E"]]
        assert net.n + sum(len(c) for c in net.copies.values()) == 5                  # 5 windows in the run, not 7


def test_family_labels_name_rules_leave_out_genes_that_do_not_count_and_mark_optional_and_mibig(tmp_path):
    import json
    import numpy as np
    from gator_gc.analysis.network import Network, _window_queries, describe
    (tmp_path / "gator_gc_settings.json").write_text(json.dumps(
        {"restricted_queries": ["Pkinase", "LANC_like"], "cds_clauses": ["cds(LANC_like and not Pkinase)"]}))
    ws = ["window_1--gA", "window_2--BGC0000535"]
    net = Network(ws, np.array([0], np.int32), np.array([1], np.int32), np.array([0.9], np.float32),
                  np.array([0.9], np.float32), np.array([0.9], np.float32))
    row = lambda q, t, locus, s: {"query_protein": q, "query_type": t, "locus": locus, "start_position": s,
                                  "end_position": s + 900}
    per = {w: [row("p450", "req", "l1", 0), row("LANC_like", "req", "l2", 2000), row("Pkinase", "req", "l3", 4000),
               row("LANC_like", "req", "l4", 6000), row("Pkinase", "req", "l4", 6000), row("kr", "opt", "l5", 8000)]
           for w in ws}
    _window_queries(net, per, str(tmp_path))
    assert net.queries[ws[0]] == {"p450": "req", "LANC_like": "req", "kr": "opt"}     # lone/fused kinase do not count
    net.rules = {w: {"lanthipeptide-class-i"} for w in ws}
    net.rule_profiles = {"lanthipeptide-class-i": {"LANC_like", "Lant_dehydr_N"}}
    (f,) = describe(net, np.array([0, 0]))
    assert f.label == "F1: @lanthipeptide-class-i + p450 (kr) · BGC0000535"
    assert [k for _, k in f.parts] == ["fam", "req", "opt", "mibig"]

    # a family of class I and class II windows: neither @rule is in every window, so both show with their share
    net.rules = {ws[0]: {"lanthipeptide-class-i"}, ws[1]: {"lanthipeptide-class-ii"}}
    net.rule_profiles["lanthipeptide-class-ii"] = {"LANC_like"}
    (f,) = describe(net, np.array([0, 0]))
    assert f.label == "F1: @lanthipeptide-class-i 50% / @lanthipeptide-class-ii 50% + p450 (kr) · BGC0000535", f.label


def test_plain_rule_family_labels_keep_the_cds_parts(tmp_path):
    import json
    import numpy as np
    from gator_gc.analysis.network import Network, _window_queries, describe
    (tmp_path / "gator_gc_settings.json").write_text(json.dumps(
        {"restricted_queries": ["a", "b", "DUF4135", "LANC_like"], "cds_clauses": ["cds(a xor b)", "cds(DUF4135 and LANC_like)"]}))
    ws = ["window_1--gA", "window_2--gB"]
    net = Network(ws, np.array([0], np.int32), np.array([1], np.int32), np.array([0.9], np.float32),
                  np.array([0.9], np.float32), np.array([0.9], np.float32))
    row = lambda q, locus: {"query_protein": q, "query_type": "req", "locus": locus, "start_position": 0, "end_position": 9}
    per = {ws[0]: [row("p450", "l1"), row("a", "l2"), row("DUF4135", "l3"), row("LANC_like", "l3")],
           ws[1]: [row("p450", "l1"), row("b", "l2"), row("DUF4135", "l3"), row("LANC_like", "l3")]}
    _window_queries(net, per, str(tmp_path))
    (f,) = describe(net, np.array([0, 0]))
    assert f.label == "F1: cds(DUF4135 and LANC_like) + cds(a xor b) + p450"    # a in one window, b in the other


def test_cytoscape_files_written_in_blocks_match_one_dump(monkeypatch):
    """The .cyjs and GraphML files are streamed block by block: the same text as building them whole."""
    import json
    import tempfile
    import xml.etree.ElementTree as ET
    import numpy as np
    from gator_gc.analysis.network import Network, describe
    from gator_gc.output import network_files as nf
    from gator_gc.output.network_html import family_colors
    n = 5
    a, b = np.array([0, 0, 1, 2, 3], np.int32), np.array([1, 2, 2, 3, 4], np.int32)
    sim = np.array([0.9, 0.8, 0.7, 0.6, 0.95], np.float32)
    net = Network([f"window_{i}--G{i}" for i in range(n)], a, b, sim, sim, sim)
    lab = np.array([0, 0, 0, 1, 1])
    fams = describe(net, lab)
    col, pos = family_colors(fams), np.arange(2 * n, dtype=float).reshape(n, 2)
    with tempfile.TemporaryDirectory() as d:
        texts = []
        for block in (2, 10 ** 6):
            monkeypatch.setattr(nf, "BLOCK", block)
            nf.write_cyjs(net, 0.5, lab, fams, col, pos, [], os.path.join(d, "n.cyjs"))
            nf.write_graphml(net, 0.5, lab, fams, col, pos, [], os.path.join(d, "n.graphml"))
            texts.append((open(os.path.join(d, "n.cyjs")).read(), open(os.path.join(d, "n.graphml")).read()))
        assert texts[0] == texts[1]
        doc = json.loads(texts[0][0])
        assert texts[0][0] == json.dumps(doc, separators=(",", ":"))
        assert [e["data"]["id"] for e in doc["elements"]["edges"]] == [f"e{k}" for k in range(5)]
        assert len(ET.fromstring(texts[0][1]).findall(".//{http://graphml.graphdrawing.org/xmlns}edge")) == 5


def _metadata_page(tmp_path, double_extension=True):
    """A small page whose first node stands for three more genomes, two of them a genus the representative is not."""
    from gator_gc.analysis.network import Network, describe, load_metadata
    from gator_gc.output.network_html import family_colors, write_html
    n = 6
    sim = np.full(5, 0.9, np.float32)
    net = Network([f"window_{i}--G{i}" for i in range(n)], np.array([0, 0, 1, 3, 4], np.int32),
                  np.array([1, 2, 2, 4, 5], np.int32), sim, sim, sim)
    net.copies = {"window_0--G0": ["window_0--G100", "window_0--G101", "window_0--G102"]}
    labels = np.array([0, 0, 0, 1, 1, 1])
    ext = ".gbff.xz" if double_extension else ""
    table = tmp_path / "meta.tsv"
    table.write_text("genome\tgenus\n" + "".join(
        f"{g}{ext}\t{v}\n" for g, v in [("G0", "Enterococcus"), ("G1", "Enterococcus"), ("G2", "Enterococcus"),
                                        ("G3", "Streptococcus"), ("G4", "Streptococcus"), ("G100", "Enterococcus"),
                                        ("G101", "Listeria"), ("G102", "Listeria")]))
    cols = load_metadata(net, str(table))
    fams = describe(net, labels)
    page = tmp_path / "net.html"
    write_html(net, [0.5], {0.5: labels}, {0.5: fams}, {0.5: family_colors(fams)},
               np.arange(2 * n, dtype=float).reshape(n, 2), cols, str(page), "test: run1")
    return net, page.read_text()


def test_grouped_windows_are_counted_with_their_own_metadata_row(tmp_path):
    """The windows grouped under a node are other genomes: each is counted with its own row, not the representative's
    (here two Listeria under an Enterococcus node), and a name is matched through both of its extensions."""
    net, html = _metadata_page(tmp_path)
    assert len(net.meta_all) == 8                                   # every window matched, .gbff.xz stripped whole
    data = json.loads(re.search(r"const D = (\{.*\});\n", html).group(1))
    assert data["nodes"][0]["mc"]["genus"] == {"Enterococcus": 2, "Listeria": 2}
    assert data["nodes"][0]["m"]["genus"] == "Enterococcus" and data["nodes"][0]["c"] == 4
    assert all(not n["mc"] for n in data["nodes"][1:])              # nodes that stand for themselves carry no counts
    assert len(net.meta_all) == 8 and len(_metadata_page(tmp_path, False)[0].meta_all) == 8


def test_the_page_s_own_javascript_counts_the_metadata_values(tmp_path):
    """Runs the shipped page script in node: its syntax, and the numbers the legend shows on both counting bases."""
    import shutil
    import subprocess
    if not shutil.which("node"):
        import pytest
        pytest.skip("node is not installed")
    _, html = _metadata_page(tmp_path)
    (tmp_path / "page.mjs").write_text(re.search(r"<script(?: [^>]*)?>(.*?)</script>", html, re.S).group(1))
    subprocess.run(["node", "--check", str(tmp_path / "page.mjs")], check=True, capture_output=True)
    harness = r"""
import fs from "fs";
const html = fs.readFileSync(process.argv[2], "utf8");
const D = JSON.parse(html.match(/const D = (\{.*?\});\n/s)[1]);
function grab(sig) {                                   // the shipped function, brace-matched out of the page
  const i = html.indexOf(sig);
  if (sig.startsWith("const")) return html.slice(i, html.indexOf("\n", i));
  let d = 0;
  for (let k = html.indexOf("{", i); k < html.length; k++) {
    if (html[k] === "{") d++; else if (html[k] === "}" && --d === 0) return html.slice(i, k + 1);
  }
}
const src = ["const mkey", "const num", "const pct", "function mcount", "function tally", "function scope",
             "function metaLegend"].map(grab).join("\n");
const N = D.nodes, ALL = N.map((_, i) => i);
const ctx = {N, ALL, metaCol: {}, catMap: {}, esc: String, hex6: c => c, fam: i => N[i].f[0],
             famInfo: k => ({label: "F" + (k + 1)})};
const build = (metaBasis, selFam) => new Function(...Object.keys(ctx), "metaBasis", "selFam", "found",
  src + "; return {tally, metaLegend};")(...Object.values(ctx), metaBasis, selFam, new Set());
const out = {};
["unique", "all"].forEach(b => {
  const t = build(b, null).tally("genus", ALL), k = b === "all" ? "a" : "u";
  out[b] = Object.fromEntries(Object.entries(t.t).map(([v, c]) => [v, c[k]]));
  out[b + "_with_value"] = b === "all" ? t.aVal : t.uVal;
  out[b + "_total"] = b === "all" ? t.aTot : t.uTot;
});
out.family = build("unique", 0).metaLegend("genus").replace(/<[^>]*>/g, " ").replace(/\s+/g, " ").trim();
console.log(JSON.stringify(out));
"""
    (tmp_path / "harness.mjs").write_text(harness)
    page = tmp_path / "page.html"
    page.write_text(html)
    got = json.loads(subprocess.run(["node", str(tmp_path / "harness.mjs"), str(page)],
                                    check=True, capture_output=True, text=True).stdout)
    assert got["unique"] == {"Enterococcus": 3, "Listeria": 0, "Streptococcus": 2}   # one node per unique window
    assert got["unique_with_value"] == 5 and got["unique_total"] == 6                # the sixth has no row
    assert got["all"] == {"Enterococcus": 4, "Listeria": 2, "Streptococcus": 2}      # the grouped genomes, each its own
    assert got["all_with_value"] == 8 and got["all_total"] == 9
    assert got["family"] == "genus F1 · 3 unique windows 100% Enterococcus 3/3 · 60% overall"   # scope, share, baseline
