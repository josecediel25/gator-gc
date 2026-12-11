"""Conservation and neighborhood figures."""
import os
import sys
import tempfile
from gator_gc.core.config import GatorConfig
from helpers import _strict_pygenomeviz_stub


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
            # the same figure from the on-disk link store, keyed by window file name as the deduplication writes it:
            # its links must still land on the tracks (named without the extension)
            from gator_gc.data.linkstore import LinkWriter
            w = LinkWriter(os.path.join(d, "links.sqlite"))
            w.add({wa.name: {wb.name: [hom]}}, {"l1": {"l4"}})
            n_links = sum(c[0] == "link" for c in calls)
            fm = plotting.FigureMaker(cfg, ws, {wa.name: {"l1": 1.0}}, links=w.close(), ranked={wa.name: [wa.name, wb.name]})
            fm.render_all({wa.name}, heatmap=False, conservation=False, neighborhoods=True)
            new_links = [c for c in calls if c[0] == "link"][n_links:]
            assert [(a[0], b[0]) for _, a, b in new_links] == [(wa.track_name, wb.track_name)]
        kinds = [c[0] for c in calls]
        assert "link" in kinds and "colorbar" in kinds and "sublabel" in kinds and kinds.count("scale_bar") == 3       # conservation + two neighborhood figures
        assert plotting.FigureMaker._blend("#008423", 0) == "#ffffff" and plotting.FigureMaker._blend("#008423", 1) == "#008423"
        html = os.path.join(tempfile.mkdtemp(), "f.html"); open(html, "w").write("<html><head></head><body></body></html>")
        plotting.FigureMaker._widen_tooltips(html); plotting.FigureMaker._widen_tooltips(html)
        text = open(html).read(); assert text.count("gator-tooltip-fix") == 1 and "max-width:none" in text and text.index("</style>") < text.index("</head>")
        FM = plotting.FigureMaker
        gv_calls_ok = not any(c[0] == "feature" and c[1] in (" ", "  ") for c in calls)      # spacer tracks stay empty
        inches = lambda w, n: FM._bar_ratio(w, n, 0.5) * FM._figure_inches(n, 0.5)                # bar height in inches
        assert inches(1, 3) >= 1.4 and inches(5, 5) >= 1.4                         # readable, as in GATOR-GC 1.x
        assert inches(5, 5) < inches(20, 20) <= 3.01                               # a little taller with many windows
        assert all(FM._bar_ratio(w, n, 0.5) <= 0.9 for w, n in ((1, 1), (2, 2), (1, 3), (50, 50)))   # never cut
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
        assert len([c for c in feats if c[1] == wa.track_name]) == 3 * 3            # one feature per gene (3 genes, 3 figures): no white duplicates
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
            fm.render_all({wins[0].name}, heatmap=False, conservation=False, neighborhoods=True)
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


def test_neighborhood_figures_are_skipped_above_the_limit(monkeypatch, caplog):
    import logging
    import types
    import gator_gc.workflow.pipeline as pl
    from gator_gc.output.tables import TableWriter
    monkeypatch.setattr(pl, "NEIGHBORHOOD_MAX", 2)
    with tempfile.TemporaryDirectory() as d:
        cfg = GatorConfig(db_dir=d, output_dir=d, threads=1)
        class W: info = {n: 1 for n in ("A.win", "B.win", "C.win")}
        class D: unique_windows = {"A.win", "B.win", "C.win"}; conservation = links = hits = None
        p = pl.GatorPipeline.__new__(pl.GatorPipeline)
        p.cfg, p.windows, p.dedup, p.tables, p.final_windows = cfg, W, D, TableWriter(cfg), [1, 2, 3]
        p.db = type("X", (), {"path": ""})()
        got = {}
        class FM:
            def __init__(s, cfg, w, c, l, h, ranked, scores, db_path=None): got["ranked"] = ranked
            def render_all(s, *a, **k): got.update(k)
        fake = types.ModuleType("gator_gc.output.plotting"); fake.FigureMaker = FM
        monkeypatch.setitem(sys.modules, "gator_gc.output.plotting", fake)
        with caplog.at_level(logging.INFO, logger="gator_gc"):
            p.make_figures()                         # no concatenated_gfs.csv needed: the scores are not read
        assert got["neighborhoods"] is False and got["ranked"] is None and got["heatmap"] is True
        assert "gator-gc-neighborhoods" in caplog.text and "--focal" in caplog.text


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


def test_html_figures_do_not_show_the_segment_field():
    import types
    sys.modules.setdefault("pygenomeviz", types.SimpleNamespace(GenomeViz=object))
    from gator_gc.output.plotting import FigureMaker
    page = """<html><head></head><body><script>
function convertFeatureJsonToHtmlTable(featureJson) {
  let tableLines = [
      `<table>`,
      `<tr><td><b>segment </b></td><td>${segment}</td></tr>`,
      `<tr><td><b>location </b></td><td>${location}</td></tr>`,
  ]
}
function convertLinkJsonToHtmlTable(linkJson) {
  return [
    `<tr><td><b>track </b></td><td>${linkJson.track1}</td><td>${linkJson.track2}</td></tr>`,
    `<tr><td><b>segment </b></td><td>${linkJson.segment1}</td><td>${linkJson.segment2}</td></tr>`,
  ]
}
const targetFieldList = ["track", "segment", "type", "gene", "product"]
const cols = [
      {
        title: "segment",
        field: "segment",
        headerSort: false,
      },
]
</script></body></html>"""
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "f.html")
        open(path, "w").write(page)
        FigureMaker._widen_tooltips(path)
        FigureMaker._widen_tooltips(path)                                       # (twice: nothing changes the second time)
        html = open(path).read()
    assert "<b>segment </b>" not in html and "<b>location </b>" in html and "<b>track </b>" in html
    assert 'targetFieldList = ["track", "type", "gene", "product"]' in html
    assert html.count('field: "segment", visible: false,') == 1


def test_tooltips_and_features_table_show_query_role_and_hit_statistics():
    import types
    sys.modules.setdefault("pygenomeviz", types.SimpleNamespace(GenomeViz=object))
    from gator_gc.core.config import GatorConfig
    from gator_gc.core.models import CDSMeta
    from gator_gc.output.plotting import FigureMaker
    with tempfile.TemporaryDirectory() as d:
        cfg = GatorConfig(db_dir="x", output_dir=d)
        os.makedirs(os.path.dirname(cfg.hits_tsv))
        with open(cfg.hits_tsv, "w") as fh:
            fh.write("query_protein\tquery_type\tis_nrps\tis_pks\tstart_position\tend_position\tlocus\tgenome_contig_id\t"
                     "identity_pct\tquery_cover_pct\tevalue\twindow\n")
            fh.write("pigC\treq\tFalse\tFalse\t1\t9\tL1|_|g.gbk\tg.gbk|-|c\t55.2\t98.6\t1e-30\t1\n")
            fh.write("pigX\treq\tFalse\tFalse\t1\t9\tL1|_|g.gbk\tg.gbk|-|c\t40.0\t70.0\t1e-05\t1\n")      # weaker second query
            fh.write("PF00109\topt\tFalse\tFalse\t1\t9\tL2|_|g.gbk\tg.gbk|-|c\tNA\t80.0\t2e-12\t1\n")   # an HMM hit
            fh.write("DUF4135\treq\tFalse\tFalse\t1\t9\tL4|_|g.gbk\tg.gbk|-|c\tNA\t99.73\t1.26e-53\t1\n")  # cds(DUF4135
            fh.write("LANC_like\treq\tFalse\tFalse\t1\t9\tL4|_|g.gbk\tg.gbk|-|c\tNA\t95.1\t3.4e-40\t1\n")   # and LANC_like)
        win = types.SimpleNamespace(cds=[types.SimpleNamespace(locus=f"L{k}|_|g.gbk") for k in range(1, 5)])
        fm = FigureMaker(cfg, types.SimpleNamespace(info={"w": win}), {"w": {"L1|_|g.gbk": 0.5}})
        cds = lambda locus, q, hit, nrps=False, edge=False: CDSMeta(1, 9, 1, locus, "p", q, nrps, False, hit, edge)
        t1 = fm._tooltip(cds("L1|_|g.gbk", "req", "pigC"))
        assert t1 == {"Role": "required", "Query": "pigC, pigX", "Identity (%)": "55.2; 40.0", "Query cover (%)": "98.6; 70.0",
                      "E-value": "1e-30; 1e-05", "Conservation": "50% (by query hit)"}           # every query, in Query's order
        t2 = fm._tooltip(cds("L2|_|g.gbk", "opt", "PF00109", nrps=True))
        assert t2["Role"] == "optional" and t2["Identity (%)"] == "-" and t2["Query cover (%)"] == "80.0" and t2["NRPS/PKS"] == "NRPS"
        t4 = fm._tooltip(cds("L4|_|g.gbk", "req", "DUF4135"))                    # two HMM profiles on one gene
        assert (t4["Query"], t4["Identity (%)"], t4["Query cover (%)"], t4["E-value"]) == \
            ("DUF4135, LANC_like", "-; -", "99.73; 95.1", "1.26e-53; 3.4e-40")
        t3 = fm._tooltip(cds("L3|_|g.gbk", None, None, edge=True))
        assert t3["Role"] == "neighbor" and "Query" not in t3 and t3["Contig edge"].startswith("yes")
        # which hits make a gene part of the cluster (GeneRoles): not() names never, cds() names only in a passing gene
        from gator_gc.search.rules import GeneRoles
        fm.roles = GeneRoles(["Pkinase", "YcaO", "a", "b", "LANC_like", "DUF4135"],
                             ["cds(LANC_like and not Pkinase)", "cds(a xor b)", "cds(DUF4135 or LANC_like)"])
        lone = fm._tooltip(cds("L3|_|g.gbk", "req", "Pkinase"))
        assert lone["Role"] == "neighbor" and lone["Rule part"] == "only not Pkinase (must be absent)"
        assert fm._role(cds("L3|_|g.gbk", "req", "Pkinase, YcaO")) == "not"
        assert fm._role(cds("L4|_|g.gbk", "req", "DUF4135, LANC_like")) == "req"
        assert fm._clause(cds("L4|_|g.gbk", "req", "DUF4135, LANC_like")) == \
            "cds(LANC_like and not Pkinase); cds(DUF4135 or LANC_like)"
        fused = cds("L4|_|g.gbk", "req", "LANC_like, Pkinase")              # passes only cds(DUF4135 or LANC_like)
        assert fm._role(fused) == "req" and fm._clause(fused) == "cds(DUF4135 or LANC_like)"
        assert fm._tooltip(cds("L4|_|g.gbk", "req", "DUF4135"))["Rule part"] == "cds(DUF4135 or LANC_like)"
        only_a = cds("L1|_|g.gbk", "req", "a")
        assert fm._label_for(only_a).startswith("[req:cds(a xor b)]")        # the part it meets (hits in the table)
        assert fm._label_for(cds("L1|_|g.gbk", "req", "x")).startswith("[req:x]")   # no cds() part: its hit
        # parts of @rules are shown only where that @rule holds in the window; the table lists every part met
        fm._parts = {"cds(LANC_like and not Pkinase)": {"lanthipeptide-class-i"},
                     "cds(DUF4135 or LANC_like)": {"lanthipeptide-class-ii"}}
        fm._subs, fm._holding = {}, {"lanthipeptide-class-ii"}
        lanm = cds("L4|_|g.gbk", "req", "DUF4135, LANC_like")
        assert fm._label_for(lanm).startswith("[req:cds(DUF4135 or LANC_like)]")
        assert fm._tooltip(lanm)["Rule part"] == "cds(LANC_like and not Pkinase); cds(DUF4135 or LANC_like)"
        # a gene hit only by a name of an @rule that does not hold around it (APH of class-v beside class-ii): neighbour
        from gator_gc.search.rules import Rule as _R
        fm._subs = {"lanthipeptide-class-ii": ("SUB", "lanthipeptide-class-ii", 20_000,
                                               _R.parse("cds(LANC_like and DUF4135)").node),
                    "lanthipeptide-class-v": ("SUB", "lanthipeptide-class-v", 20_000, _R.parse("APH and HopA1").node)}
        fm._sub_only = frozenset({"LANC_like", "DUF4135", "APH", "HopA1"})
        fm.roles = GeneRoles([], [])
        aph = CDSMeta(10_000, 11_000, 1, "L7|_|g.gbk", "p", "req", False, False, "APH", False)
        lan = CDSMeta(30_000, 31_000, 1, "L8|_|g.gbk", "p", "req", False, False, "DUF4135, LANC_like", False)
        fm._outside = fm._outside_subrules([aph, lan])
        assert fm._outside == {"L7|_|g.gbk"} and fm._role(aph) == "not" and fm._role(lan) == "req"
        assert fm._why_not(aph) == "APH: no @rule using it holds around this gene"
        hop = CDSMeta(12_000, 13_000, 1, "L9|_|g.gbk", "p", "req", False, False, "HopA1", False)
        fm._outside = fm._outside_subrules([aph, hop, lan])                 # with HopA1 nearby class-v holds: APH counts
        assert fm._outside == set() and fm._role(aph) == "req"
        fm._outside, fm._sub_only = set(), frozenset()
        fm.roles = GeneRoles(["Pkinase", "YcaO", "a", "b", "LANC_like", "DUF4135"],
                             ["cds(LANC_like and not Pkinase)", "cds(a xor b)", "cds(DUF4135 or LANC_like)"])
        fm._parts = {}
        both = cds("L1|_|g.gbk", "req", "a, b")                              # fails cds(a xor b): a neighbour
        tip = fm._tooltip(both)
        assert fm._role(both) == "not" and tip["Role"] == "neighbor" and tip["Rule part"] == "fails cds(a xor b)"
        # an optional query (-ro) on a gene: optional, also when its rule hits fail
        fm.hit_stats["L5|_|g.gbk"] = [{"query_protein": "a", "query_type": "req"}, {"query_protein": "b", "query_type": "req"},
                                      {"query_protein": "kr", "query_type": "opt"}]
        opt = cds("L5|_|g.gbk", "req", "a, b, kr")
        assert fm._role(opt) == "opt" and fm._label_for(opt).startswith("[opt:kr]")
        fm.hit_stats["L6|_|g.gbk"] = [{"query_protein": "a", "query_type": "req"}, {"query_protein": "kr", "query_type": "opt"}]
        assert fm._role(cds("L6|_|g.gbk", "opt", "a, kr")) == "req"                  # a passing rule hit wins
        page = os.path.join(d, "f.html")
        open(page, "w").write("<html><head></head><body></body></html>")
        FigureMaker._widen_tooltips(page, None, {"window_1--A": "GFS 0.72"}, "conservation (weighted) %")
        FigureMaker._widen_tooltips(page, None, {"window_1--A": "GFS 0.72"}, "conservation (weighted) %")
        html = open(page).read()
    assert html.count('id="gator-table"') == 1 and html.count("gator-tooltip-fix") == 1
    assert '"window_1--A": "GFS 0.72"' in html and '"conservation (weighted) %"' in html
    for field in ('"Query"', '"Role"', '"Rule part"', '"Identity (%)"', '"E-value"', '"NRPS/PKS"', '"Contig edge"'):
        assert field in html
    assert '["gene","type","pseudo","segment"]' in html                                  # hidden columns


def test_query_gene_labels_survive_pygenomeviz_hypothetical_filter():
    """pygenomeviz drops labels containing 'hypothetical'; a query gene's label must keep its text but not match."""
    from gator_gc.output.plotting import FigureMaker
    from gator_gc.core.models import CDSMeta
    for product in ("hypothetical protein", "Conserved Hypothetical protein"):
        label = FigureMaker._label(CDSMeta(0, 9, 1, "t1", product, "req", False, False, "PTPS", False))
        assert "hypothetical" not in label.lower() and label.replace("​", "") == f"[req:PTPS] {product}"


def test_hit_stats_keep_only_window_genes_and_the_four_columns(tmp_path):
    import sys
    sys.path.insert(0, os.path.dirname(__file__))
    from helpers import _strict_pygenomeviz_stub
    sys.modules.setdefault("pygenomeviz", _strict_pygenomeviz_stub()[0])
    from gator_gc.output.plotting import FigureMaker
    p = tmp_path / "gator_hits.tsv"
    p.write_text("genome\tlocus\tquery_protein\tidentity_pct\tquery_cover_pct\tevalue\twindow\n"
                 "g\tA\tq1\t50\t90\t1e-10\t1\ng\tB\tq1\t40\t80\t1e-5\tNA\ng\tA\tq2\tNA\tNA\t1e-20\t1\n")
    got = FigureMaker._read_hit_stats(str(p), {"A"})
    assert list(got) == ["A"] and [r["query_protein"] for r in got["A"]] == ["q1", "q2"]
    assert set(got["A"][0]) == {"query_protein", "identity_pct", "query_cover_pct", "evalue"}


def test_neighborhood_figures_get_the_windows_shown_menu_and_custom_figures_open_on_all(tmp_path):
    import re
    import shutil
    import subprocess
    import sys
    sys.path.insert(0, os.path.dirname(__file__))
    from helpers import _strict_pygenomeviz_stub
    sys.modules.setdefault("pygenomeviz", _strict_pygenomeviz_stub()[0])
    from gator_gc.output.plotting import FigureMaker
    page = "<html><head></head><body><script>var FEATURES_JSON = {};</script></body></html>"
    for shown, want in ((FigureMaker.SHOWN_NEIGHBORS, "var SHOWN = 5;"), (0, "var SHOWN = 0;")):
        p = tmp_path / f"f{shown}.html"
        p.write_text(page)
        FigureMaker._widen_tooltips(str(p), None, {}, "conservation", shown)
        FigureMaker._widen_tooltips(str(p), None, {}, "conservation", shown)       # safe to run again: added once
        html = p.read_text()
        assert html.count('id="gator-tracks"') == 1 and want in html
    q = tmp_path / "cons.html"                                                     # conservation figures: no menu
    q.write_text(page)
    FigureMaker._widen_tooltips(str(q), None, {}, "conservation")
    assert "gator-tracks" not in q.read_text()
    if shutil.which("node"):                                                       # the script parses
        js = re.search(r'<script id="gator-tracks">(.*?)</script>', html, re.S).group(1)
        (tmp_path / "t.js").write_text(js)
        assert subprocess.run(["node", "--check", str(tmp_path / "t.js")], capture_output=True).returncode == 0


def test_figure_progress_counts_tracks_biggest_first(monkeypatch):
    """Figures are drawn biggest first; the progress bar counts tracks, so the big figures at the start do not make
    the ETA too long."""
    import importlib
    import types
    monkeypatch.setitem(sys.modules, "pygenomeviz", _strict_pygenomeviz_stub()[0])
    monkeypatch.delitem(sys.modules, "gator_gc.output.plotting", raising=False)
    plotting = importlib.import_module("gator_gc.output.plotting")
    done, bars = [], []

    class Bar:
        def __init__(self, label, total, unit): bars.append([total, unit, 0])
        def __enter__(self): return self
        def __exit__(self, *a): pass
        def update(self, n=1): bars[-1][2] += n
    monkeypatch.setattr(plotting, "Progress", Bar)
    monkeypatch.setattr(plotting, "_render_worker", done.append)
    fm = plotting.FigureMaker.__new__(plotting.FigureMaker)
    fm.cfg = types.SimpleNamespace(threads=1, max_neighbors=3)
    fm.ranked = {"a": ["a", "b"], "b": ["b", "a", "c", "d", "e"]}
    fm._run_tasks([("cons", "a"), ("neigh", "a"), ("neigh", "b"), ("heat", "")])
    assert done == [("heat", ""), ("neigh", "b"), ("neigh", "a"), ("cons", "a")]
    assert bars == [[1 + 4 + 2 + 1, "tracks", 8]]                     # heatmap 1, focal + 3 neighbours, 2, 1
