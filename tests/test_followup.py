"""Follow-up commands on a finished run: windows rebuilt from the results folder, gator-gc-genbanks and
gator-gc-neighborhoods (custom order)."""
import importlib
import os
import sys
import tempfile
import types

sys.path.insert(0, os.path.dirname(__file__))
from helpers import _RecordingWriter, _strict_pygenomeviz_stub      # noqa: E402

from gator_gc.core.config import GatorConfig                         # noqa: E402
from gator_gc.core.models import Hit                                 # noqa: E402
from gator_gc.data.fileio import FastaDBWriter                       # noqa: E402


def _finished_run(d):
    """A small finished run: 4 genomes, one window each (query 'qA' on the first gene), windows 1 and 2 identical."""
    import gator_gc.analysis.windows as W
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.data.indexing import iter_genbank_records
    from gator_gc.output.tables import TableWriter
    from gator_gc.workflow.pipeline import write_settings
    w = GatorDB(os.path.join(d, "db", "x.gatordb"), create=True) if os.makedirs(os.path.join(d, "db")) is None else None
    hits = []
    for i in range(4):
        path = os.path.join(d, f"G{i}.gbff")
        open(path, "w").write(f"LOCUS       c{i}  9000 bp\nORIGIN\n{'a' * 50}\n//\n")
        (off, n, _), = list(iter_genbank_records(path))
        gid = w.add_genome(f"G{i}.gbff", path, os.path.getsize(path))
        cid = w.add_contig(gid, f"c{i}", 9000, off, n)
        w.add_cds(cid, [(1000, 1300, 1, f"t{i}a", "synthase", "MKKLLVAAG"),
                        (1400, 1700, -1, f"t{i}b", "hypothetical protein", "MSSSNNNQQ" if i < 2 else f"MRRWW{i}"),
                        (1800, 2100, 1, f"t{i}c", "kinase", "MAAAAPPPP")])
        hits.append([Hit("qA", "req", False, False, 1000, 1300, f"t{i}a|_|G{i}.gbff", f"G{i}.gbff|-|c{i}", 55.0, 90.0, 1e-30)])
    w.finalize()
    db = GatorDB(os.path.join(d, "db", "x.gatordb"))
    open(os.path.join(d, "db", "x.dmnd"), "w").write("")
    out = os.path.join(d, "out")
    os.makedirs(out)
    cfg = GatorConfig(db_dir=os.path.join(d, "db"), output_dir=out, threads=1, window_extension_kb=1)
    req = {h[0].genome_contig_id: h for h in hits}
    writer = FastaDBWriter(os.path.join(d, "p.faa"))
    ws = W.WindowBuilder(cfg, db, req, {}, writer).build(hits)
    writer.close()
    tables = TableWriter(cfg)
    tables.write_hits([h for lst in hits for h in lst], ws.locus_to_window)
    tables.write_windows(ws)
    write_settings(cfg, {"window_protein_residues": writer.residues})
    os.makedirs(cfg.dedup_dir)
    names = sorted(n[:-5] for n in ws.info)
    with open(cfg.unq_comp_tsv, "w") as fh:                           # window 2 is a copy of window 1
        fh.write(f"{names[0]}\t{names[0]}\n{names[1]}\t{names[0]}\n{names[2]}\t{names[2]}\n{names[3]}\t{names[3]}\n")
    return cfg, db, ws


def _cds(ws):
    return {n: [(c.start, c.end, c.strand, c.locus, c.product, c.gator_query, c.gator_hit, c.cds_id) for c in i.cds]
            for n, i in ws.info.items()}


def test_windows_rebuilt_from_a_finished_run_are_the_ones_the_run_built():
    from gator_gc.workflow.from_results import FinishedRun
    with tempfile.TemporaryDirectory() as d:
        cfg, db, ws = _finished_run(d)
        run = FinishedRun(cfg.output_dir)
        again, _ = run.rebuild(run.all())
        assert _cds(again) == _cds(ws) and again.where == ws.where
        assert run.unique() == ["window_1--G0", "window_3--G2", "window_4--G3"]
        assert run.resolve(["3", "window_1", "window_4--G3.gbff"]) == ["window_3--G2", "window_1--G0", "window_4--G3"]
        assert run.window_protein_residues == sum(len(s) for s in ("MKKLLVAAG", "MSSSNNNQQ", "MAAAAPPPP")) * 2 + \
            sum(len(s) for s in ("MKKLLVAAG", "MRRWW2", "MAAAAPPPP", "MKKLLVAAG", "MRRWW3", "MAAAAPPPP"))


def test_gator_gc_genbanks_writes_unique_all_or_chosen_windows():
    import gator_gc.analysis.windows as W
    from gator_gc import genbanks_cli
    saved_bio, real = sys.modules.get("Bio"), W.GenbankWindowWriter
    stub = types.ModuleType("Bio"); stub.SeqIO = types.ModuleType("Bio.SeqIO")
    sys.modules["Bio"], W.GenbankWindowWriter = stub, _RecordingWriter
    try:
        with tempfile.TemporaryDirectory() as d:
            cfg, db, ws = _finished_run(d)
            gb = lambda: sorted(f for f in os.listdir(cfg.genbanks_dir) if f.startswith("window_"))   # noqa: E731
            assert gb() == []                                                       # the run wrote none (default)
            assert genbanks_cli.main([cfg.output_dir, "unique"]) == 0
            assert gb() == ["window_1--G0.gbff", "window_3--G2.gbff", "window_4--G3.gbff"]
            assert genbanks_cli.main([cfg.output_dir, "all"]) == 0
            assert gb() == [f"window_{n}--G{n - 1}.gbff" for n in range(1, 5)]
            assert genbanks_cli.main([cfg.output_dir, "unique"]) == 0               # switching back removes the others
            assert len(gb()) == 3
            assert genbanks_cli.main([cfg.output_dir, "-w", "2"]) == 0 and "window_2--G1.gbff" in gb()
            assert genbanks_cli.main([os.path.join(d, "nope"), "all"]) == 1             # not a results folder: clear error
    finally:
        W.GenbankWindowWriter = real
        if saved_bio is None:
            sys.modules.pop("Bio", None)
        else:
            sys.modules["Bio"] = saved_bio


def test_gator_gc_neighborhoods_draws_the_windows_in_the_given_order_with_links():
    import gator_gc.search.tools as tools
    stub, calls = _strict_pygenomeviz_stub()
    saved = {k: sys.modules.get(k) for k in ("pygenomeviz", "gator_gc.output.plotting")}
    sys.modules["pygenomeviz"] = stub
    sys.modules.pop("gator_gc.output.plotting", None)
    blast = []

    class FakeDiamond:                                       # links: identical sequences
        def __init__(self, *a, **k): pass
        def makedb(self, fasta, db):
            open(db, "w").write(open(fasta).read()); return db
        def blastp(self, query, db, out, qc, idt, columns=None, dbsize=None, **k):
            blast.append(dbsize)
            recs = []
            lines = open(query).read().split("\n")
            for h, s in zip(lines[0::2], lines[1::2]):
                if h.startswith(">"):
                    recs.append((h[1:], s))
            with open(out, "w") as fh:
                for qh, qs in recs:
                    for sh, ss in recs:
                        if qs == ss:
                            fh.write("\t".join([qh, sh, "1", str(len(qs)), "1", str(len(ss)), "50.0", "100.0"]) + "\n")
    real = tools.Diamond
    tools.Diamond = FakeDiamond
    try:
        importlib.import_module("gator_gc.output.plotting")
        from gator_gc.neighborhoods_cli import make_figure
        from gator_gc.output.plotting import FigureMaker
        order = []
        real_save = FigureMaker._save_html
        FigureMaker._save_html = lambda self, gv, path, *a, **k: (order.extend(gv.tracks), real_save(self, gv, path, *a, **k))
        try:
            with tempfile.TemporaryDirectory() as d:
                cfg, db, ws = _finished_run(d)
                path = make_figure(cfg.output_dir, ["3", "window_1", "4"], name="fig2")
                assert path == os.path.join(cfg.output_dir, "gator_neighborhoods_custom", "fig2.html") and os.path.exists(path)
                assert [t.split("--")[0] for t in order] == ["window_3", "window_1", "window_4"]      # the order given
                assert any(c[0] == "link" for c in calls)                                     # links between neighbours
                assert blast and blast[0] == FinishedRunResidues(cfg)                         # E-values as in the run
                assert os.listdir(os.path.join(cfg.output_dir, "gator_neighborhoods_custom")) == ["fig2.html"]  # no temp files
        finally:
            FigureMaker._save_html = real_save
    finally:
        tools.Diamond = real
        for k, v in saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v


def test_gator_gc_neighborhoods_focal_draws_the_runs_own_figure_for_each_window():
    import gator_gc.search.tools as tools
    stub, calls = _strict_pygenomeviz_stub()
    saved = {k: sys.modules.get(k) for k in ("pygenomeviz", "gator_gc.output.plotting")}
    sys.modules["pygenomeviz"] = stub
    sys.modules.pop("gator_gc.output.plotting", None)

    class FakeDiamond:
        def __init__(self, *a, **k): pass
        def makedb(self, fasta, db):
            made.append(db); open(db, "w").write(""); return db
        def blastp(self, query, db, out, qc, idt, columns=None, dbsize=None, **k):
            open(out, "w").write("")
    made = []
    real = tools.Diamond
    tools.Diamond = FakeDiamond
    try:
        importlib.import_module("gator_gc.output.plotting")
        from gator_gc.neighborhoods_cli import focal_figures
        from gator_gc.output.plotting import FigureMaker
        drawn = []
        real_save = FigureMaker._save_html
        FigureMaker._save_html = lambda self, gv, path, seqs=None, gfs=None, shown=None: (
            drawn.append(([t.split("--")[0] for t in gv.tracks], shown, os.path.basename(path)))
            , real_save(self, gv, path, seqs, gfs, shown))
        try:
            with tempfile.TemporaryDirectory() as d:
                cfg, db, ws = _finished_run(d)
                names = sorted(n[:-5] for n in ws.info)
                os.makedirs(cfg.concatenated_dir)
                with open(cfg.concatenated_gfs, "w") as fh:
                    fh.write("Gator Focal Window,Gator Window,Gator Focal Score\n")
                    fh.write(f"{names[2]}.gbff,{names[3]}.gbff,0.8\n{names[2]}.gbff,{names[0]}.gbff,0.3\n")
                paths = focal_figures(cfg.output_dir, ["3"])
                assert drawn[0][0] == ["window_3", "window_4", "window_1"]          # by focal score; grouped window 2 left out
                assert drawn[0][1] == FigureMaker.SHOWN_NEIGHBORS                   # opens on the best 5, like the run's
                assert paths[0].startswith(cfg.neighborhood_plots_dir) and drawn[0][2].endswith("_neighborhoods.html")
                drawn.clear()
                made.clear()
                paths = focal_figures(cfg.output_dir, ["all"])
                assert len(paths) == 3 and all(os.path.exists(p) for p in paths)  # every unique window
                assert len(made) == 1                                                # their proteins aligned once
                assert ["window_3", "window_4", "window_1"] in [t for t, _, _ in drawn]
                drawn.clear()
                focal_figures(cfg.output_dir, ["all"], max_neighbors=1)                # focal + its best neighbour
                assert drawn and all(len(t) <= 2 for t, _, _ in drawn)
        finally:
            FigureMaker._save_html = real_save
    finally:
        tools.Diamond = real
        for k, v in saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v


def FinishedRunResidues(cfg):
    from gator_gc.workflow.from_results import FinishedRun
    return FinishedRun(cfg.output_dir).window_protein_residues


def test_neighborhoods_family_id_expands_to_representative_then_members_by_score():
    import pytest
    from gator_gc.core.exceptions import GatorError
    from gator_gc.neighborhoods_cli import expand_families
    with tempfile.TemporaryDirectory() as d:
        net, dedup = os.path.join(d, "gator_network"), os.path.join(d, "dedup")
        os.makedirs(net)
        os.makedirs(dedup)
        head = "family\tlabel\tunique_windows\tall_windows\tmean_similarity\trepresentative\tcore_queries\tvariable_queries\tmembers\n"
        for c in ("0.3", "0.5"):
            open(os.path.join(net, f"families_{c}.tsv"), "w").write(
                head + "F1\tlanthi\t3\t5\t0.8\twindow_5--g\t\t\twindow_2--g,window_5--g,window_9--g\n"
                       "F2\tF2\t1\t1\t1\twindow_7--g\t\t\twindow_7--g\n")
        open(os.path.join(dedup, "unq_comp.tsv"), "w").write(           # unique windows map to themselves, names may have .gbff
            "window_4--g.gbff\twindow_9--g\nwindow_3--g\twindow_9--g\nwindow_9--g.gbff\twindow_9--g\nwindow_5--g.gbff\twindow_5--g\n")
        run = types.SimpleNamespace(results=d, cfg=types.SimpleNamespace(dedup_dir=dedup),
                                    number=lambda n: int(n.split("--")[0].split("_")[1]),
                                    scores_from=lambda rep, names: {"window_9--g.gbff": 0.9, "window_2--g.gbff": 0.4})
        assert expand_families(run, ["F1"]) == (["window_5--g", "window_9--g", "window_2--g"], "F1_0.5")  # best score first
        got, name = expand_families(run, ["f1"], cutoff=0.3, with_grouped=True)
        assert got == ["window_5--g", "window_9--g", "window_3--g", "window_4--g", "window_2--g"] and name == "F1_0.3"
        assert expand_families(run, ["window_1", "F2"]) == (["window_1", "window_7--g"], None)      # mixed: no default name
        assert expand_families(run, ["window_1"]) == (["window_1"], None)                         # no family: untouched
        with pytest.raises(GatorError, match="no families at cutoff 0.7"):
            expand_families(run, ["F1"], cutoff=0.7)
        with pytest.raises(GatorError, match="No family F3"):
            expand_families(run, ["F3"])


def test_focal_rankings_keep_only_the_best_scores(tmp_path):
    """--focal reads concatenated_gfs.csv once, keeping each focal's best --max-neighbors (ties: window number);
    windows without a score follow in window order."""
    import types
    from gator_gc.neighborhoods_cli import _rankings
    from gator_gc.workflow.from_results import FinishedRun
    p = tmp_path / "c.csv"
    p.write_text("Gator Focal Window,Gator Window,Gator Focal Score\n"
                 "window_1--A.gbff,window_1--A.gbff,1.0\nwindow_1--A.gbff,window_3--C.gbff,0.5\n"
                 "window_1--A.gbff,window_2--B.gbff,0.5\nwindow_1--A.gbff,window_4--D.gbff,0.9\n"
                 "window_2--B.gbff,window_1--A.gbff,0.2\n")
    run = types.SimpleNamespace(cfg=types.SimpleNamespace(concatenated_gfs=str(p)), number=FinishedRun.number)
    unique = ["window_1--A", "window_2--B", "window_3--C", "window_4--D", "window_5--E"]
    ranks, scores = _rankings(run, ["window_1--A", "window_2--B"], unique, 2)
    assert ranks["window_1--A"] == ["window_4--D", "window_2--B"]                 # 0.9, then 0.5 with the lower number
    assert scores["window_1--A"] == {"window_4--D": 0.9, "window_2--B": 0.5}
    assert ranks["window_2--B"] == ["window_1--A", "window_3--C"]                 # unscored windows fill, in order


def test_hits_table_writes_nan_statistics_as_na(tmp_path):
    """An HMM hit without alignment details has a NaN cover: written as NA, like every missing statistic."""
    import csv
    from gator_gc.core.config import GatorConfig
    from gator_gc.core.models import Hit
    from gator_gc.output.tables import TableWriter
    cfg = GatorConfig(db_dir="x", output_dir=str(tmp_path))
    TableWriter(cfg).write_hits([Hit("PF1", "req", False, False, 1, 90, "t1|_|g.gbk", "g.gbk|-|c", None, float("nan"), 1e-5),
                                 Hit("q", "req", False, False, 200, 290, "t2|_|g.gbk", "g.gbk|-|c", 60.123, 90.0, 2e-40)],
                                {"t2|_|g.gbk": 3})
    rows = list(csv.DictReader(open(cfg.hits_tsv), delimiter="\t"))
    assert [(r["identity_pct"], r["query_cover_pct"], r["evalue"], r["window"]) for r in rows] == [
        ("NA", "NA", "1e-05", "NA"), ("60.12", "90.0", "2e-40", "3")]
