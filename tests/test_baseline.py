"""--gfs-baseline subtract: network scores above each focal's query-only score."""
import sys, os as _os
sys.path.insert(0, _os.path.dirname(__file__))
import json
import os
import tempfile

import numpy as np

from gator_gc.analysis.scoring import FocalScorer, above_baseline, query_baseline


def test_query_baseline_falls_with_window_length_and_the_rescaling_maps_it_to_zero():
    def b(n):
        loci = [f"l{i}" for i in range(n)]
        return query_baseline(FocalScorer({loci[n // 2]}), loci)
    assert abs(b(10) - 0.48) < 0.02 and abs(b(100) - 0.05) < 0.01 and b(10) > b(20) > b(60) > b(100)
    assert np.allclose(above_baseline([0.25, 0.7, 1.0, 0.1], [0.25] * 4), [0, 0.6, 1, 0])
    assert np.allclose(above_baseline([1.0, 0.99], [1.0, 1.0]), [1, 0])          # only query genes: all or nothing
    assert query_baseline(FocalScorer(set()), ["a"]) is None


def test_each_direction_uses_its_own_focal_baseline_and_gator_gc_network_follows_the_run():
    from test_network import _results
    from gator_gc.analysis.network import load_results
    A, B = "window_1--gA", "window_2--gB"
    with tempfile.TemporaryDirectory() as d:
        _results(d, {(A, A): 1.0, (B, B): 1.0, (A, B): 0.7, (B, A): 0.4})      # (focal, window): score
        with open(os.path.join(d, "concatenated_scores", "query_baseline.tsv"), "w") as fh:
            fh.write(f"window\tquery_baseline\n{A}\t0.25\n{B}\t0.1\n")
        plain = load_results(d, min_cutoff=0.1)
        sub = load_results(d, min_cutoff=0.1, baseline="subtract")
        assert np.isclose(plain.gab[0], 0.7) and np.isclose(plain.gba[0], 0.4) and np.isclose(plain.sim[0], 0.55)
        assert np.isclose(sub.gab[0], (0.7 - 0.25) / 0.75)                     # A as focal: A's baseline
        assert np.isclose(sub.gba[0], (0.4 - 0.1) / 0.9)                       # B as focal: B's baseline
        assert np.isclose(sub.sim[0], (0.6 + 1 / 3) / 2) and sub.baseline == "subtract"
        json.dump({"gfs_baseline": "subtract"}, open(os.path.join(d, "gator_gc_settings.json"), "w"))
        assert load_results(d, min_cutoff=0.1).baseline == "subtract"           # follows the run
        assert load_results(d, min_cutoff=0.1, baseline="v1").baseline == "v1"
        os.remove(os.path.join(d, "gator_gc_settings.json"))                    # a v1 run again, asked for subtract,
        os.remove(os.path.join(d, "concatenated_scores", "query_baseline.tsv"))  # without the baselines it needs
        try:
            load_results(d, min_cutoff=0.1, baseline="subtract"); assert False
        except FileNotFoundError as e:
            assert "query_baseline.tsv" in str(e)


def test_subtract_runs_carry_both_scores_and_every_reader_takes_the_right_one():
    import csv
    from gator_gc.analysis.network import load_results
    from gator_gc.core.config import GatorConfig
    from gator_gc.output.tables import TableWriter
    A, B = "window_1--gA", "window_2--gB"
    with tempfile.TemporaryDirectory() as d:
        cfg = GatorConfig(required_faa=["x"], genomes=[], db_dir="x", output_dir=d, gfs_baseline="subtract")
        os.makedirs(os.path.dirname(cfg.dedup_gfs), exist_ok=True)
        with open(cfg.dedup_gfs, "w") as fh:                                   # as the deduplication writes it
            fh.write("Gator Focal Window,Gator Window,Gator Focal Score,Gator Focal Score (v1)\n")
            for f, w, g, v in ((A, A, 1.0, 1.0), (A, B, 0.6, 0.7), (B, B, 1.0, 1.0), (B, A, 1 / 3, 0.4)):
                fh.write(f"{f}.gbff,{w}.gbff,{g},{v}\n")
        tw = TableWriter(cfg)
        tw.write_concatenated({A + ".gbff", B + ".gbff"})
        rows = list(csv.reader(open(cfg.concatenated_gfs)))
        assert rows[0][2:] == ["Gator Focal Score", "Gator Focal Score (v1)"] and len(rows) == 5
        _, scores = tw.read_concatenated()                                      # figures: the run's score
        assert np.isclose(scores[A + ".gbff"][B + ".gbff"], 0.6)
        with open(os.path.join(d, "concatenated_scores", "query_baseline.tsv"), "w") as fh:
            fh.write(f"window\tquery_baseline\n{A}\t0.25\n{B}\t0.1\n")
        json.dump({"gfs_baseline": "subtract"}, open(os.path.join(d, "gator_gc_settings.json"), "w"))
        net = load_results(d, min_cutoff=0.1)                                   # reads v1, rescales once
        assert np.isclose(net.gab[0], 0.6) and np.isclose(net.gba[0], 1 / 3) and net.alt_name == "GFS v1"
        assert np.isclose(net.alt_sim[0], 0.55)
        back = load_results(d, min_cutoff=0.1, baseline="v1")                   # gator-gc-network -b v1
        assert np.isclose(back.sim[0], 0.55) and back.alt_name == "GFS subtract"
        assert np.isclose(back.alt_sim[0], (0.6 + 1 / 3) / 2)


def test_heatmap_switches_scores_and_trees_and_can_order_rows_by_network_family():
    import re
    import shutil
    import subprocess
    from gator_gc.output.heatmap_html import write_heatmap_html
    m = np.array([[1.0, 0.4], [0.7, 1.0]])                                        # row = window, column = focal
    trees = {"v1": ([0, 1], [[5, 5, 15, 15]], [[0, 0.6, 0.6, 0]]), "subtract": ([1, 0], [[5, 5, 15, 15]], [[0, 0.8, 0.8, 0]])}
    fams = {"cutoffs": [0.3], "windows": ["w1", "w2"], "labels": [[0, 0]], "names": [["F1"]], "colors": [["#123456"]]}
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "h.html")
        write_heatmap_html(["w1", "w2"], m, trees, p, "t", fams, {"w1": 0.25, "w2": 0.1}, "subtract")
        html = open(p).read()
        data = json.loads(re.search(r"const D = (\{.*?\});\n", html, re.S).group(1))
        assert data["base"] == [0.25, 0.1] and data["mode"] == "subtract" and data["trees"]["subtract"]["leaves"] == [1, 0]
        assert 'id="baseMode"' in html and 'id="order"' in html and data["fam"]["of"] == [[0, 0]]
        above = np.array([[1.0, 0.33], [0.6, 1.0]])                              # a subtract run: stored pairwise
        write_heatmap_html(["w1", "w2"], m, trees, p, "t", None, None, "subtract", above)
        s = json.loads(re.search(r"const D = (\{.*?\});\n", open(p).read(), re.S).group(1))["s"]
        import base64
        assert np.allclose(np.frombuffer(base64.b64decode(s), dtype="<u2").reshape(2, 2) / 10000, above)
        if shutil.which("node"):
            js = os.path.join(d, "p.js")
            open(js, "w").write(re.search(r"<script>(.*)</script>", html, re.S).group(1))
            assert subprocess.run(["node", "--check", js], capture_output=True).returncode == 0
