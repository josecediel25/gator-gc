"""Interactive clustered heatmap of the focal scores."""
import base64
import json
import os
import re
import tempfile

import numpy as np


def test_heatmap_page_holds_the_scores_in_tree_order_and_exports():
    from gator_gc.output.heatmap_html import write_heatmap_html
    m = np.array([[1.0, 0.25], [0.5, 1.0]])                                        # row = window, column = focal
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "clustermap_gfs.html")
        write_heatmap_html(["w1", "w2"], m, {"v1": ([1, 0], [[5, 5, 15, 15]], [[0, 0.6, 0.6, 0]])}, p, "t")
        html = open(p).read()
    data = json.loads(re.search(r"const D = (\{.*?\});\n", html, re.S).group(1))
    v = np.frombuffer(base64.b64decode(data["v"]), dtype="<u2").reshape(2, 2) / 10000
    assert np.allclose(v, m) and data["names"] == ["w1", "w2"] and len(data["lut"]) == 256
    assert data["trees"]["v1"]["leaves"] == [1, 0] and data["s"] is None
    assert 'id="svg"' in html and 'id="png"' in html and "http" not in html.replace("http://www.w3.org", "")


def test_clustermap_writes_the_interactive_page_only():
    import sys
    import types
    sys.path.insert(0, os.path.dirname(__file__))
    from helpers import _strict_pygenomeviz_stub
    saved = {k: sys.modules.get(k) for k in ("pygenomeviz", "gator_gc.output.plotting")}
    sys.modules["pygenomeviz"] = _strict_pygenomeviz_stub()[0]
    sys.modules.pop("gator_gc.output.plotting", None)
    try:
        from gator_gc.output.plotting import FigureMaker
        _clustermap_only_html(FigureMaker, types)
    finally:
        for k, v in saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v


def _clustermap_only_html(FigureMaker, types):
    with tempfile.TemporaryDirectory() as d:
        csv_path = os.path.join(d, "concatenated_gfs.csv")
        with open(csv_path, "w") as fh:
            fh.write("Gator Focal Window,Gator Window,Gator Focal Score\n")
            for f in ("w1.gbff", "w2.gbff", "w3.gbff"):
                for w, g in (("w1.gbff", 0.9), ("w2.gbff", 0.5), ("w3.gbff", 0.1)):
                    fh.write(f"{f},{w},{1.0 if f == w else g}\n")
        fm = FigureMaker.__new__(FigureMaker)
        fm.cfg = types.SimpleNamespace(max_heatmap=0)
        fm.clustermap(csv_path, os.path.join(d, "clustermap_gfs.html"))
        assert sorted(os.listdir(d)) == ["clustermap_gfs.html", "concatenated_gfs.csv"]          # no static SVG


def test_family_strip_shows_the_network_families_and_the_page_scripts_parse():
    import shutil
    import subprocess
    import sys
    import types
    sys.path.insert(0, os.path.dirname(__file__))
    from helpers import _strict_pygenomeviz_stub
    saved = {k: sys.modules.get(k) for k in ("pygenomeviz", "gator_gc.output.plotting")}
    sys.modules["pygenomeviz"] = _strict_pygenomeviz_stub()[0]
    sys.modules.pop("gator_gc.output.plotting", None)
    try:
        from gator_gc.output.plotting import FigureMaker
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "concatenated_scores"))
            names = ["window_1--a", "window_2--b", "window_3--c", "window_4--d"]
            sim = {("window_1--a", "window_2--b"): 0.9, ("window_3--c", "window_4--d"): 0.8}
            with open(os.path.join(d, "concatenated_scores", "concatenated_gfs.csv"), "w") as fh:
                fh.write("Gator Focal Window,Gator Window,Gator Focal Score\n")
                for f in names:
                    for w in names:
                        g = 1.0 if f == w else sim.get((f, w), sim.get((w, f), 0.05))
                        fh.write(f"{f}.gbff,{w}.gbff,{g}\n")
            fm = FigureMaker.__new__(FigureMaker)
            fm.cfg = types.SimpleNamespace(max_heatmap=0, network_cutoffs=[0.3, 0.7], output_dir=d, tmp_dir=os.path.join(d, "tmp"))
            page = os.path.join(d, "clustermap_gfs.html")
            fm.clustermap(os.path.join(d, "concatenated_scores", "concatenated_gfs.csv"), page)
            html = open(page).read()
            data = json.loads(re.search(r"const D = (\{.*?\});\n", html, re.S).group(1))
            fam = data["fam"]
            assert fam["cutoffs"] == [0.3, 0.7]
            of = dict(zip(data["names"], fam["of"][0]))
            assert of["window_1--a"] == of["window_2--b"] != of["window_3--c"] == of["window_4--d"]
            color = fam["colors"][0]
            assert color[of["window_1--a"]] != color[of["window_3--c"]]
            if shutil.which("node"):                                    # the page's JavaScript is valid
                js = os.path.join(d, "page.js")
                open(js, "w").write(re.search(r"<script>(.*)</script>", html, re.S).group(1))
                assert subprocess.run(["node", "--check", js], capture_output=True).returncode == 0
    finally:
        for k, v in saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v


def test_heatmap_and_network_pages_share_family_edits_under_one_key():
    from gator_gc.output.heatmap_html import write_heatmap_html
    fams = {"cutoffs": [0.5], "windows": ["w1", "w2"], "labels": [[0, 0]], "names": [["F1"]], "colors": [["#4e79a7"]],
            "run": "myrun", "linkage": "complete", "baseline": "subtract"}
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "clustermap_gfs.html")
        write_heatmap_html(["w1", "w2"], np.eye(2), {"v1": ([0, 1], [], [])}, p, "t", families=fams)
        html = open(p).read()
    data = json.loads(re.search(r"const D = (\{.*?\});\n", html, re.S).group(1))
    assert data["fam"]["key"] == "gator-gc-families:myrun:complete:subtract"
    assert 'id="famBtn"' in html and 'addEventListener("storage"' in html
    from gator_gc.output import network_html
    src = open(network_html.__file__).read()                    # the network page builds the same key from its data
    assert "gator-gc-families:${D.run}:${D.linkage || \"average\"}:${D.baseline || \"v1\"}" in src
