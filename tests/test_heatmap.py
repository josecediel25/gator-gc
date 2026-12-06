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
        write_heatmap_html(["w1", "w2"], m, [[5, 5, 15, 15]], [[0, 0.6, 0.6, 0]], p, "t")
        html = open(p).read()
    data = json.loads(re.search(r"const D = (\{.*?\});\n", html, re.S).group(1))
    v = np.frombuffer(base64.b64decode(data["v"]), dtype="<u2").reshape(2, 2) / 10000
    assert np.allclose(v, m) and data["names"] == ["w1", "w2"] and len(data["lut"]) == 256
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
