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
