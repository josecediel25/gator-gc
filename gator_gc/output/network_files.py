"""Network files: node/edge/family tables, GraphML, Cytoscape .cyjs and style, benchmark."""
from __future__ import annotations

import csv
import json
import os
from typing import Dict, List, Optional
from xml.sax.saxutils import escape as _escape

import numpy as np

from ..analysis.network import Family, Network, genome_of, is_mibig


def escape(text: str) -> str:
    """XML text or attribute value (double quotes too: metadata column names go into attributes)."""
    return _escape(text, {'"': "&quot;"})


def _cut(c: float) -> str:
    return f"{c:g}"


def write_tables(net: Network, cutoffs: List[float], labels: Dict[float, np.ndarray], fams: Dict[float, List[Family]],
                 pos: np.ndarray, meta_cols: List[str], out_dir: str) -> List[str]:
    """nodes.tsv, edges.tsv and families_<cutoff>.tsv; returns the paths written."""
    os.makedirs(out_dir, exist_ok=True)
    paths = []
    reps = {c: {f.representative for f in fams[c]} for c in cutoffs}
    names = {c: {f.id: f.label for f in fams[c]} for c in cutoffs}
    p = os.path.join(out_dir, "nodes.tsv")
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        head = ["window", "genome", "mibig", "grouped", "grouped_windows", "queries"]
        for c in cutoffs:
            head += [f"family_{_cut(c)}", f"family_label_{_cut(c)}", f"representative_{_cut(c)}"]
        w.writerow(head + meta_cols + ["x", "y"])
        for i, win in enumerate(net.windows):
            row = [win, genome_of(win), "yes" if is_mibig(win) else "no", net.size(i), ",".join(net.copies.get(win, [])),
                   ",".join(sorted(net.queries.get(win, {})))]
            for c in cutoffs:
                f = int(labels[c][i])
                row += [f"F{f + 1}", names[c][f], "yes" if i in reps[c] else "no"]
            m = net.meta.get(win, {})
            w.writerow(row + [m.get(col, "") for col in meta_cols] + [round(float(pos[i, 0]), 4), round(float(pos[i, 1]), 4)])
    paths.append(p)

    paths.append(write_edges(net, min(cutoffs), out_dir))

    for c in cutoffs:
        p = os.path.join(out_dir, f"families_{_cut(c)}.tsv")
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["family", "label", "unique_windows", "all_windows", "mean_similarity", "representative",
                        "core_queries", "variable_queries", "members"])
            for f in fams[c]:
                w.writerow([f"F{f.id + 1}", f.label, f.unique_windows or len(f.members), f.windows_with_copies, f.mean_similarity,
                            net.windows[f.representative], ",".join(f.core), ",".join(f.variable),
                            ",".join(net.windows[i] for i in f.members)])
        paths.append(p)
    return paths


EDGES_GZ = 5_000_000          # above this many edges, edges.tsv is written gzip-compressed (edges.tsv.gz)


def write_edges(net: Network, cutoff: float, out_dir: str) -> str:
    """edges.tsv (edges.tsv.gz when big): every pair with similarity >= the lowest cutoff, written in blocks. Scores are
    4-decimal strings from a lookup table (10,001 values), which is several times faster than formatting each one."""
    import gzip
    e = net.strong(cutoff)
    gz = len(e) > EDGES_GZ
    p = os.path.join(out_dir, "edges.tsv.gz" if gz else "edges.tsv")
    names = np.array(net.windows, dtype=object)
    lut = np.array([f"{k / 10000:.4f}" for k in range(10001)], dtype=object)
    q = lambda x: lut[np.clip(np.rint(x * 10000), 0, 10000).astype(np.int64)]     # noqa: E731
    with (gzip.open(p, "wt", compresslevel=1) if gz else open(p, "w")) as fh:
        fh.write("window_a\twindow_b\tsimilarity\tgfs_a_focal\tgfs_b_focal\n")
        for k in range(0, len(e), 1_000_000):
            sl = e[k:k + 1_000_000]
            rows = names[net.a[sl]] + "\t" + names[net.b[sl]] + "\t" + q(net.sim[sl]) + "\t" + q(net.gab[sl]) + "\t" + q(net.gba[sl])
            fh.write("\n".join(rows.tolist()) + "\n")
    return p


def write_graphml(net: Network, cutoff: float, labels: np.ndarray, fams: List[Family], colors: List[str], pos: np.ndarray,
                  meta_cols: List[str], path: str) -> None:
    """GraphML for Gephi / Cytoscape: edges with similarity >= cutoff, every node annotation (family, label, colour,
    grouped windows, queries, metadata) and the layout coordinates (x, y)."""
    attrs = _node_attrs(net, labels, fams, colors, meta_cols)
    typ = lambda v: "boolean" if isinstance(v, bool) else "int" if isinstance(v, int) else "double" if isinstance(v, float) else "string"  # noqa: E731
    keys = [(k, typ(v)) for k, v in attrs[0].items()] + [("x", "double"), ("y", "double")] if attrs else []
    val = lambda v: ("true" if v else "false") if isinstance(v, bool) else str(v)                                    # noqa: E731
    with open(path, "w", encoding="utf-8") as fh:              # streamed: millions of edges would not fit as one string
        out = ['<?xml version="1.0" encoding="UTF-8"?>',
               '<graphml xmlns="http://graphml.graphdrawing.org/xmlns">']
        for k, t in keys:
            out.append(f'  <key id="{escape(k)}" for="node" attr.name="{escape(k)}" attr.type="{t}"/>')
        ekeys = (("similarity", "double"), ("gfs_a_focal", "double"), ("gfs_b_focal", "double"),
                 ("within_family", "boolean"), ("width", "double"), ("color", "string"))
        for k, t in ekeys:
            out.append(f'  <key id="e_{k}" for="edge" attr.name="{k}" attr.type="{t}"/>')
        out.append(f'  <graph id="gator_gc_network_{_cut(cutoff)}" edgedefault="undirected">')
        for i, a in enumerate(attrs):
            a = {**a, "x": f"{pos[i, 0] * SCALE:.2f}", "y": f"{pos[i, 1] * SCALE:.2f}"}
            out.append(f'    <node id="{escape(a["name"])}">' + "".join(f'<data key="{escape(k)}">{escape(val(v))}</data>'
                                                                  for k, v in a.items()) + "</node>")
        fh.write("\n".join(out) + "\n")
        out = []
        for i, j, d in _edges(net, cutoff, labels, colors):
            out.append(f'    <edge source="{escape(net.windows[i])}" target="{escape(net.windows[j])}">'
                       + "".join(f'<data key="e_{k}">{escape(val(v))}</data>' for k, v in d.items()) + "</edge>\n")
            if len(out) >= BLOCK:
                fh.write("".join(out))
                out = []
        fh.write("".join(out) + "  </graph>\n</graphml>\n")


SCALE = 60.0          # layout units -> Cytoscape / Gephi pixels
BLOCK = 100_000       # edges written to the GraphML and .cyjs files at a time


def _node_size(windows: int) -> float:
    """Node diameter: grows with the square root up to 100 windows, then slowly (big groups stay readable)."""
    return round(14 + 8 * float(np.sqrt(min(windows, 100))) + (12 * float(np.log(windows / 100)) if windows > 100 else 0), 1)


def _node_attrs(net: Network, labels: np.ndarray, fams: List[Family], colors: List[str], meta_cols: List[str]) -> List[Dict]:
    """Annotations for every node, shared by the GraphML and the Cytoscape files."""
    by_id = {f.id: f for f in fams}
    reps = {int(f.representative) for f in fams if (f.unique_windows or len(f.members)) > 1}
    rows = []
    for i, win in enumerate(net.windows):
        f = by_id[int(labels[i])]
        copies = net.size(i)
        a = {"name": win, "genome": genome_of(win), "mibig": is_mibig(win), "shape": "TRIANGLE" if is_mibig(win) else "ELLIPSE",
             "family": f"F{f.id + 1}", "family_label": f.label,
             "family_size": f.unique_windows or len(f.members), "representative": i in reps, "grouped": copies,
             "queries": ",".join(sorted(net.queries.get(win, {}))), "core_queries": ",".join(f.core),
             "color": colors[f.id], "size": _node_size(copies),
             "border_width": 4.0 if i in reps else 1.0, "display_label": f.label if i in reps else ""}
        for c in meta_cols:
            a[f"meta_{c}"] = net.meta.get(win, {}).get(c, "")
        rows.append(a)
    return rows


def _edges(net: Network, cutoff: float, labels: np.ndarray, colors: List[str]):
    for k in net.strong(cutoff):
        i, j = int(net.a[k]), int(net.b[k])
        same = labels[i] == labels[j]
        w = float(net.sim[k])
        yield i, j, {"similarity": round(w, 4), "gfs_a_focal": round(float(net.gab[k]), 4),
                     "gfs_b_focal": round(float(net.gba[k]), 4), "within_family": bool(same),
                     "width": round(0.5 + 3 * w, 2), "color": colors[int(labels[i])] if same else "#9a9a9a"}


def write_cyjs(net: Network, cutoff: float, labels: np.ndarray, fams: List[Family], colors: List[str], pos: np.ndarray,
               meta_cols: List[str], path: str) -> None:
    """Cytoscape JSON (File > Import > Network from File): opens with the GATOR-GC layout and every annotation; load
    gator_gc_style.xml (File > Import > Styles from File) to apply the colours, sizes and family labels."""
    dumps = lambda x: json.dumps(x, separators=(",", ":"))                # noqa: E731 - the C encoder (dump is not)
    doc = dumps({"format_version": "1.0", "generated_by": "GATOR-GC", "target_cytoscapejs_version": "~2.1",
                 "data": {"name": f"GATOR-GC network (cutoff {_cut(cutoff)})", "cutoff": cutoff},
                 "elements": {"nodes": [], "edges": []}})
    head, tail = doc.rsplit('[],"edges":[]', 1)
    with open(path, "w", encoding="utf-8") as fh:            # streamed in blocks: the same text as one dumps of it all
        fh.write(head + "[")
        fh.write(",".join(dumps({"data": {"id": a["name"], **a}, "position": {"x": round(float(pos[i, 0]) * SCALE, 2),
                                                                           "y": round(float(pos[i, 1]) * SCALE, 2)}})
                          for i, a in enumerate(_node_attrs(net, labels, fams, colors, meta_cols))))
        fh.write('],"edges":[')
        block: List[str] = []
        for k, (i, j, d) in enumerate(_edges(net, cutoff, labels, colors)):
            block.append(dumps({"data": {"id": f"e{k}", "source": net.windows[i], "target": net.windows[j],
                                         "interaction": "gfs", **d}}))
            if len(block) >= BLOCK:
                fh.write(("," if k >= len(block) else "") + ",".join(block))
                block = []
        if block:
            fh.write(("," if k >= len(block) else "") + ",".join(block))
        fh.write("]" + tail)


STYLE = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<vizmap id="GATOR-GC" documentVersion="3.0">
  <visualStyle name="GATOR-GC">
    <network>
      <visualProperty name="NETWORK_BACKGROUND_PAINT" default="#FFFFFF"/>
    </network>
    <node>
      <dependency name="nodeSizeLocked" value="true"/>
      <visualProperty name="NODE_SHAPE" default="ELLIPSE"><passthroughMapping attributeName="shape" attributeType="string"/></visualProperty>
      <visualProperty name="NODE_FILL_COLOR" default="#C4C4C4"><passthroughMapping attributeName="color" attributeType="string"/></visualProperty>
      <visualProperty name="NODE_SIZE" default="20.0"><passthroughMapping attributeName="size" attributeType="float"/></visualProperty>
      <visualProperty name="NODE_BORDER_PAINT" default="#333333"/>
      <visualProperty name="NODE_BORDER_WIDTH" default="1.0"><passthroughMapping attributeName="border_width" attributeType="float"/></visualProperty>
      <visualProperty name="NODE_LABEL" default=""><passthroughMapping attributeName="display_label" attributeType="string"/></visualProperty>
      <visualProperty name="NODE_LABEL_FONT_SIZE" default="14"/>
      <visualProperty name="NODE_LABEL_POSITION" default="S,N,c,0.00,-6.00"/>
      <visualProperty name="NODE_TOOLTIP" default=""><passthroughMapping attributeName="family_label" attributeType="string"/></visualProperty>
    </node>
    <edge>
      <visualProperty name="EDGE_WIDTH" default="1.0"><passthroughMapping attributeName="width" attributeType="float"/></visualProperty>
      <visualProperty name="EDGE_STROKE_UNSELECTED_PAINT" default="#9A9A9A"><passthroughMapping attributeName="color" attributeType="string"/></visualProperty>
      <visualProperty name="EDGE_TRANSPARENCY" default="110"/>
      <visualProperty name="EDGE_TOOLTIP" default=""><passthroughMapping attributeName="similarity" attributeType="float"/></visualProperty>
    </edge>
  </visualStyle>
</vizmap>
"""


def write_cytoscape_style(path: str) -> None:
    """gator_gc_style.xml: a Cytoscape style that reads the colours, sizes and labels stored on the nodes and edges."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(STYLE)


def write_benchmark(rows: List[Dict[str, float]], path: str) -> Optional[float]:
    """benchmark.tsv (one row per cutoff); returns the cutoff with the best adjusted Rand index."""
    if not rows:
        return None
    cols = ["cutoff", "windows", "families", "labels", "ARI", "homogeneity", "completeness", "V_measure", "purity"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])
    scored = [r for r in rows if "ARI" in r]
    return max(scored, key=lambda r: r["ARI"])["cutoff"] if scored else None
