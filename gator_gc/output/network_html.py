"""Interactive network page: one self-contained HTML file (no internet needed), drawn on a canvas."""
from __future__ import annotations

import json
import os
from typing import Dict, List, Optional, Tuple

import numpy as np

from ..analysis.network import Family, Network, genome_of, is_mibig

# Colour-blind-safe: the first eight are the Okabe-Ito set, the rest were grown from it by taking, each time, the
# colour whose worst-case CIELAB distance to every colour already chosen is largest under normal vision and under
# simulated protanopia, deuteranopia and tritanopia (lowest pair at twenty colours: 13.0).
PALETTE = ["#e69f00", "#56b4e9", "#009e73", "#f0e442", "#0072b2", "#d55e00", "#cc79a7", "#332288", "#bd0936", "#87487e",
           "#7548d8", "#87cf90", "#c6ab5a", "#b42451", "#8787f3", "#ab00a2", "#a26cab", "#f3366c", "#fc63e1", "#ab6324"]
SINGLETON = "#c4c4c4"


def _meta_counts(net: Network, w: str, cols: List[str]) -> Dict[str, Dict[str, int]]:
    """How many of the windows grouped under ``w`` carry each metadata value, each from its own row of the table: the
    grouped windows are different genomes, so the representative's genus is not theirs. Empty for a node that stands
    for itself alone (the page then counts its own value) and in the grouped view, where the groups are not copies.
    Values the table does not cover are left out, so a column's counts can add up to less than the node's windows."""
    if not cols or net.group_of is not None or not net.meta_all:
        return {}
    names = net.copies.get(w, [])
    if not names:
        return {}
    out: Dict[str, Dict[str, int]] = {}
    for name in [w] + names:
        row = net.meta_all.get(name)
        for c in cols if row else ():
            v = row.get(c)
            if v:
                d = out.setdefault(c, {})
                d[v] = d.get(v, 0) + 1
    return out


def family_colors(fams: List[Family]) -> List[str]:
    """One colour per family with two or more windows (20 distinct colours, then evenly spread hues); singletons grey."""
    out, k = [], 0
    for f in fams:
        if (f.unique_windows or len(f.members)) < 2:
            out.append(SINGLETON)
            continue
        if k < len(PALETTE):
            out.append(PALETTE[k])
        else:
            h = (k * 137.508) % 360
            out.append(f"hsl({h:.0f},62%,{45 + (k % 3) * 8}%)")
        k += 1
    return out


def write_html(net: Network, cutoffs: List[float], labels: Dict[float, np.ndarray], fams: Dict[float, List[Family]],
               colors: Dict[float, List[str]], pos: np.ndarray, meta_cols: List[str], path: str, title: str,
               figure_links: Optional[Dict[str, Tuple[str, bool]]] = None, bench: Optional[List[Dict]] = None,
               best: Optional[float] = None, packed: Optional[np.ndarray] = None, view: Optional[Dict] = None,
               results_dir: Optional[str] = None) -> None:
    """The interactive page. ``view``: set when every node is a family of a big run (see reduced_view).
    ``figure_links``: window -> (path of its neighborhood figure, whether it existed when the page was written)."""
    low = min(cutoffs)
    e = _page_edges(net, low)
    if net.alt_sim is not None and len(net.alt_sim) == len(net.sim):    # both scores of every link
        edges = [[int(i), int(j), round(float(w), 3), round(float(x), 3)]
                 for i, j, w, x in zip(net.a[e], net.b[e], net.sim[e], net.alt_sim[e])]
    else:
        edges = [[int(i), int(j), round(float(w), 3)] for i, j, w in zip(net.a[e], net.b[e], net.sim[e])]
    nodes = []
    for i, w in enumerate(net.windows):
        nodes.append({"n": w, "g": genome_of(w), "k": 1 if (not view and is_mibig(w)) else 0,
                      "c": net.size(i), "d": net.copies.get(w, [])[:200],
                      "q": net.queries.get(w, {}), "m": net.meta.get(w, {}), "mc": _meta_counts(net, w, meta_cols),
                      "x": round(float(pos[i, 0]), 4), "y": round(float(pos[i, 1]), 4),
                      "px": round(float((packed if packed is not None else pos)[i, 0]), 4),
                      "py": round(float((packed if packed is not None else pos)[i, 1]), 4),
                      "f": [int(labels[c][i]) for c in cutoffs],
                      "l": (figure_links or {}).get(w, ("", False))[0],
                      "lm": 1 if (figure_links or {}).get(w, ("", False))[1] else 0})
    data = {
        "title": title, "cutoffs": cutoffs, "start": cutoffs.index(best) if best in cutoffs else len(cutoffs) // 2,
        "nodes": nodes, "edges": edges, "meta": meta_cols,
        "queries": sorted({q for v in net.queries.values() for q in v}),
        "qreq": sorted({q for v in net.queries.values() for q, t in v.items() if t == "req"}),
        "qopt": sorted({q for v in net.queries.values() for q, t in v.items() if t == "opt"}),
        "view": view, "edges_shown": len(e), "edges_all": int(len(net.strong(low))),
        "fams": [[{"label": f.label, "parts": f.parts, "size": f.unique_windows or len(f.members), "all": f.windows_with_copies, "core": f.core,
                   "var": f.variable, "rep": int(f.representative), "mean": f.mean_similarity} for f in fams[c]] for c in cutoffs],
        "colors": [colors[c] for c in cutoffs],
        "results": os.path.abspath(results_dir or os.path.dirname(os.path.dirname(os.path.abspath(path)))),
        "grouped": net.grouped_cutoff, "scoring": net.scoring, "linkage": net.linkage, "baseline": net.baseline, "alt": net.alt_name, "run": title.split(": ", 1)[-1],
        "bench": bench or [],
    }
    write_page(path, TEMPLATE, title, data)


def write_page(path: str, template: str, title: str, data: Dict) -> None:
    """A self-contained page from ``template``: its title, the helpers shared by the network and heatmap pages
    (``__SHARED_JS__``) and ``data`` as JSON (``__DATA__``)."""
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(template.replace("__SHARED_JS__", SHARED_JS).replace("__TITLE__", title.replace("<", "&lt;"))
                 .replace("__PALETTE__", json.dumps(PALETTE)).replace("__DATA__", payload))


# Helpers of both pages. Family colour and label edits are kept per run in the browser, as {cutoff: {F#: {color, label}}}
# with only what differs from the original, and shared live between the network and the heatmap page.
SHARED_JS = r"""const esc = s => String(s).replace(/[&<>"]/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c]));
const hex6 = c => /^#[0-9a-f]{6}$/i.test(c) ? c : /^#[0-9a-f]{3}$/i.test(c) ? "#" + [...c.slice(1)].map(x => x + x).join("") : "#888888";
function famDiff(cutoffs, colors, origColors, labelOf, origLabels) {
  const out = {};
  cutoffs.forEach((c, ci) => origColors[ci].forEach((_, k) => {
    const e = {};
    if (colors[ci][k] !== origColors[ci][k]) e.color = colors[ci][k];
    if (labelOf(ci, k) !== origLabels[ci][k]) e.label = labelOf(ci, k);
    if (Object.keys(e).length) (out[c] = out[c] || {})["F" + (k + 1)] = e;
  }));
  return out;
}
function famApply(cutoffs, colors, setLabel, edits) {   // returns the number of changes applied
  let n = 0;
  cutoffs.forEach((c, ci) => Object.entries((edits || {})[c] || {}).forEach(([fid, e]) => {
    const k = parseInt(String(fid).replace(/^F/, ""), 10) - 1;
    if (!(k >= 0 && k < colors[ci].length)) return;
    if (e.color && /^#[0-9a-f]{6}$/i.test(e.color)) { colors[ci][k] = e.color; n++; }
    if (typeof e.label === "string" && e.label.trim()) { setLabel(ci, k, e.label.trim()); n++; }
  }));
  return n;
}"""


PAGE_EDGES = 300_000            # edges drawn in the page; above, every node keeps its strongest ones


def _page_edges(net: Network, cutoff: float, per_node: int = 10) -> np.ndarray:
    """Pairs >= cutoff to draw: all of them, or when there are more than PAGE_EDGES, the ``per_node`` strongest of
    every node (so every node keeps its links)."""
    e = net.strong(cutoff)
    if len(e) <= PAGE_EDGES:
        return e
    ends = np.concatenate([net.a[e], net.b[e]])
    both = np.concatenate([e, e])
    o = np.lexsort((-net.sim[both], ends))
    ends, both = ends[o], both[o]
    start = np.searchsorted(ends, ends, side="left")
    rank = np.arange(len(ends)) - start
    return np.unique(both[rank < per_node])


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>__TITLE__</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>
*{box-sizing:border-box}html,body{margin:0;height:100%;font:13px/1.35 -apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;color:#222;background:#fff}
#app{display:flex;height:100%}
#side{width:330px;min-width:330px;border-right:1px solid #ddd;display:flex;flex-direction:column;background:#fafafa;overflow-y:auto}
#side>*{flex:none}
#side h1{font-size:15px;margin:12px 14px 2px}#side .sub{margin:0 14px 8px;color:#666;font-size:12px}
.box{padding:8px 14px;border-top:1px solid #e6e6e6}.box label.t{display:block;font-weight:600;margin-bottom:4px;color:#444}
.cuts button{border:1px solid #bbb;background:#fff;border-radius:4px;padding:3px 9px;margin:0 4px 4px 0;cursor:pointer}
.cuts button.on{background:#333;color:#fff;border-color:#333}
select,input[type=text]{width:100%;padding:4px 6px;border:1px solid #bbb;border-radius:4px;background:#fff}
.chk{display:flex;flex-wrap:wrap;gap:4px 12px}.chk label{white-space:nowrap;cursor:pointer}
.btns button{border:1px solid #bbb;background:#fff;border-radius:4px;padding:3px 8px;margin:0 4px 4px 0;cursor:pointer}
#legend{padding:4px 8px 10px 14px;border-top:1px solid #e6e6e6}
.lg{display:flex;align-items:center;gap:7px;padding:3px 4px;border-radius:4px;cursor:pointer}
.lg:hover{background:#eee}.lg.on{background:#e3ecf7}.lg .sw{width:13px;height:13px;border-radius:50%;flex:none;border:1px solid #0003}
.lg .tx{flex:1;min-width:0;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}.lg .nm{color:#777;font-size:11px}
.lg input.swc{width:16px;height:16px;padding:0;border:1px solid #0003;border-radius:50%;flex:none;cursor:pointer;background:none}
.lg input.swc::-webkit-color-swatch-wrapper{padding:0}.lg input.swc::-webkit-color-swatch{border:none;border-radius:50%}
.lg .ed{border:none;background:none;cursor:pointer;color:#888;padding:0 2px;font-size:12px;visibility:hidden}.lg:hover .ed{visibility:visible}
.lg input.lbl{flex:1;font-size:12px;padding:1px 3px}
.lg.pb{position:relative;overflow:hidden}.lg .bar{position:absolute;left:0;top:0;bottom:0;opacity:.16;pointer-events:none}
.lg .pc{flex:none;width:34px;text-align:right;color:#333;font-variant-numeric:tabular-nums}
.lg .nm{flex:none;white-space:nowrap;font-variant-numeric:tabular-nums}
.lg.pb>*:not(.bar){position:relative}.lg.hd{cursor:default;font-weight:600;color:#444;margin:6px 0 2px;border-bottom:1px solid #ececec;padding-bottom:4px}
.lg.hd:hover{background:none}.lg.hd .nm{font-weight:400}.k2{color:#9d9d9d}
#main{flex:1;position:relative;overflow:hidden}canvas{display:block;width:100%;height:100%;cursor:grab}
#tip{position:absolute;pointer-events:none;background:#222;color:#fff;padding:7px 9px;border-radius:5px;font-size:12px;max-width:440px;display:none;z-index:5;box-shadow:0 2px 8px #0004}
#tip b{color:#fff}#tip .k{color:#bbb}
#panel{position:absolute;right:12px;top:12px;width:360px;max-height:calc(100% - 24px);overflow:auto;background:#fff;border:1px solid #ccc;border-radius:6px;box-shadow:0 2px 12px #0002;padding:10px 12px;display:none;z-index:4}
#panel h2{font-size:14px;margin:0 0 6px;word-break:break-all}#panel table{border-collapse:collapse;width:100%}#panel td{padding:2px 4px;vertical-align:top;border-top:1px solid #eee}
#panel td.k{color:#666;white-space:nowrap}#panel .x{float:right;cursor:pointer;color:#888;font-size:16px;line-height:1}
#panel a{color:#1a5fb4}#panel .hint{color:#666;font-size:11px}#panel .hint code{display:block;margin-top:2px;padding:3px 4px;background:#f4f4f4;border-radius:3px;word-break:break-all;user-select:all}
#stats{position:absolute;left:12px;bottom:10px;color:#666;font-size:12px;background:#fffc;padding:2px 6px;border-radius:4px}
#bench{font-size:12px}#bench table{border-collapse:collapse}#bench td,#bench th{padding:1px 6px;text-align:right}#bench tr.best{font-weight:700}
 .sty{display:flex;align-items:center;gap:6px;margin:3px 0} .sty span{width:92px;font-size:12px;color:#444}
 .sty input[type=range]{flex:1;min-width:60px} .sty input[type=color]{width:30px;height:22px;padding:0;border:1px solid #bbb}
 .sty select{flex:1;font-size:12px}
</style></head><body>
<div id="app">
<div id="side">
 <h1>__TITLE__</h1><div class="sub" id="sub"></div>
 <div class="box"><label class="t">Family cutoff</label><div class="cuts" id="cuts"></div></div>
 <div class="box"><label class="t">Colour by</label><select id="colorby"></select>
  <div id="basisBox" style="margin-top:6px"><label class="t" style="font-weight:400;color:#666">Count</label>
   <select id="basis"><option value="unique">unique windows</option><option value="all">all windows (grouped included)</option></select></div></div>
 <div class="box"><label class="t">Arrange families</label><select id="layout" title="Only where families are drawn: the families themselves don't change"><option value="force">by similarity (related families near each other)</option><option value="rows">by size (in rows, largest first)</option></select></div>
 <div class="box"><label class="t">Style</label>
  <div class="sty"><span>node size</span><input type="range" id="nodeS" min="0.3" max="4" step="0.1" value="1"><select id="sizeBy" style="flex:none;width:96px"><option value="grouped">by grouped</option><option value="same">all same</option></select></div>
  <div class="sty"><span>node shape</span><select id="nodeShape" style="flex:1"><option value="circle">circle</option><option value="square">square</option><option value="diamond">diamond</option><option value="triangle">triangle</option></select></div>
  <div class="sty" id="refRow"><span>MIBiG (BGC…)</span><select id="refShape" style="flex:1"><option value="same">same as others</option><option value="circle">circle</option><option value="square">square</option><option value="diamond">diamond</option><option value="triangle" selected>triangle</option></select></div>
  <div class="sty"><span>node outline</span><input type="range" id="nodeW" min="0" max="4" step="0.2" value="0.8"><input type="color" id="nodeC" value="#555555"></div>
  <div class="sty"><span>representative</span><input type="range" id="repW" min="0" max="6" step="0.2" value="2.4"><input type="color" id="repC" value="#111111"></div>
  <div class="sty"><span>edge width</span><input type="range" id="edgeW" min="0.2" max="4" step="0.1" value="1"><select id="edgeWBy" style="flex:none;width:96px"><option value="sim">by similarity</option><option value="same">all same</option></select></div>
  <div class="sty"><span>edge opacity</span><input type="range" id="edgeA" min="0.1" max="1.5" step="0.05" value="1"><select id="edgeABy" style="flex:none;width:96px"><option value="sim">by similarity</option><option value="same">all same</option></select></div>
  <div class="sty"><span>edge colour</span><select id="edgeMode"><option value="family">family (grey between)</option><option value="one">one colour</option><option value="sim">by similarity</option><option value="grey">grey</option></select><input type="color" id="edgeC" value="#3b6fb6"></div>
  <button id="styleReset">Reset style</button>
 </div>
 <div class="box"><label class="t">Search window, genome or metadata</label><input type="text" id="search" placeholder="type, then Enter to zoom"></div>
 <div class="box chk">
  <label><input type="checkbox" id="edges" checked> edges</label>
  <label><input type="checkbox" id="between" checked> edges between families <span id="nBetween" style="color:#888"></span></label>
  <label><input type="checkbox" id="labels" checked> family labels</label>
  <label><input type="checkbox" id="names"> window names</label>
  <label><input type="checkbox" id="single" checked> singletons</label>
 </div>
 <div class="box btns"><button id="fit">Fit</button><button id="png">PNG</button><button id="svg">SVG</button><button id="csv">Table (CSV)</button><button id="clear">Clear selection</button></div>
 <div class="box btns" id="famtools"><label class="t">Click a colour dot to recolour, ✎ to rename a family</label>
  <button id="famExport">Export colours/labels</button><button id="famImport">Import</button><button id="famReset">Reset colours</button>
  <input type="file" id="famFile" accept=".json" style="display:none"></div>
 <div class="box" id="bench" style="display:none"></div>
 <div id="legend"></div>
</div>
<div id="main"><canvas id="cv"></canvas><div id="tip"></div><div id="panel"></div><div id="stats"></div></div>
</div>
<script>
const D = __DATA__;
__SHARED_JS__
const N = D.nodes, E = D.edges;
let cut = D.start, colorBy = "family", selFam = null, selNode = null, hover = -1, found = new Set();
const ALL = N.map((_, i) => i);
const cv = document.getElementById("cv"), tip = document.getElementById("tip"), panel = document.getElementById("panel");
let W = 0, H = 0, dpr = 1, sc = 1, ox = 0, oy = 0;
N.forEach(n => { n.fx = n.x; n.fy = n.y; });
function setLayout(v) { N.forEach(n => { n.x = v === "rows" ? n.px : n.fx; n.y = v === "rows" ? n.py : n.fy; }); edgeKey = ""; fit(); }
const nbr = N.map(() => []);
E.forEach(([i, j, w, x]) => { nbr[i].push([j, w, x]); nbr[j].push([i, w, x]); });   // x: the other score, if known
nbr.forEach(l => l.sort((a, b) => b[1] - a[1]));
const PART_COL = {req: "#7570B3", opt: "#C87137", mibig: "#222", meta: "#555"};   // label colours, as in the figures
const fam = i => N[i].f[cut], famInfo = f => D.fams[cut][f];
const radOf = c => { const k = +document.getElementById("nodeS").value;      // c = windows behind a node
  if (document.getElementById("sizeBy").value === "same") return 6 * k;
  return k * (4 + 2.2 * Math.sqrt(Math.min(c, 100)) + (c > 100 ? 3 * Math.log(c / 100) : 0)); };   // big groups grow slowly
const radius = i => radOf(N[i].c);
// node-size legend (top right, also in PNG/SVG): circles for 1, 10, 100, ... windows up to the largest node
function sizeLegend() {
  if (document.getElementById("sizeBy").value !== "grouped" || !N.length) return;
  const max = N.reduce((m, n) => Math.max(m, n.c), 1);
  const vals = [1, 10, 100, 1000, 10000, 100000].filter(v => v < max * 0.6);
  if (vals[vals.length - 1] !== max) vals.push(max);
  ctx.font = "11px sans-serif";
  const rs = vals.map(radOf), gap = 12, pad = 10;
  const cols = vals.map((v, j) => Math.max(2 * rs[j], ctx.measureText(v.toLocaleString()).width));
  const w = Math.max(cols.reduce((a, b) => a + b, 0) + gap * (vals.length - 1), ctx.measureText("windows per node").width) + 2 * pad;
  const h = 2 * Math.max(...rs) + 44, x0 = W - w - 10, y0 = 10;
  ctx.globalAlpha = 1; ctx.fillStyle = "#ffffffe8"; ctx.strokeStyle = "#ccc"; ctx.lineWidth = 1;
  ctx.fillRect(x0, y0, w, h);
  ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x0 + w, y0); ctx.lineTo(x0 + w, y0 + h); ctx.lineTo(x0, y0 + h); ctx.closePath(); ctx.stroke();
  ctx.fillStyle = "#333"; ctx.fillText("windows per node", x0 + pad, y0 + 15);
  const base = y0 + 22 + 2 * Math.max(...rs);                 // circles sit on one line
  let x = x0 + pad;
  vals.forEach((v, j) => {
    const cx = x + cols[j] / 2;
    ctx.beginPath(); ctx.arc(cx, base - rs[j], rs[j], 0, 2 * Math.PI);
    ctx.fillStyle = "#c4c4c4"; ctx.fill(); ctx.strokeStyle = "#666"; ctx.stroke();
    const t = v.toLocaleString();                            // centred by width: the SVG export has no textAlign
    ctx.fillStyle = "#333"; ctx.fillText(t, cx - ctx.measureText(t).width / 2, base + 14);
    x += cols[j] + gap;
  });
}
const UNIT = D.view ? "windows in this group" : "grouped windows";
const GROUPED = `Grouped (GFS \u2265 ${(+D.grouped || 1).toFixed(2).replace(/0$/, "")})`;
const CAT = __PALETTE__;
let catMap = {};
function color(i) {
  if (colorBy === "family") return D.colors[cut][fam(i)];
  if (colorBy.startsWith("q:")) { const t = N[i].q[colorBy.slice(2)]; return t ? (t === "req" ? "#5b4fb0" : "#d9822b") : "#d6d6d6"; }
  if (colorBy === "copies") { const v = Math.min(1, Math.log(N[i].c) / Math.log(Math.max(2, maxCopies))); return `hsl(205,70%,${85 - 50 * v}%)`; }
  if (colorBy.startsWith("qs:")) { const [role, names] = splitCombo(colorBy);
    return names.every(q => (N[i].q || {})[q] === role) ? (role === "req" ? "#5b4fb0" : "#d9822b") : "#d6d6d6"; }
  const v = (N[i].m || {})[colorBy.slice(2)] || "";
  if (metaCol[mkey(colorBy.slice(2), v)]) return metaCol[mkey(colorBy.slice(2), v)];
  return v ? (catMap[v] || "#9a9a9a") : "#e0e0e0";
}
const maxCopies = Math.max(...N.map(n => n.c));
// the queries of one role ('req' or 'opt') a window has, as one name: "Recombinase + rve_3"; "" for none
function combo(i, role) { return Object.keys(N[i].q || {}).filter(q => N[i].q[q] === role).sort().join(" + "); }
// "qs:opt:Recombinase + rve_3" -> ["opt", ["Recombinase", "rve_3"]]
function splitCombo(v) { const r = v.slice(3, 6); return [r, v.slice(7).split(" + ")]; }
// the combinations (two or more queries of one role) that some window has, commonest first: [[text, windows], ...]
function combos(role) {
  const n = {};
  N.forEach((x, i) => { const k = combo(i, role); if (k.includes(" + ")) n[k] = (n[k] || 0) + x.c; });
  return Object.entries(n).sort((a, b) => b[1] - a[1]);
}
// ---- metadata counts. A node stands for one unique window and for the windows grouped under it; those are other
// genomes, so each one is counted with its own metadata row (n.mc) and never with the representative's.
let metaBasis = "unique";                              // what the legend counts: "unique" nodes or "all" windows
const metaCol = {};                                    // user colours: column + "\u0000" + value -> hex
const mkey = (col, v) => col + "\u0000" + v;
function mcount(n, col) { return (n.mc || {})[col] || (((n.m || {})[col]) ? {[n.m[col]]: n.c} : {}); }
function tally(col, idx) {
  const t = {}; let uTot = 0, aTot = 0, uVal = 0, aVal = 0;
  idx.forEach(i => {
    const n = N[i], own = (n.m || {})[col];
    uTot++; aTot += n.c;
    if (own) { (t[own] = t[own] || {u: 0, a: 0}).u++; uVal++; }
    Object.entries(mcount(n, col)).forEach(([v, k]) => { (t[v] = t[v] || {u: 0, a: 0}).a += k; aVal += k; });
  });
  return {t, uTot, aTot, uVal, aVal};
}
function scope() {                                     // what the legend counts over: a clicked family, a search, or all
  if (selFam !== null) { const l = famInfo(selFam).label; return {idx: ALL.filter(i => fam(i) === selFam), what: l.split(":")[0], full: l}; }
  if (found.size) return {idx: [...found].filter(i => i >= 0 && i < N.length), what: "search"};
  return {idx: ALL, what: ""};
}
function setColorBy(v) {
  colorBy = v; catMap = {};
  if (v.startsWith("m:")) {   // by the windows of the whole network, so a value keeps its colour whatever is selected or counted
    const {t} = tally(v.slice(2), ALL);
    Object.entries(t).sort((a, b) => b[1].a - a[1].a || (a[0] < b[0] ? -1 : 1))
      .slice(0, CAT.length).forEach(([k], j) => catMap[k] = CAT[j]);
  }
  legend(); draw();
}
function resize() {
  dpr = window.devicePixelRatio || 1; const r = cv.getBoundingClientRect(); W = r.width; H = r.height;
  cv.width = W * dpr; cv.height = H * dpr; draw();
}
function fit(idx) {
  idx = idx || N.map((_, i) => i).filter(visible);
  if (!idx.length) return;
  let x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
  idx.forEach(i => { x0 = Math.min(x0, N[i].x); x1 = Math.max(x1, N[i].x); y0 = Math.min(y0, N[i].y); y1 = Math.max(y1, N[i].y); });
  const pad = 60, w = Math.max(x1 - x0, 1), h = Math.max(y1 - y0, 1);
  sc = Math.min((W - 2 * pad) / w, (H - 2 * pad) / h, 120); ox = W / 2 - sc * (x0 + x1) / 2; oy = H / 2 - sc * (y0 + y1) / 2; draw();
}
const X = i => ox + sc * N[i].x, Y = i => oy + sc * N[i].y;
function visible(i) { return document.getElementById("single").checked || famInfo(fam(i)).size > 1; }
function dimmed(i) {
  if (selNode !== null) return i !== selNode && !nbr[selNode].some(([j, w]) => j === i && w >= D.cutoffs[cut]);
  if (selFam !== null) return fam(i) !== selFam;
  if (found.size) return !found.has(i);
  return false;
}
// style controls (outline, edges): read once per draw; the edge layer is redrawn when they change
const STYLE_IDS = ["nodeS", "sizeBy", "nodeShape", "refShape", "nodeW", "nodeC", "repW", "repC", "edgeW", "edgeWBy", "edgeA", "edgeABy", "edgeMode", "edgeC"];
const STYLE0 = Object.fromEntries(STYLE_IDS.map(id => [id, document.getElementById(id).value]));
const style = () => Object.fromEntries(STYLE_IDS.map(id => [id, document.getElementById(id).value]));
const HAS_REF = N.some(n => n.k);                         // MIBiG reference clusters (genome named BGC...) in the run
if (!HAS_REF) document.getElementById("refRow").style.display = "none";
const shapeOf = (i, st) => N[i].k && st.refShape !== "same" ? st.refShape : st.nodeShape;
function nodePath(c, x, y, r, shape) {                    // the shapes cover about the area of the circle of radius r
  c.beginPath();
  if (shape === "square") { const s = r * 0.89; c.moveTo(x - s, y - s); c.lineTo(x + s, y - s); c.lineTo(x + s, y + s); c.lineTo(x - s, y + s); c.closePath(); }
  else if (shape === "diamond") { const s = r * 1.25; c.moveTo(x, y - s); c.lineTo(x + s, y); c.lineTo(x, y + s); c.lineTo(x - s, y); c.closePath(); }
  else if (shape === "triangle") { const s = r * 1.35; c.moveTo(x, y - s); c.lineTo(x + s * 0.866, y + s / 2); c.lineTo(x - s * 0.866, y + s / 2); c.closePath(); }
  else c.arc(x, y, r, 0, 6.2832);
}
const GLYPH = {circle: "●", square: "■", diamond: "◆", triangle: "▲"};
function simColor(w, c) {                       // light to dark blue with the similarity above the cutoff
  const t = Math.max(0, Math.min(1, (w - c) / Math.max(1e-6, 1 - c)));
  const a = [198, 219, 239], b = [8, 48, 107], m = a.map((v, k) => Math.round(v + (b[k] - v) * t));
  return "#" + m.map(v => v.toString(16).padStart(2, "0")).join("");
}
const ec = document.createElement("canvas");
let ctx = cv.getContext("2d"), ectx = ec.getContext("2d");      // swapped for a recorder during SVG export
let edgeKey = "";
function drawEdges() {
  // the edge layer only changes with the view, the cutoff, the selection or the switches: hovering reuses it
  const c = D.cutoffs[cut], showE = document.getElementById("edges").checked, between = document.getElementById("between").checked;
  const st = style();
  const key = [W, H, dpr, sc, ox, oy, cut, colorBy, selFam, selNode, showE, between, document.getElementById("single").checked, [...found].join(","), STYLE_IDS.map(k => st[k]).join(",")].join("|");
  if (key === edgeKey) return;
  edgeKey = key; ec.width = W * dpr; ec.height = H * dpr;
  ectx.setTransform(dpr, 0, 0, dpr, 0, 0); ectx.clearRect(0, 0, W, H);
  let nb = 0;                                             // edges between families at this cutoff (shown or not)
  for (const [i, j, w] of E) if (w >= c && visible(i) && visible(j) && fam(i) !== fam(j)) nb++;
  document.getElementById("nBetween").textContent = `(${nb.toLocaleString()} at ${c})`;
  if (!showE) return;
  const famMode = colorBy === "family", sameA = st.edgeABy === "same", sameW = st.edgeWBy === "same";
  for (const [i, j, w] of E) {
    if (w < c || !visible(i) || !visible(j)) continue;
    const same = fam(i) === fam(j);
    if (!same && !between) continue;
    const dim = dimmed(i) || dimmed(j), strength = 0.25 + 0.6 * (w - c) / Math.max(1e-6, 1 - c);
    // "grey" draws every edge like a coloured one, in grey; only "family (grey between)" fades the links between families
    const mode = st.edgeMode, coloured = mode !== "family" || (same && famMode);
    ectx.strokeStyle = mode === "one" ? st.edgeC : mode === "sim" ? simColor(w, c) : mode === "grey" ? "#7a7a7a"
      : coloured ? D.colors[cut][fam(i)] : "#8a8a8a";
    // "all same": one opacity / width for every edge, set by the slider; else stronger pairs are more opaque / wider
    const a = sameA ? 0.6 : (same ? (coloured ? strength : strength * 0.6) : strength * (coloured ? 0.8 : 0.7));
    ectx.globalAlpha = Math.min(1, (dim ? 0.05 : a) * +st.edgeA);
    ectx.lineWidth = (sameW ? 1.2 : same ? 0.6 + 2.2 * w : 0.8 + 1.4 * w) * +st.edgeW;
    ectx.beginPath(); ectx.moveTo(X(i), Y(i)); ectx.lineTo(X(j), Y(j)); ectx.stroke();
  }
}
function draw() {
  ctx.setTransform(1, 0, 0, 1, 0, 0); ctx.clearRect(0, 0, cv.width, cv.height);
  drawEdges(); ctx.drawImage(ec, 0, 0);
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  const c = D.cutoffs[cut];
  ctx.globalAlpha = 1;
  const reps = new Set(D.fams[cut].filter(f => f.size > 1).map(f => f.rep)), st = style();
  for (let i = 0; i < N.length; i++) {
    if (!visible(i)) continue;
    const r = radius(i), dim = dimmed(i);
    ctx.globalAlpha = dim ? 0.18 : 1; ctx.fillStyle = color(i); nodePath(ctx, X(i), Y(i), r, shapeOf(i, st)); ctx.fill();
    const lw = reps.has(i) ? +st.repW : +st.nodeW;
    if (lw > 0) { ctx.lineWidth = lw; ctx.strokeStyle = reps.has(i) ? st.repC : st.nodeC; ctx.stroke(); }
    if (i === hover || i === selNode || found.has(i)) { ctx.lineWidth = 2.5; ctx.strokeStyle = "#e00"; nodePath(ctx, X(i), Y(i), r + 3, shapeOf(i, st)); ctx.stroke(); }
  }
  ctx.globalAlpha = 1;
  if (document.getElementById("names").checked) {
    ctx.font = "11px sans-serif"; ctx.fillStyle = "#333";
    for (let i = 0; i < N.length; i++) if (visible(i) && !dimmed(i)) ctx.fillText(N[i].n, X(i) + radius(i) + 3, Y(i) + 4);
  }
  if (document.getElementById("labels").checked) {
    const by = {}; N.forEach((n, i) => { if (!visible(i)) return; (by[fam(i)] = by[fam(i)] || []).push(i); });
    ctx.font = "600 12px sans-serif";
    const placed = [];                       // largest families first; a label that would overlap a placed one is skipped
    const order = Object.keys(by).map(Number).sort((a, b) => famInfo(b).size - famInfo(a).size);
    for (const f of order) {
      const idx = by[f], info = famInfo(f); if (info.size < 2) continue;
      if (selFam !== null && f !== selFam) continue;
      let y = 1e9, x = 0; idx.forEach(i => { y = Math.min(y, Y(i) - radius(i)); x += X(i); }); x /= idx.length;
      // the label in colours: family name in its colour, required queries purple, optional orange (as in the figures)
      const famCol = D.colors[cut][f] === "#c4c4c4" ? "#555" : D.colors[cut][f];
      const ps = info.parts || [], whole = ps.length > 1 ? ps[0][0] + ": " + ps.slice(1).map(q => q[0]).join(" ") : "";
      const segs = (ps.length > 1 && info.label === whole)                   // not renamed by the user
        ? ps.map(([s, k], j) => [j === 0 ? s + ":" : " " + s, k === "fam" ? famCol : (PART_COL[k] || "#555")])
        : [[info.label, famCol]];
      const t = segs.map(s => s[0]).join(""), tw = ctx.measureText(t).width, r = [x - tw / 2 - 4, y - 22, tw + 8, 16];
      if (r[0] + r[2] < 0 || r[0] > W || r[1] + r[3] < 0 || r[1] > H) continue;
      if (placed.some(q => r[0] < q[0] + q[2] && q[0] < r[0] + r[2] && r[1] < q[1] + q[3] && q[1] < r[1] + r[3])) continue;
      placed.push(r);
      ctx.fillStyle = "#ffffffe0"; ctx.fillRect(...r);
      let sx = x - tw / 2;
      for (const [s, col] of segs) { ctx.fillStyle = col; ctx.fillText(s, sx, y - 10); sx += ctx.measureText(s).width; }
    }
  }
  sizeLegend();
  const nf = D.fams[cut].filter(f => f.size > 1).length, ns = D.fams[cut].filter(f => f.size === 1).length;
  const V = D.view, cut_e = (D.edges_shown < D.edges_all ? ` · strongest ${D.edges_shown} of ${D.edges_all} links drawn` : "")
    + (D.scoring === "families" ? " · protein-family scoring: each window's best neighbours only" : "");
  document.getElementById("stats").textContent = (V
    ? `${V.windows} unique windows: each dot is one family at cutoff ${V.level} (${V.groups} dots${V.hidden ? `; ${V.hidden} windows of smaller families not drawn, see nodes.tsv` : ""}) · ${nf} families + ${ns} singletons at cutoff ${c}`
    : `${N.length} unique windows (${N.reduce((a, n) => a + n.c, 0)} windows in total) · ${nf} families + ${ns} singletons at cutoff ${c}`) + cut_e + " · scroll to zoom, drag to move";
}
// SVG export: run the same drawing code against a recorder that writes SVG elements instead of pixels, so the file
// matches the screen (current view, cutoff, colours, selection) and stays editable in Illustrator or Inkscape
function svgRecorder() {
  const meas = document.createElement("canvas").getContext("2d"), out = [];
  const esc = t => String(t).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  const paint = c => {                                    // "#rgb", "#rgba", "#rrggbb", "#rrggbbaa" -> colour + opacity
    let h = String(c);
    if (/^#[0-9a-f]{4}$/i.test(h)) h = "#" + [...h.slice(1)].map(x => x + x).join("");
    if (/^#[0-9a-f]{8}$/i.test(h)) return [h.slice(0, 7), parseInt(h.slice(7), 16) / 255];
    if (/^#[0-9a-f]{3}$/i.test(h)) h = "#" + [...h.slice(1)].map(x => x + x).join("");
    return [h, 1];
  };
  const r = {fillStyle: "#000", strokeStyle: "#000", globalAlpha: 1, lineWidth: 1, font: "10px sans-serif", path: [], circ: null,
    setTransform() {}, clearRect() {}, drawImage() {},
    beginPath() { this.path = []; this.circ = null; },
    moveTo(x, y) { this.path.push(`M${x.toFixed(1)} ${y.toFixed(1)}`); },
    lineTo(x, y) { this.path.push(`L${x.toFixed(1)} ${y.toFixed(1)}`); },
    arc(x, y, rad) { this.circ = [x, y, rad]; },
    closePath() { this.path.push("Z"); },
    shape(attrs) {
      return this.circ ? `<circle cx="${this.circ[0].toFixed(1)}" cy="${this.circ[1].toFixed(1)}" r="${this.circ[2].toFixed(2)}" ${attrs}/>`
                       : `<path d="${this.path.join("")}" ${attrs}/>`;
    },
    fill() { const [c, a] = paint(this.fillStyle); out.push(this.shape(`fill="${c}" fill-opacity="${(a * this.globalAlpha).toFixed(3)}"`)); },
    stroke() {
      const [c, a] = paint(this.strokeStyle);
      out.push(this.shape(`fill="none" stroke="${c}" stroke-opacity="${(a * this.globalAlpha).toFixed(3)}" stroke-width="${this.lineWidth.toFixed(2)}"`));
    },
    fillRect(x, y, w, h) {
      const [c, a] = paint(this.fillStyle);
      out.push(`<rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${w.toFixed(1)}" height="${h.toFixed(1)}" fill="${c}" fill-opacity="${(a * this.globalAlpha).toFixed(3)}"/>`);
    },
    measureText(t) { meas.font = this.font; return meas.measureText(t); },
    fillText(t, x, y) {
      const [c, a] = paint(this.fillStyle), size = (this.font.match(/(\d+)px/) || [0, 11])[1], bold = /^(600|700|bold)\s/.test(this.font);
      out.push(`<text x="${x.toFixed(1)}" y="${y.toFixed(1)}" font-family="Helvetica, Arial, sans-serif" font-size="${size}"${bold ? ' font-weight="600"' : ""} fill="${c}" fill-opacity="${(a * this.globalAlpha).toFixed(3)}">${esc(t)}</text>`);
    }};
  return [r, out];
}
function exportSVG() {
  const [rec, out] = svgRecorder(), keep = [ctx, ectx];
  ctx = rec; ectx = rec; edgeKey = "";
  try { draw(); } finally { [ctx, ectx] = keep; edgeKey = ""; draw(); }
  const svg = `<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">\n` +
              `<rect width="100%" height="100%" fill="#fff"/>\n${out.join("\n")}\n</svg>\n`;
  const a = document.createElement("a"); a.download = "gator_gc_network.svg";
  a.href = URL.createObjectURL(new Blob([svg], {type: "image/svg+xml"})); a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
// ---- family colours and labels the user changes (kept in this browser; export/import as JSON to reuse or share)
const ORIG = {colors: D.colors.map(c => c.slice()), labels: D.fams.map(fs => fs.map(f => f.label))};
// colour/label edits: one key per run, linkage and score type, shared with the heatmap page (same browser)
const STORE = `gator-gc-families:${D.run}:${D.linkage || "average"}:${D.baseline || "v1"}`, OLD_STORE = "gator-gc-network:" + document.title;
const META_STORE = `gator-gc-meta:${D.run}`;                  // colours chosen for metadata values, per run
function metaChanged() {
  try { localStorage.setItem(META_STORE, JSON.stringify(metaPack())); } catch (e) { /* storage may be unavailable */ }
  legend(); draw();
}
function metaPack() {                                          // {column: {value: colour}}, what the user changed
  const out = {};
  Object.entries(metaCol).forEach(([k, v]) => { const [c, val] = k.split("\u0000"); (out[c] = out[c] || {})[val] = v; });
  return out;
}
function metaApply(m) {                                        // returns the number of colours applied
  let n = 0;
  Object.entries(m || {}).forEach(([c, vals]) => Object.entries(vals || {}).forEach(([val, col]) => {
    if (/^#[0-9a-f]{6}$/i.test(col)) { metaCol[mkey(c, val)] = col; n++; }
  }));
  return n;
}
function famEdits() { return famDiff(D.cutoffs, D.colors, ORIG.colors, (ci, k) => D.fams[ci][k].label, ORIG.labels); }
function applyEdits(edits) { return famApply(D.cutoffs, D.colors, (ci, k, v) => { D.fams[ci][k].label = v; }, edits); }
function famChanged() {
  try { localStorage.setItem(STORE, JSON.stringify(famEdits())); } catch (e) { /* storage may be unavailable */ }
  edgeKey = ""; legend(); draw();
}
function editLabel(row, k) {
  const tx = row.querySelector(".tx"), inp = document.createElement("input");
  inp.className = "lbl"; inp.value = D.fams[cut][k].label; tx.replaceWith(inp); inp.focus(); inp.select();
  let done = false;
  const finish = save => { if (done) return; done = true; if (save && inp.value.trim()) D.fams[cut][k].label = inp.value.trim(); famChanged(); };
  inp.onkeydown = e => { e.stopPropagation(); if (e.key === "Enter") finish(true); if (e.key === "Escape") finish(false); };
  inp.onblur = () => finish(true); inp.onclick = e => e.stopPropagation(); inp.ondblclick = e => e.stopPropagation();
}
const num = x => x.toLocaleString();
const pct = (x, n) => n ? (x / n >= 0.995 && x < n ? ">99%" : x && x / n < 0.005 ? "<1%" : Math.round(100 * x / n) + "%") : "-";
function metaLegend(col) {
  const all = metaBasis === "all", sc = scope(), now = tally(col, sc.idx), base = tally(col, ALL);
  const val = all ? "a" : "u", tot = now[all ? "aVal" : "uVal"], btot = base[all ? "aVal" : "uVal"];
  const rows = Object.entries(now.t).filter(([, v]) => v[val]).sort((a, b) => b[1][val] - a[1][val]);
  const blank = now[all ? "aTot" : "uTot"] - tot;
  let h = `<div class="lg hd" title="${esc(sc.full || col)}"><span class="tx">${esc(col)}</span><span class="nm">${sc.what ? esc(sc.what) + " · " : ""}`
        + `${num(tot)}${blank ? " of " + num(tot + blank) : ""} ${all ? "windows" : "unique windows"}</span></div>`;
  rows.forEach(([k, v]) => {
    const colour = metaCol[mkey(col, k)] || catMap[k] || "#9a9a9a", b = base.t[k] ? base.t[k][val] : 0;
    h += `<div class="lg pb" data-mv="${esc(k)}" title="${esc(k)}\n${num(v.u)} unique windows · ${num(v.a)} windows in total`
       + (sc.what ? `\n${pct(b, btot)} of the whole network (${num(b)}/${num(btot)})` : "") + `">`
       + `<span class="bar" style="width:${(100 * (tot ? v[val] / tot : 0)).toFixed(1)}%;background:${colour}"></span>`
       + `<input type="color" class="swc" value="${hex6(colour)}" title="change this colour">`
       + `<span class="pc">${pct(v[val], tot)}</span><span class="tx">${esc(k)}</span>`
       + `<span class="nm">${num(v[val])}/${num(tot)}${sc.what && btot ? " · " + pct(b, btot) + " overall" : ""}</span></div>`;
  });
  if (blank) h += `<div class="lg"><span class="sw" style="background:#e0e0e0"></span><span class="tx">no value</span>`
                + `<span class="nm">${num(blank)}</span></div>`;
  return h;
}
function legend() {
  const el = document.getElementById("legend"); let h = "";
  // the families, always listed (click: highlight one, the others fade; double-click: zoom to it)
  let famList = "";
  const all = metaBasis === "all", famTot = all ? N.reduce((a, n) => a + n.c, 0) : N.length;
  D.fams[cut].forEach((f, k) => {
    if (f.size < 2 && !document.getElementById("single").checked) return;
    const v = all ? (f.all || f.size) : f.size;
    famList += `<div class="lg pb${selFam === k ? " on" : ""}" data-f="${k}" title="${esc(f.label)}\nmean similarity ${f.mean}`
      + `\n${num(f.size)} unique windows · ${num(f.all || f.size)} windows in total`
      + `${f.var.length ? "\nalso in some: " + esc(f.var.join(", ")) : ""}">`
      + `<span class="bar" style="width:${(100 * v / (famTot || 1)).toFixed(1)}%;background:${D.colors[cut][k]}"></span>`
      + `<input type="color" class="swc" value="${hex6(D.colors[cut][k])}" title="change this family's colour">`
      + `<span class="pc">${pct(v, famTot)}</span><span class="tx">${esc(f.label)}</span>`
      + `<button class="ed" title="rename this family">✎</button><span class="nm">${num(v)}/${num(famTot)}</span></div>`;
  });
  if (colorBy === "family") {
  } else if (colorBy.startsWith("m:")) {
    h = metaLegend(colorBy.slice(2));
  } else if (colorBy.startsWith("qs:")) {
    const [role, names] = splitCombo(colorBy), col = role === "req" ? "#5b4fb0" : "#d9822b";
    h = `<div class="lg"><span class="sw" style="background:${col}"></span><span class="tx">${esc(names.join(" + "))}</span></div><div class="lg"><span class="sw" style="background:#d6d6d6"></span><span class="tx">not all of them</span></div>`;
  } else if (colorBy.startsWith("q:")) {
    h = `<div class="lg"><span class="sw" style="background:#5b4fb0"></span><span class="tx">${esc(colorBy.slice(2))} as required</span></div><div class="lg"><span class="sw" style="background:#d9822b"></span><span class="tx">${esc(colorBy.slice(2))} as optional</span></div><div class="lg"><span class="sw" style="background:#d6d6d6"></span><span class="tx">absent</span></div>`;
  } else h = `<div class="lg"><span class="tx">light: 1 window · dark: ${maxCopies} grouped windows</span></div>`;
  if (colorBy !== "family") h += `<div class="lg hd"><span class="tx">Families (click to highlight)</span></div>`;
  h += famList;
  if (HAS_REF) { const st = style(), sh = st.refShape === "same" ? st.nodeShape : st.refShape;
    h = `<div class="lg"><span class="tx">${GLYPH[sh] || "●"} MIBiG reference clusters (BGC…): ${N.filter(n => n.k).length}</span></div>` + h; }
  el.innerHTML = h;
  el.querySelectorAll(".lg[data-f]").forEach(d => {
    d.onclick = () => { const f = +d.dataset.f; selFam = selFam === f ? null : f; selNode = null; panel.style.display = "none"; legend(); draw(); };
    d.ondblclick = () => { selFam = +d.dataset.f; legend(); fit(N.map((_, i) => i).filter(i => fam(i) === selFam)); };
    const sw = d.querySelector("input.swc"), ed = d.querySelector(".ed"), k = +d.dataset.f;
    if (sw) { sw.onclick = e => e.stopPropagation(); sw.oninput = () => { D.colors[cut][k] = sw.value; edgeKey = ""; draw(); }; sw.onchange = () => famChanged(); }
    if (ed) ed.onclick = e => { e.stopPropagation(); editLabel(d, k); };
  });
  el.querySelectorAll(".lg[data-mv]").forEach(d => {
    const sw = d.querySelector("input.swc"), k = mkey(colorBy.slice(2), d.dataset.mv);
    sw.onclick = e => e.stopPropagation();
    sw.oninput = () => { metaCol[k] = sw.value; d.querySelector(".bar").style.background = sw.value; draw(); };
    sw.onchange = () => metaChanged();
  });
}
function nearest(mx, my) {
  let best = -1, bd = 1e9;
  for (let i = 0; i < N.length; i++) {
    if (!visible(i)) continue; const dx = X(i) - mx, dy = Y(i) - my, d = dx * dx + dy * dy, r = radius(i) + 4;
    if (d < r * r && d < bd) { bd = d; best = i; }
  }
  return best;
}
function describe(i, full) {
  const n = N[i], f = famInfo(fam(i)), c = D.cutoffs[cut];
  const rows = [["genome", esc(n.g) + (n.k ? ' <span class="k">(MIBiG reference)</span>' : "")], ["family", `<span style="color:${D.colors[cut][fam(i)]}">●</span> ${esc(f.label)} (${f.size} windows)` + (f.rep === i ? " · <b>representative</b>" : "")]];
  rows.push([D.view ? "windows" : GROUPED, n.c > 1 ? `${n.c} ${UNIT}` + (full ? ": " + n.d.map(esc).join(", ") + (n.d.length < n.c - 1 ? ", …" : "") : "") : "1"]);
  const q = Object.entries(n.q); if (q.length) rows.push(["queries", q.map(([k, t]) => esc(k) + (t ? ` <span class="k">(${t})</span>` : "")).join(", ")]);
  (D.meta || []).forEach(k => { const v = (n.m || {})[k]; if (v) rows.push([esc(k), esc(v)]); });
  const close = nbr[i].filter(([j, w]) => w >= c).slice(0, full ? 15 : 5);
  if (close.length) rows.push(["most similar", close.map(([j, w, x]) => (full ? `<a href="#" data-n="${j}">${esc(N[j].n)}</a>` : esc(N[j].n)) + ` ${w.toFixed(2)}`
    + (x !== undefined && D.alt ? ` <span class="k">(${D.alt}: ${x.toFixed(2)})</span>` : "")).join("<br>")]);
  return rows;
}
function showTip(i, mx, my) {
  if (i < 0) { tip.style.display = "none"; return; }
  tip.innerHTML = `<b>${esc(N[i].n)}</b><br>` + describe(i, false).map(([k, v]) => `<span class="k">${k}:</span> ${v}`).join("<br>");
  tip.style.display = "block";
  const tw = tip.offsetWidth, th = tip.offsetHeight;
  tip.style.left = Math.min(mx + 14, W - tw - 6) + "px"; tip.style.top = Math.min(my + 14, H - th - 6) + "px";
}
function openPanel(i) {
  selNode = i; selFam = null; const n = N[i];
  const fig = !n.l ? "" : `<p><a href="${esc(n.l)}" target="_blank">Open its neighborhood figure ↗</a>` + (n.lm ? "" :
    `<br><span class="hint">Not made by the run. Make it with:<br><code>gator-gc-neighborhoods ${esc(D.results)} --focal -w ${esc(n.n.split("--")[0])}</code></span>`) + "</p>";
  panel.innerHTML = `<span class="x" title="close">×</span><h2>${esc(n.n)}</h2>` + fig +
    "<table>" + describe(i, true).map(([k, v]) => `<tr><td class="k">${k}</td><td>${v}</td></tr>`).join("") + "</table>";
  panel.style.display = "block";
  panel.querySelector(".x").onclick = () => { selNode = null; panel.style.display = "none"; draw(); };
  panel.querySelectorAll("a[data-n]").forEach(a => a.onclick = ev => { ev.preventDefault(); const j = +a.dataset.n; openPanel(j); fit([j, ...nbr[j].filter(([k, w]) => w >= D.cutoffs[cut]).map(([k]) => k)]); });
  legend(); draw();
}
let drag = null, moved = false;
cv.addEventListener("mousedown", e => { drag = [e.offsetX, e.offsetY, ox, oy]; moved = false; cv.style.cursor = "grabbing"; });
window.addEventListener("mouseup", e => {
  if (drag && !moved && e.target === cv) { const i = nearest(e.offsetX, e.offsetY); if (i >= 0) openPanel(i); else { selNode = null; selFam = null; panel.style.display = "none"; legend(); draw(); } }
  drag = null; cv.style.cursor = "grab";
});
cv.addEventListener("mousemove", e => {
  if (drag) { const dx = e.offsetX - drag[0], dy = e.offsetY - drag[1]; if (Math.abs(dx) + Math.abs(dy) > 3) moved = true; ox = drag[2] + dx; oy = drag[3] + dy; draw(); tip.style.display = "none"; return; }
  const i = nearest(e.offsetX, e.offsetY); if (i !== hover) { hover = i; draw(); } showTip(i, e.offsetX, e.offsetY);
});
cv.addEventListener("mouseleave", () => { hover = -1; tip.style.display = "none"; draw(); });
cv.addEventListener("wheel", e => { e.preventDefault(); const k = Math.exp(-e.deltaY * 0.0015); ox = e.offsetX - (e.offsetX - ox) * k; oy = e.offsetY - (e.offsetY - oy) * k; sc *= k; draw(); }, {passive: false});
function buildControls() {
  const cuts = document.getElementById("cuts");
  cuts.innerHTML = D.cutoffs.map((c, k) => `<button data-k="${k}">${c}${D.bench.length && D.bench.some(b => b.cutoff === c && b.best) ? " ★" : ""}</button>`).join("");
  cuts.querySelectorAll("button").forEach(b => b.onclick = () => { cut = +b.dataset.k; selFam = null; cuts.querySelectorAll("button").forEach(x => x.classList.toggle("on", x === b)); legend(); draw(); if (selNode !== null) openPanel(selNode); });
  cuts.querySelectorAll("button")[cut].classList.add("on");
  const sel = document.getElementById("colorby");
  let o = `<option value="family">family</option><option value="copies">grouped windows</option>`;
  (D.meta || []).forEach(k => o += `<option value="m:${esc(k)}">${esc(k)}</option>`);
  const group = (label, role, names) => {
    if (!names.length) return;
    o += `<optgroup label="${label}">`;
    names.forEach(k => o += `<option value="q:${esc(k)}">${role}: ${esc(k)}</option>`);
    combos(role).forEach(([k, n]) => o += `<option value="qs:${role}:${esc(k)}">${role}: ${esc(k)} (${n})</option>`);
    o += `</optgroup>`;
  };
  group("Required queries", "req", D.qreq || D.queries || []);
  group("Optional queries", "opt", D.qopt || []);
  sel.innerHTML = o; sel.onchange = () => setColorBy(sel.value);
  document.getElementById("layout").onchange = e => setLayout(e.target.value);
  ["edges", "between", "labels", "names"].forEach(id => document.getElementById(id).onchange = draw);
  STYLE_IDS.forEach(id => document.getElementById(id).oninput = () => { draw(); if (id.endsWith("Shape")) legend(); });
  document.getElementById("styleReset").onclick = () => { STYLE_IDS.forEach(id => document.getElementById(id).value = STYLE0[id]); draw(); };
  document.getElementById("single").onchange = () => { legend(); draw(); };
  document.getElementById("fit").onclick = () => fit();
  document.getElementById("clear").onclick = () => { selFam = null; selNode = null; found = new Set(); document.getElementById("search").value = ""; panel.style.display = "none"; legend(); draw(); };
  const s = document.getElementById("search");
  s.oninput = () => { const t = s.value.trim().toLowerCase(); found = new Set(); if (t) N.forEach((n, i) => { if ((n.n + " " + n.g + " " + Object.values(n.m || {}).join(" ") + " " + n.d.join(" ")).toLowerCase().includes(t)) found.add(i); }); draw(); };
  s.onkeydown = e => { if (e.key === "Enter" && found.size) fit([...found]); };
  document.getElementById("svg").onclick = exportSVG;
  try { applyEdits(JSON.parse(localStorage.getItem(STORE) || localStorage.getItem(OLD_STORE) || "{}")); } catch (e) { /* none saved */ }
  window.addEventListener("storage", ev => {               // edited in the heatmap (or another tab): follow it
    if (ev.key !== STORE) return;
    D.cutoffs.forEach((c, ci) => D.fams[ci].forEach((f, k) => { D.colors[ci][k] = ORIG.colors[ci][k]; f.label = ORIG.labels[ci][k]; }));
    try { applyEdits(JSON.parse(ev.newValue || "{}")); } catch (e) { /* ignore */ }
    edgeKey = ""; legend(); draw();
  });
  document.getElementById("famExport").onclick = () => {
    const a = document.createElement("a"); a.download = "gator_gc_network_families.json";
    a.href = URL.createObjectURL(new Blob([JSON.stringify({version: 1, families: famEdits(), meta: metaPack()}, null, 1)], {type: "application/json"})); a.click();
  };
  try { metaApply(JSON.parse(localStorage.getItem(META_STORE) || "{}")); } catch (e) { /* storage may be unavailable */ }
  document.getElementById("basis").onchange = e => { metaBasis = e.target.value; setColorBy(colorBy); legend(); };
  const ff = document.getElementById("famFile");
  document.getElementById("famImport").onclick = () => ff.click();
  ff.onchange = () => { const f = ff.files[0]; if (!f) return; f.text().then(t => {
    let n = 0; try { const j = JSON.parse(t); n = applyEdits(j.families || j) + metaApply(j.meta); } catch (e) { n = -1; }
    document.getElementById("stats").textContent = n < 0 ? "Import: not a GATOR-GC colours file" : `Import: ${n} colour/label changes applied`;
    if (n > 0) { metaChanged(); famChanged(); } ff.value = ""; }); };
  document.getElementById("famReset").onclick = () => {
    D.cutoffs.forEach((c, ci) => D.fams[ci].forEach((f, k) => { D.colors[ci][k] = ORIG.colors[ci][k]; f.label = ORIG.labels[ci][k]; }));
    Object.keys(metaCol).forEach(k => delete metaCol[k]);
    metaChanged(); famChanged();
  };
  document.getElementById("png").onclick = () => { const a = document.createElement("a"); a.download = "gator_gc_network.png"; a.href = cv.toDataURL("image/png"); a.click(); };
  document.getElementById("csv").onclick = () => {
    const c = D.cutoffs[cut], head = ["window", "genome", "grouped", "family", "family_label", "representative", "queries", ...(D.meta || [])];
    const reps = new Set(D.fams[cut].map(f => f.rep));
    const rows = N.map((n, i) => [n.n, n.g, n.c, "F" + (fam(i) + 1), famInfo(fam(i)).label, reps.has(i) ? "yes" : "no", Object.keys(n.q).join(" "), ...(D.meta || []).map(k => (n.m || {})[k] || "")]);
    const csv = [head, ...rows].map(r => r.map(v => `"${String(v).replace(/"/g, '""')}"`).join(",")).join("\n");
    const a = document.createElement("a"); a.download = `gator_gc_network_families_${c}.csv`; a.href = URL.createObjectURL(new Blob([csv], {type: "text/csv"})); a.click();
  };
  const LINK = {average: "families: average similarity between members >= cutoff", complete: "families: every pair of members >= cutoff",
                single: "families: linked by pairs >= cutoff"}[D.linkage || "average"];
  document.getElementById("sub").textContent = `${N.length} unique windows · ${D.linkage || "average"} linkage (${LINK})`
    + ` · edge scores: ${D.baseline === "subtract" ? "GFS subtract (above the query baseline)" : "GFS v1"}`;
  if (D.bench.length) {
    const b = document.getElementById("bench"); b.style.display = "block";
    b.innerHTML = `<label class="t">Agreement with your labels</label><table><tr><th>cutoff</th><th>ARI</th><th>V</th><th>purity</th></tr>` +
      D.bench.map(r => `<tr class="${r.best ? "best" : ""}"><td>${r.cutoff}</td><td>${r.ARI ?? ""}</td><td>${r.V_measure ?? ""}</td><td>${r.purity ?? ""}</td></tr>`).join("") + "</table>";
  }
}
buildControls(); legend(); window.addEventListener("resize", () => { resize(); }); resize(); fit();
</script></body></html>
"""
