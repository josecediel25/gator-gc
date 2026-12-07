"""Interactive clustered heatmap of the Gator focal scores (``clustermap_gfs.html``): one self-contained page with the
same clustering as ``clustermap_gfs.svg``, hover values, zoom, search, and PNG/SVG export."""
from __future__ import annotations

import base64
import json
from typing import Dict, List, Optional

import numpy as np

def _viridis() -> List[str]:
    from matplotlib import cm
    return ["#%02x%02x%02x" % tuple(int(round(255 * c)) for c in rgb[:3]) for rgb in cm.viridis.colors]


def _b64(m: np.ndarray) -> str:
    q = np.clip(np.round(np.asarray(m, dtype=np.float64) * 10000), 0, 10000).astype("<u2")
    return base64.b64encode(q.tobytes()).decode("ascii")


def write_heatmap_html(names: List[str], matrix: np.ndarray, trees: Dict[str, tuple], path: str, title: str,
                       families=None, baselines=None, mode: str = "v1", above: Optional[np.ndarray] = None) -> None:
    """``names`` in any fixed order; ``matrix[i, j]`` = v1 score of window i with window j as focal (same order).
    ``trees``: score type ("v1", "subtract") -> (leaf order, icoord, dcoord) of its scipy dendrogram, so the page can
    order rows by either tree. ``families``: the network's families ({cutoffs, windows, labels[cut][window],
    names[cut][family], colors[cut][family]}) for the strip and the "order by network family" view. ``above``: the
    scores above the query baseline (a run made with --gfs-baseline subtract stores them, pairwise); else ``baselines``
    (window -> query baseline) let the page compute them per window. ``mode``: the values shown first."""
    data = {"title": title, "names": list(names), "n": len(names), "v": _b64(matrix),
            "s": _b64(above) if above is not None else None,
            "trees": {k: {"leaves": [int(x) for x in t[0]], "ic": np.round(np.asarray(t[1]), 2).tolist(),
                          "dc": np.round(np.asarray(t[2]), 4).tolist()} for k, t in trees.items()},
            "lut": _viridis(), "fam": None, "base": None, "mode": mode}
    if baselines:
        b = [baselines.get(nm) for nm in names]
        if all(x is not None for x in b):
            data["base"] = [round(float(x), 6) for x in b]
    if families:
        where = {w: k for k, w in enumerate(families["windows"])}
        rows = [where.get(nm, -1) for nm in names]
        data["fam"] = {"cutoffs": families["cutoffs"],
                       "of": [[lab[r] if r >= 0 else -1 for r in rows] for lab in families["labels"]],
                       "names": families["names"], "colors": families["colors"],
                       "key": f"gator-gc-families:{families.get('run', '')}:{families.get('linkage', 'average')}:"
                              f"{families.get('baseline', 'v1')}"}
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(TEMPLATE.replace("__TITLE__", title.replace("<", "&lt;")).replace("__DATA__", payload))


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>__TITLE__</title>
<style>
 body{margin:0;font:13px -apple-system,Segoe UI,Helvetica,Arial,sans-serif;color:#222;display:flex;flex-direction:column;height:100vh}
 #bar{display:flex;gap:10px;align-items:center;padding:8px 12px;border-bottom:1px solid #ddd;background:#fafafa;flex-wrap:wrap}
 #bar h1{font-size:15px;margin:0 8px 0 0} #bar input[type=text]{width:220px;padding:4px 6px}
 button{padding:4px 10px;border:1px solid #bbb;background:#fff;border-radius:4px;cursor:pointer} button:hover{background:#eee}
 #wrap{flex:1;position:relative;overflow:hidden} canvas{display:block}
 #tip{position:absolute;pointer-events:none;background:#fff;border:1px solid #999;border-radius:4px;padding:6px 8px;
      box-shadow:0 2px 6px #0002;display:none;max-width:520px;line-height:1.45}
 #foot{padding:4px 12px;color:#666;font-size:12px;border-top:1px solid #eee}
 #fpanel{position:absolute;right:10px;top:10px;width:330px;max-height:80%;overflow-y:auto;background:#fff;border:1px solid #bbb;
         border-radius:6px;box-shadow:0 2px 8px #0003;padding:8px 10px;display:none;z-index:5}
 #fpanel .row{display:flex;gap:6px;align-items:center;margin:3px 0} #fpanel .row input[type=text]{flex:1;padding:2px 4px}
 #fpanel .row input[type=color]{width:28px;height:22px;padding:0;border:none} #fpanel .n{color:#888;font-size:11px;width:28px;text-align:right}
</style></head><body>
<div id="bar"><h1>__TITLE__</h1>
 <input type="text" id="find" placeholder="find window, Enter to zoom">
 <label><input type="checkbox" id="grid" checked> grid</label>
 <label id="baseBox">values <select id="baseMode" autocomplete="off"><option value="v1">GFS v1</option><option value="subtract">GFS subtract</option></select></label>
 <label>colours <select id="scale" autocomplete="off"><option value="data">lowest to highest score (as 1.x)</option><option value="fixed">0 to 1</option></select></label>
 <label>order rows by <select id="order" autocomplete="off"><option value="tree">clustering of the scores</option><option value="family">network family</option></select></label>
 <label id="famBox">network families at cutoff <select id="famCut" autocomplete="off"></select></label>
 <button id="famBtn">Families…</button>
 <button id="fit">Fit</button><button id="png">PNG</button><button id="svg">SVG</button><button id="csv">Matrix (CSV)</button>
</div>
<div id="wrap"><canvas id="cv"></canvas><div id="tip"></div><div id="fpanel"></div></div>
<input type="file" id="famFile" accept=".json,application/json" style="display:none">
<div id="foot"></div>
<script>
const D = __DATA__;
const n = D.n, NAMES = D.names;
const dec = b => new Uint16Array(Uint8Array.from(atob(b), c => c.charCodeAt(0)).buffer);
const V = dec(D.v), S = D.s ? dec(D.s) : null;               // [a*n+b]: window a, focal b (stored order); x10000
const baseSel = document.getElementById("baseMode"), orderSel = document.getElementById("order");
const HAS_SUB = !!(S || D.base);
if (HAS_SUB) baseSel.value = D.mode === "subtract" ? "subtract" : "v1"; else document.getElementById("baseBox").style.display = "none";
const sub = () => HAS_SUB && baseSel.value === "subtract";
const g1 = (a, b) => V[a * n + b] / 10000;                     // v1 score, stored order
const gs = (a, b) => {                                        // score above the query baseline, stored order
  if (S) return S[a * n + b] / 10000;                          // pairwise, as the run computed it
  const bb = D.base[b], r = 1 - bb, g = g1(a, b);              // else each focal's own baseline
  return r > 1e-9 ? Math.min(1, Math.max(0, (g - bb) / r)) : (g >= 1 - 1e-9 ? 1 : 0); };
// display order: P[i] = stored index of the window on row (and column) i
let P = [], T = null;
const val = (i, j) => sub() ? gs(P[i], P[j]) : g1(P[i], P[j]);
const names = i => NAMES[P[i]];
const lut = D.lut.map(h => [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)]);
const col = v => lut[Math.min(255, Math.max(0, Math.round(v * 255)))];
// colour scale: from the lowest to the highest score shown (seaborn's default, as in GATOR-GC 1.x), or fixed 0 to 1
// (comparable between runs and between the two score types)
const scaleSel = document.getElementById("scale"), RANGE = {};
function range() {
  if (scaleSel.value === "fixed") return [0, 1];
  const key = sub() ? "s" : "v";
  if (!RANGE[key]) { let lo = Infinity, hi = -Infinity;
    for (let a = 0; a < n; a++) for (let b = 0; b < n; b++) { const v = sub() ? gs(a, b) : g1(a, b); if (v < lo) lo = v; if (v > hi) hi = v; }
    RANGE[key] = hi - lo > 1e-9 ? [lo, hi] : [0, 1]; }
  return RANGE[key];
}
const colv = v => { const [lo, hi] = range(); return col((v - lo) / (hi - lo)); };
const hexv = v => { const [lo, hi] = range(); return D.lut[Math.min(255, Math.max(0, Math.round((v - lo) / (hi - lo) * 255)))]; };
const fmt = x => (Math.round(x * 100) / 100).toString();
const img = document.createElement("canvas"); img.width = n; img.height = n;   // one pixel per cell, scaled on screen
function paint() { const ictx = img.getContext("2d"), id = ictx.createImageData(n, n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const k = i * n + j, c = colv(val(i, j));
    id.data[4 * k] = c[0]; id.data[4 * k + 1] = c[1]; id.data[4 * k + 2] = c[2]; id.data[4 * k + 3] = 255; }
  ictx.putImageData(id, 0, 0); }
const cv = document.getElementById("cv"), ctx = cv.getContext("2d"), tip = document.getElementById("tip"), wrap = document.getElementById("wrap");
let W = 0, H = 0, dpr = 1, sc = 1, ox = 0, oy = 0, hi = -1, hj = -1, found = -1;
const DEND = 150, CBAR = 16, STRIP = 12;
const F = D.fam;                                               // the network's families (gator_network), if available
const famSel = document.getElementById("famCut");
if (F) { famSel.innerHTML = `<option value="-1">none</option>` + F.cutoffs.map((c, k) => `<option value="${k}">${c}</option>`).join("");
         famSel.value = String(Math.floor(F.cutoffs.length / 2)); }
else { document.getElementById("famBox").style.display = "none"; orderSel.querySelector('[value="family"]').disabled = true; }
const fcut = () => F ? +famSel.value : -1;
const famAt = a => fcut() >= 0 ? F.of[fcut()][a] : -1;      // stored index -> family
const famOf = i => famAt(P[i]);
const famColor = i => { const f = famOf(i); return f >= 0 ? F.colors[fcut()][f] : "#fff"; };
const famName = i => { const f = famOf(i); return f >= 0 ? `F${f + 1}: ${F.names[fcut()][f]}` : ""; };
const stripW = () => fcut() >= 0 ? STRIP + 4 : 0;
const byFamily = () => orderSel.value === "family" && fcut() >= 0;
function arrange() {                                           // rows by a tree, or by network family (tree order inside)
  T = D.trees[sub() && D.trees.subtract ? "subtract" : "v1"];
  P = T.leaves.slice();
  if (byFamily()) {
    const rank = new Array(n); P.forEach((a, k) => rank[a] = k);
    const size = {}; for (let a = 0; a < n; a++) { const f = famAt(a); size[f] = (size[f] || 0) + 1; }
    const key = a => { const f = famAt(a); return f < 0 || size[f] < 2 ? [1, 0, 0] : [0, -size[f], f]; };
    P.sort((a, b) => { const x = key(a), y = key(b); return x[0] - y[0] || x[1] - y[1] || x[2] - y[2] || rank[a] - rank[b]; });
  }
  paint();
}
const dmax = () => Math.max(1e-9, ...T.dc.flat());
function resize() { dpr = window.devicePixelRatio || 1; W = wrap.clientWidth; H = wrap.clientHeight; cv.width = W * dpr; cv.height = H * dpr; cv.style.width = W + "px"; cv.style.height = H + "px"; draw(); }
function fit() { const room = Math.min(W - DEND - 40 - labelRoom(), H - 70); sc = Math.max(room / n, 0.05); ox = DEND + 20; oy = 50; draw(); }
function labelRoom() { return Math.min(320, 7 * Math.max(...NAMES.map(s => s.length))); }
function draw() {
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, W, H); ctx.fillStyle = "#fff"; ctx.fillRect(0, 0, W, H);
  ctx.imageSmoothingEnabled = false; ctx.drawImage(img, ox, oy, n * sc, n * sc);
  if (document.getElementById("grid").checked && sc >= 6) {
    ctx.strokeStyle = "#000"; ctx.lineWidth = 1; ctx.beginPath();
    for (let k = 0; k <= n; k++) { ctx.moveTo(ox + k * sc, oy); ctx.lineTo(ox + k * sc, oy + n * sc); ctx.moveTo(ox, oy + k * sc); ctx.lineTo(ox + n * sc, oy + k * sc); }
    ctx.stroke(); }
  drawStrip(ctx); if (byFamily()) drawBlocks(ctx); else drawDendro(ctx); drawLabels(ctx); drawBar(ctx);
  for (const [k, c] of [[found, "#e00"], [hi, "#fff"]]) if (k >= 0) { ctx.strokeStyle = c; ctx.lineWidth = 2; ctx.strokeRect(ox, oy + k * sc, n * sc, sc); }
  if (hj >= 0) { ctx.strokeStyle = "#fff"; ctx.lineWidth = 2; ctx.strokeRect(ox + hj * sc, oy, sc, n * sc); }
}
function drawStrip(c) {                                       // each row's network family, in the network's colours
  if (fcut() < 0) return;
  for (let i = 0; i < n; i++) { const y = oy + i * sc; if (y + sc < 0 || y > H) continue;
    c.fillStyle = famColor(i); c.fillRect(ox - STRIP - 2, y, STRIP, Math.max(sc, 0.5)); }
}
function blocks() {                                            // [start, end) of each family's rows, in family order
  const out = []; let s = 0;
  for (let i = 1; i <= n; i++) if (i === n || famOf(i) !== famOf(s) || famOf(s) < 0) { out.push([s, i]); s = i; }
  return out.filter(([a, b]) => b - a > 1);
}
function drawBlocks(c) {                                       // family order: a box around each family's square
  c.strokeStyle = "#fff"; c.lineWidth = Math.max(1, Math.min(2.5, sc / 3));
  for (const [a, b] of blocks()) c.strokeRect(ox + a * sc, oy + a * sc, (b - a) * sc, (b - a) * sc);
}
function drawDendro(c) {                                       // scipy coordinates: leaves at 5, 15, 25, ... ; height = distance
  c.strokeStyle = "#222"; c.lineWidth = Math.max(0.25, Math.min(1, sc / 3)); c.globalAlpha = sc < 3 ? 0.6 : 1; c.beginPath();
  const dm = dmax();
  for (let k = 0; k < T.ic.length; k++) {
    const ys = T.ic[k].map(y => oy + (y / 10) * sc), xs = T.dc[k].map(d => ox - 6 - stripW() - (d / dm) * (DEND - 10));
    c.moveTo(xs[0], ys[0]); for (let m = 1; m < 4; m++) c.lineTo(xs[m], ys[m]); }
  c.stroke(); c.globalAlpha = 1;
}
function drawLabels(c) {
  if (sc < 7) return;
  c.fillStyle = "#222"; c.font = `${Math.min(13, sc - 1)}px sans-serif`; c.textBaseline = "middle";
  for (let i = 0; i < n; i++) { const y = oy + (i + 0.5) * sc; if (y < 0 || y > H) continue; c.fillText(names(i), ox + n * sc + 6, y); }
}
const scoreName = () => sub() ? "GFS subtract (Gator focal score above the query baseline)" : "GFS v1 (Gator focal score)";
function drawBar(c) {
  const x = 12, y = 10, w = 180;
  for (let k = 0; k < w; k++) { const q = col(k / (w - 1)); c.fillStyle = `rgb(${q})`; c.fillRect(x + k, y, 1.5, CBAR); }
  c.strokeStyle = "#444"; c.strokeRect(x, y, w, CBAR); c.fillStyle = "#222"; c.font = "11px sans-serif"; c.textBaseline = "top";
  const [lo, hi] = range(); c.fillText(fmt(lo), x, y + CBAR + 2); c.textAlign = "right"; c.fillText(fmt(hi), x + w, y + CBAR + 2); c.textAlign = "left"; c.fillText(scoreName(), x + w + 10, y + 3);
}
function cell(ev) { const r = cv.getBoundingClientRect(), x = ev.clientX - r.left, y = ev.clientY - r.top;
  const j = Math.floor((x - ox) / sc), i = Math.floor((y - oy) / sc); return [i, j, x, y]; }
cv.addEventListener("mousemove", ev => {
  if (drag) { ox += ev.movementX; oy += ev.movementY; draw(); return; }
  const [i, j, x, y] = cell(ev);
  if (i >= 0 && j >= 0 && i < n && j < n) {
    hi = i; hj = j; const a = P[i], b = P[j];
    tip.innerHTML = `<b>focal</b> ${esc(names(j))}<br><b>window</b> ${esc(names(i))}<br>GFS v1 ${g1(a, b).toFixed(4)}`
      + (HAS_SUB ? ` · GFS subtract ${gs(a, b).toFixed(4)}` + (S ? "" : ` (focal baseline ${D.base[b].toFixed(3)})`) : "")
      + (i !== j ? `<br>reverse (window as focal): GFS v1 ${g1(b, a).toFixed(4)}` + (HAS_SUB ? ` · GFS subtract ${gs(b, a).toFixed(4)}` : "") : "")
      + (fcut() >= 0 ? `<br><b>network family</b> (cutoff ${F.cutoffs[fcut()]}): window ${esc(famName(i)) || "-"}`
         + (famOf(i) === famOf(j) ? " · same family as the focal" : ` · focal ${esc(famName(j)) || "-"}`) : "");
    tip.style.display = "block"; tip.style.left = Math.min(x + 14, W - 380) + "px"; tip.style.top = (y + 14) + "px";
  } else { hi = hj = -1; tip.style.display = "none"; }
  draw();
});
cv.addEventListener("mouseleave", () => { hi = hj = -1; tip.style.display = "none"; draw(); });
let drag = false;
cv.addEventListener("mousedown", () => { drag = true; tip.style.display = "none"; });
window.addEventListener("mouseup", () => { drag = false; });
cv.addEventListener("wheel", ev => { ev.preventDefault(); const r = cv.getBoundingClientRect(), x = ev.clientX - r.left, y = ev.clientY - r.top;
  const f = Math.exp(-ev.deltaY * 0.0015), s2 = Math.min(Math.max(sc * f, 0.02), 80); ox = x - (x - ox) * s2 / sc; oy = y - (y - oy) * s2 / sc; sc = s2; draw(); }, {passive: false});
const esc = s => String(s).replace(/[&<>]/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;"}[c]));
document.getElementById("find").addEventListener("keydown", ev => {
  if (ev.key !== "Enter") return; const t = ev.target.value.trim().toLowerCase(); found = P.findIndex(a => NAMES[a].toLowerCase().includes(t));
  if (found >= 0) { sc = Math.max(sc, 14); oy = H / 2 - (found + 0.5) * sc; ox = DEND + 20; } draw(); });
document.getElementById("grid").onchange = draw;
document.getElementById("fit").onclick = fit;
baseSel.onchange = () => { arrange(); foot(); draw(); };
scaleSel.onchange = () => { paint(); draw(); };       // the other score type: its values and its tree
orderSel.onchange = () => { arrange(); foot(); draw(); };
famSel.onchange = () => { if (byFamily()) arrange(); foot(); famPanel(false); draw(); };
// family colours and labels: edited here or on the network page, saved in this browser under one key per run (the two
// pages follow each other's edits, also live when both are open), and exported/imported as the network page's file
if (!F) document.getElementById("famBtn").style.display = "none";
const ORIG = F ? {colors: F.colors.map(c => c.slice()), names: F.names.map(c => c.slice())} : null;
function famEdits() {
  const out = {};
  F.cutoffs.forEach((c, ci) => F.names[ci].forEach((nm, k) => { const e = {};
    if (F.colors[ci][k] !== ORIG.colors[ci][k]) e.color = F.colors[ci][k];
    if (nm !== ORIG.names[ci][k]) e.label = nm;
    if (Object.keys(e).length) (out[c] = out[c] || {})["F" + (k + 1)] = e; }));
  return out;
}
function applyEdits(edits, reset) {
  let n = 0;
  if (reset) F.cutoffs.forEach((c, ci) => { F.colors[ci] = ORIG.colors[ci].slice(); F.names[ci] = ORIG.names[ci].slice(); });
  F.cutoffs.forEach((c, ci) => Object.entries((edits || {})[c] || {}).forEach(([fid, e]) => {
    const k = parseInt(String(fid).replace(/^F/, ""), 10) - 1;
    if (!(k >= 0 && k < F.names[ci].length)) return;
    if (e.color && /^#[0-9a-f]{6}$/i.test(e.color)) { F.colors[ci][k] = e.color; n++; }
    if (typeof e.label === "string" && e.label.trim()) { F.names[ci][k] = e.label.trim(); n++; } }));
  return n;
}
function famSave() { try { localStorage.setItem(F.key, JSON.stringify(famEdits())); } catch (e) { /* storage unavailable */ } }
if (F) {
  try { applyEdits(JSON.parse(localStorage.getItem(F.key) || "{}")); } catch (e) { /* none saved */ }
  window.addEventListener("storage", ev => { if (ev.key !== F.key) return;
    try { applyEdits(JSON.parse(ev.newValue || "{}"), true); } catch (e) { /* ignore */ } famPanel(false); draw(); });
}
const fpanel = document.getElementById("fpanel");
const hex6 = c => /^#[0-9a-f]{6}$/i.test(c) ? c : /^#[0-9a-f]{3}$/i.test(c) ? "#" + [...c.slice(1)].map(x => x + x).join("") : "#888888";
function famPanel(toggle) {
  if (!F) return;
  if (toggle) fpanel.style.display = fpanel.style.display === "block" ? "none" : "block";
  if (fpanel.style.display !== "block") return;
  const ci = fcut() >= 0 ? fcut() : Math.floor(F.cutoffs.length / 2), count = {};
  F.of[ci].forEach(f => { if (f >= 0) count[f] = (count[f] || 0) + 1; });
  const fams = Object.keys(count).map(Number).filter(f => count[f] > 1).sort((a, b) => count[b] - count[a] || a - b);
  fpanel.innerHTML = `<b>Families at cutoff ${F.cutoffs[ci]}</b> <span style="color:#888">(shared with the network page)</span>`
    + fams.map(f => `<div class="row"><input type="color" data-f="${f}" value="${hex6(F.colors[ci][f])}"><span>F${f + 1}</span>`
      + `<input type="text" data-f="${f}" value="${esc(F.names[ci][f])}"><span class="n">${count[f]}</span></div>`).join("")
    + `<div class="row" style="margin-top:8px"><button id="fExp">Export</button><button id="fImp">Import</button><button id="fRes">Reset</button><button id="fClose">Close</button></div><div id="fMsg" style="color:#666;font-size:12px"></div>`;
  fpanel.querySelectorAll('input[type=color]').forEach(el => el.oninput = () => { F.colors[ci][+el.dataset.f] = el.value; famSave(); draw(); });
  fpanel.querySelectorAll('input[type=text]').forEach(el => el.onchange = () => { if (el.value.trim()) { F.names[ci][+el.dataset.f] = el.value.trim(); famSave(); draw(); } });
  fpanel.querySelector("#fExp").onclick = () => download("gator_gc_network_families.json",
    URL.createObjectURL(new Blob([JSON.stringify({version: 1, families: famEdits()}, null, 1)], {type: "application/json"})));
  fpanel.querySelector("#fImp").onclick = () => document.getElementById("famFile").click();
  fpanel.querySelector("#fRes").onclick = () => { applyEdits({}, true); famSave(); famPanel(false); draw(); };
  fpanel.querySelector("#fClose").onclick = () => { fpanel.style.display = "none"; };
}
document.getElementById("famBtn").onclick = () => famPanel(true);
document.getElementById("famFile").onchange = ev => { const f = ev.target.files[0]; if (!f) return; f.text().then(t => {
  let n = 0; try { const j = JSON.parse(t); n = applyEdits(j.families || j); } catch (e) { n = -1; }
  if (n > 0) famSave(); famPanel(false); draw();
  const m = document.getElementById("fMsg"); if (m) m.textContent = n < 0 ? "Not a GATOR-GC families file" : `${n} colour/label changes applied`;
  ev.target.value = ""; }); };
function download(name, href) { const a = document.createElement("a"); a.download = name; a.href = href; a.click(); }
document.getElementById("png").onclick = () => download("clustermap_gfs.png", cv.toDataURL("image/png"));
document.getElementById("csv").onclick = () => {
  const rows = [["window \\ focal", ...P.map(a => NAMES[a])].map(q).join(",")];
  for (let i = 0; i < n; i++) { const r = [q(names(i))]; for (let j = 0; j < n; j++) r.push(val(i, j)); rows.push(r.join(",")); }
  download("clustermap_gfs.csv", URL.createObjectURL(new Blob([rows.join("\n")], {type: "text/csv"})));
};
const q = s => `"${String(s).replace(/"/g, '""')}"`;
// SVG of the whole heatmap: cells as rectangles up to 400 windows, above that as one embedded pixel image (crisp, small)
document.getElementById("svg").onclick = () => {
  const cs = Math.max(4, Math.min(40, 800 / n)), x0 = DEND + 20, y0 = 50, side = n * cs, lab = cs >= 6 ? labelRoom() : 0;
  const Wd = x0 + side + lab + 20, Hd = y0 + side + 20, out = [];
  out.push(`<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="${Wd}" height="${Hd}" viewBox="0 0 ${Wd} ${Hd}">`);
  out.push(`<rect width="100%" height="100%" fill="#fff"/>`);
  if (n <= 400) {
    out.push(`<g shape-rendering="crispEdges"${n <= 120 ? ` stroke="#000" stroke-width="0.5"` : ""}>`);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) out.push(`<rect x="${(x0 + j * cs).toFixed(2)}" y="${(y0 + i * cs).toFixed(2)}" width="${cs.toFixed(2)}" height="${cs.toFixed(2)}" fill="${hexv(val(i, j))}"/>`);
    out.push(`</g>`);
  } else out.push(`<image x="${x0}" y="${y0}" width="${side}" height="${side}" preserveAspectRatio="none" style="image-rendering:pixelated" xlink:href="${img.toDataURL("image/png")}"/>`);
  if (fcut() >= 0) { out.push(`<g shape-rendering="crispEdges">`);
    for (let i = 0; i < n; i++) out.push(`<rect x="${x0 - STRIP - 2}" y="${(y0 + i * cs).toFixed(2)}" width="${STRIP}" height="${cs.toFixed(2)}" fill="${famColor(i)}"><title>${esc(famName(i))}</title></rect>`);
    out.push(`</g>`); }
  if (byFamily()) {
    for (const [a, b] of blocks()) out.push(`<rect x="${(x0 + a * cs).toFixed(2)}" y="${(y0 + a * cs).toFixed(2)}" width="${((b - a) * cs).toFixed(2)}" height="${((b - a) * cs).toFixed(2)}" fill="none" stroke="#fff" stroke-width="${Math.max(1, Math.min(2.5, cs / 3))}"/>`);
  } else {
    let d = ""; const dm = dmax();
    for (let k = 0; k < T.ic.length; k++) { const ys = T.ic[k].map(y => y0 + (y / 10) * cs), xs = T.dc[k].map(v => x0 - 6 - stripW() - (v / dm) * (DEND - 10));
      d += `M${xs[0].toFixed(1)} ${ys[0].toFixed(1)}` + [1, 2, 3].map(m => `L${xs[m].toFixed(1)} ${ys[m].toFixed(1)}`).join(""); }
    out.push(`<path d="${d}" fill="none" stroke="#222" stroke-width="${Math.max(0.25, Math.min(1, cs / 3))}"/>`);
  }
  if (lab) for (let i = 0; i < n; i++) out.push(`<text x="${x0 + side + 6}" y="${(y0 + (i + 0.5) * cs).toFixed(1)}" dominant-baseline="middle" font-family="Helvetica, Arial, sans-serif" font-size="${Math.min(12, cs - 1).toFixed(1)}">${esc(names(i))}</text>`);
  out.push(`<defs><linearGradient id="vir">${D.lut.filter((_, k) => k % 16 === 0 || k === 255).map((h, k, a) => `<stop offset="${(k / (a.length - 1)).toFixed(3)}" stop-color="${h}"/>`).join("")}</linearGradient></defs>`);
  out.push(`<rect x="12" y="10" width="180" height="${CBAR}" fill="url(#vir)" stroke="#444"/><text x="12" y="${CBAR + 22}" font-family="Helvetica, Arial, sans-serif" font-size="11">${fmt(range()[0])}</text><text x="192" y="${CBAR + 22}" text-anchor="end" font-family="Helvetica, Arial, sans-serif" font-size="11">${fmt(range()[1])}</text><text x="202" y="22" font-family="Helvetica, Arial, sans-serif" font-size="11">${scoreName()}</text>`);
  out.push(`</svg>\n`);
  download("clustermap_gfs.svg", URL.createObjectURL(new Blob([out.join("\n")], {type: "image/svg+xml"})));
};
function foot() {
  document.getElementById("foot").textContent = `${n} unique windows · rows: window, columns: focal window (same order) · `
    + (byFamily() ? `rows grouped by network family at cutoff ${F.cutoffs[fcut()]} (largest first; boxes: families; inside a family, the clustering's order)`
                  : `complete linkage on each window's row of ${sub() ? "GFS subtract" : "GFS v1"} scores`)
    + (F ? " · left strip: the window's family in gator_network (same scores, linkage and colours)" : "") + " · hover for values, scroll to zoom, drag to move";
}
window.addEventListener("resize", () => { resize(); });
arrange(); foot(); resize(); fit();
// a browser can put the menus back as they were (reload, back/forward) without telling the page: redraw from them
window.addEventListener("pageshow", () => { arrange(); foot(); draw(); });
</script></body></html>
"""
