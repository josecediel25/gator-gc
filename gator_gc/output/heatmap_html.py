"""Interactive clustered heatmap of the Gator focal scores (``clustermap_gfs.html``): one self-contained page with the
same clustering as ``clustermap_gfs.svg``, hover values, zoom, search, and PNG/SVG export."""
from __future__ import annotations

import base64
import json
from typing import List

import numpy as np

def _viridis() -> List[str]:
    from matplotlib import cm
    return ["#%02x%02x%02x" % tuple(int(round(255 * c)) for c in rgb[:3]) for rgb in cm.viridis.colors]


def write_heatmap_html(names: List[str], matrix: np.ndarray, icoord, dcoord, path: str, title: str) -> None:
    """``names`` and ``matrix`` in leaf order; ``matrix[i, j]`` = score of window i with window j as focal.
    ``icoord``/``dcoord``: scipy dendrogram coordinates of the same tree."""
    q = np.clip(np.round(np.asarray(matrix, dtype=np.float64) * 10000), 0, 10000).astype("<u2")
    data = {"title": title, "names": list(names), "n": len(names),
            "v": base64.b64encode(q.tobytes()).decode("ascii"),
            "ic": np.round(np.asarray(icoord), 2).tolist(), "dc": np.round(np.asarray(dcoord), 4).tolist(),
            "lut": _viridis()}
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
</style></head><body>
<div id="bar"><h1>__TITLE__</h1>
 <input type="text" id="find" placeholder="find window, Enter to zoom">
 <label><input type="checkbox" id="grid" checked> grid</label>
 <button id="fit">Fit</button><button id="png">PNG</button><button id="svg">SVG</button><button id="csv">Matrix (CSV)</button>
</div>
<div id="wrap"><canvas id="cv"></canvas><div id="tip"></div></div>
<div id="foot"></div>
<script>
const D = __DATA__;
const n = D.n, names = D.names;
const raw = Uint8Array.from(atob(D.v), c => c.charCodeAt(0));
const V = new Uint16Array(raw.buffer);                         // V[i*n+j] = score*10000, row = window, column = focal
const val = (i, j) => V[i * n + j] / 10000;
const lut = D.lut.map(h => [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)]);
const col = v => lut[Math.min(255, Math.round(v * 255))];
// the whole matrix as an n x n image: one pixel per cell, scaled up on screen
const img = document.createElement("canvas"); img.width = n; img.height = n;
{ const ictx = img.getContext("2d"), id = ictx.createImageData(n, n);
  for (let k = 0; k < n * n; k++) { const c = col(V[k] / 10000); id.data[4 * k] = c[0]; id.data[4 * k + 1] = c[1]; id.data[4 * k + 2] = c[2]; id.data[4 * k + 3] = 255; }
  ictx.putImageData(id, 0, 0); }
const cv = document.getElementById("cv"), ctx = cv.getContext("2d"), tip = document.getElementById("tip"), wrap = document.getElementById("wrap");
let W = 0, H = 0, dpr = 1, sc = 1, ox = 0, oy = 0, hi = -1, hj = -1, found = -1;
const DEND = 150, CBAR = 16;
const dmax = Math.max(1e-9, ...D.dc.flat());
function resize() { dpr = window.devicePixelRatio || 1; W = wrap.clientWidth; H = wrap.clientHeight; cv.width = W * dpr; cv.height = H * dpr; cv.style.width = W + "px"; cv.style.height = H + "px"; draw(); }
function fit() { const room = Math.min(W - DEND - 40 - labelRoom(), H - 70); sc = Math.max(room / n, 0.05); ox = DEND + 20; oy = 50; draw(); }
function labelRoom() { return Math.min(320, 7 * Math.max(...names.map(s => s.length))); }
function draw() {
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, W, H); ctx.fillStyle = "#fff"; ctx.fillRect(0, 0, W, H);
  ctx.imageSmoothingEnabled = false; ctx.drawImage(img, ox, oy, n * sc, n * sc);
  if (document.getElementById("grid").checked && sc >= 6) {
    ctx.strokeStyle = "#000"; ctx.lineWidth = 1; ctx.beginPath();
    for (let k = 0; k <= n; k++) { ctx.moveTo(ox + k * sc, oy); ctx.lineTo(ox + k * sc, oy + n * sc); ctx.moveTo(ox, oy + k * sc); ctx.lineTo(ox + n * sc, oy + k * sc); }
    ctx.stroke(); }
  drawDendro(ctx); drawLabels(ctx); drawBar(ctx);
  for (const [k, c] of [[found, "#e00"], [hi, "#fff"]]) if (k >= 0) { ctx.strokeStyle = c; ctx.lineWidth = 2; ctx.strokeRect(ox, oy + k * sc, n * sc, sc); }
  if (hj >= 0) { ctx.strokeStyle = "#fff"; ctx.lineWidth = 2; ctx.strokeRect(ox + hj * sc, oy, sc, n * sc); }
}
function drawDendro(c) {                                       // scipy coordinates: leaves at 5, 15, 25, ... ; height = distance
  c.strokeStyle = "#222"; c.lineWidth = Math.max(0.25, Math.min(1, sc / 3)); c.globalAlpha = sc < 3 ? 0.6 : 1; c.beginPath();
  for (let k = 0; k < D.ic.length; k++) {
    const ys = D.ic[k].map(y => oy + (y / 10) * sc), xs = D.dc[k].map(d => ox - 6 - (d / dmax) * (DEND - 10));
    c.moveTo(xs[0], ys[0]); for (let m = 1; m < 4; m++) c.lineTo(xs[m], ys[m]); }
  c.stroke(); c.globalAlpha = 1;
}
function drawLabels(c) {
  if (sc < 7) return;
  c.fillStyle = "#222"; c.font = `${Math.min(13, sc - 1)}px sans-serif`; c.textBaseline = "middle";
  for (let i = 0; i < n; i++) { const y = oy + (i + 0.5) * sc; if (y < 0 || y > H) continue; c.fillText(names[i], ox + n * sc + 6, y); }
}
function drawBar(c) {
  const x = 12, y = 10, w = 180;
  for (let k = 0; k < w; k++) { const q = col(k / (w - 1)); c.fillStyle = `rgb(${q})`; c.fillRect(x + k, y, 1.5, CBAR); }
  c.strokeStyle = "#444"; c.strokeRect(x, y, w, CBAR); c.fillStyle = "#222"; c.font = "11px sans-serif"; c.textBaseline = "top";
  c.fillText("0", x, y + CBAR + 2); c.fillText("1", x + w - 6, y + CBAR + 2); c.fillText("Gator focal score", x + w + 10, y + 3);
}
function cell(ev) { const r = cv.getBoundingClientRect(), x = ev.clientX - r.left, y = ev.clientY - r.top;
  const j = Math.floor((x - ox) / sc), i = Math.floor((y - oy) / sc); return [i, j, x, y]; }
cv.addEventListener("mousemove", ev => {
  if (drag) { ox += ev.movementX; oy += ev.movementY; draw(); return; }
  const [i, j, x, y] = cell(ev);
  if (i >= 0 && j >= 0 && i < n && j < n) {
    hi = i; hj = j;
    tip.innerHTML = `<b>focal</b> ${esc(names[j])}<br><b>window</b> ${esc(names[i])}<br>GFS ${val(i, j).toFixed(4)}` + (i !== j ? ` · reverse (window as focal) ${val(j, i).toFixed(4)}` : "");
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
  if (ev.key !== "Enter") return; const t = ev.target.value.trim().toLowerCase(); found = names.findIndex(s => s.toLowerCase().includes(t));
  if (found >= 0) { sc = Math.max(sc, 14); oy = H / 2 - (found + 0.5) * sc; ox = DEND + 20; } draw(); });
document.getElementById("grid").onchange = draw;
document.getElementById("fit").onclick = fit;
function download(name, href) { const a = document.createElement("a"); a.download = name; a.href = href; a.click(); }
document.getElementById("png").onclick = () => download("clustermap_gfs.png", cv.toDataURL("image/png"));
document.getElementById("csv").onclick = () => {
  const rows = [["window \\ focal", ...names].map(q).join(",")];
  for (let i = 0; i < n; i++) { const r = [q(names[i])]; for (let j = 0; j < n; j++) r.push(val(i, j)); rows.push(r.join(",")); }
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
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) out.push(`<rect x="${(x0 + j * cs).toFixed(2)}" y="${(y0 + i * cs).toFixed(2)}" width="${cs.toFixed(2)}" height="${cs.toFixed(2)}" fill="${D.lut[Math.min(255, Math.round(val(i, j) * 255))]}"/>`);
    out.push(`</g>`);
  } else out.push(`<image x="${x0}" y="${y0}" width="${side}" height="${side}" preserveAspectRatio="none" style="image-rendering:pixelated" xlink:href="${img.toDataURL("image/png")}"/>`);
  let d = "";
  for (let k = 0; k < D.ic.length; k++) { const ys = D.ic[k].map(y => y0 + (y / 10) * cs), xs = D.dc[k].map(v => x0 - 6 - (v / dmax) * (DEND - 10));
    d += `M${xs[0].toFixed(1)} ${ys[0].toFixed(1)}` + [1, 2, 3].map(m => `L${xs[m].toFixed(1)} ${ys[m].toFixed(1)}`).join(""); }
  out.push(`<path d="${d}" fill="none" stroke="#222" stroke-width="${Math.max(0.25, Math.min(1, cs / 3))}"/>`);
  if (lab) for (let i = 0; i < n; i++) out.push(`<text x="${x0 + side + 6}" y="${(y0 + (i + 0.5) * cs).toFixed(1)}" dominant-baseline="middle" font-family="Helvetica, Arial, sans-serif" font-size="${Math.min(12, cs - 1).toFixed(1)}">${esc(names[i])}</text>`);
  out.push(`<defs><linearGradient id="vir">${D.lut.filter((_, k) => k % 16 === 0 || k === 255).map((h, k, a) => `<stop offset="${(k / (a.length - 1)).toFixed(3)}" stop-color="${h}"/>`).join("")}</linearGradient></defs>`);
  out.push(`<rect x="12" y="10" width="180" height="${CBAR}" fill="url(#vir)" stroke="#444"/><text x="12" y="${CBAR + 22}" font-family="Helvetica, Arial, sans-serif" font-size="11">0</text><text x="186" y="${CBAR + 22}" font-family="Helvetica, Arial, sans-serif" font-size="11">1</text><text x="202" y="22" font-family="Helvetica, Arial, sans-serif" font-size="11">Gator focal score</text>`);
  out.push(`</svg>\n`);
  download("clustermap_gfs.svg", URL.createObjectURL(new Blob([out.join("\n")], {type: "image/svg+xml"})));
};
document.getElementById("foot").textContent = `${n} unique windows · rows: window, columns: focal window (same order) · complete linkage on the score profiles, as in clustermap_gfs.svg · hover for values, scroll to zoom, drag to move`;
window.addEventListener("resize", () => { resize(); });
resize(); fit();
</script></body></html>
"""
