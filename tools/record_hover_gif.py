#!/usr/bin/env python3
"""Record a GIF of the mouse hovering over genes (and a homology link) of a GATOR-GC HTML figure.

The figures written by gator-gc are self-contained HTML pages: hovering a gene shows its annotation. GitHub cannot run
them inside a README, so a short GIF of a real hover is the next best thing. Developer tool, not part of the package:

    pip install playwright pillow && playwright install chromium
    python tools/record_hover_gif.py example/results/gator_neighborhoods_plots/window_4--genomic_neighborhoods.html \
        -o images/hover_demo.gif

By default it hovers the named genes (``gene`` column) of the first track, then one homology link between the first two
tracks, then the first gene's row in the features table below the figure (``--no-table`` to leave the table out). Choose the
genes with ``--genes pigC pigE`` (matches the gene name or the protein id). It records at twice the screen's pixel density
(``--scale 2``) and writes a 1200-pixel-wide GIF: sharp on high-resolution screens.
"""
from __future__ import annotations

import argparse
import io
import sys
from pathlib import Path

CURSOR = ("<svg xmlns='http://www.w3.org/2000/svg' width='22' height='22' viewBox='0 0 22 22'><path d='M3 2 L3 17 L7 13 "
          "L10 20 L13 19 L10 12 L16 12 Z' fill='white' stroke='black' stroke-width='1.5' stroke-linejoin='round'/></svg>")


def _hit_point(page, gid: str):
    """A point inside the element ``gid`` that really belongs to it (links overlap, so the box centre may not)."""
    return page.evaluate(
        """(gid) => {
            const path = document.querySelector('#' + gid + ' path');
            if (!path) return null;
            const r = path.getBoundingClientRect();
            for (const fy of [0.5, 0.35, 0.65, 0.2, 0.8]) for (const fx of [0.5, 0.3, 0.7, 0.15, 0.85]) {
                const x = r.x + r.width * fx, y = r.y + r.height * fy;
                const el = document.elementFromPoint(x, y);
                if (el && el.closest('g') && el.closest('g').id === gid) return [x, y];
            }
            return null;
        }""", gid)


def _pick_targets(page, genes, n_genes: int, with_link: bool):
    """[(kind, element id, label)] in the order they will be hovered."""
    feats = page.evaluate("() => Object.values(FEATURES_JSON)")
    links = page.evaluate("() => Object.entries(LINKS_JSON)") if with_link else []
    tracks = page.evaluate(
        """() => { const y = {}; for (const f of Object.values(FEATURES_JSON)) { const r = document.querySelector('#' + f.gid +
        ' path').getBoundingClientRect(); (y[f.track] = y[f.track] || []).push(r.y); }
        return Object.entries(y).map(([t, v]) => [t, v.reduce((a, b) => a + b) / v.length]).sort((a, b) => a[1] - b[1]).map(x => x[0]); }""")
    first = [f for f in feats if f["track"] == tracks[0]]
    first.sort(key=lambda f: f["start"])
    if genes:
        chosen = [f for g in genes for f in first if g in (f["gene"], f["protein_id"])]
    else:
        chosen = [f for f in first if f["gene"] not in ("na", "", None)][:n_genes]
    if not chosen:
        sys.exit("no gene to hover: this figure has no gene names; use --genes with protein ids")
    out = [("feature", f["gid"], f["gene"] if f["gene"] != "na" else f["protein_id"]) for f in chosen]
    _pick_targets.first_protein = chosen[0]["protein_id"]
    if links and len(tracks) > 1:
        wanted = [(a, b) for (_, l) in links for a, b in [(l["track1"], l["track2"])] if {a, b} == {tracks[0], tracks[1]}]
        mid = (chosen[0]["start"] + chosen[-1]["end"]) / 2
        cand = [(abs((l["start1"] + l["end1"]) / 2 - mid) if l["track1"] == tracks[0] else 1e12, gid)
                for gid, l in links if {l["track1"], l["track2"]} == {tracks[0], tracks[1]}]
        if wanted and cand:
            out.append(("link", min(cand)[1], "homology link"))
    return out


def _row_point(page, protein_id: str):
    """The middle of the features-table row of ``protein_id`` (None if the table or the row is not there)."""
    return page.evaluate(
        """(pid) => { for (const row of document.querySelectorAll('.tabulator-row')) {
            const c = row.querySelector('[tabulator-field="protein_id"]');
            if (c && c.textContent.trim() === pid) { const r = row.getBoundingClientRect(); return [r.x + r.width * 0.35, r.y + r.height / 2]; } }
            return null; }""", protein_id)


def record(html: Path, out: Path, genes, n_genes: int, with_link: bool, width: int, fps: int, hold: int, scale: float,
           table: bool = True) -> int:
    from PIL import Image
    from playwright.sync_api import sync_playwright

    frames = []
    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page(viewport={"width": 1500, "height": 1000}, device_scale_factor=scale)
        page.goto(html.resolve().as_uri())
        page.wait_for_selector("svg g[id^=Feature]", timeout=15000)
        page.wait_for_timeout(500)
        if table and page.locator("#tabulator").count():                 # make the whole page visible: figure and table
            page.set_viewport_size({"width": 1500, "height": page.evaluate("() => document.body.scrollHeight") + 20})
            page.wait_for_timeout(300)
        else:
            table = False
        targets = _pick_targets(page, genes, n_genes, with_link)
        box = page.evaluate("""() => { const s = [...document.querySelectorAll('svg')].filter(e => e.getBoundingClientRect().width > 400)[0];
                                       const r = s.getBoundingClientRect(); return [r.x, r.y, r.width, r.height]; }""")
        if table:
            t = page.evaluate("() => { const r = document.querySelector('#tabulator').getBoundingClientRect(); return [r.x, r.y, r.width, r.height]; }")
            x0, y0 = min(box[0], t[0]), min(box[1], t[1])
            box = [x0, y0, max(box[0] + box[2], t[0] + t[2]) - x0, max(box[1] + box[3], t[1] + t[3]) - y0]
        clip = {"x": max(box[0] - 4, 0), "y": max(box[1] - 4, 0), "width": box[2] + 8, "height": box[3] + 8}
        page.evaluate("""(svg) => { const c = document.createElement('div'); c.id = 'demo-cursor';
            c.style.cssText = 'position:fixed;left:0;top:0;width:22px;height:22px;pointer-events:none;z-index:2147483647';
            c.innerHTML = svg; document.body.appendChild(c); }""", CURSOR)

        def snap():
            png = page.screenshot(clip=clip, type="png")
            frames.append(Image.open(io.BytesIO(png)).convert("RGB"))

        def move(x, y, steps):
            cx, cy = pos
            for i in range(1, steps + 1):
                t = i / steps
                t = t * t * (3 - 2 * t)                                     # ease in/out
                nx, ny = cx + (x - cx) * t, cy + (y - cy) * t
                page.mouse.move(nx, ny)
                page.evaluate("([x, y]) => { const c = document.getElementById('demo-cursor'); c.style.left = x + 'px'; c.style.top = y + 'px'; }", [nx, ny])
                snap()
            return (x, y)

        pos = (clip["x"] + 40, clip["y"] + 40)
        page.mouse.move(*pos)
        page.evaluate("([x, y]) => { const c = document.getElementById('demo-cursor'); c.style.left = x + 'px'; c.style.top = y + 'px'; }", list(pos))
        for _ in range(3):
            snap()
        for kind, gid, label in targets:
            point = _hit_point(page, gid)
            if point is None:
                print(f"  skipped {label}: no visible point", file=sys.stderr)
                continue
            pos = move(point[0], point[1], 8)
            try:
                page.wait_for_selector(".tippy-box", timeout=4000)
            except Exception:
                sys.exit("the tooltip never appeared: the figure's scripts did not load (is this a gator-gc HTML figure?)")
            page.wait_for_timeout(150)
            for _ in range(hold):
                snap()
            print(f"  hovered {kind}: {label}")
        row = _row_point(page, _pick_targets.first_protein) if table else None
        if row is not None:                                                  # the same gene in the features table
            pos = move(row[0], row[1], 10)
            page.wait_for_timeout(150)
            for _ in range(hold):
                snap()
            print(f"  hovered its table row: {_pick_targets.first_protein}")
        pos = move(clip["x"] + 40, clip["y"] + 40, 6)
        for _ in range(3):
            snap()
        browser.close()

    height = round(frames[0].height * width / frames[0].width)
    small = [f.resize((width, height), Image.LANCZOS) for f in frames]
    picks = small[:: max(len(small) // 12, 1)][:12]                      # one palette for all frames, from 12 of them
    sample = Image.new("RGB", (width, height * len(picks)))
    for i, f in enumerate(picks):
        sample.paste(f, (0, i * height))
    palette = sample.quantize(colors=256, method=Image.Quantize.MAXCOVERAGE, dither=Image.Dither.NONE)
    quant = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in small]
    out.parent.mkdir(parents=True, exist_ok=True)
    quant[0].save(out, save_all=True, append_images=quant[1:], duration=round(1000 / fps), loop=0, optimize=True, disposal=1)
    print(f"wrote {out} ({len(quant)} frames, {width}x{height}, {out.stat().st_size / 1e6:.2f} MB)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("html", type=Path, help="a gator_conservation_plots/*.html or gator_neighborhoods_plots/*.html figure")
    ap.add_argument("-o", "--output", type=Path, default=Path("hover_demo.gif"))
    ap.add_argument("--genes", nargs="+", help="genes to hover (gene name or protein id); default: the named genes of the first track")
    ap.add_argument("-n", type=int, default=4, help="how many named genes to hover by default (4)")
    ap.add_argument("--no-link", action="store_true", help="do not hover a homology link")
    ap.add_argument("--width", type=int, default=1200, help="width of the GIF in pixels (1200)")
    ap.add_argument("--no-table", action="store_true", help="record the figure only, without the features table")
    ap.add_argument("--fps", type=int, default=8, help="frames per second (8)")
    ap.add_argument("--hold", type=int, default=9, help="frames to stay on each gene (9)")
    ap.add_argument("--scale", type=float, default=2.0, help="browser pixel ratio (2: sharp on high-resolution screens)")
    a = ap.parse_args()
    try:
        import PIL  # noqa: F401
        import playwright  # noqa: F401
    except ImportError:
        sys.exit("needs playwright and pillow:  pip install playwright pillow && playwright install chromium")
    return record(a.html, a.output, a.genes, a.n, not a.no_link, a.width, a.fps, a.hold, a.scale, not a.no_table)


if __name__ == "__main__":
    raise SystemExit(main())
