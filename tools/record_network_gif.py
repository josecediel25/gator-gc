#!/usr/bin/env python3
"""Record a GIF of the GATOR-GC network page: hover a node, change the family cutoff and the node shape, recolour a
family, click a node, open its neighborhood figure and hover its genes. Developer tool, not part of the package:

    pip install playwright pillow && playwright install chromium
    python tools/record_network_gif.py example/results/gator_network/network.html -o images/network_demo.gif

Then, in the figure: two required and two neighbour genes are hovered, and the features table is scrolled across to the
conservation and hit statistics. The page and the figure are real gator-gc output, driven by a scripted mouse (drawn as a cursor, since screenshots do
not show the system one). Steps whose controls the page lacks are skipped with a message.
"""
from __future__ import annotations

import argparse
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from record_hover_gif import CURSOR, _hit_point, _pick_targets    # noqa: E402  (same cursor and gene picking)


class Recorder:
    def __init__(self, page, frames, hold: int):
        self.page, self.frames, self.hold, self.pos = page, frames, hold, (60.0, 60.0)

    def cursor(self) -> None:
        self.page.evaluate("""(svg) => { if (document.getElementById('demo-cursor')) return;
            const c = document.createElement('div'); c.id = 'demo-cursor';
            c.style.cssText = 'position:fixed;left:0;top:0;width:22px;height:22px;pointer-events:none;z-index:2147483647';
            c.innerHTML = svg; document.body.appendChild(c); }""", CURSOR)
        self._place(*self.pos)

    def _place(self, x, y) -> None:
        self.page.evaluate("([x, y]) => { const c = document.getElementById('demo-cursor'); if (c) { c.style.left = x + 'px'; "
                           "c.style.top = y + 'px'; } }", [x, y])

    def snap(self, n: int = 1) -> None:
        from PIL import Image
        png = self.page.screenshot(type="png")
        img = Image.open(io.BytesIO(png)).convert("RGB")
        self.frames.extend([img] * n)

    def move(self, x, y, steps: int = 10) -> None:
        cx, cy = self.pos
        for i in range(1, steps + 1):
            t = i / steps
            t = t * t * (3 - 2 * t)                                       # ease in/out
            nx, ny = cx + (x - cx) * t, cy + (y - cy) * t
            self.page.mouse.move(nx, ny)
            self._place(nx, ny)
            self.snap()
        self.pos = (x, y)

    def pause(self, k: float = 1.0) -> None:
        self.page.wait_for_timeout(200)
        self.snap(max(1, round(self.hold * k)))

    def center(self, selector: str):
        loc = self.page.locator(selector).first
        if not loc.count():
            return None
        b = loc.bounding_box()
        return (b["x"] + b["width"] / 2, b["y"] + b["height"] / 2) if b else None


def _node_point(page):
    """Screen point of the representative of the largest family (or of the first node)."""
    return page.evaluate("""() => { const r = document.getElementById('cv').getBoundingClientRect();
        const f = D.fams[cut].filter(f => f.size > 1).sort((a, b) => b.size - a.size)[0];
        const i = f ? f.rep : 0; return [r.x + X(i), r.y + Y(i), i]; }""")


def _genes_by_role(page, n_req: int, n_other: int):
    """Element ids of genes of the focal (top) track to hover: required ones first, then neighbour genes."""
    return page.evaluate("""([nr, no]) => {
        const fs = Object.values(FEATURES_JSON), y = f => document.querySelector('#' + f.gid + ' path').getBoundingClientRect().y;
        const top = fs.reduce((m, f) => Math.min(m, y(f)), Infinity);
        const first = fs.filter(f => Math.abs(y(f) - top) < 4).sort((a, b) => a.start - b.start);
        const role = f => String((f.extra || {}).Role || '');
        const req = [...first.filter(f => /required/.test(role(f))), ...first.filter(f => /optional/.test(role(f)))].slice(0, nr);
        const mid = req.length ? (req[0].start + req[req.length - 1].end) / 2 : 0;
        const other = first.filter(f => /neighbo/.test(role(f)) && f.product && !/hypothetical/i.test(f.product))
                           .sort((a, b) => Math.abs((a.start + a.end) / 2 - mid) - Math.abs((b.start + b.end) / 2 - mid)).slice(0, no);
        const name = f => (f.gene && f.gene !== 'na') ? f.gene : f.protein_id;
        return [...req, ...other].map(f => [f.gid, role(f) + ': ' + name(f)]); }""", [n_req, n_other])


def find_page(path: Path) -> Path:
    """network.html from what was given: the page itself, a gator_network folder, or a gator-gc results folder."""
    for cand in (path, path / "network.html", path / "gator_network" / "network.html"):
        if cand.is_file() and cand.suffix == ".html":
            return cand
    sys.exit(f"no network page at {path}: give network.html, its gator_network folder or the results folder "
             "(the run needs its network: without --no-network, or made later with gator-gc-network)")


def record(html: Path, out: Path, width: int, fps: int, hold: int, scale: float, genes) -> int:
    from PIL import Image
    from playwright.sync_api import sync_playwright

    frames = []
    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page(viewport={"width": 1400, "height": 820}, device_scale_factor=scale)
        page.goto(html.resolve().as_uri())
        page.wait_for_timeout(1500)
        if not page.evaluate("() => !!document.getElementById('cv') && typeof D !== 'undefined'"):
            sys.exit(f"{html} is not a GATOR-GC network page")
        rec = Recorder(page, frames, hold)
        rec.cursor()
        rec.pause()
        # 1. hover a node: its tooltip
        x, y, _ = _node_point(page)
        rec.move(x, y, 12)
        rec.pause(1.5)
        print("  hovered a node")
        # 2. another family cutoff, and back
        cuts = page.locator(".cuts button")
        if cuts.count() > 1:
            for k in (cuts.count() - 1, cuts.count() // 2):
                pt = rec.center(f".cuts button >> nth={k}")
                rec.move(*pt)
                page.mouse.click(*pt)
                rec.pause(1.2)
            print("  switched the family cutoff")
        # 3. node size by grouped windows, then all the same, and back
        if page.locator("#sizeBy").count():
            rec.move(*rec.center("#sizeBy"))
            for v in ("same", "grouped"):
                page.select_option("#sizeBy", v)
                rec.pause(1.2)
            print("  switched the node size")
        # 4. node shape
        if page.locator("#nodeShape").count():
            rec.move(*rec.center("#nodeShape"))
            page.select_option("#nodeShape", "diamond")
            rec.pause(1.2)
            page.select_option("#nodeShape", "circle")
            print("  changed the node shape")
        # 5. scroll the side bar down to the families and recolour the largest one
        if page.locator(".lg input.swc").count():
            target = page.evaluate("""() => { const s = document.getElementById('side'), d = document.querySelector('.lg input.swc');
                return Math.max(0, s.scrollTop + d.getBoundingClientRect().y - s.getBoundingClientRect().y - 120); }""")
            start = page.evaluate("() => document.getElementById('side').scrollTop")
            for i in range(1, 11):
                page.evaluate("(v) => { document.getElementById('side').scrollTop = v; }", start + (target - start) * i / 10)
                rec.snap()
            pt = rec.center(".lg input.swc")
            rec.move(*pt)
            page.evaluate("() => { const el = document.querySelector('.lg input.swc'); el.value = '#d62728'; "
                          "el.dispatchEvent(new Event('input', {bubbles: true})); el.dispatchEvent(new Event('change', {bubbles: true})); }")
            rec.pause(1.5)
            for i in range(1, 9):
                page.evaluate("(v) => { document.getElementById('side').scrollTop = v; }", target * (1 - i / 8))
                rec.snap()
            print("  recoloured a family")
        # 6. click a node: the side panel with its family, queries and most similar windows
        x, y, _ = _node_point(page)
        rec.move(x, y, 12)
        page.mouse.click(x, y)
        rec.pause(1.8)
        link = page.locator("#panel a[target=_blank]").first
        if not link.count():
            print("  no neighborhood figure linked from the node (run with -nn?): stopping here", file=sys.stderr)
        else:
            rec.move(*rec.center("#panel a[target=_blank]"))
            rec.pause(0.8)
            href = link.get_attribute("href")
            # 7. its neighborhood figure (in the same tab, so the recording continues): genes, then the features table
            page.goto((html.resolve().parent / href).resolve().as_uri())
            page.wait_for_selector("svg g[id^=Feature]", timeout=15000)
            page.wait_for_timeout(800)
            rec.cursor()
            rec.pause()
            print("  opened its neighborhood figure")
            targets = ([(gid, label) for _, gid, label in _pick_targets(page, genes, len(genes), False)] if genes
                       else _genes_by_role(page, 2, 2))
            for gid, label in targets:
                point = _hit_point(page, gid)
                if point is None:
                    continue
                rec.move(*point, 10)
                try:
                    page.wait_for_selector(".tippy-box", timeout=4000)
                except Exception:
                    pass
                rec.pause(1.3)
                print(f"  hovered {label}")
            rec.move(rec.pos[0], 790, 6)                       # off the figure: no tooltip over the table
            ty = page.evaluate("() => { const t = document.getElementById('tabulator'); return t ? t.getBoundingClientRect().y + window.scrollY - 60 : null; }")
            if ty is not None:
                for i in range(1, 13):
                    page.evaluate("(v) => window.scrollTo(0, v)", ty * i / 12)
                    rec.snap()
                rec.pause(0.8)
                wide = page.evaluate("() => { const h = document.querySelector('#tabulator .tabulator-tableholder'); return h ? h.scrollWidth - h.clientWidth : 0; }")
                for i in range(1, 17):                         # across to the conservation and hit statistics columns
                    page.evaluate("(v) => { document.querySelector('#tabulator .tabulator-tableholder').scrollLeft = v; }", wide * i / 16)
                    rec.snap()
                rec.pause(2.0)
                print("  showed the features table")
        browser.close()

    height = round(frames[0].height * width / frames[0].width)
    small = [f.resize((width, height), Image.LANCZOS) for f in frames]
    picks = small[:: max(len(small) // 16, 1)][:16]                      # one palette for all frames, from 16 of them
    sample = Image.new("RGB", (width, height * len(picks)))
    for i, f in enumerate(picks):
        sample.paste(f, (0, i * height))
    palette = sample.quantize(colors=256, method=Image.Quantize.MAXCOVERAGE, dither=Image.Dither.NONE)
    quant = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in small]
    out.parent.mkdir(parents=True, exist_ok=True)
    quant[0].save(out, save_all=True, append_images=quant[1:], duration=round(1000 / fps), loop=0, optimize=True, disposal=1)
    print(f"wrote {out} ({len(quant)} frames, {width}x{height}, {len(quant) / fps:.0f} s, {out.stat().st_size / 1e6:.2f} MB)")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("html", type=Path, help="a gator_network/network.html page, its folder, or the results folder")
    ap.add_argument("-o", "--output", type=Path, default=Path("network_demo.gif"))
    ap.add_argument("--genes", nargs="+", help="genes to hover in the neighborhood figure (default: 2 required, 2 neighbour genes)")
    ap.add_argument("--width", type=int, default=1100, help="width of the GIF in pixels (1100)")
    ap.add_argument("--fps", type=int, default=6, help="frames per second (6)")
    ap.add_argument("--hold", type=int, default=8, help="frames to stay on each step (8); slower: raise it or lower --fps")
    ap.add_argument("--scale", type=float, default=1.5, help="browser pixel ratio (1.5)")
    a = ap.parse_args()
    try:
        import PIL  # noqa: F401
        import playwright  # noqa: F401
    except ImportError:
        sys.exit("needs playwright and pillow:  pip install playwright pillow && playwright install chromium")
    return record(find_page(a.html), a.output, a.width, a.fps, a.hold, a.scale, a.genes)


if __name__ == "__main__":
    raise SystemExit(main())
