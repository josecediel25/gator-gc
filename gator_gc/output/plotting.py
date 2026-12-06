"""All figures: clustermap, per-window conservation plots, focal neighborhood comparisons."""
from __future__ import annotations

import json
import logging
import multiprocessing
import os
import re
import sys
from concurrent.futures import as_completed
from typing import Dict, List, Optional, Set, Tuple

import matplotlib

matplotlib.use("Agg")  # headless: no display needed
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from pygenomeviz import GenomeViz  # noqa: E402  (pygenomeviz >= 1.0)
from scipy.cluster.hierarchy import dendrogram, linkage  # noqa: E402
from scipy.spatial.distance import pdist  # noqa: E402

from ..core.config import GatorConfig  # noqa: E402
from ..core.log import Progress
from ..core.procs import close_pool, make_pool
from ..core.models import CDSMeta, Homology, WindowSet  # noqa: E402

log = logging.getLogger(__name__)

TRACK_LINE = dict(color="#333333", lw=2)       # track backbone line (pygenomeviz >= 1.0: line_kws)
# Prefer Arial, fall back silently: a list under the generic "sans-serif" family only uses the fonts that exist,
# whereas font.family = "Arial" logs "findfont: Font family 'Arial' not found." for every text element when it is missing.
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"]
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

HEATMAP_MAX = 4000          # default --max-heatmap: interactive heatmap (measured: 43 MB page, opens in ~4 s)
STATIC_SVG_MAX = 300        # static clustermap_gfs.svg (measured: 300 windows = 16 MB; 600 ran out of memory)
_ACTIVE: Optional["FigureMaker"] = None   # inherited by forked workers


def _render_worker(task: Tuple[str, str]) -> None:
    kind, window = task
    assert _ACTIVE is not None
    if kind == "heat":
        _ACTIVE.clustermap(_ACTIVE.cfg.concatenated_gfs, _ACTIVE.cfg.clustermap_svg)
    else:
        (_ACTIVE._render_conservation if kind == "cons" else _ACTIVE._render_neighborhood)(window)


class FigureMaker:
    def __init__(self, cfg: GatorConfig, windows: WindowSet, conservation: Dict[str, Dict[str, float]],
                 links: Optional[Dict[str, Dict[str, List[Homology]]]] = None,
                 hits: Optional[Dict[str, Set[str]]] = None,
                 ranked: Optional[Dict[str, List[str]]] = None,
                 scores: Optional[Dict[str, Dict[str, float]]] = None,
                 db_path: Optional[str] = None) -> None:
        self.cfg, self.windows, self.db_path = cfg, windows, db_path
        self.links, self.hits = links or {}, hits or {}
        self.ranked, self.scores = ranked or {}, scores or {}
        # locus -> conservation, first window wins (same as the old next(...) scan, but O(1) lookup)
        self.opacity: Dict[str, float] = {}
        for per_locus in conservation.values():
            for locus, v in per_locus.items():
                self.opacity.setdefault(locus, v)
        self.hit_stats = self._read_hit_stats(cfg.hits_tsv)

    @staticmethod
    def _read_hit_stats(path: str) -> Dict[str, List[Dict[str, str]]]:
        """locus -> its rows of gator_hits.tsv (query, identity, coverage, E-value), for the tooltips and the table."""
        out: Dict[str, List[Dict[str, str]]] = {}
        if not path or not os.path.exists(path):
            return out
        import csv
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                out.setdefault(row.get("locus", ""), []).append(row)
        return out

    # ------------------------------------------------------------------ driver
    def render_all(self, unique_windows: Set[str], heatmap: bool, conservation: bool, neighborhoods: bool) -> None:
        """Every figure in ONE worker pool, biggest first: the heatmap and the many-track neighborhood figures start
        immediately and the small ones fill the gaps, so no worker idles while one long figure finishes."""
        windows = [w for w in sorted(unique_windows) if w in self.windows.info]
        tasks: List[Tuple[int, Tuple[str, str]]] = []
        if heatmap:
            tasks.append((10 ** 9, ("heat", "")))
        if conservation:
            os.makedirs(self.cfg.conservation_plots_dir, exist_ok=True)
            tasks += [(1, ("cons", w)) for w in windows]
        if neighborhoods:
            os.makedirs(self.cfg.neighborhood_plots_dir, exist_ok=True)
            tasks += [(len(self.ranked[w][:self.cfg.max_neighbors + 1] if self.cfg.max_neighbors > 0 else self.ranked[w]), ("neigh", w))
                      for w in windows if w in self.ranked]
        tasks.sort(key=lambda t: -t[0])
        self._run_tasks([t for _, t in tasks])
        log.info("Gator figures generated")

    def _run_all(self, kind: str, names: List[str]) -> None:
        self._run_tasks([(kind, n) for n in names])

    def _run_tasks(self, tasks: List[Tuple[str, str]]) -> None:
        global _ACTIVE
        _ACTIVE = self
        with Progress("Figures", len(tasks), "figures") as bar:
            if self.cfg.threads > 1 and len(tasks) > 1 and sys.platform == "linux":
                ctx = multiprocessing.get_context("fork")
                ex = make_pool(min(self.cfg.threads, len(tasks)), ctx)
                try:
                    for fut in as_completed([ex.submit(_render_worker, t) for t in tasks]):
                        fut.result()
                        bar.update()
                finally:
                    close_pool(ex, failed=sys.exc_info()[0] is not None)
            else:
                for t in tasks:
                    _render_worker(t)
                    bar.update()

    def conservation_plots(self, unique_windows: Set[str]) -> None:
        os.makedirs(self.cfg.conservation_plots_dir, exist_ok=True)
        self._run_all("cons", [w for w in sorted(unique_windows) if w in self.windows.info])
        log.info("Gator conservation figures generated")

    def neighborhood_plots(self, unique_windows: Set[str]) -> None:
        os.makedirs(self.cfg.neighborhood_plots_dir, exist_ok=True)
        self._run_all("neigh", [w for w in sorted(unique_windows) if w in self.windows.info and w in self.ranked])
        log.info("Gator neighborhood figures generated")

    # ------------------------------------------------------------------ clustermap
    def clustermap(self, concatenated_csv: str, out_svg: str) -> None:
        df = pd.read_csv(concatenated_csv)
        n_win = df["Gator Focal Window"].nunique()
        limit = self.cfg.max_heatmap or HEATMAP_MAX
        if n_win > limit:
            log.info("Clustered heatmap skipped: %d unique windows > --max-heatmap %d (an n x n heatmap that big is "
                     "unreadable and slow to cluster; the families are in gator_network/, the scores in %s)",
                     n_win, limit, concatenated_csv)
            return
        for col in ("Gator Window", "Gator Focal Window"):
            df[col] = df[col].map(lambda x: os.path.splitext(x)[0])
        m = df.pivot(index="Gator Window", columns="Gator Focal Window", values="Gator Focal Score").fillna(0)
        names = sorted(set(m.index) | set(m.columns))
        m = m.reindex(index=names, columns=names, fill_value=0)       # force a square matrix
        link = linkage(pdist(m, metric="euclidean"), method="complete")
        self._heatmap_html(m, link, os.path.join(os.path.dirname(out_svg), "clustermap_gfs.html"))
        if len(m) > STATIC_SVG_MAX:
            log.info("Static clustermap_gfs.svg skipped: %d unique windows > %d (it would be huge and can run out of "
                     "memory); open clustermap_gfs.html, which also exports SVG", len(m), STATIC_SVG_MAX)
            return
        size = max(10 * len(m) / 30, 10)
        fig = plt.figure(figsize=(size, size))
        ax_d = fig.add_axes([0.028, 0.05, 0.24, 0.65])
        dend = dendrogram(link, labels=m.index.tolist(), link_color_func=lambda _: "black",
                          color_threshold=np.inf, orientation="left", ax=ax_d)
        ax_d.axis("off")
        ax_d.invert_yaxis()
        ax_h = fig.add_axes([0.27, 0.05, 0.68, 0.65])
        leaves = dend["leaves"]
        hm = sns.heatmap(m.iloc[leaves, leaves], ax=ax_h, linewidths=1, linecolor="black", cmap="viridis",
                         xticklabels=False, cbar=False)
        ax_h.yaxis.tick_right()
        ax_h.yaxis.set_label_position("right")
        ax_h.set_yticklabels(ax_h.get_yticklabels(), rotation=0)
        cbar = fig.colorbar(hm.collections[0], cax=fig.add_axes([0, 0.7, 0.02, 0.2]))
        cbar.set_label("Gator Focal Scores")
        fig.savefig(out_svg, bbox_inches="tight")
        plt.close(fig)
        log.info("Clustered heatmap saved to %s", out_svg)

    def _heatmap_html(self, m: pd.DataFrame, link, path: str) -> None:
        """Interactive version of the clustered heatmap (same tree), with hover values and PNG/SVG export."""
        from .heatmap_html import write_heatmap_html
        dend = dendrogram(link, no_plot=True)
        leaves = dend["leaves"]
        write_heatmap_html([str(x) for x in m.index[leaves]], m.iloc[leaves, leaves].to_numpy(), dend["icoord"],
                           dend["dcoord"], path, "GATOR-GC focal scores")
        log.info("Interactive heatmap saved to %s", path)

    # ------------------------------------------------------------------ shared helpers
    @staticmethod
    def _new_gv(track_height: float = 0.5) -> GenomeViz:
        """pygenomeviz >= 1.0: keyword-only constructor; scale bar and colorbar are configured before plotfig()."""
        gv = GenomeViz(fig_width=20, fig_track_height=track_height, track_align_type="center",
                       feature_track_ratio=0.67, link_track_ratio=1.0)
        gv.set_scale_bar(labelsize=15)
        return gv

    @staticmethod
    def _spacer(gv, name: str) -> None:
        gv.add_feature_track(name, 1000, labelmargin=0.03, line_kws=dict(color="white", lw=0))

    @staticmethod
    def _figure_inches(n_tracks: int, track_height: float) -> float:
        """Approximate height of a figure before labels: the tracks plus the scale bar (measured on rendered figures)."""
        return track_height * max(n_tracks, 1) + 0.5

    @classmethod
    def _bar_ratio(cls, windows: int, n_tracks: int, track_height: float) -> float:
        """Colorbar height as a fraction of the figure: about 1.5 in (as in GATOR-GC 1.x), a little taller with many
        windows (at most 3 in), and never more than 90% of the figure so it is not cut."""
        target = min(3.0, 1.4 + 0.1 * windows)
        return round(min(0.9, target / cls._figure_inches(n_tracks, track_height)), 3)

    def _colorbar(self, gv: GenomeViz, windows: int = 1, n_tracks: Optional[int] = None, track_height: float = 0.5) -> None:
        """Legend of the gene colours (required, optional, other) by conservation, centred next to the tracks."""
        ratio = self._bar_ratio(windows, n_tracks or windows, track_height)
        gv.set_colorbar(["#7570B3ff", "#C87137ff", "#008423ff"], alpha=1, vmin=0, vmax=100, bar_height=ratio,
                        bar_bottom=round((1 - ratio) / 2, 3), bar_width=0.012,
                        bar_label="Conservation", bar_labelsize=13, tick_labelsize=11)

    _HYPO = re.compile(r"(hypo)(thetical)", re.IGNORECASE)

    @classmethod
    def _label(cls, c: CDSMeta) -> str:
        if c.gator_hit:
            text = f"[{c.gator_query}:{c.gator_hit}] {c.product}"
        else:
            kind = "gator_nrps_pks" if c.gator_nrps and c.gator_pks else "gator_nrps" if c.gator_nrps else "gator_pks"
            text = f"[{c.gator_query}:{kind}] {c.product}"
        # pygenomeviz silently drops any label containing "hypothetical" (checked with pygenomeviz in the gator-gc2 env):
        # a query gene whose product is "hypothetical protein" lost its label. A zero-width space inside the word looks
        # the same on screen and in the SVG but no longer matches.
        return cls._HYPO.sub("\\1\u200b\\2", text)

    _ROLE = {"req": "required", "opt": "optional"}

    @staticmethod
    def _tag(c: CDSMeta) -> str:
        """Locus tag without the internal '|_|<genome file>' suffix (the genome is the track name)."""
        return c.locus.split("|_|", 1)[0]

    def _tooltip(self, c: CDSMeta) -> Dict[str, str]:
        """Extra rows for the hover tip of the interactive HTML. Locus tag, product, position and strand are NOT
        repeated here: the viewer already shows them from the feature's qualifiers (protein_id, product, location)."""
        tip = {"Role": self._ROLE.get(c.gator_query, "neighbor")}
        rows = self.hit_stats.get(c.locus, [])
        names = sorted({r["query_protein"] for r in rows if r.get("query_protein")}) or ([str(c.gator_hit)] if c.gator_hit else [])
        if names:
            tip["Query"] = ", ".join(names)
        stats = [r for r in rows if r.get("evalue") not in (None, "", "NA")]
        if stats:                                          # the best hit (lowest E-value) when several queries hit the gene
            best = min(stats, key=lambda r: float(r["evalue"]))
            for key, col in (("Identity (%)", "identity_pct"), ("Query cover (%)", "query_cover_pct"), ("E-value", "evalue")):
                if best.get(col) not in (None, "", "NA"):
                    tip[key] = best[col]
        if c.gator_nrps or c.gator_pks:
            tip["NRPS/PKS"] = "/".join(k for k, f in (("NRPS", c.gator_nrps), ("PKS", c.gator_pks)) if f)
        if c.locus in self.opacity:
            how = "by query hit" if (c.gator_query in ("req", "opt") and (c.gator_hit or c.gator_nrps or c.gator_pks)) \
                else "by DIAMOND"                          # query genes count by their query/HMM hit (see dedup._conservation)
            tip["Conservation"] = f"{100 * self.opacity[c.locus]:.0f}% ({how})"
        if c.contig_edge:
            tip["Contig edge"] = "yes (within 500 bp of a contig end; gene may be truncated)"
        return tip

    @staticmethod
    def _blend(rgb: str, alpha: float) -> str:
        """Colour ``rgb`` at opacity ``alpha`` over a white background, as one opaque hex colour. (Drawing a white
        feature underneath instead would put every gene twice into the HTML feature table.)"""
        a = int(alpha * 255) / 255
        r, g, b = (int(rgb[i:i + 2], 16) for i in (1, 3, 5))
        return "#%02x%02x%02x" % tuple(round(v * a + 255 * (1 - a)) for v in (r, g, b))

    def _seq_feature(self, c: CDSMeta, label: str):
        """A Biopython CDS feature: pygenomeviz fills its HTML feature table (type/gene/protein_id/product) from the
        qualifiers. Returns None when Biopython is unavailable (then the plain add_feature path is used)."""
        try:
            from Bio.SeqFeature import SeqFeature
            try:
                from Bio.SeqFeature import SimpleLocation as Loc
            except ImportError:                            # Biopython < 1.80
                from Bio.SeqFeature import FeatureLocation as Loc
        except ImportError:
            return None
        quals = {"protein_id": [self._tag(c)], "product": [c.product or "na"]}
        if c.gator_hit:
            quals["gene"] = [str(c.gator_hit)]
        if label:
            quals["gator_label"] = [label]
        return SeqFeature(Loc(c.start, c.end, strand=c.strand), type="CDS", qualifiers=quals)

    def _add_cds(self, track, is_focal: bool, cds: List[CDSMeta]) -> None:
        for c in cds:
            opacity = self.opacity.get(c.locus, 0)
            if c.gator_query == "req":
                color, label = "#7570B3", (self._label(c) if is_focal else "")
            elif c.gator_query == "opt":
                color, label = self._blend("#C87137", opacity), (self._label(c) if is_focal else "")
            else:
                color, label = self._blend("#008423", opacity), ""
            edge = "red" if c.contig_edge else "black"
            text_kws = dict(size=15, vpos="top", hpos="left", rotation=45)
            try:
                # "bigarrow": full-height arrows centred on the track line for both strands (pygenomeviz 1.x "arrow" is
                # half-height and sits above/below the line by strand). Labels start at the gene and run up and to the
                # right (hpos="left", rotated 45 deg), i.e. above the top track instead of across the tracks below.
                feat = self._seq_feature(c, label)
                if feat is not None:
                    try:
                        track.add_features(feat, plotstyle="bigarrow", label_type="gator_label" if label else None,
                                           label_handler=lambda text: text, extra_tooltip=self._tooltip(c),
                                           text_kws=text_kws, fc=color, ec=edge, lw=1.5)
                        continue
                    except Exception as e:  # noqa: BLE001 - fall back to a plain feature (table columns will be 'na')
                        log.debug("add_features failed for %s (%s); using add_feature", c.locus, e)
                track.add_feature(c.start, c.end, c.strand, plotstyle="bigarrow", label=label, fc=color, lw=1.5,
                                  ec=edge, extra_tooltip=self._tooltip(c), text_kws=text_kws)
            except Exception as e:  # noqa: BLE001
                log.error("Could not add feature for %s: %s", c.locus, e)

    # ------------------------------------------------------------------ conservation plot
    def _render_conservation(self, window: str) -> None:
        info = self.windows.info[window]
        gv = self._new_gv()
        # An empty, invisible track above and below gives the figure the height the colorbar needs while the gene track
        # (and so the arrows) keeps its normal size.
        self._spacer(gv, " ")
        track = gv.add_feature_track(info.track_name, info.record_length, labelmargin=0.03, line_kws=TRACK_LINE)
        self._add_cds(track, True, info.cds)
        track.add_sublabel(text=f"{round(info.record_length / 1000, 2)} Kb", ymargin=1.5)
        self._spacer(gv, "  ")
        self._colorbar(gv, 1, 3, 0.5)
        self._save_html(gv, os.path.join(self.cfg.conservation_plots_dir, f"{info.track_name}.html"),
                        self._sequences([(info.track_name, info.cds)]))

    TOOLTIP_CSS = ("<style id=\"gator-tooltip-fix\">"
                   ".tippy-box{max-width:none !important;} .tippy-content{white-space:nowrap;} "
                   ".tippy-content table{width:max-content;}</style>")

    COPY_JS = """<script id="gator-copy">
(function(){var SEQ=__SEQ__;
function toast(m){var d=document.createElement('div');d.textContent=m;d.style.cssText='position:fixed;left:50%;top:12px;transform:translateX(-50%);background:#222;color:#fff;padding:6px 14px;border-radius:4px;z-index:99999;font:13px sans-serif';document.body.appendChild(d);setTimeout(function(){d.remove()},1800)}
function legacy(t){var a=document.createElement('textarea');a.value=t;a.style.cssText='position:fixed;opacity:0';document.body.appendChild(a);a.select();var ok=false;try{ok=document.execCommand('copy')}catch(e){}a.remove();return ok}
function copy(t,name){if(navigator.clipboard&&navigator.clipboard.writeText){navigator.clipboard.writeText(t).then(function(){toast('Copied '+name+' (FASTA)')},function(){toast(legacy(t)?'Copied '+name+' (FASTA)':'Copy failed')})}else{toast(legacy(t)?'Copied '+name+' (FASTA)':'Copy failed')}}
document.addEventListener('click',function(ev){var row=ev.target.closest?ev.target.closest('.tabulator-row'):null;if(!row)return;
if(window.getSelection&&String(window.getSelection()))return;
function cell(f){var c=row.querySelector('[tabulator-field="'+f+'"]');return c?c.textContent.trim():''}
var tag=cell('protein_id'),rec=SEQ[cell('track')+'|'+tag]||SEQ[tag];if(rec)copy(rec,tag)});
})();
</script>"""

    TABLE_JS = """<script id="gator-table">
(function(){var GFS=__GFS__,CONS=__CONS__;
function col(key,title,more){var d={title:title,field:"extra."+key,headerSort:true,sorter:"alphanum",minWidth:80};for(var k in more)d[k]=more[k];return d}
function list(){return {headerFilter:"list",headerFilterParams:{valuesLookup:"active",clearable:true}}}
function setup(t){
["gene","type","pseudo","segment"].forEach(function(f){try{t.hideColumn(f)}catch(e){}});
try{
t.addColumn(col("Query","query",Object.assign({minWidth:110},list())),true,"location");
t.addColumn(col("Role","role",Object.assign({minWidth:150},list())),true,"location");
[["Contig edge","contig edge",{minWidth:110}],["Conservation",CONS,{}],["NRPS/PKS","NRPS/PKS",list()],
 ["E-value","E-value",{sorter:"number"}],["Query cover (%)","query cover %",{sorter:"number"}],
 ["Identity (%)","identity %",{sorter:"number"}]].forEach(function(c){t.addColumn(col(c[0],c[1],c[2]),false,"product")});
}catch(e){if(window.console)console.warn("gator-gc table:",e)}
if(GFS&&Object.keys(GFS).length){t.setGroupHeader(function(v,n){var s=GFS[v];
return v+(s===undefined?"":' <span style="color:#555;margin-left:8px">'+s+'</span>')+' <span style="color:#d00;margin-left:8px">('+n+' genes)</span>'})}
}
function init(k){var ts=(window.Tabulator&&Tabulator.findTable)?Tabulator.findTable("#tabulator"):[];
if(ts&&ts[0]){var t=ts[0];if(t.initialized){setup(t)}else{t.on("tableBuilt",function(){setup(t)})}return}
if(k<200)setTimeout(function(){init(k+1)},50)}
if(document.readyState==="loading")document.addEventListener("DOMContentLoaded",function(){init(0)});else init(0);
})();
</script>"""

    @staticmethod
    def _drop_segment(html: str) -> str:
        """pygenomeviz shows each feature's and link's 'segment' (always 'seg1' here: one segment per track) in the
        tooltips and as a table column; remove the tooltip rows and hide the column."""
        html = re.sub(r"\n\s*`<tr><td><b>segment </b></td>[^`\n]*`,", "", html)
        html = re.sub(r'(targetFieldList = \[[^\]]*?)"segment",\s*', r"\1", html)          # the table's filter menu
        return re.sub(r'(title:\s*"segment",\s*field:\s*"segment",)(?!\s*visible)', r"\1 visible: false,", html)

    @staticmethod
    def _widen_tooltips(path: str, seqs: Optional[Dict[str, str]] = None, gfs: Optional[Dict[str, str]] = None,
                        conservation_title: str = "conservation") -> None:
        """Post-process a saved HTML figure: (1) tooltips (Tippy.js) are capped at 350 px, so long names overflow the dark
        box; let it grow to the longest string. (2) click a row of the features table to copy that protein as FASTA.
        (3) no 'segment' rows or column. (4) the features table shows query, role, hit statistics, NRPS/PKS,
        conservation and contig edge instead of gene/type/pseudo; ``gfs`` (track -> text) labels each window's group."""
        with open(path, encoding="utf-8") as fh:
            html = fh.read()
        html = FigureMaker._drop_segment(html)
        extra = ""
        if "gator-tooltip-fix" not in html:                     # each addition only once (safe to run again)
            extra += FigureMaker.TOOLTIP_CSS
            if seqs:
                extra += FigureMaker.COPY_JS.replace("__SEQ__", json.dumps(seqs).replace("</", "<\\/"))
        if "gator-table" not in html:
            extra += (FigureMaker.TABLE_JS.replace("__GFS__", json.dumps(gfs or {}).replace("</", "<\\/"))
                      .replace("__CONS__", json.dumps(conservation_title)))
        if extra:
            html = html.replace("</head>", extra + "</head>", 1) if "</head>" in html else extra + html
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(html)

    def _sequences(self, tracks) -> Dict[str, str]:
        """{'<track>|<locus tag>': FASTA text} for every gene drawn, read from the genome index."""
        if not self.db_path:
            return {}
        from ..data.gatordb import GatorDB

        ids = {c.cds_id for _, cds in tracks for c in cds if c.cds_id}
        if not ids:
            return {}
        db = GatorDB(self.db_path)
        try:
            seqs = db.translations(ids)
        finally:
            db.close()
        out: Dict[str, str] = {}
        for track, cds in tracks:
            for c in cds:
                seq = seqs.get(c.cds_id)
                if seq:
                    tag = self._tag(c)
                    out[f"{track}|{tag}"] = f">{tag} {c.product or ''} [{track}]\n{seq}\n".replace("  ", " ")
        return out

    def _save_html(self, gv, path: str, seqs: Optional[Dict[str, str]] = None, gfs: Optional[Dict[str, str]] = None) -> None:
        try:
            gv.savefig_html(path)
            self._widen_tooltips(path, seqs, gfs, f"conservation ({self.cfg.conservation_plot}) %")
        except Exception as e:  # noqa: BLE001 - e.g. a pygenomeviz without savefig_html (needs 1.x)
            log.warning("Interactive HTML not written for %s: %s", os.path.basename(path), e)
        finally:
            plt.close("all")                       # pygenomeviz leaves its matplotlib figure open; workers are reused

    # ------------------------------------------------------------------ neighborhood plot
    def _focal_hits(self, cds: List[CDSMeta]) -> Tuple[Set[str], Optional[int]]:
        """Hits (in other windows) of the first required CDS of the focal window; sets the reference strand."""
        for c in cds:
            if c.gator_query == "req" and c.locus in self.hits:
                return set(self.hits[c.locus]), c.strand
        log.debug("No focal hits found; neighbors will not be flipped")
        return set(), None

    @staticmethod
    def _flip(focal_hits: Set[str], focal_strand, record_length: int, cds: List[CDSMeta]):
        if not any(c.locus in focal_hits and c.strand != focal_strand for c in cds):
            return cds, False
        return [c._replace(start=record_length - c.end, end=record_length - c.start,
                           strand=-c.strand if c.strand else c.strand) for c in cds], True

    @staticmethod
    def _aa_to_nt(aa_start: int, aa_end: int, g_start: int, g_end: int, strand: int) -> Tuple[int, int]:
        n = aa_end - aa_start + 1
        if strand == 1:
            s = g_start + (aa_start - 1) * 3
            e = s + n * 3 - 1
        elif strand == -1:
            e = g_end - (aa_start - 1) * 3
            s = e - n * 3 + 1
        else:
            raise ValueError("Strand must be 1 or -1")
        return max(0, s), e

    def _best_items(self, current: str, nxt: str) -> Dict[str, Homology]:
        best: Dict[str, Homology] = {}
        for item in self.links.get(current, {}).get(nxt, ()):
            prev = best.get(item.locus_query)
            if (item.query_nrps or item.query_pks) and prev is not None and item.bit_score <= prev.bit_score:
                continue
            best[item.locus_query] = item
        return best

    def _add_link(self, gv, item: Homology, i: int, flips: List[bool]) -> None:
        if i >= len(flips) - 1:
            return
        qs, qe = self._aa_to_nt(item.query_aa_start, item.query_aa_end, item.query_start, item.query_end, item.query_strand)
        hs, he = self._aa_to_nt(item.hit_aa_start, item.hit_aa_end, item.hit_start, item.hit_end, item.hit_strand)
        a = (item.query_window, qs, qe)
        b = (item.hit_window, hs, he)
        if flips[i] and i != 0:
            a = (item.query_window, item.record_length_query - qe, item.record_length_query - qs)
        if flips[i + 1]:
            b = (item.hit_window, item.record_length_hit - he, item.record_length_hit - hs)
        # v_tooltip shows the identity on hover in the HTML; unlike v it does not recolour the link
        gv.add_link(a, b, color="grey", inverted_color="green", alpha=0.5, curve=True, ignore_outside_range=True,
                    v_tooltip=item.identity)

    def _render_neighborhood(self, focal: str) -> None:
        info = self.windows.info[focal]
        ranked = self.ranked[focal]                       # focal first, then by descending GFS
        if self.cfg.max_neighbors > 0:
            ranked = ranked[:self.cfg.max_neighbors + 1]  # best neighbors only; the tables list them all
        gv = self._new_gv()
        focal_hits, focal_strand = self._focal_hits(info.cds)
        track = gv.add_feature_track(info.track_name, info.record_length, labelmargin=0.03, line_kws=TRACK_LINE)
        self._add_cds(track, True, info.cds)
        flips = [False]
        for name in ranked[1:]:
            other = self.windows.info[name]
            cds, flipped = self._flip(focal_hits, focal_strand, other.record_length, other.cds)
            flips.append(flipped)
            t = gv.add_feature_track(other.track_name, other.record_length, labelmargin=0.03, line_kws=TRACK_LINE)
            self._add_cds(t, False, cds)
        for i in range(len(ranked) - 1):
            for item in self._best_items(ranked[i], ranked[i + 1]).values():
                self._add_link(gv, item, i, flips)
        self._colorbar(gv, len(ranked), len(ranked), 0.5)
        own = self.scores.get(focal, {})
        gfs = {self.windows.info[n].track_name: ("focal window" if n == focal else
                                                 f"GFS {own[n]:.2f}" if isinstance(own.get(n), (int, float)) else "")
               for n in ranked}
        self._save_html(gv, os.path.join(self.cfg.neighborhood_plots_dir, f"{info.track_name}_neighborhoods.html"),
                        self._sequences([(self.windows.info[n].track_name, self.windows.info[n].cds) for n in ranked]),
                        {k: v for k, v in gfs.items() if v})
