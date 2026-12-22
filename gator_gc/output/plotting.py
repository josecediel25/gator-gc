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
plt.rcParams["svg.hashsalt"] = "gator-gc"      # fixed SVG ids: the same run writes the same figure files
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

HEATMAP_MAX = 4000          # default --max-heatmap: interactive heatmap (measured: 43 MB page, opens in ~4 s)
_ACTIVE: Optional["FigureMaker"] = None   # inherited by forked workers


def _render_worker(task: Tuple[str, str]) -> None:
    kind, window = task
    assert _ACTIVE is not None
    if kind == "heat":
        _ACTIVE.clustermap(_ACTIVE.cfg.concatenated_gfs, _ACTIVE.cfg.clustermap_html)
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
        self.neighborhood_dir = cfg.neighborhood_plots_dir    # where neighborhood figures go (gator-gc-neighborhoods -o)
        from ..data.linkstore import DictLinks
        # links and hits: a LinkStore on disk (runs: read per figure), or dicts (small figures)
        self.store = links if hasattr(links, "links") and hasattr(links, "has_hits") else DictLinks(links, hits)
        if not self.store.exists():
            log.warning("Figure links not found (%s, in tmp/, was deleted): figures are drawn without links between "
                        "tracks; rerun the deduplication to get them", getattr(self.store, "path", "?"))
            self.store = DictLinks()
        self.ranked, self.scores = ranked or {}, scores or {}
        self.network = None                          # the run's network (analysis.network.Built), if already built
        from ..search.rules import GeneRoles
        self.roles = GeneRoles.of(cfg)               # which hits make a gene part of the cluster (and its cds() part)
        self._parts = self._subs = None              # the rule's cds(...) parts and @rules (see _rule_parts)
        self._holding: Set[str] = set()              # @rules that hold in the window being drawn
        self._outside: Set[str] = set()              # its genes hit only by names of @rules that do not hold around them
        self._sub_only: frozenset = frozenset()      # names used only inside @rules
        # locus -> conservation, first window wins (same as the old next(...) scan, but O(1) lookup)
        self.opacity: Dict[str, float] = {}
        for per_locus in conservation.values():
            for locus, v in per_locus.items():
                self.opacity.setdefault(locus, v)
        self.hit_stats = self._read_hit_stats(cfg.hits_tsv, {c.locus for i in windows.info.values() for c in i.cds})

    _HIT_COLS = ("query_protein", "query_type", "identity_pct", "query_cover_pct", "evalue")

    @classmethod
    def _read_hit_stats(cls, path: str, loci: Optional[Set[str]] = None) -> Dict[str, List[Dict[str, str]]]:
        """locus -> its rows of gator_hits.tsv (query, identity, coverage, E-value), for the tooltips and the table.
        Only genes in ``loci`` (the windows' genes) and only those four columns: the file holds every hit of the run,
        tens of millions of rows in a big search, which as whole rows took tens of GB (and each figure worker copied it)."""
        out: Dict[str, List[Dict[str, str]]] = {}
        if not path or not os.path.exists(path):
            return out
        import csv
        with open(path, newline="") as fh:
            rd = csv.reader(fh, delimiter="\t")
            head = next(rd, [])
            if "locus" not in head:
                return out
            li, cols = head.index("locus"), [(k, head.index(k)) for k in cls._HIT_COLS if k in head]
            for row in rd:
                if len(row) > li and (loci is None or row[li] in loci):
                    out.setdefault(row[li], []).append({k: row[i] for k, i in cols if i < len(row)})
        return out

    # ------------------------------------------------------------------ driver
    def render_all(self, unique_windows: Set[str], heatmap: bool, conservation: bool, neighborhoods: bool) -> None:
        """Every figure in ONE worker pool, biggest first: the heatmap and the many-track neighborhood figures start
        immediately and the small ones fill the gaps, so no worker idles while one long figure finishes."""
        windows = [w for w in sorted(unique_windows) if w in self.windows.info]
        tasks: List[Tuple[str, str]] = [("heat", "")] if heatmap else []
        if conservation:
            os.makedirs(self.cfg.conservation_plots_dir, exist_ok=True)
            tasks += [("cons", w) for w in windows]
        if neighborhoods:
            os.makedirs(self.cfg.neighborhood_plots_dir, exist_ok=True)
            tasks += [("neigh", w) for w in windows if w in self.ranked]
        self._run_tasks(tasks)
        log.info("Gator figures generated")

    def _shown(self, focal: str) -> List[str]:
        """The windows of a neighborhood figure: the focal, then its best --max-neighbors."""
        ranked = self.ranked[focal]
        return ranked[:self.cfg.max_neighbors + 1] if self.cfg.max_neighbors > 0 else ranked

    def _tracks(self, task: Tuple[str, str]) -> int:
        """Tracks a figure draws: its cost, for the order and the progress bar. The heatmap is drawn first."""
        kind, window = task
        return 10 ** 9 if kind == "heat" else 1 if kind == "cons" else len(self._shown(window))

    def _run_tasks(self, tasks: List[Tuple[str, str]]) -> None:
        """Draw ``tasks`` ((kind, window) pairs), biggest first, in a fork pool when --threads > 1. The progress bar
        counts tracks, not figures: with the biggest figures first, a count of figures would make the ETA far too long."""
        global _ACTIVE
        _ACTIVE = self
        cost = {t: self._tracks(t) for t in tasks}
        tasks = sorted(tasks, key=lambda t: (-cost[t], t))
        weight = {t: 1 if t[0] == "heat" else cost[t] for t in tasks}     # the heatmap: one step of the bar
        with Progress(f"Figures ({len(tasks)})", sum(weight.values()), "tracks") as bar:
            if self.cfg.threads > 1 and len(tasks) > 1 and sys.platform == "linux":
                import gc
                gc.collect()
                gc.freeze()          # forked workers share the parent's objects; unfrozen, every GC pass copies them
                ctx = multiprocessing.get_context("fork")
                ex = make_pool(min(self.cfg.threads, len(tasks)), ctx)
                try:
                    running = {ex.submit(_render_worker, t): t for t in tasks}
                    for fut in as_completed(running):
                        fut.result()
                        bar.update(weight[running[fut]])
                finally:
                    close_pool(ex, failed=sys.exc_info()[0] is not None)
                    gc.unfreeze()
            else:
                for t in tasks:
                    _render_worker(t)
                    bar.update(weight[t])

    # ------------------------------------------------------------------ clustermap
    def clustermap(self, concatenated_csv: str, out_html: str) -> None:
        """The clustered heatmap of the focal scores as an interactive page (hover values, zoom, PNG/SVG/CSV export).
        No static SVG: the page's SVG export gives one, for any size it can show."""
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
        names = sorted(set(df["Gator Window"]) | set(df["Gator Focal Window"]))

        def square(column):                                           # rows: window, columns: focal (same order)
            m = df.pivot(index="Gator Window", columns="Gator Focal Window", values=column).fillna(0)
            return m.reindex(index=names, columns=names, fill_value=0).to_numpy()
        has_v1 = "Gator Focal Score (v1)" in df.columns              # a run made with --gfs-baseline subtract
        v1 = square("Gator Focal Score (v1)" if has_v1 else "Gator Focal Score")
        baselines = self._baselines()
        above = square("Gator Focal Score") if has_v1 else None       # pairwise, as the run computed it
        if above is None and baselines and all(nm in baselines for nm in names):
            from ..analysis.scoring import above_baseline
            above = above_baseline(v1, np.array([baselines[nm] for nm in names])[None, :])   # each focal's baseline
        trees = {"v1": self._tree(v1)}
        if above is not None:
            trees["subtract"] = self._tree(above)
        self._heatmap_html(names, v1, trees, out_html, self._network_families(), baselines,
                           above if has_v1 else None)

    @staticmethod
    def _tree(m):
        """(leaf order, icoord, dcoord): complete linkage on each window's row of scores."""
        dend = dendrogram(linkage(pdist(m, metric="euclidean"), method="complete"), no_plot=True)
        return dend["leaves"], dend["icoord"], dend["dcoord"]

    def _baselines(self):
        """window -> query baseline (concatenated_scores/query_baseline.tsv), for the heatmap's value switch."""
        path = os.path.join(getattr(self.cfg, "output_dir", ""), "concatenated_scores", "query_baseline.tsv")
        if not os.path.exists(path):
            return None
        with open(path) as fh:
            next(fh, None)
            return {w: float(v) for w, v in (line.rstrip("\n").split("\t")[:2] for line in fh if "\t" in line)}

    def _network_families(self):
        """The network's families of every unique window at each network cutoff, computed exactly as gator_network does
        (same scores, linkage, colours), for the heatmap's family strip. None if they cannot be computed.
        ``self.network``: the run's network, built once by the pipeline (or the error it raised)."""
        try:
            from ..analysis.network import MAX_PAIRS, build
            from .network_html import family_colors
            got = getattr(self, "network", None)
            if isinstance(got, Exception):
                raise got
            if got is None:
                got = build(self.cfg.output_dir, self.cfg.network_cutoffs,
                            max_pairs=getattr(self.cfg, "network_max_pairs", MAX_PAIRS),
                            linkage=getattr(self.cfg, "network_linkage", "average"),
                            tmp_dir=os.path.join(self.cfg.tmp_dir, "heatmap_pairs"))
            net = got.net
            if net.n < 2:
                return None
            return {"cutoffs": got.cutoffs, "windows": net.windows,
                    "labels": [[int(x) for x in got.labels[c]] for c in got.cutoffs],
                    "names": [[f.label for f in got.fams[c]] for c in got.cutoffs],
                    "colors": [family_colors(got.fams[c]) for c in got.cutoffs],
                    "run": os.path.basename(os.path.abspath(self.cfg.output_dir)), "linkage": net.linkage or "average",
                    "baseline": net.baseline or "v1"}
        except Exception as e:                       # the strip is an extra: never let it stop the heatmap
            log.warning("Heatmap: no family strip (%s)", e)
            return None

    def _heatmap_html(self, names, v1, trees, path: str, families=None, baselines=None, above=None) -> None:
        """Interactive heatmap: hover values, PNG/SVG export, rows by the clustering of either score type or by
        network family, and the family strip."""
        from .heatmap_html import write_heatmap_html
        write_heatmap_html(names, v1, trees, path, "GATOR-GC focal scores", families, baselines,
                           getattr(self.cfg, "gfs_baseline", "v1"), above)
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
    def _label(cls, c: CDSMeta, what: Optional[str] = None) -> str:
        if what:                                           # e.g. 'a | cds(a xor b)': the hit and the rule part it meets
            text = f"[{c.gator_query}:{what}] {c.product}"
        elif c.gator_hit:
            text = f"[{c.gator_query}:{c.gator_hit}] {c.product}"
        else:
            kind = "gator_nrps_pks" if c.gator_nrps and c.gator_pks else "gator_nrps" if c.gator_nrps else "gator_pks"
            text = f"[{c.gator_query}:{kind}] {c.product}"
        # pygenomeviz silently drops any label containing "hypothetical" (checked with pygenomeviz in the gator-gc2 env):
        # a query gene whose product is "hypothetical protein" lost its label. A zero-width space inside the word looks
        # the same on screen and in the SVG but no longer matches.
        return cls._HYPO.sub("\\1\u200b\\2", text)

    _ROLE = {"req": "required", "opt": "optional", "not": "neighbor"}

    @staticmethod
    def _names(c: CDSMeta) -> Set[str]:
        return {n.strip() for n in str(c.gator_hit).split(",") if n.strip()} if c.gator_hit else set()

    def _clause(self, c: CDSMeta) -> Optional[str]:
        """The rule's cds(...) parts this gene satisfies on its own (e.g. 'cds(a xor b)'), '; '-joined."""
        return "; ".join(self.roles.satisfied(self._names(c))) or None

    def _role(self, c: CDSMeta) -> Optional[str]:
        """'req' when a rule query hit makes the gene part of the cluster; else 'opt' when an optional query (-ro/-op)
        hits it; else 'not' (shown as a neighbour) when its only hits are rule names that do not count here: not()
        names (Pkinase in cds(LANC_like and not Pkinase)) or a failed cds(...) part (a and b under cds(a xor b))."""
        if c.gator_query not in ("req", "opt") or not c.gator_hit:
            return c.gator_query
        names = self._names(c)
        kinds = {r.get("query_protein"): r.get("query_type") for r in self.hit_stats.get(c.locus, ())}
        if not kinds:                                      # no per-hit roles (older tables): the gene's stored role
            return c.gator_query if self.roles.counts(self._counting(c, names)) else "not"
        req = self._counting(c, {n for n in names if kinds.get(n, c.gator_query) == "req"})
        if self.roles.counts(req):
            return "req"
        return "opt" if any(kinds.get(n) == "opt" for n in names) else "not"

    def _why_not(self, c: CDSMeta) -> str:
        """Why a gene with rule hits is a neighbour: the cds(...) part it fails, or the not() names it has."""
        failed = self.roles.failed(self._names(c))
        if failed:
            return "fails " + "; ".join(failed)
        unmet = sorted(self._names(c) & self._sub_only) if c.locus in self._outside else []
        if unmet:
            return ", ".join(unmet) + ": no @rule using it holds around this gene"
        return "only " + ", ".join(f"not {n}" for n in sorted(self._names(c))) + " (must be absent)"

    def _label_for(self, c: CDSMeta) -> str:
        """Label of a query gene: its role, the hits that count, then the cds(...) part they meet: '[req:a | cds(a xor b)]';
        an optional gene: '[opt:x]'."""
        names = self._names(c)
        role = self._role(c)
        if not names:
            return self._label(c)
        kinds = {r.get("query_protein"): r.get("query_type") for r in self.hit_stats.get(c.locus, ())}
        if role == "opt":
            shown = sorted(n for n in names if kinds.get(n) == "opt") or sorted(names)
            return self._label(c._replace(gator_query="opt"), ", ".join(shown))
        req = self._counting(c, {n for n in names if kinds.get(n, "req") == "req"})
        # the cds(...) parts this gene meets whose rule holds in this window ('[req:cds(LANC_like and DUF4135)]'):
        # a part of an @rule only when that @rule holds here; the table's "Rule part" lists every part the gene meets
        met = [m for m in self.roles.satisfied(req) if self._part_holds(m)]
        if met:
            return self._label(c._replace(gator_query="req"), "; ".join(met))
        counted = sorted(self.roles.counts(req)) or sorted(names)
        return self._label(c._replace(gator_query="req"), ", ".join(counted))

    def _rule_parts(self):
        """{cds(...) text: @rules it belongs to ('' when it is also a part of the rule outside them)} and {@rule: node},
        from the run's rule; empty without @rules."""
        if self._parts is None:
            self._parts, self._subs = {}, {}
            text, asm_dir = getattr(self.cfg, "rule", ""), getattr(self.cfg, "antismash_rules", "")
            if text and "@" in text and asm_dir:
                try:
                    from ..search.antismash import AntismashRules
                    from ..search.rules import Rule, _children, _render
                    rule = Rule.parse(text, rules=AntismashRules(asm_dir))
                    self._subs, self._sub_only = rule.subrules, rule.sub_only

                    def walk(n, owner: str) -> None:
                        if n[0] == "CDS":
                            self._parts.setdefault(_render(n), set()).add(owner)
                            return
                        for ch in _children(n):
                            walk(ch, n[1] if n[0] == "SUB" else owner)
                    walk(rule.node, "")
                except Exception as e:  # noqa: BLE001 - labels fall back to every part met
                    log.debug("Figure labels: @rules not resolved (%s)", e)
        return self._parts, self._subs

    def _window_rules(self, cds: List[CDSMeta]) -> Set[str]:
        """The @rules that hold in a window (checked as in the search, within each rule's CUTOFF)."""
        parts, subs = self._rule_parts()
        if not subs:
            return set()
        from ..search.rules import _eval_sub
        genes = [(self._names(c), (c.start, c.end)) for c in cds if c.gator_hit]
        g, sp = [x[0] for x in genes], [x[1] for x in genes]
        return {name for name, sub in subs.items() if _eval_sub(sub, g, sp)}

    def _outside_subrules(self, cds: List[CDSMeta]) -> Set[str]:
        """Genes of a window whose hits of names used only inside @rules do not count: no @rule holds around them
        (APH of class-v beside a class-ii cluster, without HopA1). Same test as the window search (sub_members)."""
        subs = self._rule_parts()[1]
        if not subs or not self._sub_only:
            return set()
        from ..search.rules import sub_members
        hit = [c for c in cds if c.gator_hit]
        members = sub_members(subs, [self._names(c) for c in hit], [(c.start, c.end) for c in hit])
        return {c.locus for i, c in enumerate(hit) if i not in members and self._names(c) & self._sub_only}

    def _counting(self, c: CDSMeta, names: Set[str]) -> Set[str]:
        """``names`` without those that do not count on this gene (see _outside_subrules)."""
        return names - self._sub_only if c.locus in self._outside else names

    def _part_holds(self, part: str) -> bool:
        owners = self._rule_parts()[0].get(part)
        return not owners or "" in owners or bool(owners & self._holding)

    @staticmethod
    def _tag(c: CDSMeta) -> str:
        """Locus tag without the internal '|_|<genome file>' suffix (the genome is the track name)."""
        return c.locus.split("|_|", 1)[0]

    @staticmethod
    def _per_query_stats(rows, names) -> Dict[str, str]:
        """Identity, cover and E-value of EVERY query hitting the gene, '; '-separated in the order of the Query field
        (e.g. a gene matching cds(DUF4135 and LANC_like)). '-' where a value does not exist: HMM hits have no % identity
        (only protein-vs-protein alignments do), NRPS/PKS domain hits have neither."""
        def ok(v):
            return v not in (None, "", "NA")
        best: Dict[str, Dict[str, str]] = {}
        for r in rows:                                     # a query's best hit on the gene (lowest E-value)
            q = r.get("query_protein")
            if q and (q not in best or (ok(r.get("evalue")) and (not ok(best[q].get("evalue"))
                                                              or float(r["evalue"]) < float(best[q]["evalue"])))):
                best[q] = r
        found = [best[n] for n in names if n in best]
        out: Dict[str, str] = {}
        if not any(ok(r.get(col)) for r in found for col in ("identity_pct", "query_cover_pct", "evalue")):
            return out
        for key, col in (("Identity (%)", "identity_pct"), ("Query cover (%)", "query_cover_pct"), ("E-value", "evalue")):
            vals = [r[col] if ok(r.get(col)) else "-" for r in found]
            if any(v != "-" for v in vals) or key == "Identity (%)":
                out[key] = "; ".join(vals)
        return out

    def _tooltip(self, c: CDSMeta) -> Dict[str, str]:
        """Extra rows for the hover tip of the interactive HTML. Locus tag, product, position and strand are NOT
        repeated here: the viewer already shows them from the feature's qualifiers (protein_id, product, location)."""
        role = self._role(c)
        tip = {"Role": self._ROLE.get(role, "neighbor")}
        rows = self.hit_stats.get(c.locus, [])
        names = sorted({r["query_protein"] for r in rows if r.get("query_protein")}) or ([str(c.gator_hit)] if c.gator_hit else [])
        if names:
            tip["Query"] = ", ".join(names)
        clause = self._clause(c)
        if role == "not":
            tip["Rule part"] = self._why_not(c)
        elif clause:
            tip["Rule part"] = clause
        tip.update(self._per_query_stats(rows, names))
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
        """Draw a track's genes. Failures are counted and logged once per track, not once per gene."""
        fallback, failed, example = 0, 0, ""
        self._holding = self._window_rules(cds) if is_focal else set()
        self._outside = self._outside_subrules(cds)
        for c in cds:
            opacity = self.opacity.get(c.locus, 0)
            role = self._role(c)
            if role == "req":
                color, label = "#7570B3", (self._label_for(c) if is_focal else "")
            elif role == "opt":
                color, label = self._blend("#C87137", opacity), (self._label_for(c) if is_focal else "")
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
                        fallback += 1
                        example = example or f"{c.locus}: {e}"
                track.add_feature(c.start, c.end, c.strand, plotstyle="bigarrow", label=label, fc=color, lw=1.5,
                                  ec=edge, extra_tooltip=self._tooltip(c), text_kws=text_kws)
            except Exception as e:  # noqa: BLE001
                failed += 1
                example = example or f"{c.locus}: {e}"
        if fallback or failed:
            log.warning("Track %s: %d gene(s) drawn without the feature table, %d not drawn (e.g. %s)",
                        getattr(track, "name", "?"), fallback, failed, example)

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

    # Neighborhood figures: a menu showing the focal window and its best N neighbours (5 / 10 / 20 / all). The figure is
    # matplotlib's SVG: one group per track (its genes), one per gap between two tracks (their links) and a few for the
    # colour bar and scale bar. Tracks are ordered best score first, so showing N hides the tracks below the Nth, the links
    # that reach them, moves the colour bar and scale bar up and crops the figure; the features table follows.
    TRACKS_JS = """<script id="gator-tracks">
window.addEventListener("load", function () {
  var SHOWN = __SHOWN__;
  var svg = Array.prototype.find.call(document.querySelectorAll("svg"), function (s) { return s.querySelector("#figure_1"); });
  if (!svg || typeof FEATURES_JSON === "undefined") return;
  var fig = svg.querySelector("#figure_1"), vb = svg.viewBox.baseVal, H0 = vb.height, h0 = svg.getAttribute("height");
  var tracks = [], links = [], decor = [], gaps = [];
  Array.prototype.forEach.call(fig.children, function (g) {
    if (g.id === "patch_1") return;
    var feat = g.querySelector("[id^=Feature]"), link = g.querySelector("[id^=Link]"), b = g.getBBox();
    if (feat && FEATURES_JSON[feat.id]) {
      var fb = feat.getBBox();
      tracks.push({g: g, name: FEATURES_JSON[feat.id].track, mid: fb.y + fb.height / 2, bottom: b.y + b.height});
    } else if (link && typeof LINKS_JSON !== "undefined" && LINKS_JSON[link.id]) {
      links.push({g: g, a: LINKS_JSON[link.id].track1, b: LINKS_JSON[link.id].track2});
    } else if (b.height > 0 && b.width < 0.15 * vb.width && b.x > vb.width / 2) {   // the colour bar (narrow, right) and its labels
      decor.push({g: g, kind: "bar", x: b.x + b.width / 2, top: b.y, bottom: b.y + b.height, t: g.getAttribute("transform") || ""});
    } else if (b.height > 0) {                       // e.g. the gap between two tracks that share no link: hidden with them
      gaps.push({g: g, top: b.y});
    }
  });
  if (tracks.length < 3) return;
  tracks.sort(function (x, y) { return x.mid - y.mid; });
  // the scale bar is drawn inside the bottom track's group, below its genes: take it out, to move it with the colour bar
  var low = tracks[tracks.length - 1], fbot = Math.max.apply(null, Array.prototype.map.call(
    low.g.querySelectorAll("[id^=Feature]"), function (f) { var b = f.getBBox(); return b.y + b.height; }));
  Array.prototype.slice.call(low.g.children).forEach(function (c) {
    var b = c.getBBox();
    if (!/^Feature/.test(c.id) && (b.width > 0 || b.height > 0) && b.y >= fbot - 0.5) {
      fig.appendChild(c); decor.push({g: c, kind: "scale", top: b.y, bottom: b.y + b.height, t: c.getAttribute("transform") || ""});
    }
  });
  var lb = low.g.getBBox(); low.bottom = lb.y + lb.height;
  var rank = {}; tracks.forEach(function (t, i) { rank[t.name] = i; });
  var bottomAll = Math.max.apply(null, tracks.map(function (t) { return t.bottom; }));
  var decoBottom = decor.length ? Math.max.apply(null, decor.map(function (d) { return d.bottom; })) : 0;
  var bars = decor.filter(function (d) { return d.kind === "bar"; });
  // the colour bar's own height: its drawing (bars, ticks, outline), not its labels; the labels are kept at their size
  var barTop = Infinity, barBottom = -Infinity, texts = [];
  function box(e) {                                   // bounding box in figure units, the element's own transforms applied
    var b = e.getBBox(), m = fig.getCTM().inverse().multiply(e.getCTM()), p = svg.createSVGPoint(), ys = [];
    [[b.x, b.y], [b.x + b.width, b.y], [b.x, b.y + b.height], [b.x + b.width, b.y + b.height]].forEach(function (c) {
      p.x = c[0]; p.y = c[1]; ys.push(p.matrixTransform(m).y); });
    return {y: Math.min.apply(null, ys), bottom: Math.max.apply(null, ys), w: b.width, h: b.height};
  }
  bars.forEach(function (d) {
    Array.prototype.forEach.call(d.g.querySelectorAll("path, image, rect, use"), function (e) {
      if (e.closest("[id^=text_]")) return;
      var b = box(e); if (b.h <= 0) return;             // flat items (ticks, axis lines) do not define the height
      barTop = Math.min(barTop, b.y); barBottom = Math.max(barBottom, b.bottom);
    });
    Array.prototype.forEach.call(d.g.querySelectorAll("[id^=text_]"), function (t) {
      var b = t.getBBox(); texts.push({g: t, y: b.y + b.height / 2, t: t.getAttribute("transform") || ""});   // local units
    });
  });
  if (!isFinite(barTop)) { barTop = 0; barBottom = 0; }
  var margin = H0 - Math.max(bottomAll, decoBottom);
  var opts = [5, 10, 20].filter(function (k) { return k < tracks.length - 1; });
  var bar = document.createElement("span");
  bar.style.cssText = "margin-right:auto;font:14px sans-serif;align-self:center";
  bar.innerHTML = "Windows shown: focal + <select id='gator-shown'>" + opts.map(function (k) {
      return "<option value='" + k + "'>" + k + " best</option>"; }).join("")
    + "<option value='0'>all " + (tracks.length - 1) + "</option></select> neighbours";
  var anchor = document.getElementById("download_png");
  if (anchor && anchor.parentElement) { anchor.parentElement.style.display = "flex"; anchor.parentElement.insertBefore(bar, anchor.parentElement.firstChild); }
  var sel = bar.querySelector("select");
  function table() { try { return Tabulator.findTable("#tabulator")[0]; } catch (e) { return null; } }
  function apply(n) {
    var last = n > 0 ? Math.min(n, tracks.length - 1) : tracks.length - 1;
    tracks.forEach(function (t, i) { t.g.style.display = i <= last ? "" : "none"; });
    links.forEach(function (l) { l.g.style.display = Math.max(rank[l.a], rank[l.b]) <= last ? "" : "none"; });
    var lastMid = tracks[last].mid;
    gaps.forEach(function (x) { x.g.style.display = x.top < lastMid ? "" : "none"; });
    var bottom = Math.max.apply(null, tracks.slice(0, last + 1).map(function (t) { return t.bottom; }));
    var all = last === tracks.length - 1, shift = Math.max(0, bottomAll - bottom);
    // the colour bar: centred on the tracks shown and shortened (vertically only, so its bars keep the width of the
    // conservation figures' colour bar), its labels moved with it at their own size
    var top = tracks[0].mid, span = Math.max(1, tracks[last].mid - top), h = barBottom - barTop;
    // as tall as _bar_ratio makes it for a figure of the shown windows (1.4 in + 0.1 in per window, at most 3 in;
    // matplotlib's SVG has 72 units per inch), and never taller than the tracks shown
    var want = 72 * Math.min(3, 1.4 + 0.1 * (last + 1));
    var k = all ? 1 : Math.min(1, want / Math.max(h, 1e-9), span / Math.max(h, 1e-9)), c0 = (barTop + barBottom) / 2, c1 = all ? c0 : top + span / 2;
    var barTf = all ? "" : "translate(0," + c1 + ") scale(1," + k + ") translate(0," + (-c0) + ")";
    texts.forEach(function (x) {                      // undo the vertical scale on each label, around its own centre
      var tf = all || k === 1 ? "" : "translate(0," + x.y + ") scale(1," + (1 / k) + ") translate(0," + (-x.y) + ")";
      x.g.setAttribute("transform", (tf + " " + x.t).trim());
    });
    var newBottom = bottom;
    decor.forEach(function (d) {                      // outer transform first, then the group's own
      var tf = d.kind === "scale" ? (shift ? "translate(0," + (-shift) + ")" : "") : barTf;
      d.g.setAttribute("transform", (tf + " " + d.t).trim());
      newBottom = Math.max(newBottom, d.kind === "scale" ? d.bottom - shift : c1 + (d.bottom - c0) * k);
    });
    var H = all ? H0 : Math.min(H0, newBottom + margin);
    svg.setAttribute("viewBox", [vb.x, vb.y, vb.width, H].join(" "));
    var m = /^([0-9.]+)(.*)$/.exec(h0 || "");
    if (m) svg.setAttribute("height", (parseFloat(m[1]) * H / H0).toFixed(3) + m[2]);
    var t = table(), names = tracks.slice(0, last + 1).map(function (x) { return x.name; });
    if (t) { try { last < tracks.length - 1 ? t.setFilter("track", "in", names) : t.clearFilter(); } catch (e) { /* ignore */ } }
  }
  var start = SHOWN > 0 && SHOWN < tracks.length - 1 ? SHOWN : 0;
  if (start && opts.indexOf(start) < 0) { var o = document.createElement("option"); o.value = start; o.textContent = start + " best"; sel.insertBefore(o, sel.firstChild); }
  sel.value = String(start);
  sel.onchange = function () { apply(parseInt(sel.value, 10)); };
  setTimeout(function () { apply(start); }, 0);
});
</script>"""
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
t.addColumn(col("Rule part","rule part",Object.assign({minWidth:150},list())),true,"location");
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

    _RANDOM_ID = re.compile(r"\b(Feature|Link)-[0-9a-f]{32}\b")
    _SVG_DATE = re.compile(r"<dc:date>[^<]*</dc:date>")

    @classmethod
    def _stable(cls, html: str) -> str:
        """Reproducible figures: pygenomeviz's random feature/link ids numbered in order of appearance (every use of an
        id gets the same number) and no creation date in the SVG."""
        ids: Dict[str, str] = {}

        def number(m) -> str:
            return ids.setdefault(m.group(0), f"{m.group(1)}-{len(ids) + 1}")
        return cls._SVG_DATE.sub("", cls._RANDOM_ID.sub(number, html))

    @staticmethod
    def _finish_html(path: str, seqs: Optional[Dict[str, str]] = None, gfs: Optional[Dict[str, str]] = None,
                     conservation_title: str = "conservation", shown: Optional[int] = None) -> None:
        """Finish a saved figure page (safe to run twice): stable ids, no 'segment' rows, tooltips as wide as their text,
        click a table row to copy its protein (``seqs``), GATOR-GC columns in the table, ``gfs`` (track -> text) on each
        window's group, and the "show N windows" menu (``shown``)."""
        with open(path, encoding="utf-8") as fh:
            html = fh.read()
        html = FigureMaker._stable(FigureMaker._drop_segment(html))
        extra = ""
        if "gator-tooltip-fix" not in html:                     # each addition only once (safe to run again)
            extra += FigureMaker.TOOLTIP_CSS
            if seqs:
                extra += FigureMaker.COPY_JS.replace("__SEQ__", json.dumps(seqs).replace("</", "<\\/"))
        if "gator-table" not in html:
            extra += (FigureMaker.TABLE_JS.replace("__GFS__", json.dumps(gfs or {}).replace("</", "<\\/"))
                      .replace("__CONS__", json.dumps(conservation_title)))
        if shown is not None and "gator-tracks" not in html:   # neighborhood figures: how many windows to show (0 = all)
            extra += FigureMaker.TRACKS_JS.replace("__SHOWN__", str(int(shown)))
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

    SHOWN_NEIGHBORS = 5        # neighbours a run's neighborhood figure opens on (its menu shows 10, 20 or all)

    def _save_html(self, gv, path: str, seqs: Optional[Dict[str, str]] = None, gfs: Optional[Dict[str, str]] = None,
                   shown: Optional[int] = None) -> None:
        try:
            gv.savefig_html(path)
            self._finish_html(path, seqs, gfs, f"conservation ({self.cfg.conservation_plot}) %", shown)
        except Exception as e:  # noqa: BLE001 - e.g. a pygenomeviz without savefig_html (needs 1.x)
            log.warning("Interactive HTML not written for %s: %s", os.path.basename(path), e)
        finally:
            plt.close("all")                       # pygenomeviz leaves its matplotlib figure open; workers are reused

    # ------------------------------------------------------------------ neighborhood plot
    def _focal_hits(self, cds: List[CDSMeta]) -> Tuple[Set[str], Optional[int]]:
        """Hits (in other windows) of the first required CDS of the focal window; sets the reference strand."""
        for c in cds:
            if c.gator_query == "req" and self.store.has_hits(c.locus):
                return self.store.hits(c.locus), c.strand
        log.debug("No focal hits found; neighbors will not be flipped")
        return set(), None

    @staticmethod
    def _flip(focal_hits: Set[str], focal_strand, record_length: int, cds: List[CDSMeta]):
        if not any(c.locus in focal_hits and c.strand != focal_strand for c in cds):
            return cds, False
        return [c._replace(start=record_length - c.end, end=record_length - c.start,
                           strand=-c.strand if c.strand else c.strand) for c in cds], True

    @staticmethod
    def _aa_to_nt(aa_start: int, aa_end: int, g_start: int, g_end: int, strand: Optional[int]) -> Tuple[int, int]:
        """Protein alignment positions -> positions on the window (a gene without a strand is drawn as forward)."""
        n = aa_end - aa_start + 1
        if strand == -1:
            e = g_end - (aa_start - 1) * 3
            s = e - n * 3 + 1
        else:
            s = g_start + (aa_start - 1) * 3
            e = s + n * 3 - 1
        return max(0, s), e

    def _best_items(self, current: str, nxt: str) -> Dict[str, Homology]:
        """One link per gene of ``current``: its highest-scoring alignment in ``nxt`` (the first one on ties)."""
        best: Dict[str, Homology] = {}
        for item in self.store.links(current, nxt):
            prev = best.get(item.locus_query)
            if prev is None or item.bit_score > prev.bit_score:
                best[item.locus_query] = item
        return best

    def _add_link(self, gv, item: Homology, i: int, flips: List[bool], tracks: Tuple[str, str]) -> None:
        """A link between tracks i and i+1, named ``tracks`` (the names stored with a link can be the window's file
        name, with its extension, while the tracks are named without it)."""
        if i >= len(flips) - 1:
            return
        qs, qe = self._aa_to_nt(item.query_aa_start, item.query_aa_end, item.query_start, item.query_end, item.query_strand)
        hs, he = self._aa_to_nt(item.hit_aa_start, item.hit_aa_end, item.hit_start, item.hit_end, item.hit_strand)
        a = (tracks[0], qs, qe)
        b = (tracks[1], hs, he)
        if flips[i] and i != 0:
            a = (tracks[0], item.record_length_query - qe, item.record_length_query - qs)
        if flips[i + 1]:
            b = (tracks[1], item.record_length_hit - he, item.record_length_hit - hs)
        # v_tooltip shows the identity on hover in the HTML; unlike v it does not recolour the link
        gv.add_link(a, b, color="grey", inverted_color="green", alpha=0.5, curve=True, ignore_outside_range=True,
                    v_tooltip=item.identity)

    def _render_neighborhood(self, focal: str, out_path: Optional[str] = None, shown: Optional[int] = None) -> None:
        """Focal window on top, then ``self.ranked[focal]`` in that order (by score in a run; any order the user gives
        with gator-gc-neighborhoods), each flipped to the focal's orientation, with homology links between neighbours."""
        info = self.windows.info[focal]
        ranked = self._shown(focal)                       # focal first, then by descending GFS (best --max-neighbors)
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
            pair = (self.windows.info[ranked[i]].track_name, self.windows.info[ranked[i + 1]].track_name)
            for item in self._best_items(ranked[i], ranked[i + 1]).values():
                self._add_link(gv, item, i, flips, pair)
        self._colorbar(gv, len(ranked), len(ranked), 0.5)
        own = self.scores.get(focal, {})
        gfs = {self.windows.info[n].track_name: ("focal window" if n == focal else
                                                 f"GFS {own[n]:.2f}" if isinstance(own.get(n), (int, float)) else "")
               for n in ranked}
        self._save_html(gv, out_path or os.path.join(self.neighborhood_dir, f"{info.track_name}_neighborhoods.html"),
                        self._sequences([(self.windows.info[n].track_name, self.windows.info[n].cds) for n in ranked]),
                        {k: v for k, v in gfs.items() if v},
                        shown if shown is not None else 0 if out_path else self.SHOWN_NEIGHBORS)   # custom: all chosen
