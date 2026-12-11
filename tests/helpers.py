"""Shared test fixtures: GenBank samples, fake pipelines and small builders (imported by the test_*.py files)."""
import itertools
import os
from gator_gc.core.models import CDSMeta


_ids = itertools.count(1)                    # unlimited: some tests build thousands of genes


def _cds(locus, start):
    return CDSMeta(start, start + 90, 1, locus, "prod", "req", False, False, "q", False, next(_ids))


class _RecordingWriter(__import__("gator_gc.analysis.windows", fromlist=["x"]).GenbankWindowWriter):
    """Module-level (so it can be sent to worker processes): writes a tiny file per window instead of using Biopython."""
    def _write_contig(self, SeqIO, path, gid, contig, text, specs):
        for spec in specs:
            with open(os.path.join(self.cfg.genbanks_dir, f"window_{spec.number}--{gid}"), "w") as fh:
                fh.write(f"{contig}\n{len(text)}\n{os.getpid()}\n")


def _strict_pygenomeviz_stub():
    """A stand-in for pygenomeviz 1.x with the documented, keyword-only signatures: any 0.x argument raises TypeError."""
    import types
    calls = []

    class FeatureTrack:
        def __init__(self, name): self.name = name
        def add_feature(self, start, end, strand=1, *, plotstyle="arrow", arrow_shaft_ratio=0.5, extra_tooltip=None,
                        annotation=False, label="", text_kws=None, **kwargs):
            assert isinstance(label, str) and set(kwargs) <= {"fc", "ec", "lw"}, kwargs
            assert plotstyle == "bigarrow", plotstyle                      # centred on the line for both strands
            assert label == "" or (text_kws["hpos"] == "left" and text_kws["vpos"] == "top"), text_kws
            calls.append(("feature", self.name, label, {**kwargs, **({"extra_tooltip": extra_tooltip} if extra_tooltip else {})}))
        def add_features(self, features, *, plotstyle="arrow", arrow_shaft_ratio=0.5, label_type=None, label_handler=None,
                         annotation=False, extra_tooltip=None, ignore_outside_range=False, text_kws=None, **kwargs):
            assert plotstyle == "bigarrow" and set(kwargs) <= {"fc", "ec", "lw"}, kwargs
            q = features.qualifiers
            label = q[label_type][0] if label_type else ""
            assert label == "" or (text_kws["hpos"] == "left" and text_kws["vpos"] == "top"), text_kws
            calls.append(("feature", self.name, label, {**kwargs, "extra_tooltip": extra_tooltip, "qualifiers": q,
                                                         "location": (int(features.location.start), int(features.location.end))}))
        def add_sublabel(self, text=None, *, size=12, pos="bottom-left", ymargin=0.2, rotation=0, **kwargs):
            calls.append(("sublabel", text))

    class GenomeViz:
        def __init__(self, *, fig_width=15, fig_track_height=1.0, track_align_type="left", feature_track_ratio=0.25,
                     link_track_ratio=1.0, theme="light", show_axis=False):
            self.tracks, self.colorbar = [], None
        def add_feature_track(self, name, segments, *, space=0.02, offset=None, labelsize=20, labelmargin=0.01,
                              align_label=True, label_kws=None, line_kws=None):
            self.tracks.append(name); return FeatureTrack(name)
        def add_link(self, target1, target2, color="grey", inverted_color=None, alpha=0.8, v=None, vmin=0, vmax=100,
                     size=1.0, curve=False, filter_length=0, ignore_outside_range=False, v_tooltip=None, **kwargs):
            assert target1[0] in self.tracks and target2[0] in self.tracks
            calls.append(("link", target1, target2))
        def set_scale_bar(self, *, ymargin=1.0, labelsize=15, scale_size_label=None): calls.append(("scale_bar",))
        def set_colorbar(self, colors=None, *, alpha=0.8, vmin=0, vmax=100, bar_height=0.2, bar_width=0.01, bar_left=1.02,
                         bar_bottom=0, bar_label="", bar_labelsize=15, tick_labelsize=10):
            self.colorbar = colors; calls.append(("colorbar", colors))
        def savefig_html(self, path, **kwargs):
            assert self.colorbar is not None, "set_colorbar must be called before savefig_html"
            open(path, "w").write("<html><head></head><body></body></html>")
        def plotfig(self, *a, **k): raise AssertionError("figures are HTML only: plotfig/SVG must not be called")
    mod = types.ModuleType("pygenomeviz"); mod.GenomeViz = GenomeViz
    return mod, calls


GBK = """LOCUS       NZ_TEST01              300 bp    DNA     linear   BCT 01-JAN-2020
DEFINITION  test.
ACCESSION   NZ_TEST01
VERSION     NZ_TEST01.1
FEATURES             Location/Qualifiers
     source          1..300
                     /organism="Test bug"
     gene            1..90
                     /locus_tag="T_0001"
     CDS             1..90
                     /locus_tag="T_0001"
                     /product="hypothetical
                     protein"
                     /translation="MKKLLPTAAAGLLLLAAQPAMA
                     MKKLLPTAAAGLLLL"
     CDS             complement(<120..>200)
                     /protein_id="WP_0002.1"
                     /product="a ""quoted"" thing"
                     /translation="MSTNPKPQRK"
     CDS             250..270
                     /note="no tag"
                     /translation="MAAAAAA"
ORIGIN
        1 acgtacgtac
//
"""


GBK_JOIN = GBK.replace("complement(<120..>200)", "join(120..150,160..200)")


def _fake_pre_env():
    """Patch pre-gator-gc's external pieces (DIAMOND, pyhmmer) so the build/update logic runs end to end."""
    import gator_gc.workflow.pre_pipeline as pp
    made = []

    class FakeDiamond:
        def __init__(self, *a, **k): pass
        def makedb(self, fasta, db):
            if getattr(FakeDiamond, "fail", False):
                raise RuntimeError("makedb boom")
            open(db, "wb").write(open(fasta, "rb").read()); made.append(os.path.basename(db)); return db
        def makedb_stream(self, proteins, db, on_start=None):
            if getattr(FakeDiamond, "fail", False):
                raise RuntimeError("makedb boom")
            if getattr(FakeDiamond, "no_pipe", False):
                from gator_gc.core.exceptions import ExternalToolError
                raise ExternalToolError("no stdin\nsecond line")
            open(db, "wb").write(b"".join(proteins)); made.append(os.path.basename(db)); return db
    from fakes import fake_index_genome
    saved = (pp.Diamond, pp.check_binaries, pp.pyhmmer_available, pp.modular_protein_hits, pp.modular_domains_hmmdb, pp.index_genome)
    pp.index_genome = fake_index_genome
    pp.Diamond, pp.check_binaries, pp.pyhmmer_available = FakeDiamond, lambda *a: None, lambda: True
    pp.modular_protein_hits = lambda *a, **k: {}
    pp.modular_domains_hmmdb = lambda: __file__          # the real HMM database ships in gator_gc/flat (not in the test tree)
    def restore():
        pp.Diamond, pp.check_binaries, pp.pyhmmer_available, pp.modular_protein_hits, pp.modular_domains_hmmdb, pp.index_genome = saved
    return pp, FakeDiamond, made, restore


def _fake_modular_search(hs):
    """Stand-in for pyhmmer (not installed in the test sandbox): replaces the library loader and the block searcher with
    deterministic fakes that emit the same record types as the real one. Reported sequences: every protein whose id is a
    multiple of 5 (so 10 of ids 1..50 per profile "PKS_KS"); its domain p-value is 1e-6 when the id is a multiple of 10 and
    1e-5 otherwise. With evalue 5e-5 and the true count of 10, only multiples of 10 pass; with a wrong (smaller) count, the
    others would pass too - so a resume that loses the saved counts gives a different answer."""
    class Lib:
        hmms = {"PKS_KS": object()}
        def add_file(self, *a, **k): pass
    saved = (hs.HmmLibrary, hs._search_parallel, hs._block_size)
    hs.HmmLibrary = Lib
    hs._block_size = lambda residues, cpus: 50                                   # 5 proteins of 10 residues per block
    ctl = {"blocks": [], "die_after": None, "die_mid_block": None}

    def fake(groups, blocks, total, cpus, markers=False, **progress):
        n = 0
        for b in blocks:
            ids = list(range(b.lo, b.hi))
            if ctl["die_mid_block"] == n:                                        # dies after part of a block's records
                yield (hs._COUNT, "PKS_KS", 99)
                raise KeyboardInterrupt("simulated Ctrl-C")
            ctl["blocks"].append(ids)
            rep = [i for i in ids if i % 5 == 0]
            yield (hs._COUNT, "PKS_KS", len(rep))
            for i in rep:
                yield (hs._RAW, "PKS_KS", str(i), 1e-9, (((1e-6 if i % 10 == 0 else 1e-5), 80.0, 90.0),))
            yield (hs._MARK, b.last_id, len(ids))
            n += 1
            if ctl["die_after"] == n:
                raise KeyboardInterrupt("simulated Ctrl-C")
    hs._search_parallel = fake

    def restore():
        hs.HmmLibrary, hs._search_parallel, hs._block_size = saved
    return ctl, restore
