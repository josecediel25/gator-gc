"""Figures, tables and network files: link choice, odd input, reproducible pages."""
from types import SimpleNamespace

import pytest

pytest.importorskip("pygenomeviz")


def _link(locus, hit_start, score):
    from gator_gc.core.models import Homology
    return Homology("w1", "w2", locus, False, False, 0, 300, 1, 1, 100, hit_start, hit_start + 300, 1, 1, 100,
                    1000, 1000, score)


def test_each_gene_draws_its_best_link_nrps_pks_or_not():
    from gator_gc.data.linkstore import DictLinks
    from gator_gc.output.plotting import FigureMaker
    links = {"w1": {"w2": [_link("g1", 0, 300.0), _link("g1", 500, 80.0), _link("g2", 700, 50.0), _link("g2", 900, 50.0)]}}
    fake = SimpleNamespace(store=DictLinks(links))
    best = FigureMaker._best_items(fake, "w1", "w2")
    assert best["g1"].hit_start == 0 and best["g2"].hit_start == 700          # best score; the first one on ties


def test_a_gene_without_strand_is_drawn_as_forward():
    from gator_gc.output.plotting import FigureMaker
    assert FigureMaker._aa_to_nt(1, 10, 100, 400, None) == FigureMaker._aa_to_nt(1, 10, 100, 400, 1) == (100, 129)
    assert FigureMaker._aa_to_nt(1, 10, 100, 400, -1) == (371, 400)


def test_figure_pages_get_stable_ids_and_no_date():
    from gator_gc.output.plotting import FigureMaker
    a, b = "Feature-" + "a" * 32, "Link-" + "b" * 32
    html = f'<dc:date>2026-01-01T10:00:00</dc:date><g id="{b}"/><g id="{a}"/>{{"{a}": 1, "{b}": 2}}'
    out = FigureMaker._stable(html)
    assert out == '<g id="Link-1"/><g id="Feature-2"/>{"Feature-2": 1, "Link-1": 2}'
    assert FigureMaker._stable(out) == out                                     # safe to run again


def test_graphml_attributes_survive_quotes_in_metadata_names():
    from xml.dom.minidom import parseString
    from gator_gc.output.network_files import escape
    name = 'strain "B951" & <x>'
    doc = parseString(f'<key id="{escape(name)}">{escape(name)}</key>')
    assert doc.documentElement.getAttribute("id") == name and doc.documentElement.firstChild.data == name


def test_each_table_writer_has_its_own_copies(tmp_path):
    from gator_gc.core.config import GatorConfig
    from gator_gc.output.tables import TableWriter
    cfg = GatorConfig(db_dir=str(tmp_path), output_dir=str(tmp_path))
    one, two = TableWriter(cfg), TableWriter(cfg)
    one.copies["w1"] = ["w9"]
    assert two.copies == {} and two._names("w1.gbff") == ["w1.gbff"]
