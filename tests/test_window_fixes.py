"""Window finding and scoring edge cases."""
import pytest

from gator_gc.core.exceptions import NoValidWindowsError
from gator_gc.core.models import Hit
from gator_gc.search.hits import WindowFinder, each_on_own_gene
from gator_gc.search.rules import Rule


def _hit(query, locus, start, end):
    return Hit(query, "req", False, False, start, end, f"{locus}|_|G.gbk", "G.gbk|-|c1")


def test_two_queries_found_only_on_one_gene_do_not_make_a_window_even_with_spare_copies():
    hits = {"c": [_hit("A", "g1", 0, 900), _hit("B", "g1", 0, 900),
                  _hit("C", "g2", 2000, 2900), _hit("C", "g3", 4000, 4900)]}       # 3 genes, but A and B share one
    with pytest.raises(NoValidWindowsError):
        WindowFinder(10_000, Rule.all_of(["A", "B", "C"])).find(hits)
    ok = [_hit("A", "g1", 0, 900), _hit("B", "g1", 0, 900), _hit("B", "g2", 2000, 2900), _hit("C", "g3", 4000, 4900)]
    assert each_on_own_gene(ok, {"A", "B", "C"})                                  # B can move to its second gene


def test_the_gap_is_measured_from_the_furthest_gene_end():
    hits = {"c": [_hit("A", "a", 0, 60_000), _hit("B", "b", 1_000, 2_000), _hit("C", "c", 80_000, 81_000)]}
    wins = WindowFinder(30_000, Rule.all_of(["A", "B", "C"])).find(hits)       # C is 20 kb from the end of A
    assert [len(w) for w in wins] == [3]


def test_query_names_with_tabs_match_diamond_and_windows_line_endings_are_stripped(tmp_path):
    from gator_gc.search.queries import QuerySet
    f = tmp_path / "q.faa"
    f.write_bytes(b">pigC\tsynthase  A\r\nMKV\r\nLLL\r\n")
    q = QuerySet()
    q.add_fasta(str(f), "req")
    assert list(q.proteins) == ["pigC_synthase__A"] and q.proteins["pigC_synthase__A"].seq == "MKVLLL"
    assert q.aliases() == {"pigC": "pigC_synthase__A"}


def test_two_different_query_proteins_with_one_name_are_an_error(tmp_path):
    from gator_gc.core.exceptions import GatorError
    from gator_gc.search.queries import QuerySet
    (tmp_path / "a.faa").write_text(">x\nMKV\n")
    (tmp_path / "b.faa").write_text(">x\nMRR\n>empty\n")
    q = QuerySet()
    q.add_fasta(str(tmp_path / "a.faa"), "req")
    q.add_fasta(str(tmp_path / "a.faa"), "req")                     # the same file twice is harmless
    with pytest.raises(GatorError, match="named 'x'"):
        q.add_fasta(str(tmp_path / "b.faa"), "opt")
    (tmp_path / "c.faa").write_text(">empty\n>y\nMKV\n")
    with pytest.raises(GatorError, match="no sequence"):
        QuerySet().add_fasta(str(tmp_path / "c.faa"), "req")


def test_the_query_overlap_check_uses_the_search_cutoff(monkeypatch, tmp_path):
    import gator_gc.search.hmm_search as hm
    from gator_gc.core.config import GatorConfig
    from gator_gc.search.overlaps import QueryOverlapChecker
    from gator_gc.search.queries import QuerySet
    seen = []
    monkeypatch.setattr(hm, "iter_hits", lambda hmms, faa, ev, cutoff, cpus: seen.append(cutoff) or iter(()))
    lib = type("Lib", (), {"hmms": {"PF1": object()}})()
    cfg = GatorConfig(db_dir=str(tmp_path), output_dir=str(tmp_path), hmm_cutoff="ga")
    QueryOverlapChecker(cfg, QuerySet(), lib)._hmm_pairs("q.faa", {})
    assert seen == ["ga"]
