"""antiSMASH @rules in -rule: rule files, DEFINE, minimum(), per-rule CUTOFF, -rd default."""
import gzip

import numpy as np
import pytest

from gator_gc.core.exceptions import NoValidWindowsError
from gator_gc.core.models import Hit
from gator_gc.search.antismash import AntismashRules, rule_refs
from gator_gc.search.hits import WindowFinder
from gator_gc.search.rules import Rule, RuleSyntaxError, rule_names

STRICT = """\
# comment line
DEFINE all_YcaO AS YcaO or TIGR03604

RULE deazapurine
    CATEGORY other
    DESCRIPTION Deazapurine
    CUTOFF 20
    NEIGHBOURHOOD 20
    CONDITIONS GTP_cyclohydroI and PTPS and (QueE or QueC)
               and not(dpdA1 or bTGT)

RULE lanthipeptide-class-ii
    CATEGORY RiPP
    CUTOFF 10
    NEIGHBOURHOOD 10
    CONDITIONS cds(LANC_like and DUF4135)
    EXTENDERS YcaO
"""
RELAXED = """\
RULE lanthipeptide-class-i
    CATEGORY RiPP
    CUTOFF 20
    NEIGHBOURHOOD 20
    CONDITIONS (Lant_dehydr_N or Lant_dehydr_C) and cds(LANC_like and not Pkinase) and not all_YcaO

RULE phosphonate
    CUTOFF 20
    CONDITIONS minimum(2, [Phosphonate, PEP_mutase, TIGR03604])
"""
LOOSE = """\
RULE oligosaccharide
    CUTOFF 20
    CONDITIONS minscore(MGT, 150) and repeatable(3, [MGT])
"""
PROFILES = ["GTP_cyclohydroI", "PTPS", "QueE", "QueC", "dpdA1", "bTGT", "LANC_like", "DUF4135", "Lant_dehydr_N",
            "Lant_dehydr_C", "Pkinase", "YcaO", "TIGR03604", "Phosphonate", "PEP_mutase", "MGT"]


@pytest.fixture
def asm_dir(tmp_path):
    d = tmp_path / "asm"
    d.mkdir()
    (d / "hmmdetails.txt").write_text("".join(f"{p}\t{p} profile\t25\t{p}.hmm\n" for p in PROFILES))
    (d / "strict.txt").write_text(STRICT)
    (d / "relaxed.txt").write_text(RELAXED)
    (d / "loose.txt").write_text(LOOSE)
    (d / "VERSION").write_text("8.0.0\n")
    (d / "filterhmmdetails.txt").write_text("YcaO,TIGR03604\nPhosphonate,PEP_mutase,MGT\n")
    with gzip.open(d / "antismash.hmm.gz", "wb") as fh:
        fh.write(b"")
    return str(d)


def test_rule_files_defines_and_refusals(asm_dir):
    asm = AntismashRules(asm_dir)
    assert asm.version == "8.0.0" and set(asm.rules) == {"deazapurine", "lanthipeptide-class-ii", "lanthipeptide-class-i",
                                                          "phosphonate", "oligosaccharide"}
    assert asm.get("lanthipeptide-class-i").strictness == "relaxed"
    kind, name, cutoff, inner = asm.node("deazapurine")
    assert (kind, name, cutoff) == ("SUB", "deazapurine", 20_000)
    assert str(Rule(inner)) == "GTP_cyclohydroI and PTPS and (QueE or QueC) and not(dpdA1 or bTGT)"   # continuation line
    assert str(Rule(asm.node("lanthipeptide-class-ii")[3])) == "cds(LANC_like and DUF4135)"            # EXTENDERS ignored
    assert "TIGR03604" in asm.profiles(["lanthipeptide-class-i"])                                       # DEFINE expanded
    with pytest.raises(RuleSyntaxError, match="minscore"):
        asm.node("oligosaccharide")
    with pytest.raises(RuleSyntaxError, match="lanthipeptide-class-i"):
        asm.get("lanthipeptide-class-1")
    assert asm.cutoff_kb(["deazapurine", "lanthipeptide-class-ii"]) == 20
    assert asm.equivalence_groups[0] == {"YcaO", "TIGR03604"}
    assert asm.related({"YcaO", "LANC_like"}) == {"TIGR03604"} and asm.related({"Phosphonate"}) == {"PEP_mutase", "MGT"}


def test_minimum_syntax_and_names():
    r = Rule.parse("minimum(2, [a, b, c]) and d")
    assert rule_names("minimum(2, [a, b, c]) and d") == {"a", "b", "c", "d"}
    assert Rule.parse(str(r)).node == r.node and str(r) == "minimum(2, [a, b, c]) and d"
    assert r.evaluate({"a", "c", "d"}) and not r.evaluate({"a", "d"})
    for bad in ("minimum(4, [a, b])", "minimum(x, [a])", "minimum(2, a, b)", "minscore(a, 3)"):
        with pytest.raises(RuleSyntaxError):
            Rule.parse(bad)


def _hit(name, locus, start, size=1000):
    return Hit(name, "req", False, False, start, start + size, f"{locus}|_|g.gbk", "g.gbk|-|c1")


def _windows(rule, *hits, gap=100_000):
    try:
        return WindowFinder(gap, rule).find({"g.gbk|-|c1": list(hits)})
    except NoValidWindowsError:
        return []


def test_rule_holds_only_within_its_own_cutoff(asm_dir):
    asm = AntismashRules(asm_dir)
    rule = Rule.parse("PF00589 and (@deazapurine or @lanthipeptide-class-ii)", {"PF00589": "PF00589"}, rules=asm)
    assert rule.has_sub and str(rule) == "PF00589 and (@deazapurine or @lanthipeptide-class-ii)"
    deaza = [_hit("GTP_cyclohydroI", "g1", 0), _hit("PTPS", "g2", 2000), _hit("QueC", "g3", 4000)]
    assert len(_windows(rule, *deaza, _hit("PF00589", "g9", 60_000))) == 1          # integrase within -rd (100 kb here)
    assert not _windows(rule, *deaza)                                                # no integrase
    far = [_hit("GTP_cyclohydroI", "g1", 0), _hit("PTPS", "g2", 2000), _hit("QueC", "g3", 30_000)]
    assert not _windows(rule, *far, _hit("PF00589", "g9", 40_000))                   # QueC 26 kb away: past CUTOFF 20
    assert not _windows(rule, *deaza, _hit("bTGT", "g4", 15_000), _hit("PF00589", "g9", 40_000))   # not(...) within 20 kb
    assert len(_windows(rule, *deaza, _hit("bTGT", "g4", 30_000), _hit("PF00589", "g9", 40_000))) == 1   # bTGT too far
    # anchors are genes with a hit the rule uses positively: a bTGT gene (only under not()) cannot start the rule
    lone = Rule.parse("@deazapurine", rules=asm)
    spread = [_hit("GTP_cyclohydroI", "g1", 0), _hit("PTPS", "g2", 2000), _hit("QueC", "g3", 30_000)]
    assert not _windows(lone, *spread, _hit("bTGT", "g4", 15_000))
    lan = [_hit("LANC_like", "g5", 0), _hit("DUF4135", "g5", 0)]                     # class II: one gene
    assert len(_windows(rule, *lan, _hit("PF00589", "g9", 5000))) == 1


def test_genes_the_rule_wants_absent_never_link_or_stretch_a_window(asm_dir):
    asm = AntismashRules(asm_dir)
    rule = Rule.parse("PF00589 and @lanthipeptide-class-i", {"PF00589": "PF00589"}, rules=asm)
    lan = [_hit("Lant_dehydr_N", "g1", 0), _hit("LANC_like", "g2", 2000)]
    # LanB/LanC ... 16 kb ... kinase ... 16 kb ... integrase: the kinase does not link them (-rd 20 kb)
    assert not _windows(rule, *lan, _hit("Pkinase", "k1", 19_000), _hit("PF00589", "g9", 36_000), gap=20_000)
    # integrase close, kinase 18 kb past it: one window that ends at the integrase, not at the kinase
    (w,) = _windows(rule, *lan, _hit("PF00589", "g9", 10_000), _hit("Pkinase", "k1", 29_000), gap=20_000)
    assert [h.query_protein for h in w] == ["Lant_dehydr_N", "LANC_like", "PF00589"]
    # a kinase fused to the LanC gene still rejects (looked up although it does not chain)
    assert not _windows(rule, *lan, _hit("Pkinase", "g2", 2000), _hit("PF00589", "g9", 10_000), gap=20_000)
    # plain rules: 'not x' still rejects an x within -rd of the hits
    plain = Rule.parse("a and b and not x")
    assert not _windows(plain, _hit("a", "g1", 0), _hit("b", "g2", 10_000), _hit("x", "g3", 28_000), gap=20_000)
    assert len(_windows(plain, _hit("a", "g1", 0), _hit("b", "g2", 10_000), _hit("x", "g3", 32_000), gap=20_000)) == 1
    # ... and in cds(LANC_like and not Pkinase) a separate kinase links nothing; a fused one still rejects
    lanc = Rule.parse("PF00589 and cds(LANC_like and not Pkinase)")
    assert not _windows(lanc, _hit("PF00589", "g1", 0), _hit("Pkinase", "k1", 19_000), _hit("LANC_like", "g2", 38_000),
                        gap=20_000)
    assert len(_windows(lanc, _hit("PF00589", "g1", 0), _hit("Pkinase", "k1", 5_000), _hit("LANC_like", "g2", 15_000),
                        gap=20_000)) == 1
    assert not _windows(lanc, _hit("PF00589", "g1", 0), _hit("LANC_like", "g2", 15_000), _hit("Pkinase", "g2", 15_000),
                        gap=20_000)


def test_names_the_rule_only_wants_absent(asm_dir):
    from gator_gc.search.rules import absent_names
    asm = AntismashRules(asm_dir)
    assert absent_names(Rule.parse("(PF04055 or p450) and @lanthipeptide-class-i", rules=asm)) == \
        ["Pkinase", "TIGR03604", "YcaO"]
    assert absent_names(Rule.parse("a and not b and (c or not a)")) == ["b"]          # a is also wanted present
    from gator_gc.search.rules import cds_clauses
    assert cds_clauses(Rule.parse("x and @lanthipeptide-class-i", rules=asm)) == ["cds(LANC_like and not Pkinase)"]
    assert cds_clauses(Rule.parse("cds(a and not c) or cds(a or c) or (a and not c)")) == \
        ["cds(a and not c)", "cds(a or c)"]


def test_prefilter_sees_inside_rules(asm_dir):
    asm = AntismashRules(asm_dir)
    rule = Rule.parse("PF00589 and @phosphonate", {"PF00589": "PF00589"}, rules=asm)
    sets = {"PF00589": np.array([1, 2, 3]), "Phosphonate": np.array([1]), "PEP_mutase": np.array([2]),
            "TIGR03604": np.array([9])}
    assert rule.possible_genomes(sets).tolist() == [1, 2]


def test_cli_rd_default_and_errors(asm_dir, tmp_path):
    from gator_gc.cli import antismash_rules, build_parser, config_from_args

    p = build_parser()

    def cfg(*extra):
        a = p.parse_args(["-d", str(tmp_path), "-o", str(tmp_path / "o"), "--antismash-rules", asm_dir, *extra])
        a.asm = antismash_rules(a, p)
        return config_from_args(a)

    c = cfg("-rule", "@deazapurine or @lanthipeptide-class-ii")
    assert c.required_distance_kb == 20 and c.optional_hmms[-1].endswith("antismash.hmm.gz") and c.antismash_rules
    assert cfg("-rule", "@lanthipeptide-class-ii").required_distance_kb == 10
    assert cfg("-rule", "@deazapurine", "-rd", "50").required_distance_kb == 50
    assert rule_refs("PF00589 and (@a or @b) and @a") == ["a", "b"]
    for bad in ("@nope", "@oligosaccharide"):
        with pytest.raises(SystemExit):
            cfg("-rule", bad)


def test_cli_plain_rule_keeps_86(tmp_path):
    from gator_gc.cli import build_parser, config_from_args
    (tmp_path / "x.faa").write_text(">a\nMKV\n>b\nMKV\n")
    a = build_parser().parse_args(["-d", str(tmp_path), "-o", str(tmp_path / "o"), "-q", str(tmp_path / "x.faa"),
                                   "-rule", "a and b"])
    assert config_from_args(a).required_distance_kb == 86 and not config_from_args(a).antismash_rules
    assert config_from_args(a).dedup_exact                       # identical windows grouped before aligning, always
    b = build_parser().parse_args(["-d", str(tmp_path), "-o", str(tmp_path / "o"), "-q", str(tmp_path / "x.faa"),
                                   "-rule", "a and b", "--score-tables", "--dedup-exact"])
    assert config_from_args(b).dedup_exact                       # the old flag is still accepted
    assert config_from_args(b).score_tables and not config_from_args(a).score_tables
    c = build_parser().parse_args(["-d", str(tmp_path), "-o", str(tmp_path / "o"), "-q", str(tmp_path / "x.faa"),
                                   "-rule", "a and b", "--dedup-method", "all-vs-all", "-cp", "unique"])
    assert (config_from_args(c).dedup_method, config_from_args(c).conservation_plot) == ("all-vs-all", "unique")


def test_genes_hit_only_by_not_names_do_not_centre_focal_weights_or_count_as_query_genes(asm_dir):
    import types
    from gator_gc.workflow.dedup import Deduplicator
    from gator_gc.workflow.pipeline import GatorPipeline
    asm = AntismashRules(asm_dir)
    p = GatorPipeline.__new__(GatorPipeline)
    p.cfg = types.SimpleNamespace(absent_queries=[], cds_clauses=[], restricted_queries=[])
    p.rule = Rule.parse("PF00589 and @lanthipeptide-class-i", {"PF00589": "PF00589"}, rules=asm)
    p.req_hits = {"c": [_hit("PF00589", "g1", 0), _hit("Pkinase", "k1", 5000), _hit("LANC_like", "g2", 9000),
                        _hit("Pkinase", "g2", 9000)]}
    p.opt_hits = {}
    assert p._query_loci() == {"g1|_|g.gbk"}       # the lone kinase k1 and the kinase-fused LanC g2 are neighbours
    gene = lambda hit: types.SimpleNamespace(gator_query="req", gator_hit=hit, gator_nrps=False, gator_pks=False)
    from gator_gc.search.rules import GeneRoles
    roles = GeneRoles.of(p.cfg)
    assert Deduplicator._gene_features(gene("Pkinase"), roles) == set()
    assert Deduplicator._gene_features(gene("LANC_like, Pkinase"), roles) == set()     # fused: fails the cds() part
    assert Deduplicator._gene_features(gene("LANC_like"), roles) == {"LANC_like"}
    assert Deduplicator._gene_features(gene("PF00589"), roles) == {"PF00589"}
    xor = GeneRoles(["a", "b"], ["cds(a xor b)"])
    assert xor.counts({"a"}) == {"a"} and xor.counts({"a", "b"}) == set() and xor.failed({"a", "b"}) == ["cds(a xor b)"]
    from gator_gc.search.rules import restricted_names
    assert restricted_names(Rule.parse("x and cds(a xor b) and not c and (a or d)")) == ["b", "c"]   # a is also free


def test_a_hit_of_an_unmet_rule_neither_links_hits_nor_counts_as_a_query_gene(asm_dir):
    """QueC is used only by @deazapurine. Next to a class-ii cluster, without GTP_cyclohydroI and PTPS, it is a neighbour:
    it must not bridge an integrase 29 kb away (-rd 20 kb) to the cluster, as APH (class-v) did beside class-ii."""
    from gator_gc.search.hits import outside_subrules
    from gator_gc.search.rules import sub_members
    asm = AntismashRules(asm_dir)
    rule = Rule.parse("PF00589 and (@deazapurine or @lanthipeptide-class-ii)", {"PF00589": "PF00589"}, rules=asm)
    assert rule.sub_only == {"GTP_cyclohydroI", "PTPS", "QueE", "QueC", "LANC_like", "DUF4135"}
    lan = [_hit("LANC_like", "g5", 30_000), _hit("DUF4135", "g5", 30_000)]
    integrase, quec = _hit("PF00589", "g9", 0), _hit("QueC", "g3", 15_000)
    assert not _windows(rule, integrase, quec, *lan, gap=20_000)                    # QueC links nothing: no window
    assert outside_subrules(rule, [integrase, quec, *lan]) == [quec]
    near = _hit("PF00589", "g9", 15_000)                                             # integrase itself within 20 kb
    (w,) = _windows(rule, near, *lan, gap=20_000)
    assert {h.locus.split("|")[0] for h in w} == {"g9", "g5"}
    # once @deazapurine holds around it, QueC counts and links again
    deaza = [_hit("GTP_cyclohydroI", "g1", 11_000), _hit("PTPS", "g2", 13_000), quec]
    assert outside_subrules(rule, [integrase, *deaza, *lan]) == []
    assert len(_windows(rule, integrase, *deaza, *lan, gap=20_000)) == 1
    genes = [{"PF00589"}, {"QueC"}, {"LANC_like", "DUF4135"}]
    assert sub_members(rule.subrules, genes, [(0, 1000), (15_000, 16_000), (30_000, 31_000)]) == {2}


def test_genes_of_a_rule_are_linked_by_its_cutoff_and_rd_links_the_rest(asm_dir):
    """-rd 5 kb: the deazapurine genes 7 kb apart (CUTOFF 20 kb) still form the cluster; PF00589 must be within 5 kb."""
    asm = AntismashRules(asm_dir)
    rule = Rule.parse("PF00589 and @deazapurine", {"PF00589": "PF00589"}, rules=asm)
    cluster = [_hit("GTP_cyclohydroI", "g1", 0), _hit("PTPS", "g2", 8_000), _hit("QueC", "g3", 16_000)]
    (w,) = _windows(rule, *cluster, _hit("PF00589", "g9", 19_000), gap=5_000)          # 2 kb after QueC
    assert {h.locus.split("|")[0] for h in w} == {"g1", "g2", "g3", "g9"}
    assert not _windows(rule, *cluster, _hit("PF00589", "g9", 27_000), gap=5_000)     # 10 kb after QueC: too far
    assert not _windows(rule, *cluster[:2], _hit("QueC", "g3", 40_000), _hit("PF00589", "g9", 43_000), gap=5_000)
