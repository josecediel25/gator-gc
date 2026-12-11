"""Rule syntax and truth tables, query files and the roles table."""
import os
import sys
import tempfile
import numpy as np
from gator_gc.core.config import GatorConfig
from gator_gc.search.hits import WindowFinder
from gator_gc.core.models import Hit
from gator_gc.search.rules import Rule, RuleSyntaxError
from gator_gc.search.queries import QuerySet


def test_cds_scope_requires_one_gene_to_satisfy_the_whole_expression():
    from gator_gc.core.exceptions import NoValidWindowsError
    rule = Rule.parse("(LanB_N or LanB_C) and cds(LANC_like and not Pkinase) and not YcaO")
    assert rule.has_cds and Rule.parse(str(rule)).node == rule.node          # printed form re-parses to the same rule
    assert str(rule) == "(LanB_N or LanB_C) and cds(LANC_like and not Pkinase) and not YcaO"

    def hit(name, locus, start):
        return Hit(name, "req", False, False, start, start + 100, f"{locus}|_|g.gbk", "g.gbk|-|c1")

    def windows(*hits):
        return WindowFinder(10_000, rule).find({"g.gbk|-|c1": list(hits)}) if hits else []

    # LanC on its own gene, kinase on another gene: the cds() condition holds
    assert len(windows(hit("LanB_N", "g1", 0), hit("LANC_like", "g2", 200), hit("Pkinase", "g3", 400))) == 1
    # kinase fused into the LanC gene (same locus): LanKC-like, rejected although both names are in the window
    try:
        windows(hit("LanB_N", "g1", 0), hit("LANC_like", "g2", 200), hit("Pkinase", "g2", 200))
        assert False
    except NoValidWindowsError:
        pass
    # two LanC genes, only one fused to a kinase: the clean one is enough
    assert len(windows(hit("LanB_C", "g1", 0), hit("LANC_like", "g2", 200), hit("Pkinase", "g2", 200),
                       hit("LANC_like", "g3", 400))) == 1
    # YcaO outside cds() still looks at the whole window
    try:
        windows(hit("LanB_N", "g1", 0), hit("LANC_like", "g2", 200), hit("YcaO", "g4", 600))
        assert False
    except NoValidWindowsError:
        pass


def test_cds_syntax_rules():
    from gator_gc.search.rules import RuleSyntaxError, rule_names
    assert rule_names("CDS(a and b) or c") == {"a", "b", "c"}                 # cds is a keyword, not a name
    assert Rule.parse("cds and b").terms == {"cds", "b"}                       # ...unless it is not followed by "("
    assert not Rule.parse("a and b").has_cds
    for bad in ("cds(a and cds(b))", "cds(a", "cds()"):
        try:
            Rule.parse(bad); assert False, bad
        except RuleSyntaxError:
            pass
    try:
        Rule.parse("cds(a)").evaluate({"a"}); assert False                    # per-gene data is required
    except ValueError:
        pass
    r = Rule.parse("cds(a and b) xor c")
    assert r.evaluate({"a", "b"}, [{"a", "b"}]) and not r.evaluate({"a", "b"}, [{"a"}, {"b"}])


def test_query_overlap_checker_pairs_modes_report_and_tsv():
    import csv as _csv, logging
    import gator_gc.search.overlaps as ov
    from gator_gc.core.exceptions import GatorError
    from gator_gc.workflow.pipeline import GatorPipeline
    from gator_gc.search.queries import QueryProtein
    calls = {"blastp": 0, "columns": None}
    ROWS = ["a\ta\t100\t100\t100\t500", "a\tb\t78.2\t92\t88\t200", "b\ta\t78.0\t88\t92\t190",
            "d\tc\t60\t70\t80\t150", "n1\tn2\t55\t60\t60\t120"]

    class FakeDiamond:
        def __init__(self, *a): pass
        def makedb(self, fasta, db): return db
        def blastp(self, q, db, out, qc, idt, us=False, columns=None):
            calls["blastp"] += 1; calls["columns"] = columns
            open(out, "w").write("\n".join(ROWS) + "\n")

    def make(mode):
        d = tempfile.mkdtemp()
        cfg = GatorConfig(db_dir="x", output_dir=os.path.join(d, "out"), threads=1, query_overlap=mode)
        os.makedirs(cfg.tmp_dir)
        p = GatorPipeline(cfg)
        for name, role in (("a", "req"), ("b", "req"), ("c", "opt"), ("d", "opt"), ("n1", "req"), ("n2", "opt"), ("h", "req")):
            p.queries.proteins[name] = QueryProtein(name, role, "MK")
        p.queries.proteins["n1"].is_nrps = p.queries.proteins["n2"].is_nrps = True
        p.queries.proteins["h"].is_nrps = p.queries.proteins["h"].is_pks = True
        merged = os.path.join(cfg.tmp_dir, "all_merged_queries.faa"); open(merged, "w").write(">a\nMK\n")
        return p, cfg

    ov_diamond, ov.Diamond = ov.Diamond, FakeDiamond
    records = []
    class Grab(logging.Handler):
        def emit(self, r): records.append(r.getMessage())
    handler = Grab(); logging.getLogger("gator_gc.search.overlaps").addHandler(handler)
    try:
        p, cfg = make("warn")
        p.check_query_overlaps()
        by = {(o.a, o.b): o for o in p.overlaps}
        assert set(by) == {("a", "b"), ("c", "d"), ("n1", "n2"), ("h", "n1"), ("h", "n2")}, set(by)
        ab = by[("a", "b")]
        assert ab.kind == "protein-protein" and (ab.identity, ab.cover_a, ab.cover_b, ab.bitscore) == (78.2, 92, 88, 200)   # best row
        cd = by[("c", "d")]
        assert (cd.cover_a, cd.cover_b, cd.role_a, cd.role_b) == (80, 70, "opt", "opt")                                  # row was d->c: swapped
        n12 = by[("n1", "n2")]
        assert n12.kind == "same modular class + protein-protein" and n12.identity == 55                                  # one merged entry
        assert by[("h", "n1")].kind == "modular subset"
        assert calls["columns"] == ("qseqid", "sseqid", "pident", "qcovhsp", "scovhsp", "bitscore")
        assert all(o.both_required for o in p.overlaps[:2]) and not p.overlaps[-1].both_required                          # worst first
        text = "\n".join(records)
        assert "5 query pair(s) are likely to hit the same genes" in text and "pure-AND rule" in text and "a <-> b" in text
        rows = list(_csv.reader(open(cfg.overlaps_file), delimiter="\t"))
        assert rows[0][:5] == ["query_a", "query_b", "kind", "role_a", "role_b"] and len(rows) == 6

        p, cfg = make("error")
        try:
            p.check_query_overlaps()
        except GatorError as e:
            assert "overlapping query pair" in str(e) and os.path.exists(cfg.overlaps_file)
        else:
            raise SystemExit("error mode did not stop")

        before = calls["blastp"]
        p, cfg = make("off"); p.check_query_overlaps()
        assert p.overlaps == [] and calls["blastp"] == before and not os.path.exists(cfg.overlaps_file)

        # HMM-protein overlap (pyhmmer search replaced by a stub); duplicate and non-query hits are ignored
        import gator_gc.search.hmm_search as hm
        real_iter = hm.iter_hits
        hm.iter_hits = lambda hmms, fasta, e, cut, cpus: iter([("PF1", "a"), ("PF1", "a"), ("PF1", "ghost")])
        try:
            p, cfg = make("warn")
            p.library, p.hmm_roles = type("L", (), {"hmms": {"PF1": object()}})(), {"PF1": "req"}
            ROWS[:] = []
            p.check_query_overlaps()
            (o,) = [x for x in p.overlaps if x.kind == "hmm-protein"]
            assert (o.a, o.b, o.role_a, o.role_b) == ("PF1", "a", "req", "req") and o.both_required
        finally:
            hm.iter_hits = real_iter

        # a single protein query makes no DIAMOND call; an HMM-only run (no merged FASTA) skips the check
        p, cfg = make("warn"); ROWS[:] = []
        for k in ("b", "c", "d", "n1", "n2", "h"): del p.queries.proteins[k]
        before = calls["blastp"]; p.check_query_overlaps()
        assert calls["blastp"] == before and p.overlaps == []
        os.remove(os.path.join(cfg.tmp_dir, "all_merged_queries.faa")); p.check_query_overlaps()
    finally:
        ov.Diamond = ov_diamond
        logging.getLogger("gator_gc.search.overlaps").removeHandler(handler)


def test_rule_truth_tables_and_precedence():
    r = Rule.parse("a AND b OR c")                      # (a AND b) OR c
    assert r.evaluate({"c"}) and r.evaluate({"a", "b"}) and not r.evaluate({"a"})
    r = Rule.parse("a XOR b")
    assert r.evaluate({"a"}) and r.evaluate({"b"}) and not r.evaluate({"a", "b"}) and not r.evaluate(set())
    r = Rule.parse("a AND NOT (b OR c)")
    assert r.evaluate({"a"}) and not r.evaluate({"a", "c"}) and not r.evaluate({"b"})
    r = Rule.parse('"my prot (1)" and x')               # quoting + case-insensitive operators
    assert r.terms == {"my prot (1)", "x"} and r.is_conjunction
    assert Rule.parse("a AND b AND c").is_conjunction and not Rule.parse("a OR b").is_conjunction
    assert Rule.parse("a XOR b XOR c").evaluate({"a", "b", "c"})        # parity
    assert str(Rule.parse("a AND b OR c")) == "(a and b) or c"


def test_rule_is_displayed_readably_and_reparses_to_the_same_rule():
    import itertools
    shown = {
        "pigC AND pigG AND pigI": "pigC and pigG and pigI",                 # flat chain, no nesting parentheses
        "pigC AND (pigG AND pigI)": "pigC and pigG and pigI",
        "a OR b OR c": "a or b or c",
        "a AND (b OR c)": "a and (b or c)",                                 # parentheses only where operators are mixed
        "a AND b OR c AND d": "(a and b) or (c and d)",
        "NOT a": "not a", "NOT (a OR b)": "not(a or b)", "a XOR NOT b": "a xor not b",   # not(...) only around more
        "NOT NOT a": "not(not a)", "not a and b": "not a and b",
        '"my prot (1)" and x': '"my prot (1)" and x',                       # names that need quotes keep them
    }
    for text, expected in shown.items():
        assert str(Rule.parse(text)) == expected, (text, str(Rule.parse(text)))
    assert str(Rule.all_of(["pigC", "pigG", "pigI"])) == "pigC and pigG and pigI"      # the default rule
    # property: displaying then re-parsing never changes the truth table
    for text in list(shown) + ["(a OR b) AND (c XOR d) AND NOT e", "a XOR b XOR c", "NOT (a AND b) OR c AND d XOR e"]:
        r = Rule.parse(text); r2 = Rule.parse(str(r))
        names = sorted(r.terms)
        for bits in itertools.product([False, True], repeat=len(names)):
            present = {n for n, b in zip(names, bits) if b}
            assert r.evaluate(present) == r2.evaluate(present), (text, present)


def test_antismash_style_rule_input_display_and_wrapping():
    text = """GTP_cyclohydroI and PTPS and (QueE or QueC) and
               not(dpdA1 or bTGT)"""                                          # multi-line, no space in not(
    r = Rule.parse(text)
    one = "GTP_cyclohydroI and PTPS and (QueE or QueC) and not(dpdA1 or bTGT)"
    assert str(r) == one and r.pretty(width=100) == one                       # short enough: one line
    assert r.evaluate({"GTP_cyclohydroI", "PTPS", "QueE"}) and r.evaluate({"GTP_cyclohydroI", "PTPS", "QueC"})
    assert not r.evaluate({"GTP_cyclohydroI", "PTPS", "QueC", "bTGT"}) and not r.evaluate({"GTP_cyclohydroI", "PTPS"})
    wrapped = r.pretty(width=48, indent="    ")
    lines = wrapped.split("\n")
    assert len(lines) >= 2 and all(l.endswith(" and") for l in lines[:-1]) and all(l.startswith("    ") for l in lines[1:])
    assert all(len(l) <= 48 for l in lines)
    assert " ".join(l.strip() for l in lines) == one                          # wrapping only inserts line breaks
    assert str(Rule.parse(wrapped)) == one                                    # and the wrapped text parses back
    assert Rule.parse("a or b").pretty(width=3, indent="  ") == "a or\n  b"    # too long -> breaks after the operator
    assert Rule.parse("a or b").pretty(width=6) == "a or b"                   # exactly fits -> stays on one line
    assert Rule.parse("not(a)").pretty(width=1) == "not a"                   # non-chain rules are never split


def test_rule_errors_and_aliases():
    known = {"PF00668": "Condensation", "Condensation": "Condensation", "q1": "q1"}
    assert Rule.parse("PF00668 AND q1", known).terms == {"Condensation", "q1"}
    for bad in ("", "a AND", "(a OR b", "a b", "a )", "AND a"):
        try:
            Rule.parse(bad); raise SystemExit(f"should have failed: {bad!r}")
        except RuleSyntaxError:
            pass
    try:
        Rule.parse("PF0066 AND q1", known)
    except RuleSyntaxError as e:
        assert "PF00668" in str(e)                      # suggestion
    else:
        raise SystemExit("unknown name accepted")


def test_queryset_hmm_features_and_rule_roles():
    q = QuerySet()
    q.proteins["q1"] = __import__("gator_gc.search.queries", fromlist=["QueryProtein"]).QueryProtein("q1", "req", "MKV")
    q.add_hmm("PF1", "req", ["41"])
    q.add_hmm("PF2", "opt", [])
    with tempfile.TemporaryDirectory() as d:
        n = q.write_fasta(os.path.join(d, "q.faa"))
        assert n == 1 and "PF1" not in open(os.path.join(d, "q.faa")).read()   # HMM features never hit FASTA/DIAMOND
    q.apply_rule({"PF1", "PF2"})
    assert q.proteins["q1"].query_type == "opt" and q.proteins["PF2"].query_type == "req"
    try:
        q.add_hmm("q1", "req", [])
    except Exception as e:
        assert "both" in str(e)
    else:
        raise SystemExit("name collision accepted")


def test_query_files_are_autodetected_and_parsed_from_the_command_line():
    from gator_gc.search.queries import sniff_query_file, split_query_files
    from gator_gc.cli import build_parser, config_from_args
    from gator_gc.core.exceptions import GatorError
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "a.faa"); open(fa, "w").write("\n>pigC prodigiosin synthase\nMKV\n")
        hm = os.path.join(d, "b.txt"); open(hm, "w").write("HMMER3/f [fake]\n")
        bad = os.path.join(d, "c.dat"); open(bad, "w").write("hello\n")
        empty = os.path.join(d, "e.faa"); open(empty, "w").write("")
        assert sniff_query_file(fa) == "fasta" and sniff_query_file(hm) == "hmm"      # by content, not extension
        assert split_query_files([fa, hm]) == ([fa], [hm])
        for p in (bad, empty, os.path.join(d, "missing")):
            try:
                sniff_query_file(p)
            except GatorError:
                pass
            else:
                raise SystemExit("bad query file accepted: " + p)
        a = build_parser().parse_args(["-rq", fa, hm, "-op", hm, "-d", "db", "-o", "out", "-n"])
        cfg = config_from_args(a)
        assert cfg.required_faa == [fa] and cfg.optional_faa == []
        assert cfg.required_hmms == [hm] and cfg.optional_hmms == [hm] and cfg.dry_run


def test_first_word_aliases_and_roles_table():
    q = QuerySet()
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "q.faa")
        open(fa, "w").write(">pigC prodigiosin synthase\nMKV\n>pigG other thing\nMKL\n>pigG second\nMKI\n")
        q.add_fasta(fa, "req")
    q.add_hmm("PF1", "opt", source="x.hmm")
    al = q.aliases()
    assert al.get("pigC") == "pigC_prodigiosin_synthase" and "pigG" not in al        # ambiguous alias dropped
    q.apply_rule({"PF1", "pigC_prodigiosin_synthase"})
    text = "\n".join(q.roles_lines())
    assert "x.hmm" in text and "q.faa" in text and "not in -rule" in text and "by -rule" in text


def test_dry_run_stops_before_the_genome_search_and_writes_params():
    from gator_gc.workflow.pipeline import GatorPipeline
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "out"); os.makedirs(out)
        fa = os.path.join(d, "q.faa"); open(fa, "w").write(">a first\nMKV\n>b second\nMKL\n")
        cfg = GatorConfig(db_dir="/db", output_dir=out, required_faa=[fa], rule="a and b", dry_run=True,
                          query_overlap="off", no_neighborhood_figs=True, threads=1)
        p = GatorPipeline(cfg)
        called = []
        for name in ("classify_queries", "search_genome_database", "search_custom_hmms", "find_windows", "build_windows",
                     "deduplicate", "write_scores", "make_figures"):
            setattr(p, name, lambda n=name: called.append(n))
        import gator_gc.workflow.pipeline as pl
        pl.pyhmmer_available = lambda: True                           # sandbox has no pyhmmer
        p.prepare = lambda: None
        p.classify_queries = lambda: (called.append("classify_queries"), p.queries.add_fasta(fa, "req"))
        p.run()
        assert called == ["classify_queries"], called                  # nothing after the overlap check ran
        text = open(cfg.params_file).read()
        assert "dry run" in text.lower() and "not searched" in text and "a and b" in text


def test_rule_mode_uses_q_and_is_exclusive_with_rq_op():
    from gator_gc.cli import main, build_parser, config_from_args
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "all.faa"); open(fa, "w").write(">a x\nMKV\n>b y\nMKL\n")
        hm = os.path.join(d, "p.hmm"); open(hm, "w").write("HMMER3/f fake\n")
        base = ["-d", "db", "-o", os.path.join(d, "out")]
        for bad in (["-q", fa, "-rq", fa, "-rule", "a"], ["-q", fa, "-op", fa, "-rule", "a"], ["-rq", fa, "-rule", "a"],
                    ["-q", fa], []):
            try:
                main(bad + base)
            except SystemExit as e:
                assert e.code == 2, bad
            else:
                raise AssertionError("accepted: %s" % bad)
        cfg = config_from_args(build_parser().parse_args(["-q", fa, hm, "-rule", "a and not p"] + base))
        assert cfg.required_faa == [] and cfg.optional_faa == [fa] and cfg.optional_hmms == [hm] and cfg.rule
        q = QuerySet()
        q.add_fasta(fa, "opt"); q.add_hmm("p", "opt", source="p.hmm")
        q.apply_rule({"a", "p"})
        text = "\n".join(q.roles_lines(rule_mode=True))
        assert "required (in -rule)" in text and "by -rule" not in text


def test_parse_marks_reports_the_bad_line():
    from gator_gc.search.homology import AllVsAllParser
    from gator_gc.core.exceptions import GatorError
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "t.tsv")
        open(f, "w").write("1|5\t2|6\ngarbage line\n")
        p = AllVsAllParser.__new__(AllVsAllParser)
        p.win_names = ["a"]; p.windows = type("W", (), {"info": {}})()
        p._key_index = lambda: (np.array([1]), np.array([0]), np.array([0]))
        try:
            p.parse_marks(f)
            raise AssertionError("expected GatorError")
        except GatorError as e:
            assert "t.tsv:2:" in str(e)


def test_big_hmm_file_with_a_rule_loads_and_searches_only_the_named_profiles():
    import types
    import gator_gc.search.hmm_search as hm
    from gator_gc.search.rules import rule_names
    assert rule_names('GTP_cyclohydroI and PTPS and (QueE or "PF00501") and not(bTGT)') == {"GTP_cyclohydroI", "PTPS", "QueE", "PF00501", "bTGT"}
    profiles = [types.SimpleNamespace(name=f"fam{i}".encode(), accession=f"PF{i:05d}.7".encode()) for i in range(25000)]
    class HMMFile:
        def __init__(self, path): pass
        def __enter__(self): return self
        def __exit__(self, *a): pass
        def __iter__(self): return iter(profiles)
    fake = types.ModuleType("pyhmmer"); fake.plan7 = types.SimpleNamespace(HMMFile=HMMFile)
    saved = sys.modules.get("pyhmmer"); sys.modules["pyhmmer"] = fake
    try:
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "Pfam-A.hmm"); open(f, "w").write("x")
            lib = hm.HmmLibrary(); lib.add_file(f, wanted={"fam3", "PF00010", "PF00020.7"})
            assert sorted(lib.hmms) == ["fam10", "fam20", "fam3"] and lib.aliases["PF00010"] == "fam10"
            lib2 = hm.HmmLibrary(); lib2.add_file(f, wanted={"nothing_here"})                 # no profile of this file is used: fine
            assert not lib2.hmms
            full = hm.HmmLibrary(); full.add_file(f); assert len(full.hmms) == 25000          # without a rule everything loads
    finally:
        if saved is None: sys.modules.pop("pyhmmer", None)
        else: sys.modules["pyhmmer"] = saved


def test_ro_names_are_kept_as_optional_and_validated():
    import gator_gc.workflow.pipeline as pl
    from gator_gc.core.exceptions import GatorError
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "q.faa")
        open(f, "w").write(">a x\nMKKLLPTAAAG\n>b\nMSTNPKPQRK\n>c\nMAAAAAA\n>d\nMGGGGGG\n")
        def make(ro):
            cfg = GatorConfig(db_dir=d, output_dir=os.path.join(d, "o" + str(len(ro))), optional_faa=[f], rule="a and b",
                              rule_optional=ro, threads=1)
            os.makedirs(cfg.tmp_dir, exist_ok=True)
            p = pl.GatorPipeline(cfg)
            saved = pl.modular_domain_hits; pl.modular_domain_hits = lambda *a, **k: {}
            try: p.classify_queries()
            finally: pl.modular_domain_hits = saved
            return p
        p = make(["c"])
        assert sorted(p.queries.proteins) == ["a_x", "b", "c"]                       # d is ignored, c is kept
        p.resolve_roles()
        assert p.queries.proteins["c"].query_type == "opt" and p.queries.proteins["a_x"].query_type == "req"
        for bad, msg in ((["zzz"], "Unknown name"), (["a"], "both -rule and -ro")):
            try: make(bad).resolve_roles(); assert False
            except GatorError as e: assert msg in str(e), str(e)
        # -ro FILE: every query in that file is optional; those the rule names stay required (no 'both' error)
        g = os.path.join(d, "opt.faa")
        open(g, "w").write(">a\nMKKLLPTAAAG\n>e\nMWWWWWW\n>f\nMQQQQQQ\n")
        cfg = GatorConfig(db_dir=d, output_dir=os.path.join(d, "of"), optional_faa=[f, g], rule="a and b",
                          rule_optional_files=[g], threads=1)
        os.makedirs(cfg.tmp_dir, exist_ok=True)
        p = pl.GatorPipeline(cfg)
        saved = pl.modular_domain_hits; pl.modular_domain_hits = lambda *a, **k: {}
        try: p.classify_queries()
        finally: pl.modular_domain_hits = saved
        p.resolve_roles()
        roles = {n: q.query_type for n, q in p.queries.proteins.items()}
        assert roles["e"] == roles["f"] == "opt" and roles["b"] == "req" and "c" not in roles and "d" not in roles


def test_ro_takes_a_query_file_from_the_command_line():
    from gator_gc.cli import build_parser, config_from_args
    with tempfile.TemporaryDirectory() as d:
        q, extra = os.path.join(d, "q.faa"), os.path.join(d, "extra.faa")
        for path in (q, extra):
            open(path, "w").write(">x\nMKKLLPTAAAG\n")
        a = build_parser().parse_args(["-q", q, "-rule", "x", "-ro", extra, "y", "-d", d, "-o", os.path.join(d, "o")])
        cfg = config_from_args(a)
        assert cfg.rule_optional == ["y"] and cfg.rule_optional_files == [os.path.abspath(extra)]
        assert os.path.abspath(extra) in map(os.path.abspath, cfg.optional_faa)              # loaded without -q too


def test_dropped_hit_runs_are_summarised_in_one_line(caplog):
    import logging
    rule = Rule.parse("a and b")

    def hit(name, locus, start, contig):
        return Hit(name, "req", False, False, start, start + 100, f"{locus}|_|g.gbk", f"g.gbk|-|{contig}")
    contigs = {f"g.gbk|-|c{i}": [hit("a", f"l{i}", 0, f"c{i}")] for i in range(1000)}      # 1000 runs with 'a' only
    contigs["g.gbk|-|ok"] = [hit("a", "x1", 0, "ok"), hit("b", "x2", 200, "ok")]
    with caplog.at_level(logging.DEBUG, logger="gator_gc"):
        assert len(WindowFinder(10_000, rule).find(contigs)) == 1
    lines = [r.getMessage() for r in caplog.records if "rule" in r.getMessage().lower()]
    assert len(lines) == 1 and "1,000" in lines[0] and "a: 1,000" in lines[0], lines


def test_a_broken_rule_stops_the_command_line_before_anything_runs(capsys):
    import pytest
    from gator_gc.cli import main, rule_syntax_error
    glued = "int|WP_1 and cds(LANC_like and DUF4135)--resume"          # no space after the closing quote in the shell
    assert "is a space missing after the rule's closing quote" in rule_syntax_error(glued)
    assert "Missing closing parenthesis" in rule_syntax_error("a and (b or c")
    assert rule_syntax_error("Lant-dehydr and cds(LANC_like and not Pkinase)") == ""    # hyphenated names are fine
    with tempfile.TemporaryDirectory() as d:
        with pytest.raises(SystemExit) as e:
            main(["-q", "x.hmm", "-rule", glued, "-d", d, "-o", os.path.join(d, "out")])
        assert e.value.code == 2 and not os.path.exists(os.path.join(d, "out"))       # nothing created, nothing searched
    assert "-rule:" in capsys.readouterr().err


def test_an_unknown_rule_name_stops_the_run_before_the_search():
    import types
    import pytest
    from gator_gc.core.exceptions import GatorError
    from gator_gc.workflow.pipeline import GatorPipeline
    p = GatorPipeline.__new__(GatorPipeline)
    p.cfg = types.SimpleNamespace(rule="pigC and pigZ", rule_optional=[])
    p.queries = types.SimpleNamespace(proteins={"pigC": None, "pigX": None}, aliases=lambda: {})
    p.library, p.rule = None, None
    with pytest.raises(GatorError, match="Unknown name 'pigZ'.*nothing was searched"):
        p._early_parameters()


def test_a_long_absent_only_gene_starting_before_another_still_rejects_the_window():
    """'not X': X hits are looked up within -rd of a run. A long X gene that starts before a short one must not be
    skipped (the lookup used to step back only one gene)."""
    from gator_gc.core.exceptions import NoValidWindowsError
    h = lambda q, s, e, tag: Hit(q, "req", False, False, s, e, f"{tag}|_|g.gbk", "g.gbk|-|c1")
    hits = [h("X", 0, 5000, "x_long"), h("X", 100, 200, "x_short"), h("A", 5500, 6000, "a1")]
    try:
        WindowFinder(1000, Rule.parse("A and not X")).find({"g.gbk|-|c1": hits})
    except NoValidWindowsError:
        pass
    else:
        raise AssertionError("X ends 500 bp before A (-rd 1000): the window must be rejected")
