"""End to end: pre-gator-gc builds a small synthetic database (real code; only the GenBank parser, DIAMOND and pyhmmer are
stand-ins, see helpers.FakeDiamond, helpers.fake_pyhmmer_module and procfake.motif_search), then the gator-gc command
line runs the whole pipeline on it in many configurations, and the follow-up commands run on a finished run.

The synthetic genomes (60 kb contigs, a gene every 2 kb) carry the query families at known places, so the windows each
rule must find are known:

    genome  A  B  C  HX  deazapurine genes          phosphonate genes             windows of 'A and B'
    G0      10 16 20 24  12,14,18 (complete)        -                             yes
    G1      = G0, other names (identical proteins: a duplicate window)            yes
    G2      A' B' at 10, 40; deaza with QueC 38 kb away (fails its CUTOFF 20)     yes
    G3      A, HX; deaza complete but bTGT within 20 kb (not(...) fails)          no
    G4      B, C                                                                  no
    G5      A, B; lone GTP_cyclohydroI; Phosphonate + PEP_mutase at 28, 30 kb      yes (and on a 2nd contig: A, B)
    G6      A, B; Phosphonate+2xMGT on one protein (MGT wins), PEP_mutase (.gz)  yes
    G7      fillers only                                                          no
"""
import contextlib
import gzip
import json
import logging
import os
import random
import shutil
import sys
import types

import pytest

sys.path.insert(0, os.path.dirname(__file__))
import procfake                                                          # noqa: E402
from helpers import (FakeDiamond, _RecordingWriter, _strict_pygenomeviz_stub, fake_pyhmmer_module,  # noqa: E402
                     hmm_text)
from test_antismash_rules import LOOSE, PROFILES, RELAXED, STRICT       # noqa: E402

AMINO = procfake.AMINO
SLOT = 2000                                     # one gene every 2 kb
CONTIG = 60_000
POOLS = []                                      # worker pools of the HMM searches started (their sizes)


def _rand_seq(rng, n):
    return "".join(rng.choice(AMINO) for _ in range(n))


def _mutate(rng, seq, frac):
    s = list(seq)
    for i in rng.sample(range(5, len(s)), int(frac * len(s))):
        s[i] = AMINO[(AMINO.index(s[i]) + 1 + rng.randrange(19)) % 20]
    return "".join(s)


def _with_motifs(rng, n, names, copies=None):
    """A protein of length ``n`` carrying the motif of each fake profile in ``names`` (``copies``: name -> times)."""
    seq = _rand_seq(rng, n)
    pos = 15
    for name in names:
        for _ in range((copies or {}).get(name, 1)):
            m = procfake.motif(name)
            seq = seq[:pos] + m + seq[pos + len(m):]
            pos += len(m) + 3
    return seq


class Families:
    def __init__(self, seed=5):
        rng = self.rng = random.Random(seed)
        self.base = {"A": _rand_seq(rng, 90), "B": _rand_seq(rng, 110), "C": _rand_seq(rng, 70)}
        self.base["HX"] = _with_motifs(rng, 95, ["HX"])
        for p in ("GTP_cyclohydroI", "PTPS", "QueC", "bTGT", "PEP_mutase"):
            self.base[p] = _with_motifs(rng, 80 + len(p), [p])
        self.base["Phosphonate"] = _with_motifs(rng, 120, ["Phosphonate"])
        self.base["PhosMGT"] = _with_motifs(rng, 121, ["Phosphonate", "MGT"], {"MGT": 2})
        self.fillers = [_rand_seq(rng, 60 + 3 * i) for i in range(30)]     # distinct lengths: distinct families


def _gbk(contig, genes):
    """GenBank text of one contig: genes = [(slot, locus, sequence, strand)]."""
    feats = []
    for slot, locus, seq, strand in genes:
        start, end = slot * SLOT + 101, slot * SLOT + 100 + 3 * len(seq) + 3
        loc = f"complement({start}..{end})" if strand < 0 else f"{start}..{end}"
        feats.append(f"     gene            {loc}\n                     /locus_tag=\"{locus}\"\n"
                     f"     CDS             {loc}\n                     /locus_tag=\"{locus}\"\n"
                     f"                     /product=\"protein {locus}\"\n                     /translation=\"{seq}\"\n")
    return (f"LOCUS       {contig}            {CONTIG} bp    DNA     linear   BCT 01-JAN-2020\nDEFINITION  synthetic.\n"
            f"ACCESSION   {contig}\nVERSION     {contig}.1\nFEATURES             Location/Qualifiers\n"
            f"     source          1..{CONTIG}\n                     /organism=\"Synthetic bug\"\n" + "".join(feats) +
            "ORIGIN\n        1 acgtacgtac\n//\n")


def _layout(fam):
    """genome -> {slot: family} (slots in units of 2 kb); fillers everywhere else."""
    deaza = {6: "GTP_cyclohydroI", 7: "PTPS", 9: "QueC"}
    g0 = {5: "A", 8: "B", 10: "C", 12: "HX", **deaza}
    return {
        "G0": g0, "G1": dict(g0),
        "G2": {5: "A'", 20: "B'", 22: "HX", 6: "GTP_cyclohydroI", 7: "PTPS", 25: "QueC"},
        "G3": {5: "A", 12: "HX", **deaza, 11: "bTGT"},
        "G4": {8: "B", 10: "C"},
        "G5": {5: "A", 6: "B", 8: "GTP_cyclohydroI", 14: "Phosphonate", 15: "PEP_mutase"},
        "G6": {5: "A", 6: "B", 14: "PhosMGT", 15: "PEP_mutase"},
        "G7": {},
    }


def write_genomes(folder):
    fam = Families()
    rng = random.Random(9)
    variants = {"A'": _mutate(rng, fam.base["A"], 0.12), "B'": _mutate(rng, fam.base["B"], 0.12)}
    os.makedirs(folder)
    g0_fill = None
    for g, slots in _layout(fam).items():
        genes = []
        if g == "G1":
            fill = g0_fill
        else:
            fill = {s: _mutate(rng, fam.fillers[rng.randrange(len(fam.fillers))], 0.05) for s in range(30)}
        if g == "G0":
            g0_fill = fill
        for s in range(30):
            name = slots.get(s)
            seq = variants.get(name) or fam.base.get(name) if name else fill[s]
            genes.append((s, f"{g}_{s:02d}", seq, -1 if s % 4 == 3 else 1))
        text = _gbk(f"NZ_{g}", genes)
        if g == "G5":                       # a second contig with A and B (no phosphonate genes)
            text += _gbk("NZ_G5b", [(s, f"G5b_{s:02d}", fill[s], 1) for s in range(3)] +
                         [(3, "G5b_03", fam.base["A"], 1), (4, "G5b_04", fam.base["B"], -1)])
        if g == "G6":                       # read compressed
            with gzip.open(os.path.join(folder, f"{g}.gbk.gz"), "wt") as fh:
                fh.write(text)
            continue
        with open(os.path.join(folder, f"{g}.gbk"), "w") as fh:
            fh.write(text)
    return fam


def write_queries(d, fam):
    with open(os.path.join(d, "req.faa"), "w") as fh:
        fh.write(f">A first query\n{fam.base['A']}\n>B second query\n{fam.base['B']}\n")
    with open(os.path.join(d, "opt.faa"), "w") as fh:
        fh.write(f">C optional query\n{fam.base['C']}\n")
    with open(os.path.join(d, "hx.hmm"), "w") as fh:
        fh.write(hmm_text(["HX"], {"HX": "PF99999.1"}, cutoffs={"HX": 12.0}))   # curated cutoffs: -hc ga/tc/nc


def write_antismash(d):
    """The rule files of tests/test_antismash_rules.py, with profiles the fake reader can load."""
    os.makedirs(d)
    with open(os.path.join(d, "hmmdetails.txt"), "w") as fh:
        fh.write("".join(f"{p}\t{p} profile\t25\t{p}.hmm\n" for p in PROFILES))
    for name, text in (("strict.txt", STRICT), ("relaxed.txt", RELAXED), ("loose.txt", LOOSE)):
        with open(os.path.join(d, name), "w") as fh:
            fh.write(text)
    with open(os.path.join(d, "VERSION"), "w") as fh:
        fh.write("8.0.0\n")
    with open(os.path.join(d, "filterhmmdetails.txt"), "w") as fh:
        fh.write("YcaO,TIGR03604\nPhosphonate,PEP_mutase,MGT\n")
    with gzip.open(os.path.join(d, "antismash.hmm.gz"), "wb") as fh:
        fh.write(hmm_text(PROFILES).encode())


@contextlib.contextmanager
def fake_tools():
    """Every external piece replaced for the duration (pyhmmer, DIAMOND, Biopython, pygenomeviz, the GenBank indexer)."""
    import gator_gc.search.hmm_search as hm
    import gator_gc.search.tools as tools
    import gator_gc.workflow.pipeline as pl
    import gator_gc.workflow.pre_pipeline as pp
    import gator_gc.analysis.windows as W
    from fakes import fake_index_genome
    stub, _ = _strict_pygenomeviz_stub()
    bio = types.ModuleType("Bio")
    bio.SeqIO = object()
    mp = pytest.MonkeyPatch()
    try:
        mp.setitem(sys.modules, "pyhmmer", fake_pyhmmer_module())
        mp.setitem(sys.modules, "pygenomeviz", stub)
        mp.setitem(sys.modules, "Bio", bio)
        mp.delitem(sys.modules, "gator_gc.output.plotting", raising=False)     # imported again with the stub
        mp.setattr(hm, "_search_block", procfake.motif_search)
        mp.setattr(hm, "_digital_block", procfake.parse_fasta)
        mp.setattr(hm, "_block_size", lambda residues, workers: 1500)       # several blocks: worker processes with cpus 2
        for name in ("makedb", "makedb_stream", "cluster", "blastp"):
            mp.setattr(tools.Diamond, name, getattr(FakeDiamond, name))
        mp.setattr(pl, "check_binaries", lambda *a: None)
        mp.setattr(pp, "check_binaries", lambda *a: None)
        mp.setattr(pp, "index_genome", fake_index_genome)
        mp.setattr(pp, "modular_protein_hits", lambda *a, **k: {})
        mp.setattr(W.GenbankWindowWriter, "_write_contig", _RecordingWriter._write_contig)
        pool_init = hm._Pool.__init__

        def counted(self, spec, workers):
            POOLS.append(workers)
            pool_init(self, spec, workers)
        mp.setattr(hm._Pool, "__init__", counted)
        yield
    finally:
        mp.undo()
        logging.getLogger("gator_gc").handlers.clear()


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """The database (built once by pre-gator-gc), queries and antiSMASH data. Each run copies the database folder, so
    HMM caches of one run never answer another's search (except where a test wants that)."""
    from gator_gc.workflow.pre_pipeline import PreConfig, PreGatorPipeline
    root = tmp_path_factory.mktemp("e2e")
    with fake_tools():
        fam = write_genomes(str(root / "genomes"))
        PreGatorPipeline(PreConfig(genomes=[str(root / "genomes")], output_dir=str(root / "db"), threads=2)).run()
    write_queries(str(root), fam)
    write_antismash(str(root / "asm"))
    return types.SimpleNamespace(root=root, db=str(root / "db"), fam=fam, asm=str(root / "asm"),
                                 req=str(root / "req.faa"), opt=str(root / "opt.faa"), hmm=str(root / "hx.hmm"))


@pytest.fixture
def tools_():
    with fake_tools():
        yield


def gator(argv):
    from gator_gc.cli import main
    return main(argv)


def fresh_db(world, tag):
    dst = str(world.root / f"db_{tag}")
    shutil.rmtree(dst, ignore_errors=True)
    shutil.copytree(world.db, dst)
    return dst


# ------------------------------------------------------------------ reading a finished run
def read_tsv(path):
    with open(path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    return rows[0], rows[1:]


def windows_of(out):
    """(header, rows) of windows.tsv."""
    head, rows = read_tsv(os.path.join(out, "windows_genbanks", "windows.tsv"))
    return head, rows


def summary(out):
    """What must be the same for equivalent runs: windows (names, places), the hits table, unique windows and scores."""
    _, wrows = windows_of(out)
    _, hrows = read_tsv(os.path.join(out, "windows_genbanks", "gator_hits.tsv"))
    res = {"windows": sorted(map(tuple, wrows)), "hits": sorted(map(tuple, hrows))}
    unq = os.path.join(out, "deduplication_data", "unq_comp.tsv")
    if os.path.exists(unq):
        res["dedup"] = sorted(map(tuple, read_tsv(unq)[1] + [read_tsv(unq)[0]]))
    gfs = os.path.join(out, "concatenated_scores", "concatenated_gfs.csv")
    if os.path.exists(gfs):
        with open(gfs) as fh:
            res["gfs"] = sorted(fh.read().splitlines())
    return res


def genomes_with_windows(out):
    head, rows = windows_of(out)
    col = next(i for i, h in enumerate(head) if h.lower() in ("genome", "genome_id"))
    return sorted({r[col].split(".")[0] for r in rows})



def run_gator(world, tmp_path, args, cpus=1, tag="run", db=None, out=None, expect=0, crash=False):
    """gator-gc on a copy of the database; returns (output folder, the pipeline object, log text)."""
    import gator_gc.workflow.pipeline as pl
    out = out or str(tmp_path / tag)
    made = []
    init = pl.GatorPipeline.__init__

    def record(self, cfg):
        init(self, cfg)
        made.append(self)
    pl.GatorPipeline.__init__ = record
    try:
        rc = gator([*args, "-d", db or fresh_db(world, tag), "-o", out, "-t", str(cpus)])
    finally:
        pl.GatorPipeline.__init__ = init
    text = open(os.path.join(out, "gator_gc.log")).read() if os.path.exists(os.path.join(out, "gator_gc.log")) else ""
    assert rc == expect, text[-3000:]
    if not crash:                                          # (a resumed run appends to the log: its own part only)
        last = text.split("Starting: prepare")[-1]
        assert "Traceback" not in last and "unexpected" not in last, last[-3000:]
    return out, (made[-1] if made else None), text


def check_outputs(out, network=True, figures=True):
    """Every result file is there and they agree with each other."""
    wt = os.path.join(out, "windows_genbanks", "windows.tsv")
    head, rows = read_tsv(wt)
    assert head[:5] == ["window", "genome", "contig", "start", "end"]
    windows = {r[0] for r in rows}
    numbers = {int(w.split("--")[0].split("_")[1]) for w in windows}
    assert numbers == set(range(1, len(windows) + 1))                     # numbered 1..n, each once
    hh, hits = read_tsv(os.path.join(out, "windows_genbanks", "gator_hits.tsv"))
    wcol = hh.index("window")
    in_windows = {h[wcol] for h in hits if h[wcol] not in ("", "NA", "None")}
    assert in_windows == {str(n) for n in numbers}                         # every window has hits; hits name real windows
    for r in rows:                                                        # each hit lies inside its window
        n = r[0].split("--")[0].split("_")[1]
        for h in hits:
            if h[wcol] == n:
                assert h[hh.index("genome_contig_id")].startswith(r[1]) and int(r[3]) <= int(h[hh.index("start_position")]) \
                    and int(h[hh.index("end_position")]) <= int(r[4]) + 1, (r, h)
    params = open(os.path.join(out, "run_parameters.txt")).read()
    assert "Status                  : completed" in params and f"Windows found           : {len(windows)}" in params
    settings = json.load(open(os.path.join(out, "gator_gc_settings.json")))
    assert settings["window_protein_residues"] > 0
    unq = os.path.join(out, "deduplication_data", "unq_comp.tsv")
    pairs = [tuple(line.split()) for line in open(unq)]                   # (window, its focal); a window that a later
    assert {w for w, _ in pairs} == windows and {r for _, r in pairs} <= windows   # focal also matched is listed again
    unique = {r for _, r in pairs}
    assert all((w, w) in pairs for w in unique)
    assert f"Unique windows          : {len(unique)}" in params
    with open(os.path.join(out, "concatenated_scores", "concatenated_gfs.csv")) as fh:
        head = fh.readline().strip()
        assert head in ("Gator Focal Window,Gator Window,Gator Focal Score",
                        "Gator Focal Window,Gator Window,Gator Focal Score,Gator Focal Score (v1)"), head
        scores = [line.strip().split(",") for line in fh if line.strip()]
    if len(unique) > 1:
        assert {s[0][:-5] for s in scores} == unique and {s[1][:-5] for s in scores} <= windows
        assert all(0 <= float(s[2]) <= 1.0 + 1e-9 for s in scores)
        assert all(float(s[2]) == 1.0 for s in scores if s[0] == s[1])
    baseline = read_tsv(os.path.join(out, "concatenated_scores", "query_baseline.tsv"))
    assert baseline[0] == ["window", "query_baseline"] and {r[0] for r in baseline[1]} <= unique
    net = os.path.join(out, "gator_network")
    if network and len(unique) > 1:
        for f in ("network.html", "nodes.tsv", "edges.tsv", "families_0.5.tsv"):
            assert os.path.getsize(os.path.join(net, f)) > 0, f
        nh, nodes = read_tsv(os.path.join(net, "nodes.tsv"))
        assert {r[0] for r in nodes} == unique
    elif not network:
        assert not os.path.exists(os.path.join(net, "nodes.tsv"))
    if figures and len(unique) > 1:
        assert os.path.getsize(os.path.join(out, "concatenated_scores", "clustermap_gfs.html")) > 0
        assert {f.split("_neighborhoods")[0] for f in os.listdir(os.path.join(out, "gator_neighborhoods_plots"))} == unique
    assert not os.path.exists(os.path.join(out, "tmp"))                    # cleaned up (no --keep-tmp, no --resume)
    return windows, unique


ALL = ["G0", "G1", "G2", "G5", "G6"]
CONFIGS = {
    # name: (arguments, genomes with windows, prefilter used, optional names expected in the hits)
    "simple": (lambda w: ["-rq", w.req, "-op", w.opt, w.hmm], ALL, True, {"C_optional_query", "HX"}),
    "rule-no-ro": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and B"], ALL, True, set()),
    "rule-ro-names": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and B", "-ro", "C,HX"], ALL, True,
                      {"C_optional_query", "HX"}),
    "rule-ro-file": (lambda w: ["-q", w.req, w.hmm, "-rule", "A and B", "-ro", w.opt, "HX"], ALL, True,
                     {"C_optional_query", "HX"}),
    "rule-no-prefilter": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A or not B", "-ro", "HX"],
                          ["G0", "G1", "G2", "G3", "G5", "G6"], False, {"HX"}),
    "asm": (lambda w: ["-q", w.req, w.opt, "-rule", "A and (@deazapurine or @phosphonate)", "-ro", "C",
                       "--antismash-rules", w.asm], ["G0", "G1", "G5"], False, {"C_optional_query"}),
    "asm-no-ro": (lambda w: ["-q", w.req, "-rule", "A and @deazapurine", "--antismash-rules", w.asm, "-nn"],
                  ["G0", "G1"], True, set()),
    "simple-hmm-required": (lambda w: ["-rq", w.req, w.hmm, "-op", w.opt], ["G0", "G1", "G2"], True,
                            {"C_optional_query"}),
    "families": (lambda w: ["-rq", w.req, "-op", w.opt, w.hmm, "--scoring", "families"], ALL, True,
                 {"C_optional_query", "HX"}),
    "all-vs-all": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and B", "-ro", "C,HX", "--dedup-method",
                              "all-vs-all", "--gfs-baseline", "subtract", "--score-tables", "-cp", "unique",
                              "--dedup-cutoff", "0.6"], ALL, True, {"C_optional_query", "HX"}),
    "rule-hmm-accession": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and PF99999", "-ro", "C"],
                           ["G0", "G1", "G2", "G3"], True, {"C_optional_query"}),
    "simple-no-op": (lambda w: ["-rq", w.req], ALL, True, set()),
    "hmm-only": (lambda w: ["-q", w.hmm, "-rule", "HX", "-nc"], ["G0", "G1", "G2", "G3"], False, set()),
    "asm-only": (lambda w: ["-rule", "@deazapurine", "--antismash-rules", w.asm], ["G0", "G1"], True, set()),
    "asm-ro-file": (lambda w: ["-q", w.req, "-rule", "@deazapurine and A", "-ro", w.opt, "--antismash-rules", w.asm,
                               "--no-network"], ["G0", "G1"], True, {"C_optional_query"}),
}


@pytest.fixture(scope="module")
def finished(world, tmp_path_factory):
    """Results of every configuration at 1 and 2 processes (computed once, compared by the tests below)."""
    base = tmp_path_factory.mktemp("runs")
    done, pools = {}, {}
    with fake_tools():
        for name, (args, *_rest) in CONFIGS.items():
            for cpus in (1, 2):
                tag = f"{name}-{cpus}"
                before = len(POOLS)
                done[name, cpus] = run_gator(world, base, args(world), cpus=cpus, tag=tag)
                pools[done[name, cpus][0]] = len(POOLS) - before
    return done, pools


@pytest.mark.parametrize("name", list(CONFIGS))
def test_whole_run_finds_the_expected_windows_and_writes_consistent_results(name, finished):
    finished, pools = finished
    args, genomes, prefilter, optional = CONFIGS[name]
    for cpus in (1, 2):
        out, pipe, text = finished[name, cpus]
        assert genomes_with_windows(out) == genomes, (name, cpus)
        check_outputs(out, network=not pipe.cfg.no_network, figures=not pipe.cfg.no_neighborhood_figs)
        assert ("only their hits are located" in text) == prefilter, name
        assert ("Genome prefilter: every genome with hits could hold a window" in text) == (not prefilter), name
        searched = "custom HMM profile(s) with pyhmmer" in text
        assert (cpus > 1 and searched) == (pools[out] > 0), (name, cpus, pools[out])     # HMM searches in worker processes
        hh, hits = read_tsv(os.path.join(out, "windows_genbanks", "gator_hits.tsv"))
        got_opt = {h[0] for h in hits if h[1] == "opt"}
        assert got_opt == optional, (name, got_opt)
    one, two = finished[name, 1][0], finished[name, 2][0]
    assert summary(one) == summary(two)                                   # in-process and worker processes agree


def test_equivalent_configurations_give_the_same_windows(finished):
    finished = finished[0]
    same = lambda a, b: summary(finished[a, 1][0])["windows"] == summary(finished[b, 1][0])["windows"]   # noqa: E731
    assert same("simple", "rule-no-ro") and same("simple", "rule-ro-names") and same("simple", "rule-ro-file")
    s, n, f = (summary(finished[k, 1][0]) for k in ("simple", "rule-ro-names", "rule-ro-file"))
    assert s == n == f                                                    # same queries, same roles: same everything


def test_antismash_runs_link_rule_members_by_their_cutoff_and_keep_unmet_rule_hits_as_neighbours(finished):
    finished = finished[0]
    out, pipe, text = finished["asm", 1]
    hh, hits = read_tsv(os.path.join(out, "windows_genbanks", "gator_hits.tsv"))
    by_window = {}
    for h in hits:
        by_window.setdefault(h[hh.index("window")], set()).add(h[0])
    _, rows = windows_of(out)
    g5 = next(r[0].split("--")[0].split("_")[1] for r in rows if r[1].startswith("G5"))
    assert {"A_first_query", "Phosphonate", "PEP_mutase"} <= by_window[g5]
    loci = pipe._query_loci()
    assert "G5_08|_|G5.gbk" not in loci and "G5_14|_|G5.gbk" in loci    # the lone GTP_cyclohydroI: a neighbour
    assert "G0_06|_|G0.gbk" in loci                                       # a GTP_cyclohydroI of a deazapurine that holds
    assert "equivalence groups" in text and "related antiSMASH profile" in text


def _same_results(a, b):
    sa, sb = summary(a), summary(b)
    assert sa == sb
    for f in ("concatenated_scores/query_baseline.tsv", "gator_network/nodes.tsv", "gator_network/edges.tsv",
              "gator_network/families_0.5.tsv"):
        pa, pb = os.path.join(a, f), os.path.join(b, f)
        assert os.path.exists(pa) == os.path.exists(pb), f
        if os.path.exists(pa):
            assert open(pa).read() == open(pb).read(), f


RESUME = {
    "simple": lambda w: ["-rq", w.req, "-op", w.opt, w.hmm],
    "asm": lambda w: ["-q", w.req, w.opt, "-rule", "A and (@deazapurine or @phosphonate)", "-ro", "C",
                      "--antismash-rules", w.asm],
}


@pytest.mark.parametrize("cpus", [1, 2])
@pytest.mark.parametrize("kind", list(RESUME))
def test_stop_after_windows_then_resume_gives_the_results_of_one_run(world, tools_, tmp_path, kind, cpus):
    args = RESUME[kind](world)
    one, _, _ = run_gator(world, tmp_path, args + ["--resume"], cpus=cpus, tag="one")
    db = fresh_db(world, "two")
    two, _, text = run_gator(world, tmp_path, args + ["--resume", "--stop-after", "windows"], cpus=cpus, tag="two", db=db)
    assert os.path.exists(os.path.join(two, "windows_genbanks", "windows.tsv"))
    assert not os.path.exists(os.path.join(two, "concatenated_scores", "concatenated_gfs.csv"))
    assert "completed (windows only" in open(os.path.join(two, "run_parameters.txt")).read()
    _, _, text = run_gator(world, tmp_path, args + ["--resume"], cpus=cpus, tag="two", db=db, out=two)
    assert "Resuming: checkpoint after 'build windows'" in text
    _same_results(one, two)
    _, _, again = run_gator(world, tmp_path, args + ["--resume"], cpus=cpus, tag="two", db=db, out=two)
    assert "Nothing to do" in again.split("Starting: prepare")[-1]
    _same_results(one, two)


@pytest.mark.parametrize("stage", ["deduplicate", "make_figures", "search_custom_hmms"])   # (write_scores resumes as make_figures)
def test_a_run_that_fails_midway_continues_with_resume_to_the_results_of_one_run(world, tools_, tmp_path, stage):
    import gator_gc.workflow.pipeline as pl
    args = RESUME["asm"](world)
    one, _, _ = run_gator(world, tmp_path, args + ["--resume"], cpus=2, tag="one")
    db = fresh_db(world, "two")
    real = getattr(pl.GatorPipeline, stage)

    def boom(self):
        raise RuntimeError(f"simulated crash in {stage}")
    setattr(pl.GatorPipeline, stage, boom)
    try:
        two, _, text = run_gator(world, tmp_path, args + ["--resume"], cpus=2, tag="two", db=db, expect=1, crash=True)
        assert f"simulated crash in {stage}" in text
    finally:
        setattr(pl.GatorPipeline, stage, real)
    _, _, text = run_gator(world, tmp_path, args + ["--resume"], cpus=1, tag="two", db=db, out=two)   # (other -t)
    text = text.split(f"simulated crash in {stage}")[-1]
    if stage != "search_custom_hmms":
        assert "Resuming: checkpoint after" in text
    _same_results(one, two)


CHANGES = {
    # first run, then the same output folder (--resume) with other options: must equal a fresh run of the second
    "rule-logic": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and B", "-ro", "C,HX"],
                   lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A or not B", "-ro", "C,HX"]),
    "smaller-rule": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and B and HX", "-ro", "C"],
                     lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and HX", "-ro", "C"]),
    "asm-subset": (lambda w: ["-q", w.req, w.opt, "-rule", "A and (@deazapurine or @phosphonate)", "-ro", "C",
                              "--antismash-rules", w.asm],
                   lambda w: ["-q", w.req, w.opt, "-rule", "A and @deazapurine", "-ro", "C", "--antismash-rules", w.asm]),
    "ro-file": (lambda w: ["-q", w.req, w.hmm, "-rule", "A and B", "-ro", w.opt, "HX"],
                lambda w: ["-q", w.req, w.hmm, "-rule", "A and HX", "-ro", w.opt]),
    "window-options": (lambda w: ["-rq", w.req, "-op", w.opt, w.hmm],
                       lambda w: ["-rq", w.req, "-op", w.opt, w.hmm, "-rd", "10", "-we", "5"]),
    "ro-hmm-file-added": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and B", "-ro", "C"],
                          lambda w: ["-q", w.req, w.opt, "-rule", "A and B", "-ro", "C", w.hmm]),
    "rule-name-becomes-optional": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and B and HX", "-ro", "C"],
                                   lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and HX", "-ro", "B,C"]),
    "figure-options": (lambda w: ["-rq", w.req, "-op", w.opt, w.hmm, "-wgbff", "all"],
                       lambda w: ["-rq", w.req, "-op", w.opt, w.hmm, "-nc", "--max-neighbors", "1", "-wgbff", "unique"]),
    "dedup-options": (lambda w: ["-q", w.req, w.opt, "-rule", "A and (@deazapurine or @phosphonate)", "-ro", "C",
                                 "--antismash-rules", w.asm],
                      lambda w: ["-q", w.req, w.opt, "-rule", "A and (@deazapurine or @phosphonate)", "-ro", "C",
                                 "--antismash-rules", w.asm, "--dedup-cutoff", "0.6", "--gfs-baseline", "subtract"]),
    "more-names": (lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and B"],
                   lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "A and B", "-ro", "C,HX"]),
}


@pytest.mark.parametrize("change", list(CHANGES))
def test_resume_with_changed_options_equals_a_fresh_run(world, tools_, tmp_path, change):
    first, second = (f(world) for f in CHANGES[change])
    fresh, _, fresh_text = run_gator(world, tmp_path, second, cpus=2, tag="fresh")
    db = fresh_db(world, "re")
    out, _, _ = run_gator(world, tmp_path, first + ["--resume"], cpus=2, tag="re", db=db)
    _, _, text = run_gator(world, tmp_path, second + ["--resume"], cpus=2, tag="re", db=db, out=out)
    _same_results(fresh, out)
    gbk = lambda o: sorted(f for f in os.listdir(os.path.join(o, "windows_genbanks")) if f.startswith("window_"))  # noqa: E731
    assert gbk(fresh) == gbk(out)
    for d in ("gator_conservation_plots", "gator_neighborhoods_plots"):
        assert sorted(os.listdir(os.path.join(fresh, d)) if os.path.isdir(os.path.join(fresh, d)) else []) == \
            sorted(os.listdir(os.path.join(out, d)) if os.path.isdir(os.path.join(out, d)) else []), d
    text = text.split("Starting: prepare")[-1]
    assert ("treated as optional" in text) == ("treated as optional" in fresh_text), change
    roles = lambda t: t.split("Query features and roles:")[-1].split("\n20")[0]          # noqa: E731
    if "Query features and roles:" in text:                     # (resolved again when the saved search is reused)
        assert roles(text) == roles(fresh_text), change
    check_outputs(fresh)


@pytest.mark.parametrize("option", [["-hc", "ga"], ["-he", "1"]])
def test_a_changed_search_threshold_refuses_to_resume(world, tools_, tmp_path, option):
    """-hc and -he decide which hits exist, so the saved search cannot be reused: the run stops and says so."""
    args = ["-q", world.req, world.opt, world.hmm, "-rule", "A and HX", "-ro", "C"]
    db = fresh_db(world, "re")
    out, _, _ = run_gator(world, tmp_path, args + ["--resume"], tag="re", db=db)
    _, _, text = run_gator(world, tmp_path, args + option + ["--resume"], tag="re", db=db, out=out, expect=1)
    assert "cannot be resumed" in text and "search thresholds" in text


def test_hmm_cutoff_uses_each_profile_s_own_bit_score_and_falls_back_to_the_e_value(world, tools_, tmp_path):
    """-hc ga: profiles with a gathering cutoff are filtered by it (HX has one), the rest by -he, named in a warning."""
    import gator_gc.search.hmm_search as hm
    plain = str(tmp_path / "plain.hmm")                                    # a profile with no curated cutoffs
    with open(plain, "w") as fh:
        fh.write(hmm_text(["HY"], {"HY": "PF88888.1"}))
    args = ["-q", world.req, world.opt, world.hmm, plain, "-rule", "A and HX", "-ro", "C,HY"]
    base, _, _ = run_gator(world, tmp_path, args, tag="ev")
    out, _, text = run_gator(world, tmp_path, args + ["-hc", "ga"], tag="ga")
    assert "GA cutoffs" in text                                            # HX by its GA
    assert "1 HMM(s) have no GA cutoff" in text and "HY" in text           # HY falls back to -he, and is named
    _same_results(base, out)                                               # the fake search ignores thresholds
    lib = hm.HmmLibrary()
    lib.add_file(world.hmm)
    groups = hm._threshold_groups(list(lib.hmms.values()), 1e-5, "ga")
    assert groups == [({"bit_cutoffs": "gathering"}, list(lib.hmms.values()))]
    assert hm._threshold_groups(list(lib.hmms.values()), 1e-5, "evalue") == [({"_evalue": 1e-5}, list(lib.hmms.values()))]


NONE = {
    "too-far": lambda w: ["-q", w.req, w.opt, "-rule", "A and C", "-rd", "1"],
    "prefilter-excludes-all": lambda w: ["-q", w.req, w.opt, w.hmm, "-rule", "C and HX and B and not A"],
    "no-genome-has-both": lambda w: ["-rq", w.opt, w.hmm, "-op", w.req, "-rd", "1"],
    "asm-never-holds": lambda w: ["-q", w.hmm, "-rule", "HX and @deazapurine", "-rd", "1", "--antismash-rules", w.asm],
}


@pytest.mark.parametrize("cpus", [1, 2])
@pytest.mark.parametrize("case", list(NONE))
def test_a_run_without_windows_ends_with_a_clear_message(world, tools_, tmp_path, case, cpus):
    out, _, text = run_gator(world, tmp_path, NONE[case](world), cpus=cpus, tag=case, expect=1)
    assert "No valid windows found" in text
    params = open(os.path.join(out, "run_parameters.txt")).read()
    assert "FAILED - NoValidWindowsError" in params
    assert not os.path.exists(os.path.join(out, "tmp"))
    out2, _, text = run_gator(world, tmp_path, NONE[case](world) + ["--resume"], cpus=cpus, tag=case + "-r", expect=1)
    assert "No valid windows found" in text.split("Starting: prepare")[-1]
    _, _, text = run_gator(world, tmp_path, NONE[case](world) + ["--resume"], cpus=cpus, tag=case + "-r", out=out2,
                           db=os.path.join(world.root, f"db_{case}-r"), expect=1)
    assert "No valid windows found" in text.split("Starting: prepare")[-1]


@pytest.mark.parametrize("kind", ["simple", "asm"])
def test_follow_up_commands_on_a_finished_run(world, tools_, tmp_path, kind):
    from gator_gc import genbanks_cli, neighborhoods_cli, network_cli
    args = RESUME[kind](world)
    out, _, _ = run_gator(world, tmp_path, args + ["-wgbff", "unique"], cpus=2, tag="run")
    windows, unique = check_outputs(out)
    gb = os.path.join(out, "windows_genbanks")
    written = lambda: sorted(f.split("--")[0] for f in os.listdir(gb) if f.startswith("window_") and "--" in f)  # noqa: E731
    assert written() == sorted(w.split("--")[0] for w in unique)                   # -wgbff unique, in the run
    for f in os.listdir(gb):
        if f.startswith("window_"):
            os.remove(os.path.join(gb, f))

    # gator-gc-network: the same network as the run's, and another linkage into another folder
    assert network_cli.main([out, "-o", str(tmp_path / "net")]) == 0
    for f in ("nodes.tsv", "edges.tsv", "families_0.5.tsv"):
        assert open(tmp_path / "net" / f).read() == open(os.path.join(out, "gator_network", f)).read(), f
    assert network_cli.main([out, "-o", str(tmp_path / "net2"), "-l", "single", "-c", "0.4", "-b", "subtract"]) == 0
    assert os.path.exists(tmp_path / "net2" / "families_0.4.tsv")

    # gator-gc-neighborhoods: chosen windows in a given order, a family, and --focal with --max-neighbors
    order = sorted(windows, key=lambda w: -int(w.split("--")[0].split("_")[1]))
    assert neighborhoods_cli.main([out, "-w", *order, "-o", str(tmp_path / "nb"), "-n", "mine"]) == 0
    assert os.listdir(tmp_path / "nb") == ["mine.html"] or [f for f in os.listdir(tmp_path / "nb") if f.endswith(".html")]
    assert neighborhoods_cli.main([out, "-w", "F1", "-o", str(tmp_path / "fam")]) == 0
    assert neighborhoods_cli.main([out, "-w", "all", "--focal", "--max-neighbors", "1", "-o", str(tmp_path / "focal")]) == 0
    assert sorted(f.split("_neighborhoods")[0] for f in os.listdir(tmp_path / "focal")) == sorted(unique)
    first = sorted(unique)[0]
    assert neighborhoods_cli.main([out, "-w", first, "--focal", "--max-neighbors", "0", "-t", "1",
                                   "-o", str(tmp_path / "focal1")]) == 0
    assert os.listdir(tmp_path / "focal1") == [f"{first}_neighborhoods.html"]

    # gator-gc-genbanks: unique, all, chosen
    assert genbanks_cli.main([out, "unique", "-t", "2"]) == 0
    assert written() == sorted(w.split("--")[0] for w in unique)
    assert genbanks_cli.main([out, "all", "-t", "1"]) == 0
    assert written() == sorted(w.split("--")[0] for w in windows)
    assert genbanks_cli.main([out, "unique"]) == 0                                 # no files of the earlier choice left
    assert written() == sorted(w.split("--")[0] for w in unique)
    assert all(f[:-5] in windows for f in os.listdir(gb) if f.startswith("window_"))   # named as the windows
    assert genbanks_cli.main([out, "-w", "1"]) == 0
    assert check_outputs(out) == (windows, unique)                                 # the run's results are untouched


@pytest.mark.parametrize("cpus", [1, 2])
def test_stop_after_windows_writes_the_window_catalogue_and_genbank_files(world, tools_, tmp_path, cpus):
    args = ["-q", world.req, world.opt, "-rule", "A and B", "-ro", "C", "--stop-after", "windows", "-wgbff", "all"]
    out, _, _ = run_gator(world, tmp_path, args, cpus=cpus, tag="w")
    _, rows = windows_of(out)
    assert genomes_with_windows(out) == ALL
    gb = os.path.join(out, "windows_genbanks")
    assert sorted(f for f in os.listdir(gb) if f.startswith("window_")) == sorted(r[0] + ".gbff" for r in rows)
    assert not os.path.exists(os.path.join(out, "concatenated_scores"))
    assert "completed (windows only" in open(os.path.join(out, "run_parameters.txt")).read()


def test_dry_run_resolves_everything_and_stops_before_the_search(world, tools_, tmp_path):
    args = RESUME["asm"](world) + ["-n"]
    out, pipe, text = run_gator(world, tmp_path, args, cpus=2, tag="dry")
    assert "dry run completed" in open(os.path.join(out, "run_parameters.txt")).read()
    assert "custom HMM profile(s) with pyhmmer" not in text and "Number of windows found" not in text
    assert not os.path.exists(os.path.join(out, "windows_genbanks"))


def test_a_database_update_is_seen_by_the_cached_hmm_hits_the_prefilter_and_the_delta_search(world, tools_, tmp_path):
    """pre-gator-gc --update adds a genome (a delta DIAMOND shard, new protein ids): a second gator-gc run on the same
    database folder (its HMM hit cache and genome ranges cache written by the first run) must find the new genome's
    window and HMM hits, exactly as a database built with every genome at once."""
    from gator_gc.workflow.pre_pipeline import PreConfig, PreGatorPipeline
    fam = world.fam
    new = tmp_path / "new"
    new.mkdir()
    genes = [(s, f"G8_{s:02d}", fam.fillers[s], 1) for s in range(30)]
    genes[5], genes[7], genes[12] = (5, "G8_05", fam.base["A"], 1), (7, "G8_07", fam.base["B"], 1), \
        (12, "G8_12", fam.base["HX"], -1)
    (new / "G8.gbk").write_text(_gbk("NZ_G8", genes))
    db = str(tmp_path / "upd" / "db")                              # (pre-gator-gc names the files after the folder)
    shutil.copytree(world.db, db)
    args = ["-rq", world.req, "-op", world.opt, world.hmm]
    before, _, _ = run_gator(world, tmp_path, args, cpus=2, tag="before", db=db)
    assert os.listdir(os.path.join(db, "hmm_cache"))
    PreGatorPipeline(PreConfig(genomes=[str(new)], output_dir=db, threads=1, update=True)).run()
    after, _, text = run_gator(world, tmp_path, args, cpus=2, tag="after", db=db)
    assert "Searching 2 DIAMOND databases" in text
    assert genomes_with_windows(after) == ALL + ["G8"]

    both = tmp_path / "both"                                        # every genome in one build
    shutil.copytree(world.root / "genomes", both)
    shutil.copy(new / "G8.gbk", both / "G8.gbk")
    PreGatorPipeline(PreConfig(genomes=[str(both)], output_dir=str(tmp_path / "both_db"), threads=1)).run()
    once, _, _ = run_gator(world, tmp_path, args, cpus=2, tag="once", db=str(tmp_path / "both_db"))
    hits = lambda out: sorted((h[0], h[6], h[8], h[10]) for h in read_tsv(os.path.join(out, "windows_genbanks",  # noqa: E731
                                                                                   "gator_hits.tsv"))[1])
    assert hits(after) == hits(once) and ("HX" in {h[0] for h in hits(after) if h[1].startswith("G8")})
    assert [r[1:] for r in windows_of(after)[1]] == [r[1:] for r in windows_of(once)[1]]


@pytest.mark.parametrize("cpus", [1, 2])
def test_a_second_run_reads_the_hmm_hits_from_the_cache_and_gives_the_same_results(world, tools_, tmp_path, cpus):
    db = fresh_db(world, f"cache{cpus}")
    args = RESUME["asm"](world) + ["-ro", world.hmm]
    first, _, text1 = run_gator(world, tmp_path, args, cpus=cpus, tag="first", db=db)
    second, _, text2 = run_gator(world, tmp_path, args, cpus=cpus, tag="second", db=db)
    assert "loaded from cache" not in text1 and "not in the cache" in text1
    assert "Custom HMM hits of 10 of 10 profile(s) loaded from cache" in text2 and "not in the cache" not in text2
    assert "related antiSMASH profile" in text2                     # helpers are searched again (never cached)
    _same_results(first, second)


def test_a_resumable_run_without_windows_continues_with_other_window_options(world, tools_, tmp_path):
    base = ["-q", world.req, world.opt, world.hmm, "-rule", "A and C", "-ro", "HX"]
    db = fresh_db(world, "nw")
    out, _, text = run_gator(world, tmp_path, base + ["-rd", "1", "--resume"], cpus=2, tag="nw", db=db, expect=1)
    assert "No valid windows found" in text
    _, _, text = run_gator(world, tmp_path, base + ["-rd", "20", "--resume"], cpus=2, tag="nw", db=db, out=out)
    assert "Resuming: checkpoint after 'custom HMM search'" in text.split("Starting: prepare")[-1]
    fresh, _, _ = run_gator(world, tmp_path, base + ["-rd", "20"], cpus=2, tag="fresh")
    assert genomes_with_windows(out) == ["G0", "G1"]
    _same_results(fresh, out)


def test_the_command_line_leaves_the_signal_handlers_as_it_found_them(world, tools_, tmp_path):
    """main() installs clean-stop SIGTERM/SIGHUP handlers for its run only: a process that calls it and later forks
    (multiprocessing.Pool.terminate sends SIGTERM to its workers) must not inherit them (workers hung on exit)."""
    import signal
    before = signal.getsignal(signal.SIGTERM), signal.getsignal(signal.SIGHUP)
    run_gator(world, tmp_path, ["-rq", world.req, "-nn", "-nc", "--no-network"], cpus=1, tag="sig")
    assert (signal.getsignal(signal.SIGTERM), signal.getsignal(signal.SIGHUP)) == before
