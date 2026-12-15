"""Genome prefilter: only hits in genomes that could hold a window are located; same windows as locating every hit."""
import itertools
import os
import random
import tempfile

import numpy as np

from gator_gc.data.gatordb import GatorDB
from gator_gc.search.hits import WindowFinder, genome_prefilter, group_hits_by_contig
from gator_gc.search.queries import QuerySet
from gator_gc.search.rules import Rule

NAMES = ["a", "b", "c", "d"]


def test_possible_genomes_never_drops_a_genome_where_some_window_satisfies_the_rule():
    rng = random.Random(3)
    rules = ["a and b", "a or b", "a and not b", "(a or b) and cds(c and not d)", "a xor b", "not a",
             "(a and b) or (c and not d)", "cds(a and b) and not(c or d)", "a and (b xor cds(c and not a))"]
    for text in rules:
        rule = Rule.parse(text)
        for _ in range(200):
            genomes = {g: {n for n in NAMES if rng.random() < 0.5} for g in range(8)}
            sets = {n: np.array(sorted(g for g, f in genomes.items() if n in f), dtype=np.int64) for n in NAMES}
            possible = rule.possible_genomes(sets)
            for g, feats in genomes.items():
                ok = any(rule.evaluate(set(s), [set(s)] + [{x} for x in s])          # some window inside the genome
                         for r in range(1, len(feats) + 1) for s in itertools.combinations(sorted(feats), r))
                if ok:
                    assert possible is None or g in set(possible.tolist()), (text, genomes, g)


def _db(d, layout):
    """layout: per genome, per contig, the number of CDS."""
    w = GatorDB(os.path.join(d, "x.gatordb"), create=True)
    for gi, contigs in enumerate(layout):
        gid = w.add_genome(f"G{gi}.gbk", f"/g/G{gi}.gbk", 1)
        for ci, n in enumerate(contigs):
            cid = w.add_contig(gid, f"c{ci}", 10 ** 6, 0, 0)
            w.add_cds(cid, [(k * 1000, k * 1000 + 900, 1, f"G{gi}c{ci}t{k}", "p", "M") for k in range(n)])
    w.finalize(n_cds=sum(map(sum, layout)))
    return GatorDB(os.path.join(d, "x.gatordb"))


def test_genome_id_ranges_follow_the_indexing_order_and_skip_genomes_without_proteins():
    with tempfile.TemporaryDirectory() as d:
        db = _db(d, [[3, 2], [0], [4], [1, 0, 2]])
        lo, hi, gid = db.genome_id_ranges()
        assert lo.tolist() == [1, 6, 10] and hi.tolist() == [5, 9, 12] and gid.tolist() == [1, 3, 4]


def test_only_hits_in_possible_genomes_are_located_and_the_windows_are_the_same():
    with tempfile.TemporaryDirectory() as d:
        db = _db(d, [[10], [10], [10]])        # ids 1-10 genome G0, 11-20 G1, 21-30 G2
        q = QuerySet()
        q.add_hmm("common", "req", [1, 12, 13, 22])           # in every genome
        q.add_hmm("rare", "req", [2, 23])                      # only G0 and G2
        q.add_hmm("other", "opt", [5, 15, 25])
        rule = Rule.parse("common and rare")
        located = []
        real = db.cds_lookup
        db.cds_lookup = lambda ids, **k: (located.extend(ids), real(ids, **k))[1]
        keep = genome_prefilter(q, rule, db)
        req, _ = group_hits_by_contig(q, "req", db, 1, keep)
        opt, _ = group_hits_by_contig(q, "opt", db, 1, keep)
        assert sorted(located) == [1, 2, 5, 22, 23, 25]                   # nothing of G1
        db.cds_lookup = real
        full, _ = group_hits_by_contig(q, "req", db, 1)
        win = lambda hits: sorted(sorted(h.locus for h in w) for w in WindowFinder(50_000, rule).find(hits))
        assert win(req) == win(full) and len(win(req)) == 2
        assert set(opt) == {"G0.gbk|-|c0", "G2.gbk|-|c0"}
        none = QuerySet()                                                  # a run without optional queries
        none.add_hmm("common", "req", [1, 12, 13, 22])
        none.add_hmm("rare", "req", [2, 23])
        assert group_hits_by_contig(none, "opt", db, 1, genome_prefilter(none, rule, db))[0] == {}

        keep.name = lambda g: "somewhere else"                             # the ids do not match the lookup:
        again, _ = group_hits_by_contig(q, "req", db, 1, keep)             # every hit is located instead
        assert keep.disabled and win(again) == win(full) and len(again) == 3


def test_no_prefilter_when_the_rule_cannot_exclude_a_genome():
    with tempfile.TemporaryDirectory() as d:
        db = _db(d, [[5], [5]])
        q = QuerySet(); q.add_hmm("a", "req", [1, 7]); q.add_hmm("b", "req", [2])
        assert genome_prefilter(q, Rule.parse("a or not b"), db) is None
        assert genome_prefilter(q, Rule.parse("a"), db) is None             # every genome with hits qualifies


def test_genome_id_ranges_are_cached_next_to_the_database_and_recomputed_when_it_changes():
    import sqlite3
    with tempfile.TemporaryDirectory() as d:
        db = _db(d, [[3, 2], [4]])
        first = db.genome_id_ranges()
        assert os.path.exists(os.path.join(d, "x.genome_ranges.npz"))
        computed = db._compute_genome_id_ranges
        db._compute_genome_id_ranges = lambda chunk=0: (_ for _ in ()).throw(AssertionError("not read from the cache"))
        assert [a.tolist() for a in db.genome_id_ranges()] == [a.tolist() for a in first]
        db.close()
        con = sqlite3.connect(os.path.join(d, "x.gatordb"))                      # the database changes (e.g. --update)
        con.execute("DELETE FROM cds WHERE id > 5")
        con.execute("UPDATE meta SET value='later' WHERE key='created'")
        con.commit()
        con.close()
        db = GatorDB(os.path.join(d, "x.gatordb"))
        assert db.genome_id_ranges()[2].tolist() == [1] and computed is not None
