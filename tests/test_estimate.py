"""Score-table estimate before a big deduplication, and its place in the --diamond-cluster-above stop."""
import os
import tempfile

from gator_gc.core.config import GatorConfig
from gator_gc.data.fileio import FastaDB, FastaDBWriter


class ExactDiamond:
    """Hits between identical sequences only."""
    def makedb(self, fasta, db):
        return fasta

    def blastp(self, q, db, out, *a, columns=None, dbsize=None, **k):
        def read(p):
            recs, h = {}, None
            for line in open(p):
                line = line.strip()
                if line.startswith(">"):
                    h = line[1:]; recs[h] = ""
                elif h:
                    recs[h] += line
            return recs
        subj = read(db)
        with open(out, "w") as fh:
            for h, s in read(q).items():
                fh.writelines(f"{h}\t{t}\n" for t, u in subj.items() if u == s)


def _proteome(d, windows):
    w = FastaDBWriter(os.path.join(d, "p.faa"))
    for n, seqs in windows:
        for i, s in enumerate(seqs):
            w.write(f"window_{n}--genome{n}", f"{n}|{i}", s)
    w.close()
    return FastaDB(w.path, w.index)


def test_estimate_counts_the_pairs_that_share_a_protein_and_scales_them():
    from gator_gc.workflow.estimate import estimate_table
    with tempfile.TemporaryDirectory() as d:
        # 6 distinct windows: 1-3 share MKK, 4-6 share MAA, nothing across; window 7 = window 1 (same proteins)
        db = _proteome(d, [(1, ["MKK", "MC"]), (2, ["MKK", "MD"]), (3, ["MKK", "ME"]),
                           (4, ["MAA", "MF"]), (5, ["MAA", "MG"]), (6, ["MAA", "MH"]), (7, ["MC", "MKK"])])
        cfg = GatorConfig(db_dir=d, output_dir=os.path.join(d, "o"), dedup_exact=True)
        est = estimate_table(cfg, None, db, db.fingerprints(), diamond=ExactDiamond())
        assert est.sampled == 6 and abs(est.share - 12 / 30) < 1e-9          # 2 groups x 3x2 ordered pairs, of 6x5
        assert abs(est.rows - 0.4 * 6 * 6) < 1e-9                            # --dedup-exact: distinct windows as columns
        cfg2 = GatorConfig(db_dir=d, output_dir=os.path.join(d, "o"))
        assert abs(estimate_table(cfg2, None, db, db.fingerprints(), diamond=ExactDiamond()).rows - 0.4 * 6 * 7) < 1e-9
        assert "40% of pairs" in est.text() and not any(f.startswith("estimate_") for f in os.listdir(cfg.tmp_dir))


def test_exact_scoring_logs_the_estimate_families_need_none_and_a_failed_estimate_never_stops_the_run():
    import gator_gc.workflow.estimate as es
    import gator_gc.workflow.pipeline as pl
    with tempfile.TemporaryDirectory() as d:
        db = _proteome(d, [(1, ["MKK"]), (2, ["MKK"] * 2), (3, ["MCC"])])
        es.ESTIMATE_FROM, saved_diamond = 2, es.Diamond
        es.Diamond = lambda *a: ExactDiamond()
        try:
            p = pl.GatorPipeline(GatorConfig(db_dir=d, output_dir=os.path.join(d, "o"), scoring="exact")); p.proteome = db
            assert p.choose_scoring() == "exact" and "of pairs share a protein" in p.table_estimate.text()
            p = pl.GatorPipeline(GatorConfig(db_dir=d, output_dir=os.path.join(d, "o"), diamond_cluster_above=2)); p.proteome = db
            assert p.choose_scoring() == "families" and p.table_estimate is None and p.n_distinct == 3
            es.Diamond = lambda *a: (_ for _ in ()).throw(RuntimeError("no diamond"))
            p = pl.GatorPipeline(GatorConfig(db_dir=d, output_dir=os.path.join(d, "o"))); p.proteome = db
            assert p.choose_scoring() == "exact" and p.table_estimate is None
        finally:
            es.ESTIMATE_FROM, es.Diamond = 20_000, saved_diamond
