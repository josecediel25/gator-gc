"""--resume (both programs), checkpoints and the DIAMOND pipe."""
import os
import sqlite3
import tempfile
from gator_gc.core.config import GatorConfig
from helpers import GBK, _fake_modular_search, _fake_pre_env


def test_search_fingerprint_ignores_rule_logic_and_window_options_but_not_names():
    from gator_gc.workflow.checkpoint import search_fingerprint, run_fingerprint
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "q.faa"); open(f, "w").write(">a\nMKK\n>b\nMKK\n>c\nMKK\n")
        mk = lambda **k: GatorConfig(db_dir=d, output_dir=os.path.join(d, "o"), optional_faa=[f], **k)
        base = search_fingerprint(mk(rule="a and b"), "s")
        assert search_fingerprint(mk(rule="b or a"), "s") == base                       # same names, other logic
        assert search_fingerprint(mk(rule="a and b", required_distance_kb=20, window_extension_kb=3,
                                     dedup_method="all-vs-all", no_neighborhood_figs=True), "s") == base
        assert search_fingerprint(mk(rule="a and c"), "s") == base                       # names are checked against the saved search
        assert search_fingerprint(mk(rule="a and b", identity=50), "s") != base          # other threshold -> other search
        assert run_fingerprint(mk(rule="b or a"), "s") != run_fingerprint(mk(rule="a and b"), "s")


def test_resume_skips_finished_stages_and_ignores_stale_checkpoints():
    import gator_gc.workflow.pipeline as pl
    from gator_gc.core.exceptions import GatorError
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.core.models import WindowInfo, WindowSet
    from gator_gc.data.fileio import FastaDB
    from gator_gc.search.rules import Rule
    pl.check_binaries = lambda *a: None; pl.pyhmmer_available = lambda: True
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "x.gatordb"), create=True); db.finalize(n_cds=1)
        open(os.path.join(d, "x.dmnd"), "w").write("")
        qf = os.path.join(d, "q.faa"); open(qf, "w").write(">a\nMKK\n")
        out = os.path.join(d, "out")

        def make(fail_dedup, **kw):
            cfg = GatorConfig(db_dir=d, output_dir=out, required_faa=[qf], resume=True, threads=1, **kw)
            p = pl.GatorPipeline(cfg); ran = []
            def stage(name, fn=None):
                def f():
                    ran.append(name)
                    if fn: fn()
                return f
            def search():
                p.queries.add_fasta(qf, "req")
            def build():
                p.rule = Rule.parse("a", {"a": "a"})                     # a real Rule must survive pickling
                p.windows = WindowSet(info={"w": WindowInfo("window_1--g.gbff", 10, [])})
                p.proteome = FastaDB(os.path.join(cfg.tmp_dir, "p.faa"), {})
                open(p.proteome.path, "w").write("")
            def dedup():
                if fail_dedup: raise RuntimeError("crash in dedup")
                p.dedup = "done"
            for n, f in (("classify_queries", None), ("load_hmms", None), ("check_query_overlaps", None),
                         ("search_genome_database", search), ("search_custom_hmms", None), ("find_windows", None),
                         ("build_windows", build), ("deduplicate", dedup), ("write_scores", None), ("make_figures", None)):
                setattr(p, n, stage(n, f))
            p.load_hmms = lambda: None
            p.write_parameters = lambda: None; p.write_results = lambda s: None
            return p, ran

        p1, ran1 = make(True)
        try: p1.run(); assert False
        except RuntimeError: pass
        assert os.path.isdir(os.path.join(out, "checkpoint")) and os.path.isdir(os.path.join(out, "tmp"))   # kept for resume
        p2, ran2 = make(False); p2.run()
        assert ran2 == ["deduplicate", "write_scores", "make_figures"], ran2          # everything before dedup was skipped
        assert "a" in p2.queries.proteins and p2.rule is not None and p2.dedup == "done"
        assert os.listdir(os.path.join(out, "tmp")) == ["p.faa"]                      # only the windows' protein FASTA is kept
        assert sorted(f for f in os.listdir(os.path.join(out, "checkpoint")) if f.endswith(".pkl")) == \
            ["stage_04.pkl", "stage_06.pkl", "stage_07.pkl"]                          # search, windows and dedup are kept
        # a finished run repeated with exactly the same options has nothing to do (output folders present); --force redoes it
        assert os.path.exists(os.path.join(out, "checkpoint", "done.json"))
        os.makedirs(p2.cfg.scores_dir, exist_ok=True); os.makedirs(p2.cfg.concatenated_dir, exist_ok=True)
        p2c, ran2c = make(False); p2c.run()
        assert ran2c == [] and p2c._nothing_to_do and os.path.exists(os.path.join(out, "tmp", "p.faa")), ran2c
        p2d, ran2d = make(False, no_conservation_figs=True); p2d.run()               # a figure option changed: figures are redone
        assert ran2d == ["write_scores", "make_figures"], ran2d      # (the deduplication checkpoint is reused)
        p2e, ran2e = make(False, no_conservation_figs=True, force=True); p2e.run()   # --force: redone even though identical
        assert ran2e == ["write_scores", "make_figures"], ran2e      # (the deduplication checkpoint is reused)
        os.makedirs(p2.cfg.scores_dir, exist_ok=True); os.makedirs(p2.cfg.concatenated_dir, exist_ok=True)   # (the fake stages write nothing)
        p2f, ran2f = make(False, no_conservation_figs=True); p2f.run(); assert ran2f == []   # and it is marked finished again
        # only the search is kept: changing window/dedup/figure options (not the search) reuses it and recomputes the rest
        open(os.path.join(out, "stale_window_output.txt"), "w").write("old")
        p2b, ran2b = make(False, required_distance_kb=50.0); p2b.run()
        assert ran2b == ["find_windows", "build_windows", "deduplicate", "write_scores", "make_figures"], ran2b
        assert "a" in p2b.queries.proteins and p2b.rule is not None and not os.path.exists(os.path.join(out, "stale_window_output.txt"))
        # a changed search parameter or query invalidates checkpoints
        import shutil; shutil.rmtree(out)
        p3, _ = make(True)
        try: p3.run()
        except RuntimeError: pass
        p4, _ = make(False, identity=50.0)
        try: p4.run(); assert False
        except GatorError as e: assert "different queries" in str(e)
        # a directory with results but no checkpoint (a run started without --resume) is never continued into
        shutil.rmtree(out); os.makedirs(out); open(os.path.join(out, "gator_hits.tsv"), "w").write("x")
        p6, _ = make(False)
        try: p6.run(); assert False
        except GatorError as e: assert "no resume checkpoint" in str(e)


def test_resume_with_a_smaller_rule_filters_the_saved_search_and_a_bigger_one_searches_again():
    import gator_gc.workflow.pipeline as pl
    from types import SimpleNamespace as NS
    pl.check_binaries = lambda *a: None; pl.pyhmmer_available = lambda: True
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "x.gatordb"), create=True); db.finalize(n_cds=1)
        open(os.path.join(d, "x.dmnd"), "w").write("")
        qf = os.path.join(d, "q.faa"); open(qf, "w").write(">a\nMKK\n>b\nMKK\n>c\nMKK\n>d\nMKK\n")
        out = os.path.join(d, "out")

        def make(rule, searched):
            cfg = GatorConfig(db_dir=d, output_dir=out, optional_faa=[qf], rule=rule, resume=True, threads=1)
            p = pl.GatorPipeline(cfg); ran = []
            def search():
                for n in searched: pass
                p.queries.add_fasta(qf, "opt")
                p.queries.keep_only(set(searched))
                p.queries.apply_rule(set(searched))
                p.req_hits = {"c1": [NS(query_protein=n) for n in searched]}
            for n in ("classify_queries", "check_query_overlaps", "search_custom_hmms", "find_windows", "build_windows",
                      "deduplicate", "write_scores", "make_figures"):
                setattr(p, n, (lambda n: lambda: ran.append(n))(n))
            p.search_genome_database = lambda: (ran.append("search_genome_database"), search())
            p.load_hmms = lambda: None
            p.write_parameters = lambda: None; p.write_results = lambda s_: None
            return p, ran

        p1, ran1 = make("a or b or c", ["a", "b", "c"]); p1.run()
        assert "search_genome_database" in ran1
        p2, ran2 = make("a and b", ["a", "b"]); p2.run()                        # a subset of the saved names
        assert "search_genome_database" not in ran2 and ran2[0] == "find_windows", ran2
        assert sorted(p2.queries.proteins) == ["a", "b"]
        assert sorted(h.query_protein for h in p2.req_hits["c1"]) == ["a", "b"]
        p3, ran3 = make("a and d", ["a", "d"]); p3.run()                         # d was never searched
        assert "search_genome_database" in ran3 and sorted(p3.queries.proteins) == ["a", "d"]


def test_resume_keeps_everything_so_a_tweak_restarts_at_the_earliest_stage_it_affects():
    import gator_gc.workflow.pipeline as pl
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.core.models import WindowInfo, WindowSet
    from gator_gc.data.fileio import FastaDB
    from gator_gc.search.rules import Rule
    pl.check_binaries = lambda *a: None; pl.pyhmmer_available = lambda: True
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "x.gatordb"), create=True); db.finalize(n_cds=1)
        open(os.path.join(d, "x.dmnd"), "w").write("")
        qf = os.path.join(d, "q.faa"); open(qf, "w").write(">a\nMKK\n")
        out = os.path.join(d, "out")

        def make(**kw):
            cfg = GatorConfig(db_dir=d, output_dir=out, required_faa=[qf], resume=True, threads=1, **kw)
            p = pl.GatorPipeline(cfg); ran = []
            def build():
                p.rule = Rule.parse("a", {"a": "a"})
                p.windows = WindowSet(info={"w": WindowInfo("window_1--g.gbff", 10, [])})
                p.proteome = FastaDB(os.path.join(cfg.tmp_dir, "allvall_proteins.faa"), {})
                open(p.proteome.path, "w").write(">1|1\nMKK\n")
                os.makedirs(cfg.genbanks_dir, exist_ok=True); open(cfg.hits_tsv, "w").write("windows")
            def dedup():
                os.makedirs(cfg.dedup_dir, exist_ok=True); open(cfg.unq_comp_tsv, "w").write(cfg.dedup_method)
                open(os.path.join(cfg.tmp_dir, "scratch.tsv"), "w").write("x")
                p.dedup = cfg.dedup_method
            fns = {"search_genome_database": lambda: p.queries.add_fasta(qf, "req"), "build_windows": build, "deduplicate": dedup}
            for n in ("classify_queries", "check_query_overlaps", "search_genome_database", "search_custom_hmms", "find_windows",
                      "build_windows", "deduplicate", "write_scores", "make_figures"):
                setattr(p, n, (lambda n: lambda: (ran.append(n), fns.get(n, lambda: None)()))(n))
            p.load_hmms = lambda: None
            p.write_parameters = lambda: None; p.write_results = lambda s_: None
            return p, ran

        make()[0].run()
        pk = lambda: sorted(f for f in os.listdir(os.path.join(out, "checkpoint")) if f.endswith(".pkl"))
        assert pk() == ["stage_04.pkl", "stage_06.pkl", "stage_07.pkl"], pk()          # search, windows and dedup are all kept
        assert os.listdir(os.path.join(out, "tmp")) == ["allvall_proteins.faa"]
        p2, ran2 = make(dedup_method="all-vs-all"); p2.run()
        assert ran2 == ["deduplicate", "write_scores", "make_figures"], ran2        # windows and search were not redone
        assert open(os.path.join(out, "deduplication_data", "unq_comp.tsv")).read() == "all-vs-all"
        assert open(os.path.join(out, "windows_genbanks", "gator_hits.tsv")).read() == "windows"
        os.makedirs(os.path.join(out, "concatenated_scores"), exist_ok=True)
        open(os.path.join(out, "concatenated_scores", "stale.svg"), "w").write("old")
        p3, ran3 = make(dedup_method="all-vs-all", max_neighbors=5); p3.run()        # a figure option: dedup is not redone either
        assert ran3 == ["write_scores", "make_figures"], ran3
        assert not os.path.exists(os.path.join(out, "concatenated_scores", "stale.svg"))
        p4, ran4 = make(dedup_method="all-vs-all", required_distance_kb=20.0); p4.run()   # a window option: windows are rebuilt
        assert ran4[0] == "find_windows" and "build_windows" in ran4 and "search_genome_database" not in ran4, ran4


def test_pre_gator_resume_continues_an_interrupted_build():
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.core.exceptions import GatorError
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd, out = os.path.join(d, "g"), os.path.join(d, "mydb")
            os.makedirs(gd)
            for i in range(4):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            mk = lambda resume=True: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=2, resume=resume))
            # crash while indexing the second batch
            real, calls = pp.index_genome, []
            def flaky(task):
                calls.append(task[1])
                if len(calls) == 3: raise KeyboardInterrupt("simulated crash")
                return real(task)
            pp.index_genome = flaky
            import logging
            recs = []; h = logging.Handler(); h.emit = lambda r: recs.append(r.getMessage())
            lgr = logging.getLogger("gator_gc.workflow.pre_pipeline"); lgr.addHandler(h); lgr.setLevel(logging.DEBUG)
            try: mk().run(); assert False
            except KeyboardInterrupt: pass
            finally: lgr.removeHandler(h)
            assert any("Build stopped during indexing genomes: 2 of 4 genome files indexed" in r and "2 still to do" in r for r in recs), recs
            pp.index_genome = real
            assert GatorDB.build_state(out + "/mydb.gatordb").get("schema_version") is None        # unfinished
            assert not os.path.exists(out + "/mydb.dmnd")
            try: mk(resume=False).run(); assert False
            except (GatorError, FileExistsError) as e: assert "resume" in str(e).lower() or "exists" in str(e).lower()
            seen = []
            pp.index_genome = lambda t: (seen.append(t[1]), real(t))[1]
            mk().run()
            pp.index_genome = real
            assert seen == ["g2.gbk", "g3.gbk"], seen                                       # g0, g1 were committed in batch 1
            db = GatorDB(out + "/mydb.gatordb"); m = db.meta()
            assert (m["n_cds"], m["n_genomes"]) == ("8", "4") and db.residue_count() == 4 * 47
            assert [r[0] for r in db.con.execute("SELECT id FROM cds ORDER BY id")] == list(range(1, 9)); db.close()
            assert os.path.exists(out + "/mydb.dmnd") and not os.path.exists(out + "/mydb.part.dmnd")
    finally:
        restore()


def test_pre_gator_resume_uses_saved_totals_and_never_scans_the_proteins():
    import logging
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    real_stats = GatorDB.protein_stats
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = os.path.join(d, "g"); os.makedirs(gd)
            for i in range(4):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))

            def interrupted(name):                                     # crash while indexing the second batch (2 genomes committed)
                out = os.path.join(d, name)
                real, calls = pp.index_genome, []
                def flaky(task):
                    calls.append(task[1])
                    if len(calls) == 3: raise KeyboardInterrupt("simulated crash")
                    return real(task)
                pp.index_genome = flaky
                try: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=2, resume=True)).run(); assert False
                except KeyboardInterrupt: pass
                finally: pp.index_genome = real
                return out, os.path.join(out, f"{name}.gatordb")

            def resume(out, name):
                msgs = []
                h = logging.Handler(); h.emit = lambda r: msgs.append(r.getMessage())
                lgr = logging.getLogger("gator_gc.workflow.pre_pipeline"); lgr.addHandler(h); lgr.setLevel(logging.DEBUG)
                try: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=2, resume=True)).run()
                finally: lgr.removeHandler(h)
                return msgs

            # 1. totals are committed with each batch: they match the committed genomes (2 genomes x 2 proteins x 47 residues)
            out, path = interrupted("a")
            st = GatorDB.build_state(path)
            assert (st["build_n_cds"], st["build_n_residues"]) == ("4", "94"), st
            # 2. resuming never scans the proteins
            def no_scan(self, first_id=0): raise AssertionError("protein_stats must not run on a resumed build")
            GatorDB.protein_stats = no_scan
            try:
                msgs = resume(out, "a")
            finally:
                GatorDB.protein_stats = real_stats
            assert any(m.startswith("Indexing complete: 4 genome files, 8 proteins (188 residues)") for m in msgs), msgs
            assert not any("Counting the proteins" in m for m in msgs)
            db = GatorDB(path); m = db.meta()
            assert (m["n_cds"], m["n_genomes"], m["n_residues"]) == ("8", "4", "188")
            assert not any(k.startswith("build_n_") for k in m), m                          # helper keys are gone once finished
            db.close()
            # 3. a build interrupted by an older version has no saved totals: they are counted once, with a message
            out, path = interrupted("b")
            con = sqlite3.connect(path); con.execute("DELETE FROM meta WHERE key LIKE 'build_n_%'"); con.commit(); con.close()
            msgs = resume(out, "b")
            assert any(m.startswith("Counting the proteins stored so far") for m in msgs) and any(m.startswith("Counted 4 proteins (94 residues)") for m in msgs), msgs
            db = GatorDB(path); m = db.meta(); db.close()
            assert (m["n_cds"], m["n_residues"]) == ("8", "188")
    finally:
        GatorDB.protein_stats = real_stats
        restore()


def test_nrps_pks_search_resumes_from_its_checkpoint_and_gives_the_same_hits():
    import gator_gc.search.hmm_search as hs
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.search.modular import ModularCheckpoint
    ctl, restore = _fake_modular_search(hs)
    saved_every = hs.CHECKPOINT_SECONDS; hs.CHECKPOINT_SECONDS = 0.0              # save after every block
    try:
        with tempfile.TemporaryDirectory() as d:
            class FakeDb:                                                       # 50 proteins, ids 1..50
                reads_from_other_threads = True
                def protein_id_ranges(self, first_id, step):
                    for lo in range(max(first_id, 1), 51, step): yield lo, min(lo + step, 51)
            run = lambda ck, start=1: hs.classify_modular_proteins(FakeDb(), start, 50, 500, "x.hmmdb", 5e-5, 2, ck)
            reference = run(None)
            assert sorted(reference, key=int) == [str(i) for i in range(10, 51, 10)] and set(map(frozenset, reference.values())) == {frozenset({"PKS-KS"})}

            db = GatorDB(os.path.join(d, "a.gatordb"), create=True, durable=True)
            ck = ModularCheckpoint(db, "fp1")
            ctl["blocks"].clear(); ctl["die_after"] = 4                           # Ctrl-C after 4 of 10 blocks (ids 1..20)
            try: run(ck); assert False
            except KeyboardInterrupt: pass
            ck = ModularCheckpoint(db, "fp1")                                     # a new process: state read back from the file
            assert (ck.done_id, ck.n_done, ck.counts) == (20, 20, {"PKS_KS": 4})
            ctl["blocks"].clear(); ctl["die_after"] = None
            resumed = run(ck, start=ck.done_id + 1)
            assert [b[0] for b in ctl["blocks"]] == [21, 26, 31, 36, 41, 46], ctl["blocks"]        # only the unfinished part was searched
            assert resumed == reference, (resumed, reference)                     # same hits as one uninterrupted search
            ck.clear(); db.commit()
            assert db.con.execute("SELECT COUNT(*) FROM sqlite_master WHERE name='modular_raw'").fetchone()[0] == 0
            assert db.con.execute("SELECT COUNT(*) FROM meta WHERE key='modular_ck'").fetchone()[0] == 0

            # a Ctrl-C in the middle of a block must not leave half a block in the saved state (nothing counted twice)
            ck = ModularCheckpoint(db, "fp1"); ctl["die_mid_block"] = 3
            try: run(ck); assert False
            except KeyboardInterrupt: pass
            ctl["die_mid_block"] = None
            ck = ModularCheckpoint(db, "fp1")
            assert (ck.done_id, ck.counts) == (15, {"PKS_KS": 3}), (ck.done_id, ck.counts)       # 3 whole blocks; the 99 of the cut block is not there
            assert run(ck, start=ck.done_id + 1) == reference

            # progress saved for other settings is discarded, not trusted
            other = ModularCheckpoint(db, "fp2")
            assert (other.done_id, other.n_done) == (0, 0) and other.counts == {}
            db.close()
    finally:
        hs.CHECKPOINT_SECONDS = saved_every
        restore()


def test_pre_gator_resumes_the_nrps_pks_search_where_it_stopped():
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd, out = os.path.join(d, "g"), os.path.join(d, "mydb")
            os.makedirs(gd)
            for i in range(4):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            mk = lambda: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=2, resume=True))
            calls = []

            def search(db, first_id, total, residues, evalue, threads, checkpoint=None, searched=None):
                ids = [i for i, _ in db.iter_proteins(first_id)]; calls.append((ids, checkpoint.n_done if checkpoint else None))
                half = ids[: len(ids) // 2]
                if len(calls) == 1:                                              # first run: searches half of the proteins, then is stopped
                    checkpoint.save([("PKS_KS", i, 1e-9) for i in half[:1]], {"PKS_KS": len(half)}, half[-1], len(half))
                    raise KeyboardInterrupt("simulated Ctrl-C")
                assert checkpoint.done_id == calls[0][0][len(calls[0][0]) // 2 - 1]          # continues after the saved protein
                done = {str(p) for _, p, _ in checkpoint.iter_raw()}
                return {p: {"PKS-KS", "PKS-AT"} for p in done}                 # (and the saved raw hits are still there)
            pp.modular_protein_hits = search
            try: mk().run(); assert False
            except KeyboardInterrupt: pass
            st = GatorDB.build_state(out + "/mydb.gatordb")
            assert "modular_ck" in st and "stage_modular" not in st               # saved, not finished
            mk().run()
            (first_ids, _), (second_ids, n_done_before) = calls
            assert second_ids == first_ids[len(first_ids) // 2:] and n_done_before == len(first_ids) // 2, calls   # only the rest was searched
            db = GatorDB(out + "/mydb.gatordb"); m = db.meta()
            assert "modular_ck" not in m and "stage_modular" in m and db.con.execute("SELECT COUNT(*) FROM modular").fetchone()[0] == 1
            assert db.con.execute("SELECT COUNT(*) FROM sqlite_master WHERE name='modular_raw'").fetchone()[0] == 0   # cleaned up
            db.close()
    finally:
        restore()


def test_no_protein_fasta_is_written_unless_asked_or_the_pipe_fails():
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = os.path.join(d, "g"); os.makedirs(gd)
            for i in range(2):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            run = lambda name, **kw: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=os.path.join(d, name), threads=1, **kw)).run()
            faas = lambda name: [f for f in os.listdir(os.path.join(d, name)) if f.endswith(".faa")]
            run("a")                                                    # default: piped, no FASTA file at any time
            assert os.path.exists(d + "/a/a.dmnd") and faas("a") == []
            assert open(d + "/a/a.dmnd").read().count(">") == 2          # the pipe carried each distinct protein once (2 genomes, same proteins)
            run("b", keep_faa=True)                                     # --keep-faa: the file is written and kept
            assert faas("b") == ["b.faa"] and os.path.exists(d + "/b/b.dmnd")
            FakeDiamond.no_pipe = True
            try:
                run("c")                                                # stdin makedb unavailable: temporary FASTA, then removed
            finally:
                FakeDiamond.no_pipe = False
            assert os.path.exists(d + "/c/c.dmnd") and faas("c") == []
    finally:
        restore()


def test_makedb_stream_pipes_proteins_to_diamond_and_reports_failures():
    import stat
    from gator_gc.search.tools import Diamond
    from gator_gc.core.exceptions import ExternalToolError
    with tempfile.TemporaryDirectory() as d:
        exe = os.path.join(d, "diamond")
        open(exe, "w").write("#!/bin/sh\nout=\nwhile [ $# -gt 0 ]; do [ \"$1\" = --db ] && out=$2; shift; done\n"
                             "if [ -n \"$FAIL\" ]; then echo 'bad input' >&2; exit 3; fi\ncat > \"$out\"\n")
        os.chmod(exe, os.stat(exe).st_mode | stat.S_IEXEC)
        old = os.environ.get("PATH", ""); os.environ["PATH"] = d + os.pathsep + old
        try:
            out = os.path.join(d, "x.dmnd")
            Diamond(1, 2, 0).makedb_stream(iter([b">1\nMKV\n", b">2\nMLL\n"]), out)
            assert open(out).read() == ">1\nMKV\n>2\nMLL\n"
            os.environ["FAIL"] = "1"
            try: Diamond(1, 2, 0).makedb_stream(iter([b">1\nMKV\n"]), out); assert False
            except ExternalToolError as e: assert "exit 3" in str(e) and "bad input" in str(e)
        finally:
            os.environ["PATH"] = old; os.environ.pop("FAIL", None)


def test_resume_refuses_a_build_that_was_started_without_it():
    from gator_gc.data.gatordb import GatorDB
    from gator_gc.core.exceptions import GatorError
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd, out = os.path.join(d, "g"), os.path.join(d, "mydb")
            os.makedirs(gd); os.makedirs(out)
            open(os.path.join(gd, "a.gbk"), "w").write(GBK)
            db = GatorDB(out + "/mydb.gatordb", create=True); db.add_genome("a.gbk", "p", 1); db.commit(); db.close()   # a normal (non-durable) build, stopped
            try:
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, resume=True)).run(); assert False
            except GatorError as e:
                assert "without --resume" in str(e)
            try:
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1)).run(); assert False
            except GatorError as e:
                assert "unfinished" in str(e)
    finally:
        restore()


def _limit_pipeline(d, out, ran, **kw):
    """A pipeline whose stages are fakes except the --diamond-cluster-above check; 4 windows, 3 distinct protein sets."""
    import gator_gc.workflow.pipeline as pl
    from gator_gc.core.models import WindowInfo, WindowSet
    from gator_gc.data.fileio import FastaDBWriter
    pl.check_binaries = lambda *a: None; pl.pyhmmer_available = lambda: True
    qf = os.path.join(d, "q.faa")
    cfg = GatorConfig(db_dir=d, output_dir=out, required_faa=[qf], resume=True, threads=1, **kw)
    p = pl.GatorPipeline(cfg)

    def build():
        os.makedirs(cfg.tmp_dir, exist_ok=True)
        w = FastaDBWriter(os.path.join(cfg.tmp_dir, "p.faa"))
        for n, seqs in ((1, "MKK MAA"), (2, "MAA MKK"), (3, "MCC"), (4, "MDD")):     # 1 and 2: same proteins
            for i, s in enumerate(seqs.split()):
                w.write(f"window_{n}--g", f"{n}|{i}", s)
        w.close()
        from gator_gc.data.fileio import FastaDB
        p.proteome = FastaDB(w.path, w.index)
        p.windows = WindowSet(info={f"window_{n}--g.gbff": WindowInfo(f"window_{n}--g.gbff", 10, []) for n in range(1, 5)})

    def stage(name, fn=None):
        def f():
            ran.append(name)
            if fn:
                fn()
        return f
    for n, f in (("classify_queries", None), ("check_query_overlaps", None), ("search_genome_database", None),
                 ("search_custom_hmms", None), ("find_windows", None), ("build_windows", build),
                 ("deduplicate", lambda: ran.append("mode: " + p.choose_scoring())), ("write_scores", None), ("make_figures", None),
                 ("make_network", None), ("make_genbanks", None)):
        setattr(p, n, stage(n, f))
    p.load_hmms = lambda: None
    p.write_parameters = lambda: None; p.write_results = lambda s: ran.append("status: " + s)
    return p


def test_above_diamond_cluster_above_auto_scoring_switches_to_families_and_scoring_exact_forces_1x():
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "x.gatordb"), create=True); db.finalize(n_cds=1)
        open(os.path.join(d, "x.dmnd"), "w").write(""); open(os.path.join(d, "q.faa"), "w").write(">a\nMKK\n")
        for kw, mode in (({"diamond_cluster_above": 2}, "families"), ({"diamond_cluster_above": 3}, "exact"), ({"diamond_cluster_above": 0}, "exact"),
                         ({"diamond_cluster_above": 2, "scoring": "exact"}, "exact"), ({"scoring": "families"}, "families")):
            ran = []
            _limit_pipeline(d, os.path.join(d, "out_" + "_".join(f"{k}{v}" for k, v in kw.items())), ran, **kw).run()
            assert f"mode: {mode}" in ran and ran[-1] == "status: completed", (kw, ran)


def test_stop_after_windows_finishes_with_the_windows_and_resume_without_it_continues():
    from gator_gc.data.gatordb import GatorDB
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "x.gatordb"), create=True); db.finalize(n_cds=1)
        open(os.path.join(d, "x.dmnd"), "w").write(""); open(os.path.join(d, "q.faa"), "w").write(">a\nMKK\n")
        out = os.path.join(d, "out")
        ran = []
        _limit_pipeline(d, out, ran, stop_after="windows").run()
        assert ran[-2:] == ["build_windows", "status: completed (windows only: --stop-after windows)"], ran
        ran = []
        _limit_pipeline(d, out, ran, stop_after="windows", genbanks="all").run()      # -wgbff all: only the GenBank files
        assert ran == ["make_genbanks", "status: completed (windows only: --stop-after windows)"], ran
        ran = []
        _limit_pipeline(d, out, ran).run()                                          # the full run, from the windows
        assert ran[:3] == ["deduplicate", "mode: exact", "write_scores"] and ran[-1] == "status: completed", ran


def test_stop_after_windows_refuses_wgbff_unique_and_fingerprints_are_cached_but_not_pickled():
    import pickle
    from gator_gc.cli import main
    from gator_gc.data.fileio import FastaDBWriter
    try:
        main(["-rq", "q.faa", "-d", "db", "-o", "o", "--stop-after", "windows", "-wgbff", "unique"]); assert False
    except SystemExit as e:
        assert e.code == 2
    with tempfile.TemporaryDirectory() as d:
        w = FastaDBWriter(os.path.join(d, "p.faa")); w.write("window_1--g", "1|0", "MKK"); w.close()
        from gator_gc.data.fileio import FastaDB
        db = FastaDB(w.path, w.index)
        assert db.fingerprints() is db.fingerprints()
        assert "_prints" not in pickle.loads(pickle.dumps(db)).__dict__


def test_a_code_update_is_named_as_the_reason_and_display_modules_do_not_block_a_resume(tmp_path):
    import json
    import pytest
    import gator_gc.workflow.checkpoint as ck
    from gator_gc.core.exceptions import GatorError
    d = tmp_path / "out" / "checkpoint"
    ck.Checkpoints(str(d), "full1", "search1", "win1").claim()
    fp = json.loads((d / "run.fp").read_text())
    assert fp["code"] == ck.code_digest()
    fp.update(code="older-code", full="x", windows="y", search="z")             # saved by another version
    (d / "run.fp").write_text(json.dumps(fp))
    with pytest.raises(GatorError, match="different version of gator-gc") as e:
        ck.Checkpoints(str(d), "full1", "search1", "win1").claim()
    assert str(tmp_path / "out") in str(e.value)
    assert {os.path.join("output", "plotting.py"), os.path.join("output", "heatmap_html.py")} <= ck._DISPLAY_ONLY
    assert os.path.join("output", "tables.py") not in ck._DISPLAY_ONLY            # tables are written during the deduplication
