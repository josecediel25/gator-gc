"""pre-gator-gc runs diamond makedb in the background during the NRPS/PKS search; stopping, errors and --resume."""
import os
import tempfile
import threading
import time

from helpers import GBK, _fake_pre_env


def _genomes(d, n=3):
    gd = os.path.join(d, "g")
    os.makedirs(gd)
    for i in range(n):
        open(os.path.join(gd, f"g{i}.gbk"), "w").write(
            GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1")
               .replace("MSTNPKPQRK", f"MSTNPKPQR{'KLM'[i]}"))
    return gd


def _logged(caplog_records):
    return "\n".join(r.getMessage() for r in caplog_records)


def test_makedb_runs_alongside_the_nrps_pks_search_and_gives_the_same_database(caplog):
    import logging
    pp, FakeDiamond, made, restore = _fake_pre_env()
    seen = {}

    def search(db, first_id, total, residues, evalue, threads, checkpoint=None, searched=None):
        deadline = time.time() + 5
        while not made and time.time() < deadline:                # the makedb finishes while the search is still running
            time.sleep(0.01)
        seen["during_search"] = list(made)
        return {}
    pp.modular_protein_hits = search
    try:
        with tempfile.TemporaryDirectory() as d, caplog.at_level(logging.INFO):
            gd = _genomes(d)
            pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=os.path.join(d, "par"), threads=2)).run()
            pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=os.path.join(d, "ser"), threads=1)).run()
            assert seen["during_search"] == ["par.part.dmnd"]                  # built in the background, during the search
            par, ser = (open(os.path.join(d, n, f"{n}.dmnd")).read() for n in ("par", "ser"))
            assert par == ser and par.count(">") == 4                        # same content as the one-thread build
            assert not [f for f in os.listdir(os.path.join(d, "par")) if ".part." in f]
            text = _logged(caplog.records)
            assert "DIAMOND makedb runs in the background" in text and "DIAMOND makedb finished in the background" in text
    finally:
        restore()


def test_a_failing_search_stops_the_background_makedb_and_leaves_no_partial_file():
    pp, FakeDiamond, made, restore = _fake_pre_env()
    killed, started = threading.Event(), threading.Event()

    class SlowProc:
        def poll(self): return None if not killed.is_set() else -9
        def kill(self): killed.set()

    def slow_stream(self, chunks, db, on_start=None):
        on_start(SlowProc())
        open(db, "w").write("partial")
        started.set()
        for _ in chunks:                                             # (the stop flag is checked between chunks)
            pass
        while not killed.is_set():
            time.sleep(0.01)
        from gator_gc.core.exceptions import ExternalToolError
        raise ExternalToolError("killed")
    FakeDiamond.makedb_stream = slow_stream

    def search(*a, **k):
        started.wait(5)
        raise RuntimeError("search boom")
    pp.modular_protein_hits = search
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = _genomes(d)
            out = os.path.join(d, "x")
            try:
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=2)).run()
                raise AssertionError("the search error was swallowed")
            except RuntimeError as e:
                assert "search boom" in str(e)
            assert killed.is_set()                                           # diamond was stopped
            assert not [f for f in os.listdir(out) if f.endswith(".dmnd")]  # no partial or final .dmnd left
            assert not [t for t in threading.enumerate() if t.name == "diamond-makedb"]
    finally:
        restore()


def test_a_failing_background_makedb_fails_the_build_after_the_search():
    pp, FakeDiamond, made, restore = _fake_pre_env()
    calls = []

    def broken(self, chunks, db, on_start=None):
        raise RuntimeError("makedb boom")
    FakeDiamond.makedb_stream = broken
    pp.modular_protein_hits = lambda *a, **k: calls.append("search") or {}
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = _genomes(d)
            out = os.path.join(d, "x")
            try:
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=2)).run()
                raise AssertionError("the makedb error was swallowed")
            except RuntimeError as e:
                assert "makedb boom" in str(e)
            assert calls == ["search"] and not [f for f in os.listdir(out) if f.endswith(".dmnd")]
    finally:
        restore()


def test_resume_keeps_a_finished_dmnd():
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    pp.modular_protein_hits = lambda *a, **k: {}
    real_finalize = GatorDB.finalize
    state = {"fail": True}

    def finalize(self, **meta):
        if state["fail"]:
            state["fail"] = False
            raise KeyboardInterrupt("simulated Ctrl-C while finalizing")
        return real_finalize(self, **meta)
    GatorDB.finalize = finalize
    try:
        with tempfile.TemporaryDirectory() as d:
            gd = _genomes(d)
            out = os.path.join(d, "x")
            mk = lambda: pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=2, resume=True))
            try:
                mk().run()
                raise AssertionError("expected the simulated stop")
            except KeyboardInterrupt:
                pass
            assert made == ["x.part.dmnd"] and os.path.exists(os.path.join(out, "x.dmnd"))
            mk().run()                                                       # resumes: finalize only, no second makedb
            assert made == ["x.part.dmnd"]
            assert GatorDB(os.path.join(out, "x.gatordb")).protein_count() == 6
    finally:
        GatorDB.finalize = real_finalize
        restore()
