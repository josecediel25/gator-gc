"""Log file, progress bars, run reports and Ctrl-C."""
import os
import tempfile
from gator_gc.core.config import GatorConfig
from gator_gc.core.models import Hit
from gator_gc.search.rules import Rule
from helpers import GBK, _fake_pre_env


def test_log_file_replays_buffered_records_and_records_debug_even_when_console_is_quiet():
    import logging
    from gator_gc.core.log import attach_log_file, setup_logging
    setup_logging(verbose=False)
    root = logging.getLogger()
    lg = logging.getLogger("gator_gc.test")
    lg.info("before attach"); lg.debug("debug before attach")
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "run.log")
        attach_log_file(path)
        lg.info("after attach"); lg.debug("debug after attach")
        logging.getLogger("matplotlib").debug("font chatter")                 # third-party debug noise is silenced
        console = [h for h in root.handlers if type(h).__name__ == "ConsoleHandler"]
        assert len(console) == 1 and console[0].level == logging.INFO         # console still follows -v (off here)
        assert not any(type(h).__name__ == "_BufferHandler" for h in root.handlers)
        text = open(path).read()
        order = [text.index(m) for m in ("before attach", "debug before attach", "after attach", "debug after attach")]
        assert order == sorted(order) and "font chatter" not in text and "| INFO " in text and "| DEBUG " in text
        for h in list(root.handlers):
            if isinstance(h, logging.FileHandler):
                h.close(); root.removeHandler(h)


def test_run_parameters_report_contains_rule_queries_hmms_window_settings_and_results():
    from types import SimpleNamespace
    from gator_gc.workflow.pipeline import GatorPipeline
    from gator_gc.search.queries import QueryProtein
    from gator_gc.output.report import gator_parameters_text, gator_results_text, safe_write
    with tempfile.TemporaryDirectory() as d:
        hmm = os.path.join(d, "pf.hmm"); open(hmm, "w").write("HMMER3/f fake")
        cfg = GatorConfig(db_dir="/db", output_dir=os.path.join(d, "out"), required_faa=["q.faa"], required_hmms=[hmm],
                          rule="PF1 AND NOT kr", window_extension_kb=12, required_distance_kb=50,
                          identity=40, no_neighborhood_figs=True, command_line="gator-gc -rq q.faa pf.hmm")
        p = GatorPipeline(cfg)
        p.queries.proteins["kr"] = QueryProtein("kr", "req", "MKVL" * 5); p.queries.proteins["kr"].hits = {1, 2, 3}
        p.queries.proteins["extra"] = QueryProtein("extra", "opt", "MM"); p.queries.proteins["extra"].is_nrps = True
        p.queries.add_hmm("PF1", "req", ["7", "8"])
        p.rule = Rule.parse("PF1 AND NOT kr")
        p.library = SimpleNamespace(source={"PF1": hmm}, accession={"PF1": "PF00001.1"})
        p.dmnd_db = "/db/x.dmnd"
        import re
        text = gator_parameters_text(p)
        squash = lambda t: re.sub(r" +", " ", t)
        for needle in ("gator-gc -rq q.faa pf.hmm", "PF1 AND NOT kr", "PF1 AND NOT kr", "Rule (normalized) : PF1 and not kr", "Window extension (-we) : 12 kb",
                       "Max distance (-rd) : 50 kb", "PF1: 2 database proteins", "kr: 3 database proteins",
                       "PF00001.1", "sha256", "Domain E-value (-he) : 1e-05", "Identity (-idt) : 40 %", "Neighborhood figures : off (-nn)",
                       "Max targets (-k) : unlimited"):
            assert needle in squash(text), needle
        assert [l for l in text.splitlines() if l.strip().startswith("kr ")][0].split()[1:4] == ["protein", "req", "yes"]
        assert [l for l in text.splitlines() if l.strip().startswith("extra")][0].split()[-2] == "NRPS"
        os.makedirs(cfg.output_dir)
        p.final_windows = [[Hit("kr", "req", False, False, 0, 9, "t|_|G.gbk", "G.gbk|-|c1")]]
        res = gator_results_text(p, "completed")
        assert "Windows found" in res and "Genomes with windows" in res and "completed" in res
        safe_write(cfg.params_file, lambda: text, "w"); safe_write(cfg.params_file, lambda: res, "a")
        assert open(cfg.params_file).read().rstrip().endswith(cfg.log_file)
        safe_write(os.path.join(d, "no_such_dir", "x.txt"), lambda: "x")           # must not raise


def test_pre_gator_report():
    import re
    from gator_gc.workflow.pre_pipeline import PreConfig, PreGatorPipeline
    from gator_gc.output.report import pre_parameters_text, pre_results_text
    with tempfile.TemporaryDirectory() as d:
        pipe = PreGatorPipeline(PreConfig(genomes=["genomes/"], output_dir=os.path.join(d, "mydb"), skip_compound=True,
                                          command_line="pre-gator-gc -g genomes/ -o mydb --skip-compound"))
        pipe.failed = ["bad.gbk"]; pipe.n_cds = 12; pipe.n_modular = 3; pipe.n_indexed = 9
        t = pre_parameters_text(pipe, ["a", "b"]) + pre_results_text(pipe, "completed")
        for needle in ("pre-gator-gc -g genomes/ -o mydb --skip-compound", "Genome files found : 2", "no (--skip-compound)",
                       "Genomes indexed", "skipped", "bad.gbk", "NRPS/PKS proteins", "pre_gator_gc.log"):
            assert needle in re.sub(r" +", " ", t), needle


def test_progress_bar_redraws_on_a_terminal_and_the_log_follows_along():
    import io, logging
    from gator_gc.core import log as lg
    from gator_gc.core.log import ConsoleHandler, Progress

    class Tty(io.StringIO):
        def isatty(self): return True
        encoding = "utf-8"

    records = []
    h = logging.Handler(); h.emit = lambda r: records.append(r)
    root = logging.getLogger("gator_gc.core.log"); root.addHandler(h); root.setLevel(logging.DEBUG)
    msgs = lambda: [r.getMessage() for r in records]
    try:
        out = Tty()
        with Progress("Indexing genomes", 10, "genome files", stream=out) as bar:
            for _ in range(3): bar.update()
            bar.draw(force=True)                                                         # (redraws are throttled to 10 per second)
            assert Progress.active is bar and "3/10" in out.getvalue() and "30%" in out.getvalue() and "\r" in out.getvalue()
            for _ in range(7): bar.update()
        assert Progress.active is None and out.getvalue().endswith("\r\033[K")           # the bar line is cleared at the end
        m = msgs()                                                                      # start, every 10% crossed, completion
        assert m[0] == "Indexing genomes: started, 10 genome files to do" and len(m) == 11, m
        assert m[1].startswith("Indexing genomes: 1/10 genome files (10.0%)") and m[-1].startswith("Indexing genomes: complete, 10/10 genome files in "), m
        assert all(getattr(r, "file_only", False) for r in records[:-1])                # with a live bar: log file only ...
        assert not getattr(records[-1], "file_only", False)                             # ... except the completion line (on screen too)
        console = ConsoleHandler(io.StringIO()); console.stream = io.StringIO()
        console.emit(records[1]); assert console.stream.getvalue() == ""                # the console handler skips file_only lines
        console.setFormatter(logging.Formatter("%(message)s")); console.emit(records[-1]); assert "complete" in console.stream.getvalue()
        records.clear()
        quiet = io.StringIO()                                                           # not a terminal: no bar, the same lines on the console too
        with Progress("Figures", 20, "figures", stream=quiet) as bar:
            for _ in range(20): bar.update()
        assert quiet.getvalue() == "" and len(records) == 11 and "complete, 20/20" in msgs()[-1], msgs()   # start + 9 steps of 10% + done
        assert not any(getattr(r, "file_only", False) for r in records)
        records.clear()
        # time-based lines: a slow loop (few % per step) still reports every LOG_EVERY_SECONDS
        saved = lg.LOG_EVERY_SECONDS; lg.LOG_EVERY_SECONDS = 0.0
        try:
            with Progress("NRPS/PKS domain search", 1000, "proteins", stream=Tty()) as bar:
                bar.update(1); bar.update(1); bar.update(0)                              # no new progress -> no repeated line
        finally:
            lg.LOG_EVERY_SECONDS = saved
        assert [m.split(" (")[0] for m in msgs()[1:-1]] == ["NRPS/PKS domain search: 1/1000 proteins", "NRPS/PKS domain search: 2/1000 proteins"], msgs()
        records.clear()
        with Progress("Empty", 0, "x", stream=Tty()) as bar: bar.update(0)               # nothing to do: silent
        assert records == []
        # a log message during the bar erases it first and draws it again afterwards
        out = Tty(); bar = Progress("Work", 4, "items", stream=out); bar.update(2)
        console = ConsoleHandler(out); console.setFormatter(logging.Formatter("%(message)s"))
        console.emit(logging.LogRecord("x", logging.INFO, "", 0, "Skipping a.gbk", None, None))
        text = out.getvalue()
        assert "\r\033[KSkipping a.gbk\n" in text and "2/4" in text[text.index("Skipping"):]       # erased, message, bar again
        bar.close(summary=False)
    finally:
        root.removeHandler(h)


def test_progress_eta_skips_the_wait_for_the_first_item_and_can_follow_work_instead_of_items():
    import io
    from gator_gc.core import log as lg
    clock, saved = [0.0], lg.time.time
    lg.time.time = lambda: clock[0]
    try:
        eta = lambda bar: bar.eta_seconds()                # noqa: E731
        bar = lg.Progress("Figures", 100, "figures", stream=io.StringIO())
        clock[0] = 60.0; bar.update()                     # worker processes start: the first figure after a minute
        assert bar._eta() == ""                           # no speed yet: only the first item is done
        for _ in range(19):
            clock[0] += 1.0; bar.update()
        assert abs(eta(bar) - 80.0) < 1e-6                # 1 figure a second since the first one, not 20 in 79 s
        bar.close(summary=False)
        clock[0] = 0.0                                    # biggest first: 10 items, the first holds half the work
        bar = lg.Progress("GenBank", 10, "windows", stream=io.StringIO(), work=100.0)
        clock[0] = 50.0; bar.update(1, work=50.0)
        clock[0] = 60.0; bar.update(1, work=10.0)
        assert abs(eta(bar) - 40.0) < 1e-6                # 1 unit of work a second: 40 left
        bar.close(summary=False)
    finally:
        lg.time.time = saved


def test_stage_timer_logs_start_and_finish():
    import logging
    from gator_gc.core.log import StageTimer
    got = []
    h = logging.Handler(); h.emit = lambda r: got.append(r.getMessage())
    L = logging.getLogger("gator_gc.core.log"); L.addHandler(h); L.setLevel(logging.DEBUG)
    try:
        t = StageTimer()
        with t.stage("index genomes", "1/3"): pass
        try:
            with t.stage("boom"): raise RuntimeError("x")
        except RuntimeError:
            pass
    finally:
        L.removeHandler(h)
    assert got[0] == "[1/3] Starting: index genomes" and got[1].startswith("[1/3] Finished: index genomes in "), got
    assert got[2] == "Starting: boom" and len(got) == 3                                # a stage that raised has no "Finished" line
    assert set(t.durations) == {"index genomes", "boom"}


def test_progress_starts_at_resumed_count_and_log_records_why_a_run_ended():
    import io, logging, os, signal, tempfile
    from gator_gc.core import log as lg

    class Tty(io.StringIO):
        def isatty(self): return True
        encoding = "utf-8"

    out = Tty(); bar = lg.Progress("Indexing genomes", 200, "genome files", stream=out, initial=100)
    assert "100/200" in out.getvalue() and " 50%" in out.getvalue() and "ETA" not in out.getvalue()     # starts where the last session ended
    bar.update(10); bar.draw(force=True)
    assert "110/200" in out.getvalue(); bar.close(summary=False)
    quiet = io.StringIO(); recs = []
    h = logging.Handler(); h.emit = lambda r: recs.append(r.getMessage())
    L = logging.getLogger("gator_gc.core.log"); L.addHandler(h); L.setLevel(logging.DEBUG)
    try:
        with lg.Progress("X", 10, "u", stream=quiet, initial=5) as b:
            for _ in range(5): b.update()
        assert recs[0] == "X: started, 5 u to do (5 of 10 were done before this session)", recs
        assert recs[1].startswith("X: 6/10 u (60.0%)") and not any("(50.0%)" in r for r in recs), recs      # no lines for the 5 already done
    finally:
        L.removeHandler(h)

    d = tempfile.mkdtemp(); path = os.path.join(d, "run.log"); root = logging.getLogger(); saved = list(root.handlers)
    def run(fn):
        lg.attach_log_file(path, append=os.path.exists(path))
        try:
            return lg.run_logged(fn, "tool", "Resume me.")
        finally:
            for x in list(root.handlers):
                if x not in saved: x.close(); root.removeHandler(x)
    def boom(): raise RuntimeError("pool died")
    def intr(): raise KeyboardInterrupt
    def term(): os.kill(os.getpid(), signal.SIGTERM)
    try:
        assert run(boom) == 1 and run(intr) == 130 and run(term) == 143 and run(lambda: 0) == 0
        text = open(path).read()
        assert "CRITICAL" in text and "RuntimeError: pool died" in text and "Traceback" in text
        assert "interrupted by the user" in text and "terminated by signal SIGTERM" in text and "Resume me." in text
        open(path, "a").write("2026-01-01 | INFO    | Indexing genomes: 10/100\n")      # a run killed by SIGKILL leaves no ending
        run(lambda: 0)
        assert "left no closing message" in open(path).read()
    finally:
        signal.signal(signal.SIGTERM, signal.SIG_DFL)


def test_gator_gc_reports_where_an_unfinished_run_stopped():
    import logging
    from gator_gc.workflow.pipeline import GatorPipeline
    pl = object.__new__(GatorPipeline)
    pl.cfg = GatorConfig(db_dir="x", output_dir="y", resume=True); pl.req_hits = {"A": [1, 2, 3]}; pl.opt_hits = {}; pl.final_windows = [[1], [2]]
    pl.windows = None; pl.dedup = None; pl._stage, pl._stage_no, pl._stage_total, pl._saved = "build windows", 7, 10, "custom HMM search"
    recs = []; h = logging.Handler(); h.emit = lambda r: recs.append(r.getMessage())
    L = logging.getLogger("gator_gc.workflow.pipeline"); L.addHandler(h); L.setLevel(logging.DEBUG)
    try:
        pl._report_stop()
    finally:
        L.removeHandler(h)
    m = recs[0]
    assert "during 'build windows' (stage 7 of 10)" in m and "3 hits located in 1 contig(s)" in m \
        and "2 candidate window(s)" in m and "Last checkpoint: custom HMM search" in m, m


def test_pre_gator_stop_message_counts_only_committed_genomes():
    import logging
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            gd, out = os.path.join(d, "g"), os.path.join(d, "mydb")
            os.makedirs(gd)
            for i in range(4):
                open(os.path.join(gd, f"g{i}.gbk"), "w").write(GBK.replace("NZ_TEST01", f"NZ_T{i}").replace("T_0001", f"L{i}_1").replace("WP_0002.1", f"WP_{i}.1"))
            real, calls = pp.index_genome, []
            def flaky(task):
                calls.append(task[1])
                if len(calls) == 3: raise KeyboardInterrupt
                return real(task)
            pp.index_genome = flaky
            recs = []; h = logging.Handler(); h.emit = lambda r: recs.append(r.getMessage())
            L = logging.getLogger("gator_gc.workflow.pre_pipeline"); L.addHandler(h); L.setLevel(logging.DEBUG)
            try:
                pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=4, resume=True)).run(); assert False
            except KeyboardInterrupt: pass
            finally:
                L.removeHandler(h); pp.index_genome = real
            assert any("0 of 4 genome files indexed" in r for r in recs) and any("2 genome(s) of the unfinished batch" in r for r in recs), recs
            seen = []
            pp.index_genome = lambda t: (seen.append(t[1]), real(t))[1]
            pp.PreGatorPipeline(pp.PreConfig(genomes=[gd], output_dir=out, threads=1, batch_size=4, resume=True)).run()
            assert len(seen) == 4, seen
    finally:
        restore()


def test_diamond_progress_lines_drive_a_step_callback():
    import stat
    from gator_gc.search.tools import Diamond, parse_diamond_step
    from gator_gc.core.exceptions import ExternalToolError
    assert parse_diamond_step("Processing query block 1, reference block 1/1, shape 2/2, index chunk 3/4.") == (1, 6, 8)
    assert parse_diamond_step("Processing query block 2, reference block 1/3, shape 1/2, index chunk 1/4.") == (2, 0, 24)
    # DIAMOND 2.2 query-indexed mode prints no index chunk (the bar stayed empty before this was handled)
    assert parse_diamond_step("Processing query block 1, reference block 3/41, shape 2/2.") == (1, 5, 82)
    assert parse_diamond_step("Processing query block 1, reference block 1/41, shape 1/2.") == (1, 0, 82)
    assert parse_diamond_step("Building reference seed array...  [0.013s]") is None
    with tempfile.TemporaryDirectory() as d:
        script = os.path.join(d, "diamond")
        open(script, "w").write("#!/bin/sh\nif [ -n \"$FAKE_FAIL\" ]; then echo 'Error: bad database' >&2; exit 3; fi\n"
                                "for s in 1 2; do for c in 1 2; do\n"
                                "echo \"Processing query block 1, reference block 1/1, shape $s/2, index chunk $c/2.\" >&2\n"
                                "echo 'Building reference seed array...  [0.013s]' >&2\ndone; done\n: > \"$7\"\n")
        os.chmod(script, os.stat(script).st_mode | stat.S_IXUSR)
        old = os.environ["PATH"]; os.environ["PATH"] = d + os.pathsep + old
        try:
            seen = []
            Diamond(1, 2.0, 25).blastp("q.faa", "db.dmnd", os.path.join(d, "out.tsv"), 50, 30, on_step=lambda *a: seen.append(a))
            assert seen == [(1, 0, 4), (1, 1, 4), (1, 2, 4), (1, 3, 4)], seen
            os.environ["FAKE_FAIL"] = "1"
            try:
                Diamond(1, 2.0, 25).blastp("q.faa", "db.dmnd", os.path.join(d, "out.tsv"), 50, 30, on_step=lambda *a: None); assert False
            except ExternalToolError as e:
                assert "exit 3" in str(e) and "bad database" in str(e)
        finally:
            os.environ["PATH"] = old; os.environ.pop("FAKE_FAIL", None)


def test_ctrl_c_stops_worker_pools_quickly_and_workers_ignore_sigint():
    import signal, time
    from gator_gc.core.procs import close_pool, make_pool
    pool = make_pool(2)
    futs = [pool.submit(time.sleep, 30) for _ in range(6)]
    deadline = time.time() + 30                                   # "spawn" (macOS) starts workers slowly: wait until both run a task
    while sum(f.running() for f in futs) < 2 and time.time() < deadline:
        time.sleep(0.05)
    time.sleep(0.2)
    procs = list(pool._processes.values())
    for p in procs: os.kill(p.pid, signal.SIGINT)                 # what a terminal Ctrl-C does to the whole process group
    time.sleep(0.3)
    assert all(p.is_alive() for p in procs)                       # workers ignore it: no traceback, no stuck lock
    t0 = time.time(); close_pool(pool, failed=True)
    elapsed = time.time() - t0
    def gone(p):                                                  # is_alive() can say True for a child that the pool's own manager
        deadline = time.time() + 5                                # thread has already reaped (ECHILD race): ask the OS instead
        while time.time() < deadline:
            try:
                os.kill(p.pid, 0)
            except ProcessLookupError:
                return True
            time.sleep(0.02)
        return not p.is_alive()
    assert elapsed < 5 and all(gone(p) for p in procs)
    ok = make_pool(2); assert ok.submit(pow, 2, 5).result() == 32; close_pool(ok, failed=False)


def test_workers_die_on_terminate_and_forget_the_parents_pools():
    """Regression: a forked worker inherited the parent's SIGTERM handler and its list of pool threads, so a worker
    stopped after a failure could hang while exiting, and the program with it (seen about once in ten runs)."""
    import signal
    from gator_gc.core.procs import close_pool, make_pool
    from fakes import worker_state
    old = signal.signal(signal.SIGTERM, lambda *a: None)          # like run_logged's clean-stop handler
    first = make_pool(1)
    try:
        assert first.submit(pow, 2, 3).result() == 8                # a live pool: its thread is registered in the parent
        second = make_pool(1)
        try:
            dies, inherited = second.submit(worker_state).result()
        finally:
            close_pool(second, failed=False)
    finally:
        close_pool(first, failed=False)
        signal.signal(signal.SIGTERM, old)
    assert dies and inherited == 0


def test_run_parameters_written_before_the_genome_search():
    """The file exists from the start, holds the rule and queries before the long search, and says the search is
    running instead of reporting 0 hits."""
    import gator_gc.workflow.pipeline as pl
    from gator_gc.data.gatordb import GatorDB
    pl.check_binaries = lambda *a: None
    pl.pyhmmer_available = lambda: True
    with tempfile.TemporaryDirectory() as d:
        db = GatorDB(os.path.join(d, "x.gatordb"), create=True)
        db.finalize(n_cds=1)
        open(os.path.join(d, "x.dmnd"), "w").write("")
        qf = os.path.join(d, "q.faa")
        open(qf, "w").write(">pigC synthase\nMKKLLV\n>pigG carrier\nMRRLLA\n")
        cfg = GatorConfig(db_dir=d, output_dir=os.path.join(d, "out"), required_faa=[qf], threads=1)
        p = pl.GatorPipeline(cfg)
        seen = {}

        def search():
            seen["text"] = open(cfg.params_file).read()                  # what a user sees during the search
            raise RuntimeError("stop here")
        p.classify_queries = lambda: p.queries.add_fasta(qf, "req")
        p.load_hmms = lambda: None
        p.check_query_overlaps = lambda: None
        p.search_genome_database = search
        try:
            p.run()
            assert False
        except RuntimeError:
            pass
    text = seen["text"]
    assert "pigC_synthase and pigG_carrier" in text and "genome search running" in text and "0 database proteins" not in text
