"""Logging setup, the progress bar, stage timers and the run's closing message."""
from __future__ import annotations

import logging
import os
import signal
import shutil
import sys
import threading
import time
from contextlib import contextmanager

log = logging.getLogger(__name__)


class CounterFormatter(logging.Formatter):
    """Prefixes every record with a running message number: [12] - time - LEVEL - msg. The number is in shared memory,
    so forked workers (figures, searches) continue the main process's count instead of repeating numbers."""

    def __init__(self, fmt=None, datefmt=None):
        super().__init__(fmt, datefmt)
        import multiprocessing
        self._n = multiprocessing.Value("q", 0)

    @property
    def counter(self) -> int:
        return self._n.value

    def format(self, record):
        with self._n.get_lock():
            self._n.value += 1
            n = self._n.value
        record.custom_counter = f"[{n}]"
        return super().format(record)


LOG_EVERY_SECONDS = 300.0       # a progress line in the log at least this often (and at every 10%), see Progress


class ConsoleHandler(logging.StreamHandler):
    """Console handler that keeps a live progress bar intact: the bar line is erased before a message is printed and
    drawn again after it. Records marked ``file_only`` (the bar's periodic lines, which the live bar already shows)
    are left to the log file."""

    def emit(self, record) -> None:
        if getattr(record, "file_only", False):
            return
        bar = Progress.active
        if bar is not None:
            bar.erase()
        super().emit(record)
        if bar is not None:
            bar.draw(force=True)


class Progress:
    """One line that fills up while a long loop runs::

        Indexing genomes      [██████░░░░░░░░░░░░░░]  3/10  30%  2.0 s  ETA 4.7 s

    On a terminal the line is redrawn in place. Either way the *log* tells the same story, so a long run can be followed
    with ``tail -f`` from another session: a line when the loop starts, one at every 10% and at least every
    ``LOG_EVERY_SECONDS`` (counts, percentage, elapsed time, ETA), and one when it completes. On a terminal those lines go
    to the log file only (the bar is already on screen); without a terminal (redirected output, a scheduler) there is no
    bar and they also go to the console.  ``with Progress(label, total, unit) as bar: ... bar.update(n)``."""

    active: "Progress | None" = None
    _lock = threading.Lock()

    def __init__(self, label: str, total: int, unit: str = "", stream=None, initial: int = 0,
                 initial_note: str = "done before this session", work: float = 0.0) -> None:
        """``initial``: items already finished before the work counted by the bar (by an earlier session with --resume,
        or by a quick step such as grouping identical windows); the bar starts there and the ETA is based only on the
        speed of the rest. ``initial_note`` says which, in the log. ``work``: total work when items differ in size
        (bytes, proteins): pass each item's share to ``update``/``set`` and the ETA follows the work, not the count."""
        self.initial_note = initial_note
        self.label, self.total, self.unit = label, int(total), unit
        self.initial = min(max(int(initial), 0), self.total)
        self.done, self.t0, self._last = self.initial, time.time(), 0.0
        self.work_total, self.work_done = float(work), 0.0
        self._first = None                          # (time, work or items) of the first progress this session
        self._next_pct = 10 * (100 * self.done // self.total // 10 + 1) if self.total and self.done else 10
        self.stream = stream if stream is not None else sys.stderr
        self.tty = self.total > 0 and bool(getattr(self.stream, "isatty", lambda: False)())
        enc = (getattr(self.stream, "encoding", None) or "").lower()
        self.fill, self.empty = ("█", "░") if "utf" in enc else ("#", "-")
        self._shown = 0
        self._last_log, self._logged_done = self.t0, self.done
        if self.total > 0:
            todo = self.total - self.done
            self._say("%s: started, %d %s to do%s", self.label, todo, self.unit,
                      f" ({self.done} of {self.total} were {self.initial_note})" if self.initial else "")
        if self.tty:
            Progress.active = self
            self.draw(force=True)

    def _say(self, msg: str, *args) -> None:
        """Log an INFO line; with a live bar it goes to the log file only."""
        log.info(msg, *args, extra={"file_only": True} if self.tty else None)

    def __enter__(self) -> "Progress":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close(summary=exc_type is None)

    def update(self, n: int = 1, work: float = 0.0) -> None:
        self.set(self.done + n, self.work_done + work)

    def set(self, done: int, work: "float | None" = None, work_total: "float | None" = None) -> None:
        """``work_total``: a new estimate of the total work, when it is only known as the loop runs."""
        self.done = min(max(done, self.done), self.total) if self.total else done
        if work_total is not None:
            self.work_total = float(work_total)
        if work is not None:
            self.work_done = max(work, self.work_done)
        if self.total <= 0:
            return
        if self._first is None and self._progress() > 0:
            self._first = (time.time(), self._progress())
        if self.tty:
            self.draw()
        self._log_progress()

    def _log_progress(self) -> None:
        """A line in the log at every 10% crossed and whenever LOG_EVERY_SECONDS passed since the last one. The final line
        (100%) is the completion message written by ``close``."""
        crossed = False
        while self._next_pct <= 100 and 100 * self.done >= self._next_pct * self.total:
            self._next_pct += 10
            crossed = True
        if self.done >= self.total or self.done == self._logged_done:
            return
        now = time.time()
        if crossed or now - self._last_log >= LOG_EVERY_SECONDS:
            self._last_log, self._logged_done = now, self.done
            self._say("%s: %d/%d %s (%.1f%%), %s elapsed%s", self.label, self.done, self.total, self.unit,
                      100.0 * self.done / self.total, format_seconds(now - self.t0), self._eta())

    def _progress(self) -> float:
        """Work done this session: the work given to ``update``/``set``, else the items."""
        return self.work_done if self.work_total > 0 else float(self.done - self.initial)

    def eta_seconds(self) -> "float | None":
        """Seconds left, or None until 1% of the session's work is done and progress was seen twice. The speed is
        measured from the first progress on: the wait for the first item (worker processes starting, a search's first
        block) is left out."""
        fresh = self._progress()
        todo = self.work_total if self.work_total > 0 else float(self.total - self.initial)
        if self.done >= self.total or self._first is None or fresh < todo / 100:
            return None
        t_first, p_first = self._first
        spent = time.time() - t_first
        if fresh <= p_first or spent < 1.0:
            return None
        return max(todo - fresh, 0.0) * spent / (fresh - p_first)

    def _eta(self, sep: str = ", ") -> str:
        left = self.eta_seconds()
        return "" if left is None else f"{sep}ETA {format_seconds(left)}"

    def _line(self) -> str:
        elapsed = time.time() - self.t0
        frac = self.done / self.total if self.total else 0.0
        eta = self._eta("  ")
        tail = f" {self.done}/{self.total} {int(100 * frac):3d}%  {format_seconds(elapsed)}{eta}"
        head = f"{self.label:<26.26} "
        cols = shutil.get_terminal_size((100, 20)).columns
        width = max(8, min(30, cols - len(head) - len(tail) - 4))
        full = int(width * frac)
        return f"{head}[{self.fill * full}{self.empty * (width - full)}]{tail}"

    def draw(self, force: bool = False) -> None:
        if not self.tty:
            return
        now = time.time()
        if not force and now - self._last < 0.1 and self.done < self.total:
            return
        self._last = now
        with Progress._lock:
            self.stream.write("\r\033[K" + self._line())
            self.stream.flush()
            self._shown = 1

    def erase(self) -> None:
        if self.tty and self._shown:
            with Progress._lock:
                self.stream.write("\r\033[K")
                self.stream.flush()
                self._shown = 0

    def close(self, summary: bool = True) -> None:
        if self.tty:
            self.erase()
            if Progress.active is self:
                Progress.active = None
        if summary and self.total > 0:                      # on the console too, so it is the last thing the bar leaves behind
            before = f" ({self.initial} {self.initial_note})" if self.initial else ""
            log.info("%s: complete, %d/%d %s in %s%s", self.label, self.done, self.total, self.unit,
                     format_seconds(time.time() - self.t0), before)


class _BufferHandler(logging.Handler):
    """Holds records emitted before the output directory (and so the log file) exists."""

    def __init__(self) -> None:
        super().__init__(logging.DEBUG)
        self.records = []

    def emit(self, record) -> None:
        self.records.append(record)


FILE_FORMAT = "%(asctime)s | %(levelname)-7s | %(message)s"


def setup_logging(verbose: bool = False) -> None:
    """Console: INFO, or DEBUG with -v. The log file (see ``attach_log_file``) always records DEBUG."""
    console = ConsoleHandler()           # (skips the records marked file_only)
    console.setLevel(logging.DEBUG if verbose else logging.INFO)
    console.setFormatter(CounterFormatter("%(custom_counter)s - %(asctime)s - %(levelname)s - %(message)s"))
    root = logging.getLogger()
    root.handlers[:] = [console, _BufferHandler()]
    root.setLevel(logging.DEBUG)
    for noisy in ("matplotlib", "PIL", "fontTools"):          # third-party DEBUG chatter is not useful in the log
        logging.getLogger(noisy).setLevel(logging.WARNING)
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)    # "findfont: Font family ... not found"


def attach_log_file(path: str, append: bool = False) -> None:
    """Start writing the process log to ``path``; messages logged so far are replayed first, in order."""
    root = logging.getLogger()
    unfinished = append and _ended_abruptly(path)
    handler = logging.FileHandler(path, mode="a" if append else "w", encoding="utf-8")
    handler.setLevel(logging.DEBUG)
    handler.setFormatter(logging.Formatter(FILE_FORMAT))
    for h in list(root.handlers):
        if isinstance(h, _BufferHandler):
            for record in h.records:
                handler.handle(record)
            root.removeHandler(h)
    root.addHandler(handler)
    if append:
        logging.getLogger("gator_gc").info("---------------- resumed run ----------------")
    if unfinished:
        logging.getLogger("gator_gc").warning(
            "The previous run left no closing message in this log: it was probably killed without warning "
            "(out-of-memory killer, power loss, kill -9). Check `dmesg | grep -i -E 'killed process|out of memory'`.")
    try:                                                # native crashes (segfault in a C library) leave a traceback here too
        import faulthandler
        global _FAULT_FILE
        _FAULT_FILE = open(path, "a", encoding="utf-8")
        faulthandler.enable(file=_FAULT_FILE, all_threads=True)
    except (OSError, RuntimeError, ValueError):
        pass


_FAULT_FILE = None
_CLOSING = ("Execution time", "interrupted by the user", "terminated by signal", "stopped by an unexpected",
            "ran out of memory", "| ERROR", "| CRITICAL")


def _ended_abruptly(path: str) -> bool:
    """True when a non-empty log's tail has no line saying how the run ended."""
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            fh.seek(max(0, fh.tell() - 8192))
            tail = fh.read().decode("utf-8", "replace")
    except OSError:
        return False
    last_run = tail.rsplit("resumed run", 1)[-1]
    return bool(tail.strip()) and not any(m in last_run for m in _CLOSING)


class Stopwatch:
    def __init__(self) -> None:
        self.start = time.time()

    def report(self) -> str:
        secs = time.time() - self.start
        if secs < 60:
            return f"{secs:.2f} seconds"
        if secs < 3600:
            return f"{secs / 60:.2f} minutes"
        return f"{secs / 3600:.2f} hours"


def format_seconds(secs: float) -> str:
    if secs < 60:
        return f"{secs:.1f} s"
    if secs < 3600:
        return f"{secs / 60:.1f} min"
    return f"{secs / 3600:.2f} h"


class StageTimer:
    """Times named stages so you can see what dominates a real run (a start and a finish line per stage + a final table)."""

    def __init__(self) -> None:
        self.durations = {}

    @contextmanager
    def stage(self, name: str, step: str = ""):
        """Time a stage and say in the log when it starts and when it finishes (``step`` such as "3/10" is shown in front)."""
        tag = f"[{step}] " if step else ""
        log.info("%sStarting: %s", tag, name)
        t0 = time.perf_counter()
        try:
            yield
        finally:
            d = time.perf_counter() - t0
            self.durations[name] = self.durations.get(name, 0.0) + d
        log.info("%sFinished: %s in %s", tag, name, format_seconds(d))      # (not reached when the stage raised)

    def summary(self) -> str:
        total = sum(self.durations.values()) or 1.0
        return "\n".join(f"  {n:<34}{format_seconds(d):>10}  {100 * d / total:5.1f}%" for n, d in self.durations.items())


class Terminated(BaseException):
    """Raised by the SIGTERM/SIGHUP handler so the run unwinds normally and the reason reaches the log file."""

    def __init__(self, signum: int) -> None:
        try:
            self.name = signal.Signals(signum).name
        except ValueError:
            self.name = str(signum)
        super().__init__(self.name)


def _on_signal(signum, _frame) -> None:
    raise Terminated(signum)


def run_logged(main, tool: str, resume_hint: str = "") -> int:
    """Run ``main()`` and make sure the log file says how the run ended, whatever happened.

    GatorError/OSError are handled by the callers; here: Ctrl-C, SIGTERM/SIGHUP (scheduler, ``kill``, logout) and any
    unexpected exception (with the traceback in the log file). SIGKILL (the kernel's out-of-memory killer) cannot be
    caught by any program: the log then simply stops, and the next ``--resume`` run says so."""
    lg = logging.getLogger("gator_gc")
    previous = {}
    for name in ("SIGTERM", "SIGHUP"):
        try:
            previous[name] = signal.signal(getattr(signal, name), _on_signal)
        except (ValueError, OSError, AttributeError):   # not the main thread, or not available on this platform
            pass
    hint = f" {resume_hint}" if resume_hint else ""
    try:
        return _run_logged(main, lg, tool, hint)
    finally:                    # main() called from a longer-lived process (tests, scripts): leave its handlers as they
        for name, old in previous.items():              # were, or processes it forks later would raise Terminated on
            try:                                        # SIGTERM (multiprocessing.Pool.terminate) instead of dying
                signal.signal(getattr(signal, name), old)
            except (ValueError, OSError, TypeError):
                pass


def _run_logged(main, lg, tool: str, hint: str) -> int:
    try:
        return main()
    except KeyboardInterrupt:
        _clear_bar()
        lg.error("%s was interrupted by the user (Ctrl-C).%s", tool, hint)
        return 130
    except Terminated as t:
        _clear_bar()
        lg.error("%s was terminated by signal %s (killed by the scheduler, `kill`, or the session closing).%s", tool, t.name, hint)
        return 143
    except MemoryError:
        _clear_bar()
        lg.error("%s ran out of memory (MemoryError). Use fewer --threads or a smaller batch.%s", tool, hint, exc_info=True)
        return 1
    except Exception as e:
        _clear_bar()
        lg.critical("%s stopped by an unexpected %s: %s%s", tool, type(e).__name__, e, hint, exc_info=True)
        return 1


def _clear_bar() -> None:
    bar = Progress.active
    if bar is not None:
        bar.close(summary=False)
