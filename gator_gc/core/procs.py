"""Worker-process helpers: a Ctrl-C must stop the run quickly and quietly, not hang or print one traceback per worker."""
from __future__ import annotations

import signal
from concurrent.futures import ProcessPoolExecutor


def ignore_sigint() -> None:
    """Pool initializer. Ctrl-C is sent to the whole foreground process group; only the parent should react to it
    (it then stops the workers itself). Without this, every worker prints a KeyboardInterrupt traceback and may be left
    stuck inside a lock, and the parent waits for it forever."""
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def make_pool(workers: int, mp_context=None) -> ProcessPoolExecutor:
    return ProcessPoolExecutor(max_workers=workers, mp_context=mp_context, initializer=ignore_sigint)


def close_pool(pool: ProcessPoolExecutor, failed: bool) -> None:
    """Normal end: wait for the workers. Failure or Ctrl-C: cancel what is queued and stop the workers right away."""
    if not failed:
        pool.shutdown(wait=True)
        return
    procs = list((getattr(pool, "_processes", None) or {}).values())     # (private attribute; guarded: only used to stop workers)
    pool.shutdown(wait=False, cancel_futures=True)
    for p in procs:
        try:
            p.terminate()
        except Exception:
            pass
    for p in procs:
        try:
            p.join(timeout=5)
        except Exception:
            pass
