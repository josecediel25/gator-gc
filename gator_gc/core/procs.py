"""Worker-process helpers: a Ctrl-C must stop the run quickly and quietly, not hang or print one traceback per worker."""
from __future__ import annotations

import signal
from concurrent.futures import ProcessPoolExecutor


def ignore_sigint() -> None:
    """Pool initializer. Ctrl-C is sent to the whole foreground process group; only the parent should react to it
    (it then stops the workers itself). Without this, every worker prints a KeyboardInterrupt traceback and may be left
    stuck inside a lock, and the parent waits for it forever."""
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    for name in ("SIGTERM", "SIGHUP"):            # the parent's clean-stop handlers are inherited by a fork: a worker that the
        if hasattr(signal, name):                 # parent terminates must just die, not start a shutdown of its own
            signal.signal(getattr(signal, name), signal.SIG_DFL)
    _forget_parent_pools()


def _forget_parent_pools() -> None:
    """A forked worker inherits the parent's list of pool manager threads. Those threads do not exist in the worker, but at
    exit Python still tries to wake them, through a lock the parent may have held at the moment of the fork: the worker
    then never exits and the parent's pool waits for it forever (an occasional hang after a run or a Ctrl-C). The worker
    has no pools of its own, so the list is emptied. (Private CPython detail, guarded: without it nothing changes.)"""
    try:
        import concurrent.futures.process as cfp
        cfp._threads_wakeups.clear()
    except Exception:  # noqa: BLE001
        pass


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
