"""Thin wrapper around the external DIAMOND binary (HMM searches run in-process with pyhmmer)."""
from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
from collections import deque
from typing import Callable, List, Optional, Sequence, Tuple

from ..core.doctor import DIAMOND_HELP, ENV_DIAMOND, diamond_command, find_diamond
from ..core.exceptions import ExternalToolError

log = logging.getLogger(__name__)


def check_binaries(names=("diamond",)) -> None:
    """Fail fast, with one clear message, if a required binary is not on PATH."""
    missing = [n for n in names if (find_diamond() if n == "diamond" else shutil.which(n)) is None]
    custom = os.environ.get(ENV_DIAMOND)
    if "diamond" in missing and custom:                # say what is wrong, not "install DIAMOND"
        raise ExternalToolError(f"{ENV_DIAMOND}={custom} is not an executable file. Fix or unset {ENV_DIAMOND}.")
    if missing:
        hint = f"\n{DIAMOND_HELP}" if "diamond" in missing else ""
        raise ExternalToolError(f"Required program(s) not found: {', '.join(missing)}.{hint}")


def _run(cmd: List[str], stdout=None) -> None:
    log.debug("Running: %s", " ".join(cmd))
    try:
        subprocess.run(cmd, check=True, stdout=stdout, stderr=subprocess.PIPE, text=True)
    except FileNotFoundError as e:
        raise ExternalToolError(f"'{cmd[0]}' not found on PATH") from e
    except subprocess.CalledProcessError as e:
        raise ExternalToolError(
            f"{cmd[0]} failed (exit {e.returncode}).\nCommand: {' '.join(cmd)}\n{(e.stderr or '').strip()}"
        ) from e


_STEP = re.compile(r"Processing query block (\d+), reference block (\d+)/(\d+), shape (\d+)/(\d+)"
                   r"(?:, index chunk (\d+)/(\d+))?")              # no index chunks in some modes (e.g. query-indexed)


def parse_diamond_step(line: str) -> Optional[Tuple[int, int, int]]:
    """``(query block, steps finished, steps in this query block)`` from a DIAMOND progress line, else None.

    A step is one (reference block, shape, index chunk) combination; chunks are the innermost loop, then shapes, then
    reference blocks. Some modes (e.g. DIAMOND 2.2's query-indexed search) print no index chunk: then it counts as 1/1. The line is printed when a step starts, so the steps *finished* are the current index minus one."""
    m = _STEP.search(line)
    if not m:
        return None
    q, r, R, sh, S, c, C = (int(x) if x is not None else 1 for x in m.groups())
    if min(R, S, C) < 1:
        return None
    index = ((r - 1) * S + (sh - 1)) * C + c
    return q, index - 1, R * S * C


def _run_progress(cmd: List[str], on_step: Callable[[int, int, int], None]) -> None:
    """Run DIAMOND, reading its stderr as it goes: progress lines go to ``on_step``; the tail is kept for error messages."""
    log.debug("Running: %s", " ".join(cmd))
    tail: deque = deque(maxlen=40)
    try:
        proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, bufsize=1)
    except FileNotFoundError as e:
        raise ExternalToolError(f"'{cmd[0]}' not found on PATH") from e
    try:
        for line in proc.stderr:
            step = parse_diamond_step(line)
            if step is not None:
                try:
                    on_step(*step)
                except Exception:                           # a display problem must never stop the search
                    log.debug("progress callback failed", exc_info=True)
            tail.append(line.rstrip())
        rc = proc.wait()
    except BaseException:
        proc.kill()
        proc.wait()
        raise
    if rc != 0:
        raise ExternalToolError(f"{cmd[0]} failed (exit {rc}).\nCommand: {' '.join(cmd)}\n" + "\n".join(tail))


class Diamond:
    def __init__(self, threads: int, block_size: float, max_targets: int) -> None:
        self.threads = threads
        self.block_size = block_size
        self.max_targets = max_targets

    def makedb(self, fasta: str, db: str) -> str:
        _run([diamond_command(), "makedb", "--in", fasta, "--db", db, "--quiet", "--threads", str(self.threads)])
        return db

    def makedb_stream(self, chunks, db: str, on_start=None) -> str:
        """``diamond makedb`` reading the FASTA from stdin (documented: with --in omitted the input is read from stdin), so
        no FASTA file is written. ``chunks`` yields FASTA text as bytes. ``on_start(process)`` lets a caller stop it."""
        import tempfile

        with tempfile.TemporaryFile("w+") as err:
            try:
                proc = subprocess.Popen([diamond_command(), "makedb", "--db", db, "--quiet", "--threads", str(self.threads)],
                                        stdin=subprocess.PIPE, stderr=err, bufsize=1 << 20)
            except FileNotFoundError as e:
                raise ExternalToolError("'diamond' not found on PATH") from e
            if on_start is not None:
                on_start(proc)
            try:
                for chunk in chunks:
                    proc.stdin.write(chunk)
                proc.stdin.close()
            except BrokenPipeError:                      # diamond stopped reading: its exit code and message explain why
                pass
            except BaseException:
                proc.kill()
                proc.wait()
                raise
            rc = proc.wait()
            if rc != 0:
                err.seek(0)
                raise ExternalToolError(f"diamond makedb failed (exit {rc}) while reading the proteins from stdin.\n{err.read().strip()}")
        return db

    def cluster(self, fasta: str, out: str, identity: float, member_cover: float, memory: str = "") -> str:
        """``diamond cluster`` (DIAMOND 2.1+): every sequence assigned to one representative with at least ``identity``
        % approximate identity and ``member_cover`` % of the member covered. Output: representative TAB member."""
        cmd = [diamond_command(), "cluster", "-d", fasta, "-o", out, "--approx-id", str(identity),
               "--member-cover", str(member_cover), "--threads", str(self.threads), "--quiet"]
        if memory:
            cmd += ["-M", memory]
        _run(cmd)
        return out

    def blastp(self, query: str, db: str, out: str, query_cover: float, identity: float,
               ultra_sensitive: bool = False, columns: Optional[Sequence[str]] = None,
               dbsize: Optional[int] = None, on_step: Optional[Callable[[int, int, int], None]] = None) -> None:
        """``columns`` (e.g. ("qseqid", "sseqid")) trims the tabular output to what the caller parses:
        far smaller files and much faster parsing than the 12 default columns."""
        cmd = [diamond_command(), "blastp", "-q", query, "-d", db, "-o", out] + ([] if on_step else ["--quiet"]) + [
               "--threads", str(self.threads), "-k", str(self.max_targets) if self.max_targets < 10 ** 15 else "0", "-b", str(self.block_size)]
        if columns:
            cmd += ["--outfmt", "6", *columns]
        if dbsize:                                   # several shards: same effective database size => same E-values
            cmd += ["--dbsize", str(dbsize)]
        if ultra_sensitive:
            cmd.append("--ultra-sensitive")
        else:
            cmd += ["--query-cover", str(query_cover), "--id", str(identity)]
        if on_step:                                  # ``on_step(query_block, steps_done, steps_total)``: DIAMOND's own progress lines
            _run_progress(cmd, on_step)
        else:
            _run(cmd)
