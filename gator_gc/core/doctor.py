"""Installation check (``gator-gc --doctor``) and DIAMOND discovery.

Everything GATOR-GC needs installs with ``pip install gator-gc`` except DIAMOND, which is a separate C++ program. It is looked
up in this order: the ``GATOR_GC_DIAMOND`` environment variable (path to the executable), then ``diamond`` on ``PATH``.
"""
from __future__ import annotations

import argparse
import os
import platform
import re
import shutil
import subprocess
import sys
from importlib import metadata
from typing import List, Optional, Tuple

from .. import __version__

ENV_DIAMOND = "GATOR_GC_DIAMOND"

# (distribution name, minimum version as a tuple, needed for)
REQUIRED = [("numpy", (1, 24), "scoring"), ("pandas", (2, 0), "heatmap table"), ("scipy", (1, 10), "heatmap clustering"),
            ("matplotlib", (3, 8), "figures"), ("biopython", (1, 81), "GenBank parsing"),
            ("pygenomeviz", (1, 0), "gene-cluster figures"), ("pyhmmer", (0, 10), "HMM searches")]
OPTIONAL = [("isal", "faster .gz genomes: pip install 'gator-gc[fast-gzip]'")]

DIAMOND_HELP = (
    "DIAMOND is not installed (or not on PATH). Install it with ONE of:\n"
    "  conda install -c bioconda -c conda-forge diamond          (any conda/mamba environment)\n"
    "  apt install diamond-aligner                                (Debian/Ubuntu)\n"
    "  download the binary from https://github.com/bbuchfink/diamond/releases and put it on PATH\n"
    f"If it lives somewhere else, point GATOR-GC to it:  export {ENV_DIAMOND}=/path/to/diamond")


def find_diamond() -> Optional[str]:
    """Path of the DIAMOND executable, or None."""
    custom = os.environ.get(ENV_DIAMOND)
    if custom:
        return custom if os.path.isfile(custom) and os.access(custom, os.X_OK) else None
    return shutil.which("diamond")


def diamond_command() -> str:
    """What to run: the resolved path when found, else plain ``diamond`` (the caller reports a clear error)."""
    return find_diamond() or "diamond"


def diamond_version(exe: Optional[str] = None) -> Optional[str]:
    exe = exe or find_diamond()
    if not exe:
        return None
    try:
        res = subprocess.run([exe, "version"], capture_output=True, text=True, timeout=15)
    except (OSError, subprocess.SubprocessError):
        return None
    text = (res.stdout or res.stderr).strip()
    return text.replace("diamond version", "").strip() or None


def _parse(version: str) -> Tuple[int, ...]:
    parts: List[int] = []
    for piece in version.replace("-", ".").split("."):
        m = re.match(r"\d+", piece)                  # "0rc1" -> 0: pre-release tags are ignored
        if not m:
            break
        parts.append(int(m.group()))
    return tuple(parts)


def doctor_report() -> Tuple[str, bool]:
    """(text, everything required is present)."""
    ok, lines = True, [f"GATOR-GC {__version__}", f"Python  {platform.python_version()} ({sys.executable})",
                       f"System  {platform.platform()}", ""]
    if sys.version_info < (3, 10):
        ok = False
        lines.append("[FAIL] Python >= 3.10 is required")
    for dist, minimum, why in REQUIRED:
        try:
            got = metadata.version(dist)
        except metadata.PackageNotFoundError:
            ok = False
            lines.append(f"[FAIL] {dist:<12} not installed (needed for {why}): pip install gator-gc")
            continue
        if _parse(got) and _parse(got) < minimum:
            ok = False
            lines.append(f"[FAIL] {dist:<12} {got} is older than {'.'.join(map(str, minimum))} (needed for {why})")
        else:
            lines.append(f"[ ok ] {dist:<12} {got}")
    exe = find_diamond()
    if exe:
        lines.append(f"[ ok ] {'diamond':<12} {diamond_version(exe) or 'version unknown'}  ({exe})")
    else:
        ok = False
        lines.append("[FAIL] diamond      not found")
        lines += ["       " + ln for ln in DIAMOND_HELP.splitlines()]
    for dist, why in OPTIONAL:
        try:
            lines.append(f"[ ok ] {dist:<12} {metadata.version(dist)} (optional)")
        except metadata.PackageNotFoundError:
            lines.append(f"[ -- ] {dist:<12} not installed (optional: {why})")
    try:
        from .config import modular_domains_hmmdb

        hmmdb = modular_domains_hmmdb()
        lines.append(f"[ ok ] bundled NRPS/PKS HMMs  {hmmdb}" if os.path.isfile(hmmdb)
                     else f"[FAIL] bundled NRPS/PKS HMM file missing: {hmmdb}")
        ok = ok and os.path.isfile(hmmdb)
    except Exception as e:                                   # noqa: BLE001 - a diagnostic must never crash
        ok = False
        lines.append(f"[FAIL] could not locate the bundled HMMs: {e}")
    asm = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "flat", "antismash")
    if os.path.isfile(os.path.join(asm, "VERSION")):
        lines.append(f"[ ok ] antiSMASH rules        {open(os.path.join(asm, 'VERSION')).read().strip()} ({asm})")
    else:
        lines.append(f"[ -- ] antiSMASH rules        not bundled (only -rule @name needs them): {asm}")
    lines += ["", "Everything needed is installed." if ok else "Something is missing: fix the [FAIL] lines above, then run --doctor again."]
    return "\n".join(lines), ok


class DoctorAction(argparse.Action):
    """``--doctor``: print the installation report and exit (0 = fine, 1 = something is missing)."""

    def __call__(self, parser, namespace, values, option_string=None):
        text, ok = doctor_report()
        print(text)
        parser.exit(0 if ok else 1)
