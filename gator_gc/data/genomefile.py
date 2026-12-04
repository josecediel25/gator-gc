"""Reads GenBank files that are plain, gzip or xz compressed, streamed (never decompressed to disk).

Byte offsets in the index refer to the uncompressed stream. Seeking forward re-reads the stream, so visit records in offset
order. ``pip install isal`` makes gzip faster."""
from __future__ import annotations

import gzip
import lzma
import os
from typing import BinaryIO

from ..core.config import COMPRESSION_SUFFIXES  # noqa: F401  (re-exported for callers)

try:  # optional accelerated gzip
    from isal import igzip as _igzip

    _gzip_open = _igzip.open
except Exception:  # noqa: BLE001 - not installed / incompatible
    _gzip_open = gzip.open


def open_binary(path: str) -> BinaryIO:
    """Open a (possibly compressed) file for binary reading, chosen by its suffix."""
    lower = path.lower()
    if lower.endswith(".gz"):
        return _gzip_open(path, "rb")
    if lower.endswith(".xz"):
        return lzma.open(path, "rb")
    return open(path, "rb")


class RecordReader:
    """Reads ``nbytes`` of the uncompressed stream at ``offset``. Keep one open per genome and ask in ascending
    offset order: for .gz/.xz that is a single sequential pass over the file."""

    def __init__(self, path: str) -> None:
        self.path = path
        self._fh = open_binary(path)

    def read(self, offset: int, nbytes: int) -> str:
        self._fh.seek(offset)
        return self._fh.read(nbytes).decode("utf-8", errors="replace")

    def close(self) -> None:
        self._fh.close()

    def __enter__(self) -> "RecordReader":
        return self

    def __exit__(self, *exc) -> None:
        self.close()


def is_compressed(path: str) -> bool:
    return os.path.basename(path).lower().endswith(COMPRESSION_SUFFIXES)
