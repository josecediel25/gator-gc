"""File-system helpers: output dir, genome discovery, and an indexed protein FASTA database."""
from __future__ import annotations

import glob
import hashlib
import logging
import os
from typing import Dict, Iterable, List, Optional, Set, Tuple

from ..core.config import GENBANK_EXTENSIONS, strip_ext
from ..core.exceptions import GatorError

log = logging.getLogger(__name__)


def create_directory(path: str, exist_ok: bool = False) -> None:
    if not path:
        raise ValueError("Directory name cannot be empty")
    if "--" in path or any(c in path for c in '<>:"\\|?*'):
        raise ValueError(f"Invalid directory name: {path}")
    if os.path.exists(path):
        if exist_ok:
            return
        raise FileExistsError(f"Directory already exists: {path}")
    os.mkdir(path)
    log.debug("Created directory %s", path)


def list_genomes(patterns: Iterable[str]) -> List[str]:
    """Expand directories / wildcards into a de-duplicated list of GenBank files."""
    found: List[str] = []
    for pattern in patterns:
        if os.path.isdir(pattern):                       # plain directory, no trailing slash needed
            dir_part, wildcard = pattern, ""
        else:
            dir_part, wildcard = os.path.split(pattern)
            dir_part = dir_part or "."
        dirs = glob.glob(dir_part)
        if not dirs:
            log.warning("No directories found matching: %s", dir_part)
        for d in dirs:
            globs = [wildcard] if wildcard else GENBANK_EXTENSIONS
            matched = [f for g in globs for f in glob.glob(os.path.join(d, g))]
            if not matched:
                log.warning("No genome files found in %s (patterns: %s)", d, globs)
            found.extend(matched)
    genomes = list(dict.fromkeys(sorted(found)))
    log.info("Total genome files found: %d", len(genomes))
    return genomes


def find_databases(db_dir: str) -> Tuple[str, str]:
    """Return (diamond .dmnd, .gatordb SQLite index) from a pre-gator-gc output directory."""
    if not os.path.isdir(db_dir):
        raise GatorError(f"Database directory does not exist: {db_dir}")
    out = []
    for ext in ("*.dmnd", "*.gatordb"):
        files = sorted(glob.glob(os.path.join(db_dir, ext)))
        if ext == "*.dmnd":                      # delta shards (pre-gator-gc --update) are listed in the .gatordb, not picked here
            files = [f for f in files if ".delta" not in os.path.basename(f)]
        if not files:
            if ext == "*.gatordb" and glob.glob(os.path.join(db_dir, "*.domtblout")):
                raise GatorError(f"{db_dir} was built by an older pre-gator-gc (.domtblout). "
                                 "Rebuild it with the current pre-gator-gc to get the .gatordb index.")
            raise GatorError(f"No '{ext}' file found in {db_dir}")
        if len(files) > 1:
            log.warning("Several %s files in %s; using %s", ext, db_dir, files[0])
        out.append(files[0])
    log.debug("Databases: %s", out)
    return out[0], out[1]


def remove_files(paths: Iterable[Optional[str]]) -> None:
    for p in paths:
        if p and os.path.exists(p):
            try:
                os.remove(p)
            except OSError as e:
                log.warning("Could not remove %s: %s", p, e)


# ------------------------------------------------------------------ indexed protein database
class FastaDB:
    """Protein FASTA whose records are grouped by window, plus a byte-offset index.

    Records look like ``>1|20431`` (window number | cds id). Because every window is written as
    one contiguous block, extracting a window or dropping windows is a seek+copy instead of
    re-parsing the whole file on every deduplication round (the old ``get_faa``/``subset_dbfaa``).
    """

    def __init__(self, path: str, index: Dict[str, Tuple[int, int]]) -> None:
        self.path = path
        self.index = index                        # window (no ext) -> (offset, length)

    def __contains__(self, window: str) -> bool:
        return window in self.index

    def extract_window(self, window: str, dest_dir: str) -> Optional[str]:
        entry = self.index.get(window)
        if entry is None:
            return None
        offset, length = entry
        dest = os.path.join(dest_dir, f"{window}.faa")
        with open(self.path, "rb") as src, open(dest, "wb") as out:
            src.seek(offset)
            out.write(src.read(length))
        return dest

    def extract_windows(self, windows: List[str], dest: str) -> List[str]:
        """Concatenate the blocks of several windows into one query FASTA. Returns the windows that were found."""
        found: List[str] = []
        with open(self.path, "rb") as src, open(dest, "wb") as out:
            for window in windows:
                entry = self.index.get(window)
                if entry is None:
                    continue
                src.seek(entry[0])
                out.write(src.read(entry[1]))
                found.append(window)
        return found

    def fingerprints(self) -> Dict[str, str]:
        """window -> digest of its sorted protein sequences. Equal digests = same protein content (order, ids and
        non-coding sequence are ignored), so such windows are guaranteed to be GFS == 1.0 against each other."""
        cached = getattr(self, "_prints", None)
        if cached is not None:
            return cached
        out: Dict[str, str] = {}
        with open(self.path, "rb") as fh:
            for window, (offset, length) in sorted(self.index.items(), key=lambda kv: kv[1][0]):
                fh.seek(offset)
                seqs = sorted(fh.read(length).split(b"\n")[1::2])          # records are '>header\nsequence\n'
                out[window] = hashlib.blake2b(b"\n".join(seqs), digest_size=16).hexdigest()
        self._prints = out
        return out

    def __getstate__(self):
        return {k: v for k, v in self.__dict__.items() if k != "_prints"}

    def subset(self, exclude: Set[str], out_path: str) -> "FastaDB":
        """Copy every window except those in ``exclude`` into a new database."""
        new_index: Dict[str, Tuple[int, int]] = {}
        pos = 0
        with open(self.path, "rb") as src, open(out_path, "wb") as out:
            for window, (offset, length) in sorted(self.index.items(), key=lambda kv: kv[1][0]):
                if window in exclude:
                    continue
                src.seek(offset)
                out.write(src.read(length))
                new_index[window] = (pos, length)
                pos += length
        return FastaDB(out_path, new_index)


class FastaDBWriter:
    """Streams proteins window by window and builds the index while writing."""

    def __init__(self, path: str) -> None:
        self.path = path
        self._fh = open(path, "wb")
        self._offset = 0
        self._current: Optional[str] = None
        self._start = 0
        self.index: Dict[str, Tuple[int, int]] = {}
        self.residues = 0                         # amino acids written: the DIAMOND --dbsize of all window proteins

    def write(self, window_name: str, header: str, seq: str) -> None:
        key = strip_ext(window_name)
        if key != self._current:
            self._close_block()
            if key in self.index:
                raise GatorError(f"Window {key} written in non-contiguous blocks")
            self._current, self._start = key, self._offset
        data = f">{header}\n{seq}\n".encode()
        self.residues += len(seq)
        self._fh.write(data)
        self._offset += len(data)

    def _close_block(self) -> None:
        if self._current is not None:
            self.index[self._current] = (self._start, self._offset - self._start)
            self._current = None

    def close(self) -> FastaDB:
        self._close_block()
        self._fh.close()
        return FastaDB(self.path, self.index)

    def __enter__(self) -> "FastaDBWriter":
        return self

    def __exit__(self, *exc) -> None:
        if not self._fh.closed:
            self._fh.close()
