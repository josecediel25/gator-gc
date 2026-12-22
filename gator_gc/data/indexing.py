"""One pass over a GenBank file: contigs, CDS rows and translations (pre-gator-gc worker processes)."""
from __future__ import annotations

import io
import os
from dataclasses import dataclass, field
from typing import Iterator, List, Optional, Tuple

from ..core.exceptions import GatorError
from .gatordb import fingerprint
from .genomefile import open_binary


@dataclass
class ContigIndex:
    name: str
    length: int
    byte_offset: int
    nbytes: int
    cds: List[tuple] = field(default_factory=list)   # (start, end, strand, locus_tag, product, translation)
    fps: Optional[list] = None                       # fingerprint of each translation (None without one), made by the worker


@dataclass
class IndexedGenome:
    name: str
    path: str
    size: int
    contigs: List[ContigIndex] = field(default_factory=list)
    error: Optional[str] = None


def iter_genbank_records(path: str) -> Iterator[Tuple[int, int, str]]:
    """Yield (byte offset, byte length, text) of each ``LOCUS ... //`` record without parsing it."""
    with open_binary(path) as fh:                  # plain, .gz or .xz; offsets are in the uncompressed stream
        offset, start, buf = 0, None, []
        for line in fh:
            if start is None:
                if line.startswith(b"LOCUS"):
                    start, buf = offset, [line]
            else:
                buf.append(line)
                if line.startswith(b"//"):
                    yield start, offset + len(line) - start, b"".join(buf).decode("utf-8", errors="replace")
                    start, buf = None, []
            offset += len(line)
        if start is not None:                      # a cut-off file must not silently lose its last contig
            raise GatorError(f"the file ends inside the record starting at byte {start} (no closing '//'): "
                             "truncated or incomplete download?")


def cds_locus(feat) -> Optional[str]:
    """locus_tag, else protein_id (same precedence as always); None if the CDS has neither."""
    for key in ("locus_tag", "protein_id"):
        values = feat.qualifiers.get(key)
        if values:
            return values[0]
    return None


def translate_cds(feat, rec, skip_compound: bool = False) -> Optional[str]:
    """Protein of a CDS: its /translation, else translated in its /codon_start frame with its /transl_table."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation

    compound = isinstance(feat.location, CompoundLocation)
    if compound and skip_compound:
        return None
    existing = feat.qualifiers.get("translation")
    if existing and existing[0]:
        return existing[0]
    if compound:
        return None
    try:
        frame = int((feat.qualifiers.get("codon_start") or ["1"])[0]) - 1
        table = int((feat.qualifiers.get("transl_table") or ["1"])[0])
        nt = str(feat.extract(rec.seq))[frame if 0 <= frame <= 2 else 0:]
        nt += "N" * (-len(nt) % 3)
        return str(Seq(nt).translate(table=table, to_stop=True)) or None
    except Exception:  # noqa: BLE001 - undefined sequence, bad coordinates, ...
        return None


def _biopython_record(text: str, skip_compound: bool):
    from Bio import SeqIO

    rec = SeqIO.read(io.StringIO(text), "genbank")
    cds = []
    for feat in rec.features:
        if feat.type != "CDS":
            continue
        tag = cds_locus(feat)
        if tag:
            product = (feat.qualifiers.get("product") or [None])[0]
            cds.append((int(feat.location.start), int(feat.location.end), feat.location.strand,
                        tag, product, translate_cds(feat, rec, skip_compound)))
    return rec.id, len(rec), cds


def index_genome(task: tuple) -> IndexedGenome:
    """Worker: (path, genome id, skip_compound) -> IndexedGenome, parsed with Biopython. Never raises; errors are returned."""
    path, name, skip_compound = task[:3]
    try:
        out = IndexedGenome(name, os.path.abspath(path), os.stat(path).st_size)
        seen = set()
        for offset, nbytes, text in iter_genbank_records(path):
            rec_id, length, cds = _biopython_record(text, skip_compound)
            if rec_id in seen:
                raise GatorError(f"contig identifiers must be unique within a file; '{rec_id}' appears twice")
            seen.add(rec_id)
            out.contigs.append(ContigIndex(rec_id, length, offset, nbytes, cds, [fingerprint(r[5]) if r[5] else None for r in cds]))
        return out
    except Exception as e:  # noqa: BLE001
        return IndexedGenome(name, path, 0, error=f"{type(e).__name__}: {e}")
