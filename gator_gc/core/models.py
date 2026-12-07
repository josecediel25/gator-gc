"""Plain data containers shared across the pipeline (no I/O, no heavy logic)."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, NamedTuple, Optional, Union

import numpy as np

from .config import FIELD_SEP, strip_ext


@dataclass
class Hit:
    """One query protein hitting one genome CDS (a row of gator_hits.tsv)."""

    query_protein: str
    query_type: str            # 'req' | 'opt'
    is_nrps: bool
    is_pks: bool
    start_position: int
    end_position: int
    locus: str                 # '<locus_tag>|_|<genome file>'
    genome_contig_id: str      # '<genome file>|-|<contig id>'
    identity_pct: Optional[float] = None     # protein hits: % identity of the best alignment (HMM / NRPS-PKS hits: NA)
    query_cover_pct: Optional[float] = None  # protein hits: % of the query covered; HMM hits: % of the profile covered
    evalue: Optional[float] = None           # DIAMOND E-value (protein) or full-sequence E-value (HMM); NRPS/PKS hits: NA
    window: Union[int, float, str] = float("inf")

    @property
    def genome_file(self) -> str:
        return self.genome_contig_id.split(FIELD_SEP)[0]

    @property
    def contig(self) -> str:
        return self.genome_contig_id.split(FIELD_SEP)[1]


class CDSMeta(NamedTuple):
    """Everything the plots and the homology step need to know about one CDS."""

    start: int
    end: int
    strand: Optional[int]
    locus: str
    product: str
    gator_query: Optional[str]
    gator_nrps: bool
    gator_pks: bool
    gator_hit: Optional[str]
    contig_edge: bool
    cds_id: int = 0            # integer id in the .gatordb (used to build compact all-vs-all headers)


@dataclass
class WindowInfo:
    name: str                  # 'window_3--genomeA.gbff'
    record_length: int
    cds: List[CDSMeta]
    track_name: str = field(init=False)
    loci: List[str] = field(init=False)
    locus_index: Dict[str, int] = field(init=False)
    by_locus: Dict[str, CDSMeta] = field(init=False)
    number: int = field(init=False)
    id_to_locus: Dict[int, str] = field(init=False)

    def __post_init__(self) -> None:
        self.number = int(self.name.split("--", 1)[0].rsplit("_", 1)[1])      # 'window_12--g.gbff' -> 12
        self.id_to_locus = {c.cds_id: c.locus for c in self.cds}
        self.track_name = strip_ext(self.name)
        self.by_locus = {c.locus: c for c in self.cds}
        self.loci = list(self.by_locus)                      # unique, in genome order
        self.locus_index = {l: i for i, l in enumerate(self.loci)}


@dataclass
class WindowSet:
    """All gator windows of a run (replaces map_pa / map_ge / map_dmnd / map_lo_wn / map_win_size)."""

    info: Dict[str, WindowInfo] = field(default_factory=dict)
    locus_to_window: Dict[str, int] = field(default_factory=dict)
    where: Dict[str, tuple] = field(default_factory=dict)     # window -> (genome id, contig, start on the contig)

    def __len__(self) -> int:
        return len(self.info)


@dataclass
class PresenceAbsence:
    """Presence/absence of one focal window's loci across every window (rows=loci, cols=windows)."""

    focal: str
    loci: List[str]
    matrix: np.ndarray


class Homology(NamedTuple):
    """One all-vs-all alignment, trimmed to what the neighborhood figures use."""

    query_window: str
    hit_window: str
    locus_query: str
    query_nrps: bool
    query_pks: bool
    query_start: int
    query_end: int
    query_strand: Optional[int]
    query_aa_start: int
    query_aa_end: int
    hit_start: int
    hit_end: int
    hit_strand: Optional[int]
    hit_aa_start: int
    hit_aa_end: int
    record_length_query: int
    record_length_hit: int
    bit_score: float
    identity: Optional[float] = None       # % identity of the alignment (shown in the HTML link tooltip)
