"""NRPS/PKS domain search shared by pre-gator-gc (whole genome collection) and gator-gc (query proteins)."""
from __future__ import annotations

from typing import Dict, Set

from ..core.config import modular_domains_hmmdb
from .hmm_search import classify_modular, classify_modular_proteins


def modular_domain_hits(faa: str, evalue: float, threads: int, tmp_dir: str = "") -> Dict[str, Set[str]]:
    """protein id -> {NRPS-C, NRPS-A, PKS-KS, PKS-AT}, searched in-process with pyhmmer."""
    return classify_modular(faa, modular_domains_hmmdb(), evalue, threads)


def modular_protein_hits(proteins, total: int, residues: int, evalue: float, threads: int) -> Dict[str, Set[str]]:
    """Same as :func:`modular_domain_hits` for (id, sequence) pairs streamed from the .gatordb: no FASTA file is written."""
    return classify_modular_proteins(proteins, total, residues, modular_domains_hmmdb(), evalue, threads)
