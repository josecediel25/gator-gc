"""Constants, defaults and the run configuration (GatorConfig, with every output path)."""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import List, Optional, Tuple

# --------------------------------------------------------------------------- constants
NRPS = frozenset({"NRPS-C", "NRPS-A"})
PKS = frozenset({"PKS-KS", "PKS-AT"})

MODULE_TYPE = {
    "Condensation_LCL": "NRPS-C",
    "Condensation_DCL": "NRPS-C",
    "Condensation_Dual": "NRPS-C",
    "Condensation_Starter": "NRPS-C",
    "Cglyc": "NRPS-C",
    "AMP-binding": "NRPS-A",
    "A-OX": "NRPS-A",
    "Enediyne-KS": "PKS-KS",
    "Modular-KS": "PKS-KS",
    "Trans-AT-KS": "PKS-KS",
    "Hybrid-KS": "PKS-KS",
    "PKS_KS": "PKS-KS",
    "Iterative-KS": "PKS-KS",
    "PKS_AT": "PKS-AT",
}

COMPRESSION_SUFFIXES = (".gz", ".xz")      # GenBank files may be gzip/xz compressed; they are read on the fly
_PLAIN_EXTENSIONS = ("*.gbk", "*.gbff", "*.gb")
GENBANK_EXTENSIONS = _PLAIN_EXTENSIONS + tuple(e + c for e in _PLAIN_EXTENSIONS for c in COMPRESSION_SUFFIXES)
KB = 1000                 # kilobases -> bases
NEIGHBORHOOD_MAX = 1000   # above this many unique windows a run draws no neighborhood figures (gator-gc-neighborhoods --focal)
EDGE_THRESHOLD = 500      # CDS closer than this (bp) to a contig end are flagged "contig_edge"
WINDOW_EXT = ".gbff"      # extension carried by internal window names
FIELD_SEP = "|-|"         # separates fields inside protein ids / hit ids
GENOME_SEP = "|_|"        # separates locus tag from genome file name
from .. import __version__

VERSION = "v" + __version__          # single source of truth: gator_gc/__init__.py

DESCRIPTION = r"""

     -\ ---\--\ -------\ ----\ ---\--\ ---\ --\ ----\ ----\--------\ /--- 
   /--/ ---/--/ -------/ ----/ ---/--/ ---/ --/ ----/ ----/--------/ \----\ 
  ________   _____  __________________  __________         _________________  
 /  _____/  /  _  \ \__    ___/_____  \ \______   \       /  _____/\_   ___ \ 
/   \  ___ /  /_\  \  |    |   /   |   \ |       _/ _____    \  ___/    \  \/ 
\    \_\  \    |    \ |    |  /    |    \|    |   \/_____/    \_\  \     \_____
 \______  /____|__  / |____|  \_______  /|____|_  /       \______  /\_______  /
        \/        \/                  \/        \/               \/         \/ 
    -----\--\ -------\ ----\ ---\--\ ---\ --\ ------\ ----\---------\ /----
    \----/--/ -------/ ----/ ---/--/ ---/ --/ ------/ ----/---------/ \----/

GATOR-GC: Genomic Assessment Tool for Orthologous Regions and Gene Clusters
Developer: José Cediel-Becerra
Please contact José at jcedielbecerra@gmail.com if you have any issues
Version: """ + VERSION


def strip_ext(name: str) -> str:
    """'window_1--genomeA.gbff' -> 'window_1--genomeA' (only strips the .gbff window extension)."""
    return name[: -len(WINDOW_EXT)] if name.endswith(WINDOW_EXT) else os.path.splitext(name)[0]


def sanitize_genome_name(basename: str) -> str:
    """Genome id used inside protein names: '--' is reserved (window naming), so it becomes '_'."""
    return basename.replace("--", "_")


def strip_compression(name: str) -> str:
    """'GCF_1.gbff.gz' -> 'GCF_1.gbff' (so a genome has the same id, and the same outputs, compressed or not)."""
    return name[: -3] if name.lower().endswith(COMPRESSION_SUFFIXES) else name


def genome_id(path: str) -> str:
    """Genome id from a file path: base name, compression suffix removed, '--' replaced."""
    return sanitize_genome_name(strip_compression(os.path.basename(path)))


def modular_domains_hmmdb() -> str:
    """Path of the bundled NRPS/PKS HMM database."""
    from .. import flat  # lazy: only needed when the NRPS/PKS domain search runs

    return os.path.join(os.path.dirname(flat.__file__), "modular_domains.hmmdb")


# --------------------------------------------------------------------------- configuration
@dataclass
class GatorConfig:
    """All user-facing options plus every output path derived from ``output_dir``."""

    db_dir: str
    output_dir: str
    genomes: List[str] = field(default_factory=list)      # optional: only to relocate GenBank files moved since indexing
    genbanks: str = "none"                                 # window .gbff files (-wgbff): none | unique | all
    required_faa: List[str] = field(default_factory=list)    # protein FASTA files (-rq)
    optional_faa: List[str] = field(default_factory=list)    # protein FASTA files (-op)
    required_hmms: List[str] = field(default_factory=list)   # HMM files whose profiles are required
    optional_hmms: List[str] = field(default_factory=list)
    rule: Optional[str] = None                               # boolean window rule; default = AND of all required
    rule_optional: List[str] = field(default_factory=list)   # rule mode (-ro): optional queries, scored but not in the rule
    rule_optional_files: List[str] = field(default_factory=list)   # -ro FILE: every query in it is optional (unless in -rule)
    antismash_rules: str = ""                                # folder of the antiSMASH rules/profiles, set when -rule uses @rules
    absent_queries: List[str] = field(default_factory=list)  # set from the rule: names it only wants absent (not x), shown as such
    cds_clauses: List[str] = field(default_factory=list)     # set from the rule: its cds(...) parts, used to label genes
    restricted_queries: List[str] = field(default_factory=list)   # set from the rule: names that count only in a cds() / never
    hmm_evalue: float = 1e-5
    hmm_cutoff: str = "evalue"            # -hc: ga/tc/nc filter each profile by its own curated bit score
    dry_run: bool = False                                    # resolve queries, rule and roles, then stop before the genome search
    dedup_batch: int = 8                                     # focal windows per DIAMOND call (same results as 1)
    dedup_exact: bool = False                                # collapse windows with identical proteins before aligning
    diamond_cluster_above: int = 100_000                               # --scoring auto: families above this many windows of distinct protein content
    dedup_cutoff: float = 1.0                                # windows group when GFS >= this (both directions below 1.0)
    scoring: str = "auto"                                    # auto | exact (DIAMOND per window, 1.x) | families
    gfs_baseline: str = "v1"                                # v1 | subtract: Gator focal scores above the query-only score
    network_linkage: str = "average"                          # average | complete | single
    network_neighbors: int = 30                              # family scoring: best neighbours kept per window
    gfs_floor: float = -1.0                                  # family scoring: lowest pair score kept (-1: lowest network cutoff)
    stop_after: str = ""                                     # 'windows': finish after building the windows
    score_tables: bool = False                              # also write gator_scores/ and presence_absence/
    dedup_method: str = "iterative"                          # iterative | all-vs-all
    conservation_plot: str = "weighted"                      # figures colour genes by: weighted (all windows) | unique
    query_overlap: str = "warn"                              # warn | error | off  (pre-flight check of overlapping queries)
    threads: int = os.cpu_count() or 1
    ultra_sensitive: bool = False
    query_cover: float = 70
    identity: float = 35
    block_size: float = 2
    max_targets: int = int(1e50)
    evalue: float = 1e-4
    required_distance_kb: float = 86
    window_extension_kb: int = 10
    no_conservation_figs: bool = False
    no_neighborhood_figs: bool = False
    max_neighbors: int = 300                                 # windows drawn under the focal one in a neighborhood figure (0 = all)
    max_heatmap: int = 4000                                  # skip the clustered heatmap above this many unique windows
    no_network: bool = False                                 # skip the similarity network (gator_network/)
    network_cutoffs: Tuple[float, ...] = (0.3, 0.5, 0.7)     # family cutoffs (average GFS within a family)
    network_metadata: Optional[str] = None                   # table to annotate / colour the network (first column: genome or window)
    network_max_pairs: int = 50_000_000                        # pairs the network keeps in memory (see docs/network.md)
    verbose: bool = False
    keep_tmp: bool = False
    force: bool = False                                      # --resume: redo scores and figures even if the finished run is identical
    resume: bool = False                                     # checkpoint after the long stages and continue from them on re-run
    command_line: str = ""

    # ---- derived paths ----------------------------------------------------------------
    def _p(self, *parts: str) -> str:
        return os.path.join(self.output_dir, *parts)

    @property
    def log_file(self) -> str: return self._p("gator_gc.log")
    @property
    def params_file(self) -> str: return self._p("run_parameters.txt")
    @property
    def overlaps_file(self) -> str: return self._p("query_overlaps.tsv")
    @property
    def checkpoint_dir(self) -> str: return self._p("checkpoint")
    @property
    def tmp_dir(self) -> str: return self._p("tmp")
    @property
    def genbanks_dir(self) -> str: return self._p("windows_genbanks")
    @property
    def hits_tsv(self) -> str: return self._p("windows_genbanks", "gator_hits.tsv")

    @property
    def windows_tsv(self) -> str: return self._p("windows_genbanks", "windows.tsv")

    @property
    def settings_json(self) -> str: return self._p("gator_gc_settings.json")
    @property
    def pa_dir(self) -> str: return self._p("presence_absence")
    @property
    def scores_dir(self) -> str: return self._p("gator_scores")
    @property
    def concatenated_dir(self) -> str: return self._p("concatenated_scores")
    @property
    def concatenated_gfs(self) -> str: return self._p("concatenated_scores", "concatenated_gfs.csv")
    @property
    def neighbor_pairs(self) -> str: return self._p("concatenated_scores", "neighbor_pairs.npz")
    @property
    def query_baseline_tsv(self) -> str: return self._p("concatenated_scores", "query_baseline.tsv")

    @property
    def clustermap_html(self) -> str: return self._p("concatenated_scores", "clustermap_gfs.html")
    @property
    def conservation_plots_dir(self) -> str: return self._p("gator_conservation_plots")
    @property
    def conservation_tables_dir(self) -> str: return self._p("gator_conservation_tables")
    @property
    def neighborhood_plots_dir(self) -> str: return self._p("gator_neighborhoods_plots")
    @property
    def network_dir(self) -> str: return self._p("gator_network")
    @property
    def dedup_dir(self) -> str: return self._p("deduplication_data")
    @property
    def dedup_gfs(self) -> str:
        """Every focal score, duplicates included: the source of concatenated_gfs.csv. Kept in deduplication_data/ with
        --score-tables; otherwise an intermediate (checkpoint/ with --resume, so a resumed run can rebuild the scores;
        tmp/ without)."""
        if self.score_tables:
            return self._p("deduplication_data", "deduplication_gfs.csv")
        return os.path.join(self.checkpoint_dir if self.resume else self.tmp_dir, "deduplication_gfs.csv")
    @property
    def unq_comp_tsv(self) -> str: return self._p("deduplication_data", "unq_comp.tsv")
