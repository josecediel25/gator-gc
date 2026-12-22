"""run_parameters.txt: everything that defines a run, then what came out of it. Best effort: failures are
only logged."""
from __future__ import annotations

import datetime
import logging
import os
import platform
from importlib import metadata
from typing import Callable, Dict, List, Optional

from ..core.config import VERSION
from ..search.hmm_search import file_digest

log = logging.getLogger(__name__)
_W = 24                                   # key column width


def safe_write(path: str, make_text: Callable[[], str], mode: str = "w") -> None:
    try:
        text = make_text()
        with open(path, mode, encoding="utf-8") as fh:
            fh.write(text)
    except Exception as e:  # noqa: BLE001 - reports are best effort
        log.warning("Could not write %s: %s", path, e)


def _kv(lines: List[str], key: str, value) -> None:
    lines.append(f"  {key:<{_W}}: {value}")


def _section(lines: List[str], title: str) -> None:
    lines += ["", title.upper(), "-" * len(title)]


def _now() -> str:
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _sha(path: str) -> str:
    try:
        return f"sha256 {file_digest(path)[:16]}"
    except OSError:
        return "sha256 unreadable"


def _size(path: str) -> str:
    try:
        n = float(os.path.getsize(path))
    except OSError:
        return "missing"
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024
    return ""


def _versions() -> Dict[str, str]:
    out = {"gator-gc": VERSION.lstrip("v"), "python": platform.python_version(), "platform": platform.platform()}
    try:
        from ..core.doctor import diamond_version

        out["diamond"] = diamond_version() or "not found"
    except Exception:  # noqa: BLE001
        out["diamond"] = "not found"
    for pkg in ("pyhmmer", "biopython", "numpy", "pandas", "scipy", "matplotlib", "pygenomeviz"):
        try:
            out[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            out[pkg] = "not installed"
    return out


def _header(lines: List[str], title: str, command: str) -> None:
    lines += [title, "=" * len(title)]
    _kv(lines, "Started", _now())
    _kv(lines, "Command", command or "(not recorded)")
    _kv(lines, "Working directory", os.getcwd())
    v = _versions()
    _kv(lines, "Versions", " | ".join(f"{k} {val}" for k, val in v.items() if k != "platform"))
    _kv(lines, "Platform", v["platform"])


# ===================================================================== gator-gc
def gator_parameters_text(p, partial: bool = False) -> str:
    cfg, q = p.cfg, p.queries
    lines: List[str] = []
    _header(lines, "GATOR-GC run parameters", cfg.command_line)
    _kv(lines, "Output directory", os.path.abspath(cfg.output_dir))
    if partial:
        lines.append("\n  (the window rule and queries are added once the queries are loaded, within seconds of the start;"
                     "\n   if this is all there is, the run stopped before that: see gator_gc.log)")
        return "\n".join(lines) + "\n"

    _section(lines, "Window definition")
    _kv(lines, "Rule as given", cfg.rule or "(none: every required protein/HMM, AND)")
    if cfg.rule_optional:
        _kv(lines, "Optional queries (-ro)", ", ".join(cfg.rule_optional))
    if getattr(cfg, "rule_optional_files", None):
        _kv(lines, "Optional query files (-ro, every query)", ", ".join(cfg.rule_optional_files))
    _kv(lines, "Rule (normalized)", p.rule.pretty(width=88, indent=" " * (_W + 6)))
    _kv(lines, "Rule precedence", "not > and > xor > or")
    subs = p.rule.subrules if p.rule is not None else {}
    if subs:
        asm = p.antismash
        _kv(lines, "antiSMASH rules", f"antiSMASH {asm.version} ({asm.dir})")
        for name, sub in subs.items():
            from ..search.rules import Rule
            _kv(lines, f"  @{name}", f"{asm.get(name).strictness}, within {sub[2] / 1000:g} kb (CUTOFF): "
                + Rule(sub[3]).pretty(width=88, indent=" " * (_W + 6)))
    _kv(lines, "Max distance (-rd)", f"{cfg.required_distance_kb:g} kb between rule-feature hits"
        + (" (default: the largest @rule CUTOFF)" if subs and "-rd" not in (cfg.command_line or "").split() else ""))
    _kv(lines, "Window extension (-we)", f"{cfg.window_extension_kb:g} kb on each side")
    terms = sorted(p.rule.terms) if p.rule else []
    for name in terms:
        searched = not cfg.dry_run and not getattr(p, "before_search", False)
        _kv(lines, "  term hits", f"{name}: " + ("not searched (dry run)" if cfg.dry_run
                                                    else f"{len(q.proteins[name].hits)} database proteins" if searched
                                                    else "genome search running (filled in when it ends)"))

    _section(lines, "Query features")
    for label, paths in (("Required protein files (-rq)", cfg.required_faa), ("Optional protein files (-op)", cfg.optional_faa)):
        for path in paths:
            _kv(lines, label, f"{os.path.abspath(path)}  ({_sha(path)})")
    lines.append("")
    searched = not cfg.dry_run and not getattr(p, "before_search", False)
    lines.append(f"  {'name':<28}{'source':<22}{'kind':<9}{'given':<7}{'in rule':<9}{'length':<8}{'modular':<9}{'db hits'}")
    for name, f in q.proteins.items():
        modular = "hybrid" if f.is_nrps and f.is_pks else "NRPS" if f.is_nrps else "PKS" if f.is_pks else "-"
        length = str(len(f.seq)) if f.kind == "protein" else "-"
        lines.append(f"  {name[:27]:<28}{f.source[:21]:<22}{f.kind:<9}{f.given_type:<7}{'yes' if name in terms else 'no':<9}"
                     f"{length:<8}{modular:<9}{len(f.hits) if searched else '-'}")

    _section(lines, "Query overlap check")
    _kv(lines, "Mode (-qo)", cfg.query_overlap)
    overlaps = getattr(p, "overlaps", [])
    if cfg.query_overlap != "off":
        _kv(lines, "Overlapping pairs", len(overlaps) if overlaps else "none found")
        for o in overlaps[:25]:
            lines.append(f"    {o.describe()}")
        if len(overlaps) > 25:
            lines.append(f"    ... {len(overlaps) - 25} more in {os.path.basename(cfg.overlaps_file)}")
        if overlaps:
            _kv(lines, "Details", cfg.overlaps_file)

    lib = p.library
    if cfg.required_hmms or cfg.optional_hmms:
        _section(lines, "Custom HMMs")
        for label, files in (("Required HMM files (-rq)", cfg.required_hmms), ("Optional HMM files (-op)", cfg.optional_hmms)):
            for f in files:
                _kv(lines, label, f"{os.path.abspath(f)}  ({_sha(f)})")
        cut = getattr(cfg, "hmm_cutoff", "evalue")
        _kv(lines, "HMM hits decided by (-hc)", f"{cut} cutoff of each profile" if cut != "evalue" else "the E-value below")
        _kv(lines, "Domain E-value (-he)", f"{cfg.hmm_evalue:g}")
        _kv(lines, "Sequences searched", "all proteins of the genome database (streamed from the .gatordb)")
        _kv(lines, "Hit cache", os.path.join(cfg.db_dir, "hmm_cache"))
        if lib is not None:
            acc = getattr(lib, "accession", {})
            for name, src in lib.source.items():
                _kv(lines, "  profile", f"{name}  accession {acc.get(name) or '-'}  ({os.path.basename(src)})")

    _section(lines, "Protein search (DIAMOND) and modular domains")
    _kv(lines, "Query cover (-qc)", f"{cfg.query_cover:g} %")
    _kv(lines, "Identity (-idt)", f"{cfg.identity:g} %")
    _kv(lines, "Ultra sensitive (-us)", cfg.ultra_sensitive)
    _kv(lines, "Block size (-bs)", cfg.block_size)
    _kv(lines, "Max targets (-k)", "unlimited" if cfg.max_targets >= 10 ** 18 else cfg.max_targets)
    _kv(lines, "NRPS/PKS E-value (-e)", f"{cfg.evalue:g}")
    _kv(lines, "Threads (-t)", cfg.threads)

    _section(lines, "Deduplication")
    _kv(lines, "Method (--dedup-method)", cfg.dedup_method)
    _kv(lines, "Focal windows per DIAMOND call", cfg.dedup_batch if cfg.dedup_method == "iterative" else "n/a (single run)")
    _kv(lines, "Scoring (--scoring)", cfg.scoring + (f", protein families above {cfg.diamond_cluster_above:,} windows of distinct protein content"
                                                      if cfg.scoring == "auto" and cfg.diamond_cluster_above else ""))
    _kv(lines, "Network", "skipped (--no-network)" if cfg.no_network else
        f"cutoffs {' '.join(f'{c:g}' for c in cfg.network_cutoffs)}, {cfg.network_linkage} linkage"
        )
    _kv(lines, "Gator focal score (--gfs-baseline)", "v1 (as GATOR-GC 1.x)" if cfg.gfs_baseline != "subtract" else
        "subtract: above each focal window's query-only score, for deduplication, tables, figures and network")
    _kv(lines, "Grouping cutoff (--dedup-cutoff)", f"{cfg.dedup_cutoff:g}" + (" (both directions)" if cfg.dedup_cutoff < 1 else ""))
    if cfg.stop_after:
        _kv(lines, "Stop after (--stop-after)", f"{cfg.stop_after}: no deduplication, scores, figures or network")

    _section(lines, "Database")
    _kv(lines, "Directory (-d)", os.path.abspath(cfg.db_dir))
    _kv(lines, "DIAMOND database", f"{p.dmnd_db}  ({_size(p.dmnd_db)})")
    if p.db is not None and p.db.shards():
        _kv(lines, "Delta DIAMOND databases", ", ".join(p.db.shards()))
    if p.db is not None:
        _kv(lines, "Genome index", f"{p.db.path}  ({_size(p.db.path)})")
        for k, v in p.db.meta().items():
            _kv(lines, f"  {k}", v)
    if cfg.genomes:
        _kv(lines, "Genome paths override (-g)", " ".join(cfg.genomes))

    _section(lines, "Output options")
    _kv(lines, "Conservation figures", "off (-nc)" if cfg.no_conservation_figs else "on")
    _kv(lines, "Conservation counted",
        "required/optional genes by query/HMM hit; neighbour genes by DIAMOND (-idt/-qc). Focal scores: DIAMOND for all")
    _kv(lines, "Conservation shown in figures (-cp)",
        "share of all windows (weighted)" if cfg.conservation_plot == "weighted" else "share of unique windows")
    _kv(lines, "Neighborhood figures", "off (-nn)" if cfg.no_neighborhood_figs else "on")
    _kv(lines, "Neighbors per neighborhood figure (--max-neighbors)", cfg.max_neighbors or "all")
    _kv(lines, "Clustered heatmap limit (--max-heatmap)", f"{cfg.max_heatmap} unique windows" if cfg.max_heatmap else "none")
    _kv(lines, "Window GenBank files", {"none": "none (add later: gator-gc-genbanks <results> unique|all)",
                                         "unique": "unique windows (-wgbff unique)", "all": "every window (-wgbff all)"}
        .get(cfg.genbanks, cfg.genbanks))
    _kv(lines, "Resume checkpoints (--resume)", "on" if cfg.resume else "off")
    _kv(lines, "Keep tmp (--keep-tmp)", cfg.keep_tmp)
    _kv(lines, "Verbose console (-v)", cfg.verbose)
    return "\n".join(lines) + "\n"


def gator_results_text(p, status: str) -> str:
    lines: List[str] = []
    _section(lines, "Results")
    _kv(lines, "Finished", _now())
    _kv(lines, "Status", status)
    if p.final_windows:
        _kv(lines, "Windows found", len(p.final_windows))
        _kv(lines, "Genomes with windows", len({w[0].genome_contig_id.split('|-|')[0] for w in p.final_windows}))
    if getattr(p, "n_distinct", None) is not None:
        _kv(lines, "Windows with distinct protein content", p.n_distinct)
    if getattr(p, "scoring_mode", None):
        _kv(lines, "Scoring used", "protein families (docs/scaling.md)" if p.scoring_mode == "families" else "exact (DIAMOND per window, as 1.x)")
    if getattr(p, "table_estimate", None) is not None:
        _kv(lines, "Score table estimate", p.table_estimate.text())
    if p.dedup is not None:
        _kv(lines, "Unique windows", len(p.dedup.unique_windows))
    _kv(lines, "Process log", p.cfg.log_file)
    return "\n".join(lines) + "\n"


# ===================================================================== pre-gator-gc
def pre_parameters_text(pipe, files: Optional[List[str]] = None) -> str:
    cfg = pipe.cfg
    lines: List[str] = []
    _header(lines, "PRE-GATOR-GC run parameters", cfg.command_line)
    _kv(lines, "Output directory", os.path.abspath(cfg.output_dir))
    _kv(lines, "Mode", "update (--update)" if cfg.update else ("merge delta shards (--merge-shards)" if cfg.merge_shards else "build"))
    _section(lines, "Input")
    _kv(lines, "Genome locations (-g)", " ".join(cfg.genomes))
    _kv(lines, "Genome files found", len(files) if files is not None else "?")
    _kv(lines, "Batch size (-b)", cfg.batch_size or 1000)
    _kv(lines, "Include spliced CDS", "no (--skip-compound)" if cfg.skip_compound else "yes (with /translation)")
    _section(lines, "Modular domains (NRPS/PKS)")
    _kv(lines, "E-value (-e)", f"{cfg.evalue:g}")
    _kv(lines, "Search engine", "pyhmmer")
    _kv(lines, "Threads (-t)", cfg.threads)
    _section(lines, "Options")
    _kv(lines, "Restartable build (--resume)", "on" if cfg.resume and not cfg.update else "off")
    _kv(lines, "Keep protein FASTA", cfg.keep_faa)
    _kv(lines, "Identical proteins", "stored and searched once")
    _kv(lines, "Verbose console (-v)", cfg.verbose)
    return "\n".join(lines) + "\n"


def pre_results_text(pipe, status: str) -> str:
    cfg = pipe.cfg
    lines: List[str] = []
    _section(lines, "Results")
    _kv(lines, "Finished", _now())
    _kv(lines, "Status", status)
    _kv(lines, "Genomes indexed", getattr(pipe, "n_indexed", "?"))
    _kv(lines, "Genomes skipped", len(pipe.failed))
    for name in pipe.failed[:20]:
        _kv(lines, "  skipped", name)
    if len(pipe.failed) > 20:
        _kv(lines, "  skipped", f"... and {len(pipe.failed) - 20} more (all, with the error: skipped_genomes.tsv)")
    if cfg.update:
        _kv(lines, "Genomes already in the database (skipped)", getattr(pipe, "n_skipped_existing", 0))
        _kv(lines, "Delta DIAMOND database", getattr(pipe, "shard_name", "") if getattr(pipe, "n_proteins", 0)
            else "none (no new sequences)")
    _kv(lines, "CDS with protein", getattr(pipe, "n_cds", "?"))
    _kv(lines, "Identical copies (not searched)", getattr(pipe, "n_dup", 0))
    _kv(lines, "NRPS/PKS proteins", getattr(pipe, "n_modular", "?"))
    for label, path in (("DIAMOND database", cfg.dmnd), ("Genome index", cfg.gatordb)):
        _kv(lines, label, f"{path}  ({_size(path)})")
    _kv(lines, "Process log", cfg.log_file)
    return "\n".join(lines) + "\n"
