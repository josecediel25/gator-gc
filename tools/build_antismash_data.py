#!/usr/bin/env python
"""Copy antiSMASH's detection rules and profiles into a folder GATOR-GC reads for @rules in -rule.

    python tools/build_antismash_data.py /path/to/antismash                     # -> gator_gc/flat/antismash
    python tools/build_antismash_data.py /path/to/antismash -o my_rules         # then: gator-gc --antismash-rules my_rules

The path is an antiSMASH source tree or installed package (the folder holding detection/hmm_detection). Each profile
listed in hmmdetails.txt is written to antismash.hmm.gz with its antiSMASH bit-score cutoff as the domain trusted cutoff
(TC2; TC1 = 0), so GATOR-GC keeps the domains antiSMASH keeps. filterhmmdetails.txt (equivalence groups) is copied too. At the end every rule is parsed and the ones GATOR-GC cannot use are listed.
"""
from __future__ import annotations

import argparse
import gzip
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from gator_gc.search.antismash import RULE_FILES, AntismashRules, default_dir  # noqa: E402


def find_detection(root: str) -> str:
    for path, dirs, _ in os.walk(root):
        if path.endswith(os.path.join("detection", "hmm_detection")):
            return path
    sys.exit(f"No detection/hmm_detection folder under {root}: give an antiSMASH source tree or installed package")


def antismash_version(root: str, given: str) -> str:
    if given:
        return given
    try:
        from importlib import metadata
        return metadata.version("antismash")
    except Exception:  # noqa: BLE001
        pass
    for path, _, files in os.walk(root):
        if "main.py" in files and path.endswith("antismash"):
            for line in open(os.path.join(path, "main.py")):
                if line.startswith("__version__"):
                    return line.split("=", 1)[1].strip().strip("\"'")
    return "unknown"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("antismash", help="antiSMASH source tree or installed package")
    ap.add_argument("-o", default=default_dir(), help="output folder (default: gator_gc/flat/antismash)")
    ap.add_argument("--version", default="", help="antiSMASH version to record (default: detected)")
    a = ap.parse_args()

    import pyhmmer

    det = find_detection(a.antismash)
    data, rules = os.path.join(det, "data"), os.path.join(det, "cluster_rules")
    os.makedirs(a.o, exist_ok=True)
    shutil.copy(os.path.join(data, "hmmdetails.txt"), a.o)
    for name in RULE_FILES:
        shutil.copy(os.path.join(rules, name), a.o)
    shutil.copy(os.path.join(det, "filterhmmdetails.txt"), a.o)       # equivalence groups

    seeds = {}
    bundled = os.path.join(data, "bgc_seeds.hmm")                # a prepared installation: every profile in one file
    if os.path.isfile(bundled):
        with pyhmmer.plan7.HMMFile(bundled) as fh:
            seeds = {h.name.decode() if isinstance(h.name, bytes) else h.name: h for h in fh}
    written, missing = 0, []
    with gzip.open(os.path.join(a.o, "antismash.hmm.gz"), "wb") as out:
        for line in open(os.path.join(data, "hmmdetails.txt")):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4 or line.startswith("#"):
                continue
            name, cutoff, fname = parts[0], float(parts[2]), parts[3]
            path = os.path.join(data, fname)
            if os.path.isfile(path):
                with pyhmmer.plan7.HMMFile(path) as fh:
                    models = list(fh)
                if len(models) != 1:
                    sys.exit(f"{path}: {len(models)} profiles, expected 1")
                hmm = models[0]
            elif name in seeds:
                hmm = seeds[name]
            else:
                missing.append(name)
                continue
            hmm.name = name.encode()
            hmm.cutoffs.trusted = (min(0.0, cutoff), cutoff)    # antiSMASH filters on the domain score only
            hmm.write(out)
            written += 1
    if missing:
        sys.exit(f"{len(missing)} profile(s) of hmmdetails.txt not found (e.g. {', '.join(missing[:5])}): run "
                 "'download-databases' in antiSMASH first, or give its source tree")
    version = antismash_version(a.antismash, a.version)
    with open(os.path.join(a.o, "VERSION"), "w") as fh:
        fh.write(version + "\n")
    with open(os.path.join(a.o, "NOTICE.txt"), "w") as fh:
        fh.write(f"Detection rules and profiles from antiSMASH {version} (https://github.com/antismash/antismash),\n"
                 "AGPL-3.0. Cite: Blin et al., antiSMASH. Copied unchanged except that each profile's bit-score\n"
                 "cutoff from hmmdetails.txt is stored as its domain trusted cutoff (TC2).\n")

    asm = AntismashRules(a.o)
    refused = {}
    for name in asm.rules:
        try:
            asm.node(name)
        except Exception as e:  # noqa: BLE001
            refused[name] = str(e)
    size = sum(os.path.getsize(os.path.join(a.o, f)) for f in os.listdir(a.o)) / 1e6
    print(f"antiSMASH {version}: {written} profiles, {len(asm.rules)} rules ({len(asm.defines)} DEFINEs), "
          f"{len(asm.equivalence_groups)} equivalence groups, "
          f"{size:.1f} MB in {a.o}")
    for name, why in refused.items():
        print(f"  not usable: @{name}: {why}")


if __name__ == "__main__":
    main()
