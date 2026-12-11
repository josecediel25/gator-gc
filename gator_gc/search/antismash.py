"""antiSMASH detection rules in -rule: ``@deazapurine``, ``PF00589 and (@lanthipeptide-class-i or @lanthipeptide-class-ii)``."""
from __future__ import annotations

import difflib
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Set

from ..core.exceptions import GatorError
from .rules import Node, RuleSyntaxError, _Parser, _terms, _tokenize

RULE_FILES = ("strict.txt", "relaxed.txt", "loose.txt")
_KEYWORDS = {"RULE", "DEFINE", "CATEGORY", "DESCRIPTION", "EXAMPLE", "CUTOFF", "NEIGHBOURHOOD", "CONDITIONS",
             "SUPERIORS", "RELATED", "COMMENTS", "EXTENDERS"}


def _lines(path: str) -> List[str]:
    with open(path) as fh:
        return fh.readlines()


def default_dir() -> str:
    return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "flat", "antismash")


@dataclass
class AntismashRule:
    name: str
    strictness: str
    cutoff_kb: float = 0.0
    conditions: str = ""
    description: str = ""


def _statements(text: str) -> List[List[str]]:
    """[keyword, rest] per statement: a statement starts on a line whose first word is a keyword and runs on over the
    following lines; '#' starts a comment."""
    out: List[List[str]] = []
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        word, _, rest = line.partition(" ")
        if word in _KEYWORDS:
            out.append([word, rest.strip()])
        elif out:
            out[-1][1] = f"{out[-1][1]} {line}".strip()
        else:
            raise GatorError(f"antiSMASH rule file: text before the first keyword: {line[:60]!r}")
    return out


class AntismashRules:
    """antiSMASH's own rules and profiles, read from a data folder (default: the antiSMASH 8 copy in gator_gc/flat/antismash,
    built by tools/build_antismash_data.py; --antismash-rules DIR for another one)::

        hmmdetails.txt                      profile name, description, bit-score cutoff, file (antiSMASH's format)
        antismash.hmm(.gz)                  every profile, its bit-score cutoff stored as the domain trusted cutoff (TC2)
        strict.txt relaxed.txt loose.txt    the rule files (relaxed adds rules to strict, loose to relaxed)
        filterhmmdetails.txt                groups of related profiles: where they overlap on a protein only the best counts
        VERSION                             the antiSMASH version they come from

    A rule's CONDITIONS become a GATOR-GC rule (DEFINE names are expanded), checked within the rule's CUTOFF. Rules using
    minscore() or repeatable() cannot be checked here and are refused when named. CATEGORY, NEIGHBOURHOOD, SUPERIORS,
    RELATED and EXTENDERS are not used (they shape antiSMASH regions, not what matches)."""

    def __init__(self, directory: Optional[str] = None) -> None:
        self.dir = os.path.abspath(directory or default_dir())
        if not os.path.isfile(os.path.join(self.dir, "hmmdetails.txt")):
            hint = ("build it from an antiSMASH installation with tools/build_antismash_data.py" if directory is None
                    else "give a folder made by tools/build_antismash_data.py")
            raise GatorError(f"antiSMASH rule data not found in {self.dir}: {hint}")
        self.cutoffs: Dict[str, float] = {}             # profile -> bit-score cutoff
        for line in _lines(os.path.join(self.dir, "hmmdetails.txt")):
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[0] and not line.startswith("#"):
                self.cutoffs[parts[0]] = float(parts[2])
        self.rules: Dict[str, AntismashRule] = {}
        self.defines: Dict[str, str] = {}
        for fname in RULE_FILES:
            path = os.path.join(self.dir, fname)
            if os.path.isfile(path):
                self._read(path, fname[:-4])
        if not self.rules:
            raise GatorError(f"No antiSMASH rules found in {self.dir} ({', '.join(RULE_FILES)})")
        self.equivalence_groups: List[frozenset] = []
        efile = os.path.join(self.dir, "filterhmmdetails.txt")
        if os.path.isfile(efile):
            for line in _lines(efile):
                names = frozenset(n.strip() for n in line.split("#", 1)[0].strip().split(",") if n.strip())
                if len(names) > 1:
                    self.equivalence_groups.append(names)
        vfile = os.path.join(self.dir, "VERSION")
        self.version = "".join(_lines(vfile)).strip() if os.path.isfile(vfile) else "unknown"
        self._nodes: Dict[str, Node] = {}

    def _read(self, path: str, strictness: str) -> None:
        current: Optional[AntismashRule] = None
        for key, rest in _statements("".join(_lines(path))):
            if key == "RULE":
                current = AntismashRule(rest.split()[0], strictness)
                self.rules[current.name] = current
            elif key == "DEFINE":
                name, sep, body = rest.partition(" AS ")
                if not sep:
                    raise GatorError(f"{path}: DEFINE without AS: {rest[:60]!r}")
                self.defines[name.strip()] = body.strip()
                current = None
            elif current is not None:
                if key == "CUTOFF":
                    current.cutoff_kb = float(rest)
                elif key == "CONDITIONS":
                    current.conditions = rest
                elif key == "DESCRIPTION":
                    current.description = rest

    @property
    def hmm_file(self) -> str:
        for name in ("antismash.hmm", "antismash.hmm.gz"):
            path = os.path.join(self.dir, name)
            if os.path.isfile(path):
                return path
        raise GatorError(f"antiSMASH profiles not found in {self.dir} (antismash.hmm or antismash.hmm.gz)")

    def get(self, name: str) -> AntismashRule:
        rule = self.rules.get(name)
        if rule is None:
            hint = difflib.get_close_matches(name, list(self.rules), n=3)
            raise RuleSyntaxError(f"Unknown antiSMASH rule '@{name}'." + (f" Did you mean: {', '.join('@' + h for h in hint)}?"
                                                                           if hint else ""))
        return rule

    def node(self, name: str) -> Node:
        """("SUB", name, cutoff in bp, conditions) for -rule."""
        if name not in self._nodes:
            rule = self.get(name)
            try:
                inner = self._parse(rule.conditions, set())
            except RuleSyntaxError as e:
                raise RuleSyntaxError(f"antiSMASH rule '@{name}' cannot be used: {e}") from None
            self._nodes[name] = ("SUB", name, int(round(rule.cutoff_kb * 1000)), inner)
        return self._nodes[name]

    def _parse(self, text: str, seen: Set[str]) -> Node:
        def resolve(word: str):
            if word in self.defines:
                if word in seen:
                    raise RuleSyntaxError(f"DEFINE {word} refers to itself")
                return self._parse(self.defines[word], seen | {word})
            if word not in self.cutoffs:
                raise RuleSyntaxError(f"'{word}' is not an HMM profile (antiSMASH computes some, such as precursor "
                                      "finders, in its own code) nor a DEFINE")
            return word
        return _Parser(_tokenize(text), resolve).parse()

    def profiles(self, names) -> Set[str]:
        """Every profile the named rules (without '@') can look at."""
        return set().union(set(), *(_terms(self.node(n)[3]) for n in names))

    def related(self, profiles: Set[str]) -> Set[str]:
        """Profiles that share an equivalence group with ``profiles`` but are not among them: antiSMASH compares their
        scores, so they are searched too (only for that)."""
        return {n for g in self.equivalence_groups if g & profiles for n in g} - profiles

    def cutoff_kb(self, names) -> float:
        return max((self.get(n).cutoff_kb for n in names), default=0.0)


def rule_refs(text: str) -> List[str]:
    """The antiSMASH rules named in a -rule (without '@'), in order."""
    out: List[str] = []
    for kind, value in _tokenize(text):
        if kind == "NAME" and value.startswith("@") and len(value) > 1 and value[1:] not in out:
            out.append(value[1:])
    return out
