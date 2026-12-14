"""Boolean window rules (antiSMASH style: not/and/xor/or, cds(...), minimum(n, [...]), @antismash-rule).
Syntax and examples: docs/usage.md."""
from __future__ import annotations

import difflib
import re
from functools import lru_cache
from typing import Dict, FrozenSet, Iterable, List, Optional, Set, Tuple

from ..core.exceptions import GatorError


class RuleSyntaxError(GatorError):
    """The window rule could not be parsed or refers to an unknown name."""


_OPS = {"AND", "OR", "XOR", "NOT"}
_TOKEN = re.compile(r'\s*(?:(?P<lp>\()|(?P<rp>\))|(?P<lb>\[)|(?P<rb>\])|(?P<comma>,)|"(?P<q>[^"]*)"|(?P<w>[^\s()\[\],"]+))')

Node = tuple  # ("T", name) | ("NOT", n) | ("CDS", n) | ("AND"|"OR"|"XOR", a, b) | ("MIN", count, (n, ...))
#              | ("SUB", rule name, cutoff in bp, n): an antiSMASH rule, true where n holds within cutoff of one gene


def _tokenize(text: str) -> List[Tuple[str, str]]:
    text, pos, out = text.strip(), 0, []
    while pos < len(text):
        m = _TOKEN.match(text, pos)
        if not m or m.end() == pos:
            raise RuleSyntaxError(f"Cannot parse rule near: {text[pos:pos + 20]!r}")
        pos = m.end()
        if m.group("lp"):
            out.append(("LP", "("))
        elif m.group("rp"):
            out.append(("RP", ")"))
        elif m.group("lb"):
            out.append(("LB", "["))
        elif m.group("rb"):
            out.append(("RB", "]"))
        elif m.group("comma"):
            out.append(("COMMA", ","))
        elif m.group("q") is not None:
            out.append(("NAME", m.group("q")))
        else:
            w = m.group("w")
            if w.lower() == "cds" and text[pos:].lstrip().startswith("("):
                out.append(("CDS", w))
            elif w.lower() == "minimum" and text[pos:].lstrip().startswith("("):
                out.append(("MIN", w))
            elif text[pos:pos + 1] == "(" and w.upper() not in _OPS:
                raise RuleSyntaxError(f"{w}() is not supported (only cds(...) and minimum(n, [...]))")
            else:
                out.append((w.upper(), w) if w.upper() in _OPS else ("NAME", w))
    return out


def rule_names(text: str) -> Set[str]:
    """Every name/identifier written in a rule (operators, parentheses and the count of minimum(n, ...) excluded)."""
    toks = _tokenize(text)
    return {v for i, (k, v) in enumerate(toks) if k == "NAME" and not (i >= 2 and toks[i - 2][0] == "MIN")}


class _Parser:
    def __init__(self, tokens, resolve) -> None:
        self.t, self.i, self.resolve = tokens, 0, resolve
        self.in_cds = False

    def _peek(self) -> Optional[str]:
        return self.t[self.i][0] if self.i < len(self.t) else None

    def _take(self) -> Tuple[str, str]:
        tok = self.t[self.i]
        self.i += 1
        return tok

    def parse(self) -> Node:
        if not self.t:
            raise RuleSyntaxError("Empty rule")
        node = self._or()
        if self._peek() is not None:
            raise RuleSyntaxError(f"Unexpected '{self.t[self.i][1]}': expected AND / OR / XOR or end of rule")
        return node

    def _binary(self, op: str, nxt):
        node = nxt()
        while self._peek() == op:
            self._take()
            node = (op, node, nxt())
        return node

    def _or(self): return self._binary("OR", self._xor)
    def _xor(self): return self._binary("XOR", self._and)
    def _and(self): return self._binary("AND", self._not)

    def _not(self):
        if self._peek() == "NOT":
            self._take()
            return ("NOT", self._not())
        return self._atom()

    def _atom(self):
        kind = self._peek()
        if kind == "LP":
            self._take()
            node = self._or()
            if self._peek() != "RP":
                raise RuleSyntaxError("Missing closing parenthesis")
            self._take()
            return node
        if kind == "CDS":
            if self.in_cds:
                raise RuleSyntaxError("cds() cannot be nested inside another cds()")
            self._take()
            if self._peek() != "LP":
                raise RuleSyntaxError("cds must be followed by '(': cds(a and not b)")
            self._take()
            self.in_cds = True
            inner = self._or()
            self.in_cds = False
            if self._peek() != "RP":
                raise RuleSyntaxError("Missing closing parenthesis for cds(")
            self._take()
            return ("CDS", inner)
        if kind == "MIN":
            return self._minimum()
        if kind == "NAME":
            node = self.resolve(self._take()[1])
            if isinstance(node, str):
                return ("T", node)
            if self.in_cds and (_has_cds(node) or _has_sub(node)):
                raise RuleSyntaxError("cds() cannot hold another cds() or an @rule")
            return node
        raise RuleSyntaxError("Rule ends unexpectedly" if kind is None else f"Expected a name or '(' but found '{self.t[self.i][1]}'")


    def _minimum(self):
        """minimum(n, [a, b, ...]): at least n of the listed names (or expressions) hold."""
        self._take()
        if self._peek() != "LP":
            raise RuleSyntaxError("minimum must be followed by '(': minimum(2, [a, b, c])")
        self._take()
        count = self._take()[1] if self._peek() == "NAME" else ""
        if not count.isdigit():
            raise RuleSyntaxError(f"minimum(n, [...]) needs a whole number first, not '{count}'")
        if self._peek() != "COMMA":
            raise RuleSyntaxError("minimum(n, [...]): expected ',' after the number")
        self._take()
        if self._peek() != "LB":
            raise RuleSyntaxError("minimum(n, [...]): expected '[' before the list")
        self._take()
        items = [self._or()]
        while self._peek() == "COMMA":
            self._take()
            items.append(self._or())
        if self._peek() != "RB":
            raise RuleSyntaxError("minimum(n, [...]): missing ']'")
        self._take()
        if self._peek() != "RP":
            raise RuleSyntaxError("Missing closing parenthesis for minimum(")
        self._take()
        if int(count) > len(items):
            raise RuleSyntaxError(f"minimum({count}, [...]) can never hold: the list has {len(items)} item(s)")
        return ("MIN", int(count), tuple(items))


def _gap(a: Tuple[int, int], b: Tuple[int, int]) -> int:
    """Distance between two genes (0 when they overlap)."""
    return max(0, b[0] - a[1], a[0] - b[1])


def _eval(n: Node, present: Set[str], genes: Optional[List[Set[str]]] = None,
          spans: Optional[List[Tuple[int, int]]] = None) -> bool:
    """``present``: names found in the window (or, inside cds(), in one gene). ``genes``: the name set of each gene;
    ``spans``: each gene's (start, end), in the same order (only for @rules)."""
    k = n[0]
    if k == "T":
        return n[1] in present
    if k == "NOT":
        return not _eval(n[1], present, genes, spans)
    if k == "CDS":                                           # one single gene must satisfy the whole inner expression
        return any(_eval(n[1], g) for g in (genes or ()))
    if k == "MIN":
        return sum(1 for c in n[2] if _eval(c, present, genes, spans)) >= n[1]
    if k == "SUB":                                           # antiSMASH: genes within CUTOFF of one gene with a hit
        return _eval_sub(n, genes or [], spans or [])
    a = _eval(n[1], present, genes, spans)
    if k == "AND":
        return a and _eval(n[2], present, genes, spans)
    if k == "OR":
        return a or _eval(n[2], present, genes, spans)
    return a != _eval(n[2], present, genes, spans)   # XOR


def _eval_sub(n: Node, genes: List[Set[str]], spans: List[Tuple[int, int]]) -> bool:
    """An antiSMASH rule holds when, around some gene with its own hit for one of the rule's names (the anchor; a name
    under not() does not count), the genes within the rule's CUTOFF of that gene satisfy its conditions. antiSMASH
    (apply_cluster_rules) tries every gene with a detection hit, but keeps a rule only when the anchor itself
    contributes a match, so genes hitting only other profiles never start one."""
    _, _, cutoff, inner = n
    names = _anchor_names(inner)
    for i, g in enumerate(genes):
        if not g & names:
            continue
        near = [j for j in range(len(genes)) if _gap(spans[i], spans[j]) <= cutoff]
        sub = [genes[j] for j in near]
        if _eval(inner, set().union(*sub), sub, [spans[j] for j in near]):
            return True
    return False


def sub_groups(subs: Dict[str, Node], genes: List[Set[str]], spans: List[Tuple[int, int]]) -> List[Set[int]]:
    """Each place an @rule holds: the genes (indices) within its CUTOFF of an anchor where it holds (as _eval_sub)
    that have a hit for one of its names."""
    out: List[Set[int]] = []
    for _, _, cutoff, inner in subs.values():
        names, positive = _anchor_names(inner), _positive_terms(inner)
        for i, g in enumerate(genes):
            if not g & names:
                continue
            near = [j for j in range(len(genes)) if _gap(spans[i], spans[j]) <= cutoff]
            sub = [genes[j] for j in near]
            if _eval(inner, set().union(*sub), sub, [spans[j] for j in near]):
                out.append({j for j in near if genes[j] & positive})
    return out


def sub_members(subs: Dict[str, Node], genes: List[Set[str]], spans: List[Tuple[int, int]]) -> Set[int]:
    """Genes (indices) that belong to an @rule holding around them (sub_groups). A gene hit only by names used inside
    @rules counts for the cluster only then: APH (in class-v) next to a class-ii cluster, without HopA1, is a neighbour."""
    return set().union(*sub_groups(subs, genes, spans))


def _sub_only(n: Node) -> Set[str]:
    """Names that can count by being present only inside @rules (none of their positive uses is outside one)."""
    free: Set[str] = set()

    def walk(x: Node, negated: bool) -> None:
        if x[0] == "SUB":
            return
        if x[0] == "T":
            if not negated:
                free.add(x[1])
            return
        for c in _children(x):
            walk(c, negated != (x[0] == "NOT"))
    walk(n, False)
    return _positive_terms(n) - free


@lru_cache(maxsize=None)
def _anchor_names(inner: Node) -> FrozenSet[str]:
    """``_positive_terms`` of an @rule's conditions, computed once (it was recomputed for every window)."""
    return frozenset(_positive_terms(inner))


def _necessary(n: Node, sets):
    """A superset of the genomes that can hold a window satisfying ``n``: ``sets`` maps each name to the sorted genome
    ids with a hit; None stands for every genome. not(...) is dropped (always possible), xor becomes or, and cds(...)
    is checked across the whole genome, so only names that must be present remain: never excludes a valid genome."""
    import numpy as np

    k = n[0]
    if k == "T":
        return sets.get(n[1], np.empty(0, dtype=np.int64))
    if k == "NOT":
        return None
    if k in ("CDS", "SUB"):
        return _necessary(n[-1], sets)
    if k == "MIN":                                           # at least one item must hold (none when n = 0)
        if n[1] == 0:
            return None
        parts = [_necessary(c, sets) for c in n[2]]
        if any(p is None for p in parts):
            return None
        out = parts[0]
        for p in parts[1:]:
            out = np.union1d(out, p)
        return out
    a, b = _necessary(n[1], sets), _necessary(n[2], sets)
    if k == "AND":
        return b if a is None else a if b is None else np.intersect1d(a, b, assume_unique=True)
    return None if a is None or b is None else np.union1d(a, b)       # OR, XOR


def _children(n: Node) -> Tuple[Node, ...]:
    k = n[0]
    return () if k == "T" else n[2] if k == "MIN" else (n[3],) if k == "SUB" else n[1:]


def _has_cds(n: Node) -> bool:
    return n[0] == "CDS" or any(_has_cds(c) for c in _children(n))


def _has_sub(n: Node) -> bool:
    return n[0] == "SUB" or any(_has_sub(c) for c in _children(n))


def _subs(n: Node) -> Dict[str, Node]:
    out = {n[1]: n} if n[0] == "SUB" else {}
    for c in _children(n):
        out.update(_subs(c))
    return out


def _positive_terms(n: Node) -> Set[str]:
    """Names that can make the expression true by being present (not those only under not())."""
    if n[0] == "T":
        return {n[1]}
    if n[0] == "NOT":
        return set()
    return set().union(set(), *(_positive_terms(c) for c in _children(n)))


def cds_clauses(rule: "Rule") -> List[str]:
    """Every cds(...) of the rule (inside @rules too), written out: figures label a gene with the one it satisfies."""
    out: List[str] = []

    def walk(n: Node) -> None:
        if n[0] == "CDS":
            text = _render(n)
            if text not in out:
                out.append(text)
            return
        for c in _children(n):
            walk(c)
    walk(rule.node)
    return out


def restricted_names(rule: "Rule") -> List[str]:
    """Names whose hit alone does not make a gene part of the cluster: used only inside cds(...) or only under not().
    A gene counts for them only when it satisfies one of the cds(...) parts (see GeneRoles)."""
    free: Set[str] = set()

    def walk(n: Node, in_cds: bool, negated: bool) -> None:
        k = n[0]
        if k == "T":
            if not in_cds and not negated:
                free.add(n[1])
            return
        for c in _children(n):
            walk(c, in_cds or k == "CDS", negated != (k == "NOT"))
    walk(rule.node, False, False)
    return sorted(rule.terms - free)


class GeneRoles:
    """Which of a gene's query hits make it part of the cluster (a 'query gene': it centres a focal-score weight and its
    conservation counts query hits). Names used freely in the rule always count; names used only inside cds(...) count
    when the gene satisfies that cds(...) part; names only under not() never count. Without rule information (runs from
    older versions) every hit counts, as before."""

    def __init__(self, restricted=(), clauses=()) -> None:
        self.restricted = set(restricted)
        self.clauses = []
        for text in clauses:
            try:
                inner = Rule.parse(text).node[1]
            except RuleSyntaxError:
                continue
            self.clauses.append((text, inner, _positive_terms(inner), _terms(inner)))

    @classmethod
    def of(cls, cfg) -> "GeneRoles":
        return cls(getattr(cfg, "restricted_queries", None) or (), getattr(cfg, "cds_clauses", None) or ())

    def satisfied(self, names: Set[str]) -> List[str]:
        return [text for text, inner, _, _ in self.clauses if _eval(inner, names, [names], [(0, 0)])]

    def failed(self, names: Set[str]) -> List[str]:
        """cds(...) parts this gene has hits for but does not satisfy."""
        return [text for text, inner, positive, _ in self.clauses if names & positive and not _eval(inner, names, [names], [(0, 0)])]

    def counts(self, names: Set[str]) -> Set[str]:
        out = set(names) - self.restricted
        for text, inner, positive, _ in self.clauses:
            if names & positive and _eval(inner, names, [names], [(0, 0)]):
                out |= names & positive
        return out


def absent_names(rule: "Rule") -> List[str]:
    """Names the rule only wants absent (they appear only under not()): their hits are checked, never needed."""
    return sorted(rule.terms - _positive_terms(rule.node))


def _terms(n: Node) -> Set[str]:
    return {n[1]} if n[0] == "T" else set().union(set(), *(_terms(c) for c in _children(n)))


def _is_conjunction(n: Node) -> bool:
    return n[0] == "T" or (n[0] == "AND" and _is_conjunction(n[1]) and _is_conjunction(n[2]))


_NEEDS_QUOTES = re.compile(r'[\s()"]')


def _name(name: str) -> str:
    """Quote names that would not survive re-parsing (spaces, parentheses, operator words)."""
    return f'"{name}"' if not name or _NEEDS_QUOTES.search(name) or name.upper() in _OPS else name


def _flatten(n: Node, op: str) -> List[Node]:
    return _flatten(n[1], op) + _flatten(n[2], op) if n[0] == op else [n]


def _render_parts(n: Node):
    """(operator word, rendered operands) for a binary chain, else None."""
    kind = n[0]
    if kind in _ATOMS:
        return None
    parts = _flatten(n, kind)
    return kind.lower(), [_render(p) if p[0] in _ATOMS else f"({_render(p)})" for p in parts]


_ATOMS = ("T", "NOT", "CDS", "MIN", "SUB")


def _render(n: Node) -> str:
    """antiSMASH-style text: lowercase ``and`` / ``or`` / ``xor`` and ``not(...)``. A chain of one operator is written flat
    (``a and b and c``; the operators are associative); parentheses appear only around a sub-expression that uses a
    different operator. The result re-parses to the same rule."""
    if n[0] == "T":
        return _name(n[1])
    if n[0] == "NOT":                                  # 'not b' for one name, 'not(b or c)' otherwise
        return f"not {_render(n[1])}" if n[1][0] in ("T", "SUB") else f"not({_render(n[1])})"
    if n[0] == "CDS":
        return f"cds({_render(n[1])})"
    if n[0] == "MIN":
        return f"minimum({n[1]}, [{', '.join(_render(c) for c in n[2])}])"
    if n[0] == "SUB":
        return f"@{n[1]}"
    op, parts = _render_parts(n)
    return f" {op} ".join(parts)


class Rule:
    """A parsed window rule."""

    def __init__(self, node: Node) -> None:
        self.node = node
        self.terms: FrozenSet[str] = frozenset(_terms(node))
        self.has_cds = _has_cds(node)                 # needs per-gene hits (see evaluate)
        self.has_sub = _has_sub(node)                 # @rules: needs per-gene hits and positions
        self.positive_terms: FrozenSet[str] = frozenset(_positive_terms(node))   # names that count by being present
        self.subrules: Dict[str, Node] = _subs(node)  # name -> ("SUB", name, cutoff bp, conditions)
        self.sub_only: FrozenSet[str] = frozenset(_sub_only(node))   # count only inside an @rule that holds (sub_members)
        self.is_conjunction = _is_conjunction(node)   # plain AND of terms (the classic behaviour)

    @classmethod
    def parse(cls, text: str, known: Optional[Dict[str, str]] = None, rules=None) -> "Rule":
        """``known`` maps every accepted spelling (name, accession, ...) to the canonical name. ``rules`` (an
        AntismashRules) turns ``@name`` into that antiSMASH rule; without it ``@name`` stays a plain name (syntax check)."""
        def resolve(word: str):
            if word.startswith("@") and len(word) > 1 and rules is not None:
                return rules.node(word[1:])
            if known is None:
                return word
            if word in known:
                return known[word]
            hint = difflib.get_close_matches(word, list(known), n=3)
            raise RuleSyntaxError(f"Unknown name '{word}' in rule." + (f" Did you mean: {', '.join(hint)}?" if hint else ""))
        return cls(_Parser(_tokenize(text), resolve).parse())

    @classmethod
    def all_of(cls, names: Iterable[str]) -> "Rule":
        names = list(names)
        if not names:
            raise RuleSyntaxError("No required queries: provide -rq or a -rule")
        node: Node = ("T", names[0])
        for n in names[1:]:
            node = ("AND", node, ("T", n))
        return cls(node)

    def evaluate(self, present: Set[str], genes: Optional[List[Set[str]]] = None,
                 spans: Optional[List[Tuple[int, int]]] = None) -> bool:
        """``present``: names with a hit in the window. ``genes``: for each gene of the window the names it hit
        (only needed when the rule uses ``cds()``; see ``has_cds``); ``spans``: each gene's (start, end), same order
        (only needed for @rules; see ``has_sub``)."""
        if (self.has_cds or self.has_sub) and genes is None:
            raise ValueError("this rule uses cds() or an @rule: pass the per-gene name sets as 'genes'")
        if self.has_sub and spans is None:
            raise ValueError("this rule uses an @rule: pass the gene positions as 'spans'")
        return _eval(self.node, present, list(genes) if genes is not None else None, spans)

    def possible_genomes(self, sets):
        """Genome ids that could hold a window (see ``_necessary``), or None when the rule cannot exclude any genome."""
        return _necessary(self.node, sets)

    def pretty(self, width: int = 100, indent: str = "    ") -> str:
        """Same text as ``str(rule)``, wrapped after operators so no line exceeds ``width`` where possible
        (continuation lines start with ``indent``), like antiSMASH rule files::

            GTP_cyclohydroI and PTPS and (QueE or QueC) and
                not(dpdA1 or bTGT)
        """
        flat = str(self)
        chain = _render_parts(self.node)
        if len(flat) <= width or chain is None:
            return flat
        op, parts = chain
        lines, cur = [], parts[0]
        for part in parts[1:]:
            candidate = f"{cur} {op} {part}"
            if len(candidate) > width:
                lines.append(f"{cur} {op}")
                cur = indent + part
            else:
                cur = candidate
        lines.append(cur)
        return "\n".join(lines)

    def __str__(self) -> str:
        return _render(self.node)
