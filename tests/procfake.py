"""pyhmmer stand-ins that worker processes can import by name (pyhmmer is not installed in the test sandbox): a "block" is
the list of (id, sequence); profiles hit sequences as a hash of both says. See test_hmm_search (searches in processes)."""
import hashlib
import os
import time

from gator_gc.search.hmm_search import _COUNT, _RAW


def parse(text, n):
    lines = text.split()
    return [(int(lines[k][1:]), lines[k + 1].decode()) for k in range(0, len(lines), 2)]


def _x(name, seq):
    return hashlib.sha256(f"{name}|{seq}".encode()).digest()


def search(groups, block, total, weights=None):
    out = []
    for opts, group in groups:
        for h in group:
            name = h.name.decode()
            rep = [(pid, seq, _x(name, seq)) for pid, seq in block if _x(name, seq)[0] % 3 == 0]
            if "_evalue" in opts:                              # E-value records, counted with the copies
                out.append((_COUNT, name, sum((weights or {}).get(pid, 1) for pid, _, _ in rep)))
                out += [(_RAW, name, str(pid), x[1] * 1e-9, ((x[2] * 1e-8 / total, 30.0, float(x[3] % 100)),))
                        for pid, _, x in rep]
            else:
                out += [(name, str(pid), x[1] * 1e-12, float(x[4] % 100), ((0, len(seq), float(x[5])),))
                        for pid, seq, x in rep]
    return out


def pids(groups, block, total, weights=None):
    if block and block[0][0] <= 2:                             # the first block is slow: the others go to other workers
        time.sleep(1.0)
    return [("pid", os.getpid(), block[0][0] if block else None)]


def boom(groups, block, total, weights=None):
    raise RuntimeError(f"boom in {os.getpid()}")


# ---- motif-based stand-ins for the end-to-end tests (tests/test_end_to_end.py) ----
AMINO = "ACDEFGHIKLMNPQRSTVWY"


def motif(name: str) -> str:
    """The 10 residues a fake profile ``name`` recognises: a protein carrying them is hit (score 100 per copy)."""
    h = hashlib.sha256(f"motif|{name}".encode()).digest()
    return "".join(AMINO[b % 20] for b in h[:10])


def parse_fasta(text, n):
    """FASTA text -> [(id, sequence)]: ids as written (database ids are numbers, query FASTA ids are names)."""
    out = []
    for rec in text.decode().split(">")[1:]:
        head, _, seq = rec.partition("\n")
        out.append((head.split()[0], "".join(seq.split())))
    assert len(out) == n, (len(out), n)
    return out


def motif_search(groups, block, total, weights=None):
    """Like pyhmmer's records (see hmm_search._search_block): a profile hits every protein that carries its motif; the
    domain spans the whole protein (overlapping domains of related profiles are compared by score, as antiSMASH does)."""
    out = []
    for opts, group in groups:
        for h in group:
            name = h.name.decode()
            m = motif(name)
            rep = [(pid, seq, seq.count(m)) for pid, seq in block if m in seq]
            if "_evalue" in opts:
                w = lambda pid: (weights or {}).get(int(pid), 1) if pid.isdigit() else 1      # noqa: E731
                out.append((_COUNT, name, sum(w(pid) for pid, _, _ in rep)))
                out += [(_RAW, name, pid, 1e-40, ((1e-50 / max(total, 1), 100.0 * k, 90.0),)) for pid, _, k in rep]
            else:
                out += [(name, pid, 1e-40, 90.0, ((0, len(seq), 100.0 * k),)) for pid, seq, k in rep]
    return out
