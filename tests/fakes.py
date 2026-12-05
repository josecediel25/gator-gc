"""Importable test doubles. They live in a module (not inside a test function) so worker processes started with the
"spawn" method (macOS, Windows) can unpickle them; with "fork" (Linux) any function would do."""
import os


def fake_index_genome(task):
    """Stand-in for the Biopython-based indexer (Biopython is not installed in the test sandbox): parses the GBK fixture."""
    import re
    from gator_gc.data.indexing import ContigIndex, IndexedGenome, iter_genbank_records
    path, name = task[0], task[1]
    out = IndexedGenome(name, os.path.abspath(path), os.stat(path).st_size)
    for offset, nbytes, text in iter_genbank_records(path):
        rid = re.search(r"^VERSION\s+(\S+)", text, re.M).group(1)
        length = int(re.search(r"^LOCUS\s+\S+\s+(\d+)", text, re.M).group(1))
        cds = []
        for m in re.finditer(r"^     CDS\s+(complement\()?<?(\d+)\.\.>?(\d+)\)?\n((?:                     .*\n)+)", text, re.M):
            body = m.group(4)
            tag = re.search(r'/(?:locus_tag|protein_id)="([^"]+)"', body)
            seq = re.search(r'/translation="([^"]+)"', body)
            if tag and seq:
                prod = re.search(r'/product="([^"]*)"', body)
                cds.append((int(m.group(2)) - 1, int(m.group(3)), -1 if m.group(1) else 1, tag.group(1),
                            prod.group(1) if prod else None, re.sub(r"\s", "", seq.group(1))))
        out.contigs.append(ContigIndex(rid, length, offset, nbytes, cds))
    return out


def worker_state(_=None):
    """What a pool worker sees: its SIGTERM handler and how many parent pool threads it would try to wake at exit."""
    import signal
    import concurrent.futures.process as cfp
    return signal.getsignal(signal.SIGTERM) == signal.SIG_DFL, len(getattr(cfp, "_threads_wakeups", {}))
