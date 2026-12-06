"""Distinct-protein searches in the deduplication: same presence marks and links as searching every copy."""
import os
import tempfile

import numpy as np

from gator_gc.core.models import CDSMeta, WindowInfo, WindowSet
from gator_gc.data.fileio import FastaDBWriter
from gator_gc.search.homology import AllVsAllParser
from gator_gc.search.window_proteins import WindowProteins


def _fake_search(query, db, out, links):
    """Deterministic stand-in for DIAMOND: a hit when two sequences share their first 4 residues; coordinates and scores
    depend only on the two sequences (as for DIAMOND: identical sequences, identical alignments)."""
    def read(p):
        recs, h = [], None
        for line in open(p):
            line = line.strip()
            if line.startswith(">"):
                h = line[1:]
            elif h:
                recs.append((h, line)); h = None
        return recs
    with open(out, "w") as fh:
        for qh, qs in read(query):
            for sh, ss in read(db):
                if qs[:4] == ss[:4]:
                    extra = [str(len(qs) % 7 + 1), str(len(qs)), "2", str(len(ss)), f"{len(qs) + len(ss):.1f}", "88.5"]
                    fh.write("\t".join([qh, sh] + (extra if links else [])) + "\n")


def test_distinct_searches_give_the_marks_and_links_of_searching_every_copy():
    rng = np.random.default_rng(5)
    alphabet = list("MKRLAVGST")
    pool = ["".join(rng.choice(alphabet, 12)) for _ in range(9)]          # few sequences: many identical copies
    with tempfile.TemporaryDirectory() as d:
        ws, writer = WindowSet(), FastaDBWriter(os.path.join(d, "all.faa"))
        cid = 0
        for n in range(1, 31):
            name = f"window_{n}--g{n}.gbff"
            cds = []
            for k in range(int(rng.integers(2, 7))):
                cid += 1
                cds.append(CDSMeta(k * 100, k * 100 + 90, 1, f"w{n}_{k}|_|g{n}", "p", None, False, False, None, False, cid))
                writer.write(name, f"{n}|{cid}", pool[int(rng.integers(0, len(pool)))])
            ws.info[name] = WindowInfo(name, 1000, cds)
        fasta = writer.close()
        for links in (False, True):
            parser = AllVsAllParser(ws, collect_links=links)
            wp = WindowProteins(fasta.path, os.path.join(d, "distinct.faa"))
            wp.attach(*parser._key_index())
            assert wp.n_distinct <= len(pool) < len(wp.key)
            n_win, n_row = len(parser.win_names), max(len(i.loci) for i in ws.info.values()) + 1
            # windows 1-12 as focals against windows 5-30 as the database (a round of the iterative method)
            qwin, swin = set(range(1, 13)), set(range(5, 31))
            full_q, full_s = os.path.join(d, "q.faa"), os.path.join(d, "s.faa")
            fasta.extract_windows([f"window_{n}--g{n}" for n in sorted(qwin)], full_q)
            fasta.extract_windows([f"window_{n}--g{n}" for n in sorted(swin)], full_s)
            _fake_search(full_q, full_s, os.path.join(d, "full.tsv"), links)
            qm, sm = wp.mask(qwin), wp.mask(swin)
            dq, ds = os.path.join(d, "dq.faa"), os.path.join(d, "ds.faa")
            wp.write_distinct(qm, dq)
            _, residues = wp.write_distinct(sm, ds)
            assert residues == sum(len(line.strip()) for line in open(full_s) if not line.startswith(">"))   # --dbsize
            _fake_search(dq, ds, os.path.join(d, "distinct.tsv"), links)
            full = parser.parse_marks(os.path.join(d, "full.tsv"))
            mine = wp.marks(os.path.join(d, "distinct.tsv"), qm, sm, n_win, n_row)
            assert full.keys() == mine.keys() and full
            for f in full:
                assert np.array_equal(full[f][0], mine[f][0]) and np.array_equal(full[f][1], mine[f][1])
            if links:
                rows_full = sorted(line.rstrip("\n").split("\t") for line in open(os.path.join(d, "full.tsv")))
                rows_mine = sorted(wp.expanded_rows(os.path.join(d, "distinct.tsv"), qm, sm))
                assert rows_full == rows_mine
                a = parser.parse(os.path.join(d, "full.tsv"))
                b = parser.parse_rows(iter(rows_mine), presence=False)
                assert {k: sorted(map(str, v)) for k, v in a.hits.items()} == {k: sorted(map(str, v)) for k, v in b.hits.items()}
                assert {k: {w: sorted(map(repr, x)) for w, x in v.items()} for k, v in a.links.items()} == \
                       {k: {w: sorted(map(repr, x)) for w, x in v.items()} for k, v in b.links.items()}
