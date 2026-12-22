"""Main pipeline and deduplication: memory-saving paths give the same results."""
import os


class _Copies:
    def __init__(self, copies):
        self.copies = copies

    def copies_of(self, ids):
        ids = set(ids)
        return {k: v for k, v in self.copies.items() if k in ids}


def test_a_table_without_copies_is_left_untouched(tmp_path):
    from gator_gc.workflow.pipeline import expand_diamond_hits
    path = tmp_path / "hits.tsv"
    path.write_text("q1\t5\t90.0\t95.0\t1e-50\t300\n")
    before = os.stat(path).st_mtime_ns
    assert expand_diamond_hits(str(path), _Copies({}), int(1e50)) == 0
    assert os.stat(path).st_mtime_ns == before


def test_the_neighborhood_parser_can_skip_presence_matrices(tmp_path):
    from gator_gc.core.models import CDSMeta, WindowInfo, WindowSet
    from gator_gc.search.homology import AllVsAllParser
    ws = WindowSet()
    for n in (1, 2):
        cds = [CDSMeta(0, 300, 1, f"t{n}|_|G.gbk", "p", "req", False, False, "q", False, cds_id=n)]
        ws.info[f"window_{n}--G.gbff"] = WindowInfo(f"window_{n}--G.gbff", 1000, cds)
    table = tmp_path / "links.tsv"
    table.write_text("1|1\t2|2\t1\t100\t1\t100\t50.0\t90.0\n")
    parser = AllVsAllParser(ws, collect_links=True)
    full, lean = parser.parse(str(table)), parser.parse(str(table), presence=False)
    assert full.presence and not lean.presence
    assert lean.links == full.links and lean.hits == full.hits
