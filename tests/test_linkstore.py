"""Figure links on disk: same items back, hits merged, readable after pickling and in forked workers."""
import multiprocessing
import os
import pickle
import sys

from gator_gc.core.models import Homology
from gator_gc.data.linkstore import DictLinks, LinkWriter


def _h(a, b, s):
    return Homology(a, b, f"L{s}|_|{a}", False, True, s, s + 90, 1, 1, 30, s, s + 90, -1, 1, 30, 9000, 8000, 55.5, 61.0)


def _read(args):
    store, a, b = args
    return [tuple(x) for x in store.links(a, b)]


def test_links_and_hits_come_back_from_disk_after_pickling_and_in_forked_workers(tmp_path):
    a, b, c = "window_1--A.gbff", "window_2--B.gbff", "window_3--C.gbff"
    w = LinkWriter(str(tmp_path / "links.sqlite"))
    w.add({a: {b: [_h(a, b, 0), _h(a, b, 100)], c: [_h(a, c, 5)]}}, {"L0|_|A": {"x|_|B"}})
    w.add({b: {a: [_h(b, a, 7)]}}, {"L0|_|A": {"y|_|C"}})                          # a later chunk adds to the hits
    store = pickle.loads(pickle.dumps(w.close()))                                     # as a checkpoint restores it
    assert store.links(a, b) == [_h(a, b, 0), _h(a, b, 100)] and store.links(b, a) == [_h(b, a, 7)]
    assert store.links(c, a) == [] and store.hits("L0|_|A") == {"x|_|B", "y|_|C"} and store.has_hits("L0|_|A")
    assert not store.has_hits("nope") and store.hits("nope") == set()
    store.links(a, c)                                                                 # parent connection open before the fork
    if sys.platform == "linux":
        with multiprocessing.get_context("fork").Pool(2) as pool:
            got = pool.map(_read, [(store, a, b), (store, a, c)])
        assert got == [[tuple(_h(a, b, 0)), tuple(_h(a, b, 100))], [tuple(_h(a, c, 5))]]
    d = DictLinks({a: {b: [_h(a, b, 0)]}}, {"L0|_|A": {"x"}})                       # small figures: same read side
    assert d.links(a, b) == [_h(a, b, 0)] and d.links(b, a) == [] and d.hits("L0|_|A") == {"x"} and d.has_hits("L0|_|A")
    assert os.path.getsize(tmp_path / "links.sqlite") > 0
