"""Database-building edge cases: truncated files, reading frames, path spellings, interrupted final steps."""
import os
import tempfile

import pytest

from helpers import GBK, _fake_pre_env


def test_a_truncated_genbank_file_is_an_error_not_a_silently_missing_contig():
    from gator_gc.core.exceptions import GatorError
    from gator_gc.data.indexing import iter_genbank_records
    with tempfile.TemporaryDirectory() as d:
        gb = os.path.join(d, "g.gbk")
        open(gb, "wb").write(b"LOCUS       c1  10 bp\nORIGIN\n//\nLOCUS       c2  10 bp\nORIGIN\n        1 acgt\n")
        with pytest.raises(GatorError, match="truncated"):
            list(iter_genbank_records(gb))


def test_cds_without_translation_use_their_codon_start_and_table():
    pytest.importorskip("Bio")
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord
    from gator_gc.data.indexing import translate_cds
    rec = SeqRecord(Seq("A" + "ATGAAATGAGGG"))                       # frame 2: ATG AAA TGA GGG
    f = SeqFeature(FeatureLocation(0, 13, 1), type="CDS", qualifiers={"codon_start": ["2"]})
    assert translate_cds(f, rec) == "MK"                             # standard table: TGA stops
    f.qualifiers["transl_table"] = ["4"]
    assert translate_cds(f, rec) == "MKWG"                           # mycoplasma table: TGA is Trp
    plain = SeqFeature(FeatureLocation(1, 13, 1), type="CDS", qualifiers={"transl_table": ["11"]})
    assert translate_cds(plain, rec) == "MK"                         # table 11 reads like table 1 (as before)


def test_the_same_folder_spelled_two_ways_is_one_set_of_genomes():
    from gator_gc.data.fileio import list_genomes
    with tempfile.TemporaryDirectory() as d:
        g = os.path.join(d, "genomes")
        os.makedirs(g)
        open(os.path.join(g, "a.gbk"), "w").write(GBK)
        cwd = os.getcwd()
        try:
            os.chdir(d)
            assert list_genomes(["genomes", "./genomes/", os.path.join(d, "genomes")]) == ["./genomes/a.gbk"]
        finally:
            os.chdir(cwd)


def _broken_cache_step(pp):
    from gator_gc.data.gatordb import GatorDB
    saved = GatorDB.save_search_files

    def boom(self):
        raise RuntimeError("cache boom")
    GatorDB.save_search_files = boom
    return lambda: setattr(GatorDB, "save_search_files", saved)


def test_a_failing_cache_step_keeps_a_finished_build_and_a_committed_update(caplog):
    from gator_gc.data.gatordb import GatorDB
    pp, FakeDiamond, made, restore = _fake_pre_env()
    try:
        with tempfile.TemporaryDirectory() as d:
            g1, g2, out = os.path.join(d, "g1"), os.path.join(d, "g2"), os.path.join(d, "mydb")
            os.makedirs(g1); os.makedirs(g2)
            open(os.path.join(g1, "a.gbk"), "w").write(GBK)
            open(os.path.join(g2, "b.gbk"), "w").write(GBK.replace("NZ_TEST01", "NZ_TEST02").replace("T_0001", "U_0001")
                                                       .replace("MKKLLPTAAAG", "MKKLLPTAAAW"))
            mk = lambda **kw: pp.PreGatorPipeline(pp.PreConfig(output_dir=out, threads=1, **kw))
            undo = _broken_cache_step(pp)
            try:
                mk(genomes=[g1]).run()                                     # no exception: the database is complete
                mk(genomes=[g2], update=True).run()
            finally:
                undo()
            db = GatorDB(out + "/mydb.gatordb")
            shards = db.shards()
            assert db.meta()["n_genomes"] == "2" and len(shards) == 1
            assert os.path.exists(os.path.join(out, shards[0]))           # the committed delta is still there
            db.close()
            assert "search caches were not saved" in caplog.text
    finally:
        restore()


def test_a_bad_diamond_path_in_the_environment_is_named(monkeypatch, tmp_path):
    from gator_gc.core.exceptions import ExternalToolError
    from gator_gc.search.tools import check_binaries
    monkeypatch.setenv("GATOR_GC_DIAMOND", str(tmp_path / "nope"))
    with pytest.raises(ExternalToolError, match="GATOR_GC_DIAMOND=.*not an executable"):
        check_binaries(("diamond",))


@pytest.mark.parametrize("args", [["-t", "0"], ["-b", "-1"], ["-e", "0"]])
def test_pre_gator_rejects_impossible_numbers(args, capsys):
    from gator_gc.pre_cli import main
    with pytest.raises(SystemExit):
        main(["-g", "x", "-o", "y"] + args)
