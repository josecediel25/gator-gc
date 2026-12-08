"""Package layout, version, installation check, DIAMOND lookup and console scripts (no external programs needed)."""
import ast
import importlib
import os
import pkgutil
import re
import stat

import pytest

import gator_gc

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PKG = os.path.dirname(os.path.abspath(gator_gc.__file__))

# which sub-packages each sub-package may import (the dependency direction documented in docs/development.md)
ALLOWED = {
    "core": set(),
    "data": {"core"},
    "search": {"core", "data"},
    "analysis": {"core", "data", "search"},
    "output": {"core", "data", "search", "analysis"},
    "workflow": {"core", "data", "search", "analysis", "output"},
}


def _modules():
    for info in pkgutil.walk_packages(gator_gc.__path__, "gator_gc."):
        yield info.name


def test_every_module_imports():
    missing = set()
    for name in _modules():
        if name.endswith("__main__"):                       # importing it would run the program
            continue
        try:
            importlib.import_module(name)
        except ModuleNotFoundError as e:                    # an optional third-party package is absent: not a layout error
            if e.name and e.name.split(".")[0] == "gator_gc":
                raise
            missing.add(e.name)
    if missing:
        pytest.skip(f"imports checked except where {sorted(missing)} is not installed")


def test_sub_packages_only_import_downwards():
    for sub, allowed in ALLOWED.items():
        for fname in os.listdir(os.path.join(PKG, sub)):
            if not fname.endswith(".py"):
                continue
            tree = ast.parse(open(os.path.join(PKG, sub, fname)).read())
            for node in ast.walk(tree):
                if isinstance(node, ast.ImportFrom) and node.level >= 2 and node.module:
                    target = node.module.split(".")[0]
                    if target in ALLOWED:
                        assert target in allowed, f"{sub}/{fname} imports from {target}: layering violated"


def test_version_has_a_single_source():
    from gator_gc.core.config import VERSION

    assert re.fullmatch(r"\d+\.\d+\.\d+", gator_gc.__version__)
    assert VERSION == "v" + gator_gc.__version__
    text = open(os.path.join(ROOT, "pyproject.toml")).read()
    assert 'dynamic = ["version"]' in text and 'attr = "gator_gc.__version__"' in text
    assert not re.search(r'(?m)^version\s*=\s*"\d', text)            # no second hard-coded version


def test_bundled_hmm_library_is_present():
    from gator_gc.core.config import modular_domains_hmmdb

    path = modular_domains_hmmdb()
    assert os.path.getsize(path) > 1000 and open(path).read(5).startswith("HMMER")


def test_console_scripts_point_at_callables():
    tomllib = pytest.importorskip("tomllib") if False else None
    try:
        import tomllib
    except ImportError:                                          # Python 3.10
        tomllib = pytest.importorskip("tomli")
    data = tomllib.loads(open(os.path.join(ROOT, "pyproject.toml"), "rb").read().decode())
    scripts = data["project"]["scripts"]
    assert set(scripts) == {"gator-gc", "pre-gator-gc", "gator-gc-network", "gator-gc-genbanks", "gator-gc-neighborhoods"}
    for target in scripts.values():
        mod, func = target.split(":")
        assert callable(getattr(importlib.import_module(mod), func))
    assert data["tool"]["setuptools"]["package-data"]["gator_gc.flat"] == ["modular_domains.hmmdb", "antismash/*"]


@pytest.mark.parametrize("module,prog", [("gator_gc.cli", "gator-gc"), ("gator_gc.pre_cli", "pre-gator-gc")])
def test_version_flag(module, prog, capsys):
    with pytest.raises(SystemExit) as e:
        importlib.import_module(module).main(["--version"])
    assert e.value.code == 0
    assert capsys.readouterr().out.strip() == f"{prog} {gator_gc.__version__}"


def _fake_diamond(directory, version="2.1.9"):
    path = os.path.join(directory, "diamond")
    with open(path, "w") as fh:
        fh.write(f"#!/bin/sh\necho 'diamond version {version}'\n")
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
    return path


def test_diamond_lookup_prefers_the_environment_variable(tmp_path, monkeypatch):
    from gator_gc.core import doctor

    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    monkeypatch.delenv(doctor.ENV_DIAMOND, raising=False)
    assert doctor.find_diamond() is None and doctor.diamond_command() == "diamond"
    exe = _fake_diamond(tmp_path)
    monkeypatch.setenv(doctor.ENV_DIAMOND, exe)
    assert doctor.find_diamond() == exe and doctor.diamond_version() == "2.1.9"
    monkeypatch.setenv(doctor.ENV_DIAMOND, str(tmp_path / "missing"))        # a wrong path is reported, not silently ignored
    assert doctor.find_diamond() is None


def test_missing_diamond_gives_an_actionable_error(tmp_path, monkeypatch):
    from gator_gc.core.exceptions import ExternalToolError
    from gator_gc.search.tools import check_binaries

    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.delenv("GATOR_GC_DIAMOND", raising=False)
    with pytest.raises(ExternalToolError) as e:
        check_binaries(("diamond",))
    assert "conda install -c bioconda" in str(e.value) and "GATOR_GC_DIAMOND" in str(e.value)
    monkeypatch.setenv("GATOR_GC_DIAMOND", _fake_diamond(tmp_path))
    check_binaries(("diamond",))                                              # found through the variable


def test_doctor_report_and_exit_code(tmp_path, monkeypatch, capsys):
    from gator_gc.core import doctor

    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    monkeypatch.delenv(doctor.ENV_DIAMOND, raising=False)
    text, ok = doctor.doctor_report()
    assert not ok and "[FAIL] diamond" in text and f"GATOR-GC {gator_gc.__version__}" in text and "bundled NRPS/PKS HMMs" in text
    with pytest.raises(SystemExit) as e:                                      # same through the command line
        importlib.import_module("gator_gc.cli").main(["--doctor"])
    assert e.value.code == 1 and "FAIL" in capsys.readouterr().out
    monkeypatch.setenv(doctor.ENV_DIAMOND, _fake_diamond(tmp_path))
    text, _ = doctor.doctor_report()
    assert "[ ok ] diamond" in text and "2.1.9" in text


def test_doctor_version_parsing():
    from gator_gc.core.doctor import _parse

    assert _parse("2.1.9") == (2, 1, 9) and _parse("0.13.2") == (0, 13, 2) and _parse("3.0.0rc1") == (3, 0, 0)
    assert _parse("weird") == ()


def test_documentation_pages_exist_and_are_linked():
    docs = os.path.join(ROOT, "docs")
    index = open(os.path.join(docs, "index.md")).read()
    readme = open(os.path.join(ROOT, "README.md")).read()
    for page in sorted(os.listdir(docs)):
        if page.endswith(".md") and page != "index.md":
            assert f"({page})" in index, f"{page} missing from docs/index.md"
    for link in re.findall(r"\]\((docs/[\w.\-]+\.md)\)", readme):
        assert os.path.isfile(os.path.join(ROOT, link)), f"README links to missing {link}"
