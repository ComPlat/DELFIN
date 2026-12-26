"""The guard floor's cache key watches a venv's own site-packages.

``land_base.interpreter_id`` resolved the interpreter's path BEFORE taking its
prefix. A venv's ``bin/python`` links to the base interpreter, so the prefix
was the base environment's and the venv's own ``site-packages`` -- where
pytest and the tests' imports live -- was in no watched directory (measured on
origin/main 892d55cc1: two venvs on one base gave the same id). Two venvs
shared one cache entry, and an install into a venv left its key unchanged, so
a floor measured under other packages was reused.
"""
from __future__ import annotations

import os
import sys
import time

import pytest

from delfin.agent.swarm import land_base

SHA = "a" * 40
FILES = ["tests/test_every_x.py"]


def _venv(root, name):
    venv = root / name
    (venv / "bin").mkdir(parents=True)
    site = venv / "lib" / "python3.11" / "site-packages"
    site.mkdir(parents=True)
    os.symlink(os.path.realpath(sys.executable), venv / "bin" / "python")
    return venv / "bin" / "python", site


@pytest.fixture
def venvs(tmp_path):
    return _venv(tmp_path, "v1"), _venv(tmp_path, "v2")


def test_two_venvs_on_one_base_have_two_keys(venvs):
    (py1, _), (py2, _) = venvs
    assert land_base.cache_key(SHA, FILES, str(py1), {}) != \
        land_base.cache_key(SHA, FILES, str(py2), {})


def test_the_venvs_own_site_packages_is_watched(venvs):
    (py1, site1), _ = venvs
    watched = [entry[0] for entry in land_base.interpreter_id(str(py1))["site"]]
    assert str(site1) in watched


def test_an_install_into_the_venv_changes_its_key(venvs):
    (py1, site1), _ = venvs
    before = land_base.cache_key(SHA, FILES, str(py1), {})
    stamp = site1.stat().st_mtime_ns
    (site1 / "newpkg").mkdir()
    if site1.stat().st_mtime_ns == stamp:      # a coarse-clock filesystem
        time.sleep(0.05)
        os.utime(site1)
    assert land_base.cache_key(SHA, FILES, str(py1), {}) != before


def test_the_same_interpreter_keeps_its_key(venvs):
    """Control: nothing changed, the key is stable (a hit stays a hit), and
    the base interpreter's own site-packages is still watched."""
    (py1, _), _ = venvs
    assert land_base.cache_key(SHA, FILES, str(py1), {}) == \
        land_base.cache_key(SHA, FILES, str(py1), {})
    base = land_base.interpreter_id(os.path.realpath(sys.executable))
    via_venv = land_base.interpreter_id(str(py1))
    assert set(map(tuple, base["site"])) <= set(map(tuple, via_venv["site"]))
