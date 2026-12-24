"""A rerun runs the ORCA the tool lookup finds, not only one on PATH."""

from __future__ import annotations

import os

import pytest

from delfin import qm_runtime
from delfin.agent import run_rerun


@pytest.fixture
def orca_off_path(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    empty = tmp_path / "empty-path"
    empty.mkdir()
    monkeypatch.setenv("PATH", str(empty))
    for var in ("ORCA_BINARY", "ORCA_PATH", "DELFIN_ORCA_BINARY"):
        monkeypatch.delenv(var, raising=False)
    install = tmp_path / "orca-install"
    install.mkdir()
    orca = install / "orca"
    orca.write_text("#!/bin/sh\nexit 0\n")
    orca.chmod(0o755)
    qm_runtime.clear_resolver_cache()
    yield orca
    qm_runtime.clear_resolver_cache()


def test_the_lookup_module_has_the_function_the_rerun_imports():
    from delfin.qm_runtime import find_tool_executable  # noqa: F401


def test_a_rerun_takes_orca_binary(orca_off_path, monkeypatch):
    monkeypatch.setenv("ORCA_BINARY", str(orca_off_path))
    qm_runtime.clear_resolver_cache()
    found = run_rerun._executable("orca")
    assert found and os.path.samefile(found, orca_off_path)
