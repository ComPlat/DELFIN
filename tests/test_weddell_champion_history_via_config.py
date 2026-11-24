# SYNTHETIC test fixture written for DELFIN -- not ORCA output
"""WEDDELL_CHAMPION_HISTORY routes through delfin/weddell/_config.py.

The port eye reads the champion-best envelope (champion / beats_champion
columns) from an optional TSV whose path comes from WEDDELL_CHAMPION_HISTORY.
The path must be resolvable through the weddell config accessor (so it is
documented and validated in one place); unset -> None and the columns stay
None.
"""
import importlib
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
_weddell = pytest.importorskip("delfin.weddell", reason="delfin.weddell not importable")


def _clean(monkeypatch):
    monkeypatch.delenv("WEDDELL_CHAMPION_HISTORY", raising=False)


def test_unset_returns_none(monkeypatch):
    _clean(monkeypatch)
    cfg = importlib.import_module("delfin.weddell._config")
    assert cfg.champion_history() is None


def test_set_returns_path(monkeypatch, tmp_path):
    _clean(monkeypatch)
    p = tmp_path / "best_hist.tsv"
    monkeypatch.setenv("WEDDELL_CHAMPION_HISTORY", str(p))
    cfg = importlib.import_module("delfin.weddell._config")
    assert cfg.champion_history() == str(p)


def test_empty_string_is_none(monkeypatch):
    _clean(monkeypatch)
    monkeypatch.setenv("WEDDELL_CHAMPION_HISTORY", "")
    cfg = importlib.import_module("delfin.weddell._config")
    assert cfg.champion_history() is None


def test_eye_takes_the_history_path_from_the_environment(monkeypatch, tmp_path):
    """eye._CHAMPION_BEST_HIST follows WEDDELL_CHAMPION_HISTORY at import (set -> path, unset -> None)."""
    eye = importlib.import_module("delfin.weddell.eye")
    p = tmp_path / "best_hist.tsv"
    try:
        monkeypatch.setenv("WEDDELL_CHAMPION_HISTORY", str(p))
        assert importlib.reload(eye)._CHAMPION_BEST_HIST == str(p)
        monkeypatch.delenv("WEDDELL_CHAMPION_HISTORY")
        assert importlib.reload(eye)._CHAMPION_BEST_HIST is None
    finally:
        monkeypatch.delenv("WEDDELL_CHAMPION_HISTORY", raising=False)
        importlib.reload(eye)
