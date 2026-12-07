"""The metasearch's switch is described as the key that exists.

Measured 2026-12-05 (PR #1070 review, reworked here): the docstring,
``pyproject.toml`` and ``LICENSE_GUARD.md`` all said the metasearch is switched
on "in the Settings tab", and there is no such control -- ``grep`` over
``delfin/`` finds no widget, setting or label for it. The switch that exists is
the settings key ``agent.web_metasearch`` or ``DELFIN_WEB_METASEARCH=on``.

A person who reads "Settings tab" goes looking for a control that is not
there; a person who reads the key can turn it on. This test holds the text to
the code.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

import pytest

from delfin.agent import search_sources as ss

_REPO = Path(__file__).resolve().parents[1]
_SOURCES = [
    _REPO / "pyproject.toml",
    _REPO / "LICENSE_GUARD.md",
    Path(ss.__file__),
]


@pytest.mark.parametrize("path", _SOURCES, ids=lambda p: p.name)
def test_the_metasearch_is_not_described_as_a_settings_tab_control(path):
    """RED on the base: all three files sent the reader to a Settings tab."""
    text = path.read_text(encoding="utf-8")
    offending = [line.strip() for line in text.splitlines()
                 if re.search(r"Settings tab", line)]
    assert not offending, f"{path.name} points at a control that does not exist: {offending}"


def test_the_key_that_does_switch_it_on_is_named_and_works(monkeypatch):
    """The control: the replacement wording is not just an absence. The key it
    names is the one ``metasearch_enabled`` reads, and setting it switches the
    metasearch on."""
    for path in _SOURCES:
        assert "agent.web_metasearch" in path.read_text(encoding="utf-8"), path.name

    monkeypatch.delenv("DELFIN_WEB_METASEARCH", raising=False)
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: {"agent": {"web_metasearch": True}})
    assert ss.metasearch_enabled() is True

    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: {"agent": {}})
    assert ss.metasearch_enabled() is False

    monkeypatch.setenv("DELFIN_WEB_METASEARCH", "on")
    assert ss.metasearch_enabled() is True


def test_there_really_is_no_settings_widget_for_it():
    """Why the wording had to change: the dashboard has no control named after
    it. A future control may add one, and then this test should be the thing
    that is updated -- together with the wording it contradicts."""
    hits = []
    for path in ( _REPO / "delfin").rglob("*.py"):
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        if "web_metasearch" in text or "Web metasearch" in text:
            hits.append(path.relative_to(_REPO).as_posix())
    assert hits == ["delfin/agent/search_sources.py"], (
        "a settings control now mentions the metasearch -- update the wording "
        f"test, it was written when there was none: {hits}")
