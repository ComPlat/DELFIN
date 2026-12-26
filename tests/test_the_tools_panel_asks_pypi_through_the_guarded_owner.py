"""The Tools panel's "Check for newer releases" asks PyPI through the owner.

``tool_updates._pypi_latest`` used a hand-rolled ``urlopen`` with a bare
``timeout=8`` and an unbounded read. It now goes through
``source_apis.fetch_json``, the guarded owner for public fixed-host JSON
GETs. The page shows nothing of the lookup until the button is pressed, so
these tests press the real button of the real panel (``tool_updates.panel``,
the accordion the Settings tab shows) and read the status line a person
reads.

Red on origin/main: there the lookup never reaches ``source_apis.fetch_json``
and asks ``urlopen`` instead, which is planted to fail here, so the status
line says "PyPI could not be reached" where the owner's answer is expected.
"""
from __future__ import annotations

import urllib.request

import pytest

from delfin.agent import source_apis
from delfin.dashboard import tool_updates


class _NowThread:
    """threading.Thread stand-in that runs its target at start()."""

    def __init__(self, target=None, daemon=None, **_kw):
        self._target = target

    def start(self):
        self._target()


@pytest.fixture
def panel(monkeypatch):
    row = tool_updates.Row("orca_mlips", "ORCA-MLIPs", "1.0.0", "1.0.0",
                           "up_to_date")
    monkeypatch.setattr(tool_updates, "rows", lambda: [row])
    monkeypatch.setattr(tool_updates.threading, "Thread", _NowThread)

    def _no_raw_urlopen(*_a, **_kw):
        raise AssertionError("the lookup bypassed the guarded owner")

    monkeypatch.setattr(urllib.request, "urlopen", _no_raw_urlopen)
    box = tool_updates.panel()
    buttons = box.children[0].children[1].children
    check = next(b for b in buttons
                 if b.description == "Check for newer releases")
    return check, box.delfin_tools["status"]


def test_the_check_button_reports_the_release_the_owner_returned(
        panel, monkeypatch):
    asked = []

    def _owner(url, **kwargs):
        asked.append(url)
        return {"info": {"version": "9.9.9"}}

    monkeypatch.setattr(source_apis, "fetch_json", _owner)
    check, status = panel
    check.click()
    assert asked == ["https://pypi.org/pypi/orca-mlips/json"]
    assert "ORCA-MLIPs: PyPI has 9.9.9 (DELFIN pins 1.0.0)" in status.value


def test_the_check_button_reports_an_owner_refusal_as_unreachable(
        panel, monkeypatch):
    """Control (green on both trees): any failure of the lookup reads as
    "PyPI could not be reached", now also a refusal of the guarded owner."""

    def _refused(url, **kwargs):
        raise ValueError("refused to ask 'pypi.org': blocked")

    monkeypatch.setattr(source_apis, "fetch_json", _refused)
    check, status = panel
    check.click()
    assert "ORCA-MLIPs: PyPI could not be reached" in status.value
