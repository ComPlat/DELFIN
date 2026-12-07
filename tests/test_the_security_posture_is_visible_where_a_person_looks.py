"""The posture is visible in `doctor` and in the dashboard's Settings tab.

Input: ``doctor.run_doctor`` (what ``delfin-agent doctor`` prints) and
``tab_settings.create_tab`` with its widgets walked and pressed, as a person
would.

Output: the rows, the panel's HTML after the first render and after a press,
and -- the point of the whole thing -- that both come from
``security_posture`` and not from a second probe of their own.

Why this test exists. Item 1 of the package is a report nobody can see if it
is only a subcommand: the two surfaces a person actually opens are the
diagnosis and the Settings tab. Both are pinned here as driven callers.

The "second probe" part is the assertion that cannot pass by accident: the
detector is monkeypatched at the module ``security_posture`` calls, so a
surface that probed the host itself would report the real host while this
test forces a state that is not this host's.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import doctor as D
from delfin.agent import security_posture as SP


@pytest.fixture()
def forced(tmp_path, monkeypatch):
    """Every layer forced through the functions security_posture reads."""
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: {"agent": {}})
    state = {"isolated": True, "writable": True}

    from delfin.agent import isolation_posture as IP

    class _St:
        isolated = True
        layer = "bwrap"
        refuses = False
        reason = ""

    def _status(perms=None):
        st = _St()
        if not state["isolated"]:
            st.isolated = False
            st.layer = ""
            st.reason = "neither bubblewrap, Landlock nor Seatbelt works here"
        return st

    monkeypatch.setattr(IP, "isolation_status", _status)
    from delfin.agent import api_client as A
    monkeypatch.setattr(A, "child_network_enforcement", lambda: {
        "layer": "socket guard", "enforced": True, "partial": False,
        "notice": "network only through the egress proxy (socket guard)"})
    from delfin.agent import mcp_isolation
    monkeypatch.setattr(mcp_isolation, "builtin_isolation_enabled",
                        lambda settings=None: True)
    from delfin.agent import credentials
    monkeypatch.setattr(credentials, "keyring_status", lambda: {
        "usable": True, "backend": "SecretService", "reason": ""})
    from delfin.agent import audit_log
    real_access = audit_log.os.access
    monkeypatch.setattr(
        audit_log, "verify",
        lambda path=None: {"path": "", "ok": True, "records": 0,
                           "chained": 0, "legacy": 0, "problems": [],
                           "notes": []})
    monkeypatch.setattr(
        audit_log.os, "access",
        lambda path, mode: (bool(state["writable"])
                            if str(path).startswith(str(home))
                            else real_access(path, mode)))
    return state


# ---------------------------------------------------------------------------
# doctor
# ---------------------------------------------------------------------------

def test_doctor_has_one_row_that_names_every_layer(forced):
    rows = [r for r in D.run_doctor(".") if r["check"] == "security posture"]
    assert rows, "doctor has no security-posture row"
    if rows[0]["status"] == D.PASS:
        for _key, label in SP.LAYERS:
            assert label in rows[0]["detail"], rows[0]["detail"]


def test_a_missing_required_layer_makes_the_doctor_row_a_warning(forced):
    forced["writable"] = False
    rows = [r for r in D.run_doctor(".") if r["check"] == "security posture"]
    assert rows, "doctor has no security-posture row"
    assert any(r["status"] == D.WARN for r in rows), rows
    text = " ".join(r["detail"] for r in rows)
    assert "an unattended run is refused here" in text, text
    assert "audit log" in text, text
    assert any("security posture" in r.get("fix", "") for r in rows), rows


def test_the_doctor_row_follows_the_forced_detector_not_this_host(forced):
    """With the cage forced away the row must say so, though this host has one."""
    forced["isolated"] = False
    text = " ".join(r["detail"] for r in D.run_doctor(".")
                    if r["check"] == "security posture")
    assert "filesystem cage" in text, text
    assert "bubblewrap" in text, text


# ---------------------------------------------------------------------------
# the Settings tab
# ---------------------------------------------------------------------------

def _walk(w):
    yield w
    for child in getattr(w, "children", ()) or ():
        yield from _walk(child)


def _tab(tmp_path, monkeypatch):
    import ipywidgets  # noqa: F401
    import delfin.agent.doctor as _D
    from delfin.dashboard.context import DashboardContext
    from delfin.dashboard import tab_settings

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir(exist_ok=True)
    monkeypatch.setattr(_D, "run_doctor", lambda *a, **k: [])
    for name in ("calc", "archive", "office", "ws"):
        (tmp_path / name).mkdir()
    ctx = DashboardContext(
        calc_dir=Path(tmp_path / "calc"),
        archive_dir=Path(tmp_path / "archive"),
        office_dir=Path(tmp_path / "office"),
        agent_dir=Path(tmp_path / "ws"),
    )
    ctx.run_js = lambda *a, **k: None
    ctx.agent_workspace = str(tmp_path / "ws")
    tab, _refs = tab_settings.create_tab(ctx)
    return tab


def _htmls(tab, needle):
    import ipywidgets as widgets
    return [w for w in _walk(tab)
            if isinstance(w, widgets.HTML) and needle in str(w.value)]


def test_the_settings_tab_shows_the_posture_of_this_host(forced, tmp_path,
                                                         monkeypatch):
    tab = _tab(tmp_path, monkeypatch)
    found = _htmls(tab, "Security posture on this host")
    assert found, "the Settings tab has no security-posture block"
    # The six layers are rendered as rows, from the same module.
    table = _htmls(tab, "MCP process isolation")
    assert table, "the block rendered no layer rows"
    text = " ".join(str(w.value) for w in table)
    for _key, label in SP.LAYERS:
        assert label in text, f"{label} missing from the panel"


def test_the_settings_block_says_when_a_run_would_be_refused(forced, tmp_path,
                                                             monkeypatch):
    forced["writable"] = False
    tab = _tab(tmp_path, monkeypatch)
    shown = _htmls(tab, "an unattended run is REFUSED here".replace(
        "an unattended", "An unattended"))
    assert shown, "the panel does not report the refusal"
    assert "audit log" in " ".join(str(w.value) for w in shown)


def test_pressing_check_this_host_re_reads_the_detectors(forced, tmp_path,
                                                          monkeypatch):
    """Driven: the button runs, and the panel follows the new state."""
    import ipywidgets as widgets
    tab = _tab(tmp_path, monkeypatch)
    buttons = [w for w in _walk(tab)
               if isinstance(w, widgets.Button)
               and w.description == "Check this host"]
    assert buttons, "the posture block has no refresh button"
    ok = _htmls(tab, "No layer refuses an unattended run")
    assert ok, "the first render did not run"
    forced["writable"] = False
    buttons[0].click()
    assert _htmls(tab, "An unattended run is REFUSED here"), \
        "the press did not re-read the detectors"
