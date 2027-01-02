"""Defects in the Calc NMR panel, evidence freshness, the
gateway's schedule news feed, blank-separated multi-frame XYZ and the REPL
box viewport.

Each test pins one behaviour that was wrong on main and is right after the
fix; the fix is at the cause in the module the product path reaches.
"""

from __future__ import annotations

import asyncio
import os
import pathlib
import subprocess

import pytest


# ---------------------------------------------------------------------------
# 1. Calc NMR: charge and multiplicity reach the generated input
# ---------------------------------------------------------------------------

def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()) or ():
        yield from _walk(child)


def _calc_nmr_panel(tab):
    """The Calc NMR panel itself, not the neighbouring CENSO/ANMR panel
    (which already had its own Charge/Mult widgets)."""
    for widget in _walk(tab):
        kids = getattr(widget, "children", None)
        if kids and type(kids[0]).__name__ == "HTML" \
                and "<b>Calc NMR</b>" in str(getattr(kids[0], "value", "")):
            return widget
    raise AssertionError("Calc NMR panel not found in the tab")


def test_calc_nmr_input_carries_the_species_charge_and_multiplicity():
    from delfin.dashboard.tab_calculations_browser import build_calc_nmr_input

    inp = build_calc_nmr_input(
        ["C 0.0 0.0 0.0", "H 0.0 0.0 1.0"],
        pal=4, maxcore=2000, solvent="chloroform",
        charge=1, multiplicity=2,
    )
    assert "* xyz 1 2" in inp


def test_calc_nmr_panel_offers_charge_and_multiplicity_widgets(tmp_path, monkeypatch):
    widgets = pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_calculations_browser
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    monkeypatch.setattr(pathlib.Path, "home", lambda: tmp_path / "home")
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = lambda *a, **k: None
    tab, _refs = tab_calculations_browser.create_tab(ctx)
    panel = _calc_nmr_panel(tab)
    descriptions = {getattr(w, "description", None) for w in _walk(panel)}
    assert "Charge" in descriptions
    assert "Mult" in descriptions


# ---------------------------------------------------------------------------
# 3. evidence_freshness: a git C-quoted dirty path is dequoted correctly
# ---------------------------------------------------------------------------

def _git(repo, *args):
    env = {
        "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
        "GIT_CONFIG_GLOBAL": "/dev/null",
        "GIT_CONFIG_SYSTEM": "/dev/null",
        "GIT_CONFIG_NOSYSTEM": "1",
        "GIT_CONFIG_COUNT": "1",
        "GIT_CONFIG_KEY_0": "safe.directory",
        "GIT_CONFIG_VALUE_0": "*",
        "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
        "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
    }
    subprocess.run(["git", "-C", str(repo), *args], check=True,
                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)


def test_a_dirty_non_ascii_file_is_not_marked_gone(tmp_path):
    from delfin.agent.evidence_freshness import fingerprint

    (tmp_path / "pkg").mkdir()
    (tmp_path / "pkg" / "café.py").write_text("X = 1\n")
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-qm", "init")
    (tmp_path / "pkg" / "café.py").write_text("X = 2\n")

    fp = fingerprint(tmp_path)
    assert "pkg/café.py" in fp["files"], fp["files"]
    assert fp["files"]["pkg/café.py"] != "gone"


# ---------------------------------------------------------------------------
# 4. Calc NMR submit refuses a multi-frame trajectory
# ---------------------------------------------------------------------------

def test_calc_nmr_submit_refuses_a_multi_frame_xyz(tmp_path, monkeypatch):
    widgets = pytest.importorskip("ipywidgets")
    from delfin.dashboard import tab_calculations_browser
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    xyz = tmp_path / "calc" / "traj.xyz"
    xyz.write_text(
        "3\nframe 1\nH 0 0 0\nH 0 0 1\nH 0 1 0\n\n"
        "3\nframe 2\nH 0 0 0\nH 0 0 2\nH 0 2 0\n"
    )
    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    monkeypatch.setattr(pathlib.Path, "home", lambda: tmp_path / "home")
    ctx = DashboardContext(
        calc_dir=tmp_path / "calc",
        archive_dir=tmp_path / "archive",
        office_dir=tmp_path / "office",
    )
    ctx.run_js = lambda *a, **k: None
    submitted = []

    class Backend:
        def submit_orca(self, **kw):
            submitted.append(kw)
            raise AssertionError("a multi-frame xyz was submitted as an NMR job")

    ctx.backend = Backend()
    tab, refs = tab_calculations_browser.create_tab(ctx)
    refs["calc_list_directory"]()
    file_list = refs["calc_file_list"]
    label = next(opt for opt in file_list.options if "traj.xyz" in str(opt))
    file_list.value = (label,)
    panel = _calc_nmr_panel(tab)
    submit_btn = next(w for w in _walk(panel)
                      if isinstance(w, widgets.Button) and getattr(w, "description", "") == "Submit")
    submit_btn.click()
    assert submitted == [], "the submit was attempted for a multi-frame xyz"


# ---------------------------------------------------------------------------
# 5. gateway schedule_news: an unsent run is not advanced past
# ---------------------------------------------------------------------------

def test_schedule_news_does_not_advance_past_an_unsent_run(tmp_path, monkeypatch):
    from delfin.messenger import store
    from delfin.messenger.gateway import Rooms

    monkeypatch.setenv("DELFIN_MESSENGER_DIR", str(tmp_path / "m"))
    monkeypatch.setenv("DELFIN_MESSENGER_LABEL", "Pi")
    monkeypatch.setenv("DELFIN_MESSENGER_LANG", "de")
    store.save("7")
    store.put_room("#10", "s1", "t", owner="7", ready=True)

    class Daemon:
        def __init__(self):
            self.sent = []
            self.groups = []

        async def send_chat(self, chat, text):
            self.sent.append((chat, text))
            return {"chatItems": []}

        async def create_group(self, title):
            self.groups.append(title)
            return "#500"

        async def invite(self, chat, owner):
            pass

    class Bridge:
        def __init__(self):
            self.runs = []
            self.calls = []

        def ask(self, command):
            self.calls.append(command)
            if command["cmd"] == "schedules":
                after = int(command.get("after") or 0)
                return {"ok": True, "host": "pi", "schedules": [],
                        "runs": [r for r in self.runs if r["seq"] > after],
                        "last": max([r["seq"] for r in self.runs] or [0])}
            raise AssertionError(command)

    daemon, bridge = Daemon(), Bridge()
    rooms = Rooms(daemon, bridge)
    asyncio.run(rooms.handle({"chat": "@7", "text": "zeitpläne", "sender": "7", "id": "1"}))
    chat = store.schedules_room()
    # First look: learns the head, reports no backlog.
    bridge.runs.append({"seq": 1, "id": 3, "status": "done", "text": "alt",
                        "costUsd": 0.0, "task": "Jobs", "when": "täglich 07:30",
                        "notify": "always"})
    asyncio.run(rooms.schedule_news())
    assert store.schedule_seq() == 1
    bridge.runs.append({"seq": 2, "id": 3, "status": "done", "text": "neu",
                        "costUsd": 0.0, "task": "Jobs", "when": "täglich 07:30",
                        "notify": "always"})
    # The send is refused while the run is wanted: the seq must NOT advance.
    monkeypatch.setattr(rooms, "_may_send", lambda _chat: False)
    asyncio.run(rooms.schedule_news())
    assert store.schedule_seq() == 1, "the seq advanced past an unsent run"
    # Once sending is allowed the same run is still reported.
    monkeypatch.setattr(rooms, "_may_send", lambda _chat: True)
    asyncio.run(rooms.schedule_news())
    assert any("neu" in text for _c, text in daemon.sent), daemon.sent


# ---------------------------------------------------------------------------
# 6. blank-separated multi-frame XYZ keeps every frame
# ---------------------------------------------------------------------------

def test_blank_separated_frames_all_parse():
    from delfin.dashboard.xyz_frames import parse_xyz_frames

    text = (
        "3\nframe 1\nH 0 0 0\nH 0 0 1\nH 0 1 0\n\n"
        "3\nframe 2\nH 0 0 0\nH 0 0 2\nH 0 2 0\n"
    )
    frames = parse_xyz_frames(text)
    assert len(frames) == 2
    assert frames[1][0] == "frame 2"


# ---------------------------------------------------------------------------
# 7. repl_box viewport keeps the bottom rule with a status row present
# ---------------------------------------------------------------------------

def test_viewport_with_status_keeps_the_bottom_rule():
    from delfin.agent.repl_box import render_box, viewport

    view = render_box("a\nb\nc\nd\ne\nf\ng\n", cursor=0, width=40,
                      hint="esc · /help", status="running suite")
    win = viewport(view, 3)
    rule = view.rows[0]
    assert rule in win.rows[1:], "the bottom rule survives the window"
    rule_index = win.rows.index(rule, 1)
    assert any("running suite" in r for r in win.rows[rule_index + 1:]), \
        "the status row sits below the bottom rule, not in its place"
    assert win.rows[-1].strip().endswith("/help"), "the hint stays last"
