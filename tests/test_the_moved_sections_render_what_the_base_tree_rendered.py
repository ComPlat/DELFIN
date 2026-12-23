"""The move keeps the rendered sections byte-identical to the base tree's.

A split that only moves statements owes a person the same screen: same markup,
same order, same words. The unit tests around this bundle pin *behaviour* (a
button is wired, a report is written), and behaviour assertions pass just as
happily when a stray space, a reordered row or a dropped wrapper changes what
the browser receives. This file compares the exact strings the two sections
hand the page with the strings the base tree handed the page.

The expected strings were recorded from a ``git archive origin/main`` copy by
``scratch/landfix/record_base_render.py`` -- the base tree's own code, not this
branch's -- with the same stubbed inputs used here, and are committed as
``tests/fixtures/moved_sections/origin_main_render.json``.

Host independence: the diagnostics and the security layers are stubbed, so the
comparison is over the RENDERING (which is what a refactor can break) and not
over what this machine happens to have installed. The widgets are real, the
handlers are real, and the markup is read from ``widgets.HTML.value`` -- the
string a page inserts into its DOM.

Red on the base: this file imports ``delfin.dashboard.posture_panel`` and
``delfin.dashboard.tool_health``, which the base tree does not have, so it
cannot be collected there at all.
"""

from __future__ import annotations

import json
import pathlib
import subprocess
import time

import ipywidgets as widgets

FIXTURE = (pathlib.Path(__file__).resolve().parent
           / "fixtures" / "moved_sections" / "origin_main_render.json")


def _walk(w):
    yield w
    for child in getattr(w, "children", ()) or ():
        yield from _walk(child)


def _stub_inputs(monkeypatch, tab_settings):
    """The fixed input state both trees are rendered with."""
    from delfin.agent import security_posture as sp

    monkeypatch.setattr(sp, "posture", lambda *a, **k: [
        sp.Layer(key="filesystem_cage", label="filesystem cage", state="active",
                 detail="bwrap holds each command a shell starts"),
        sp.Layer(key="command_network", label="command network",
                 state="unavailable", detail="no socket guard"),
    ], raising=True)
    monkeypatch.setattr(sp, "source_of_this_process", lambda *a, **k: "",
                        raising=True)
    monkeypatch.setattr(sp, "exceptions_in_settings", lambda *a, **k: [],
                        raising=True)
    monkeypatch.setattr(tab_settings, "collect_runtime_diagnostics",
                        lambda *a, **k: [
                            {"name": "xtb", "status": "ok", "detail": "6.7.1"},
                            {"name": "crest", "status": "missing", "detail": ""},
                        ], raising=True)

    real_run = subprocess.run

    def _no_pip_outdated(args, *a, **k):
        argv = [str(x) for x in args]
        if (len(argv) >= 4 and "pip" in argv[:3] and "list" in argv
                and "--outdated" in argv):
            return subprocess.CompletedProcess(args, 0, stdout="", stderr="")
        return real_run(args, *a, **k)

    monkeypatch.setattr(subprocess, "run", _no_pip_outdated)


def _rendered(tmp_path, monkeypatch):
    """``{"posture": ..., "health": ...}`` -- the two sections' painted markup."""
    from delfin.dashboard import tab_settings
    from delfin.dashboard.context import DashboardContext

    _stub_inputs(monkeypatch, tab_settings)
    for name in ("calc", "archive", "office", "home"):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda *a, **k: None
    tab, _refs = tab_settings.create_tab(ctx)

    def _values():
        return [w.value for w in _walk(tab) if isinstance(w, widgets.HTML)]

    before = _values()
    for button in _walk(tab):
        if isinstance(button, widgets.Button) and button.description == "Refresh QM status":
            button.click()
            break
    time.sleep(2.0)
    after = _values()
    written = [v for v in after if v not in before]

    posture = next((v for v in after
                    if "An unattended run is REFUSED" in v
                    or "No layer refuses an unattended" in v
                    or "Security posture unavailable" in v), None)
    health = next((v for v in written
                   if "<span" in v and "font-size:0.9em" in v), None)
    return {"posture": posture, "health": health}


def test_both_moved_sections_render_exactly_what_the_base_tree_rendered(
        tmp_path, monkeypatch):
    """The markup a person receives is byte-identical to ``origin/main``'s.

    An input that would make this fail: any changed character in either
    section's output -- a reordered layer row, a dropped wrapper ``div``, a
    reformatted style attribute, a reworded label.
    """
    assert FIXTURE.exists(), f"the recorded base render is missing: {FIXTURE}"
    expected = json.loads(FIXTURE.read_text())
    got = _rendered(tmp_path, monkeypatch)

    for section in ("posture", "health"):
        assert expected[section], f"the fixture records no {section} render"
        assert got[section] is not None, (
            f"the {section} section painted nothing -- there is nothing to "
            "compare, which is itself a change a person would see")
        if got[section] != expected[section]:
            # Name the first difference, so a failure is actionable without
            # pasting two long HTML strings.
            a, b = expected[section], got[section]
            at = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y),
                      min(len(a), len(b)))
            raise AssertionError(
                f"the {section} section's markup changed (first difference at "
                f"character {at}; base len {len(a)}, branch len {len(b)})\n"
                f"  base:   ...{a[max(0, at - 60):at + 60]!r}\n"
                f"  branch: ...{b[max(0, at - 60):at + 60]!r}")
