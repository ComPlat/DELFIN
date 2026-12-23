"""Every field the moved health report draws is drawn from the real handlers.

``_health_html``, ``_check_tools`` and ``_repair_tools`` live inside
``tool_health.install()`` after the move, and each has one conditional that
decides what a person sees: the row's ``why`` line, its ``fix`` suggestion, the
closing note, the Repair button's own "nothing to do" guard, and the command a
repair prints. A mutation that negates one of those conditionals changes what
the pane says and nothing else, so only a test that reads the pane catches it.

These drive the handlers the tab wires to its buttons -- not a copy of the
formatting, and not the closure directly, which is not reachable from outside.
"""

from __future__ import annotations

import threading
import time

import pytest

import ipywidgets as widgets

#: How long a handler's worker thread may take before the test calls it stuck.
#: Short on purpose: a mutation that breaks a pane update makes the press wait
#: out this budget, and the land stage kills a mutant run at 300 s -- a test
#: that hangs under mutation measures nothing, so it must fail fast instead.
_BUDGET_S = 5


def _settings_tab(tmp_path, monkeypatch):
    """``create_tab`` on a throwaway dashboard with the slow index query stubbed."""
    from delfin.dashboard import tab_settings
    from delfin.dashboard.context import DashboardContext
    import subprocess

    for name in ("calc", "archive", "office", "home"):
        (tmp_path / name).mkdir(exist_ok=True)

    real_run = subprocess.run

    def _no_pip_outdated(args, *a, **k):
        argv = [str(x) for x in args]
        if (len(argv) >= 4 and "pip" in argv[:3] and "list" in argv
                and "--outdated" in argv):
            return subprocess.CompletedProcess(args, 0, stdout="", stderr="")
        return real_run(args, *a, **k)

    monkeypatch.setattr(subprocess, "run", _no_pip_outdated)
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    tab, _refs = tab_settings.create_tab(ctx)
    return tab


def _walk(widget):
    yield widget
    for child in getattr(widget, "children", ()) or ():
        yield from _walk(child)


def _button(root, description):
    for w in _walk(root):
        if isinstance(w, widgets.Button) and w.description == description:
            return w
    raise LookupError(description)


def _html_values(root):
    return {id(w): w.value for w in _walk(root) if isinstance(w, widgets.HTML)}


def _after_press(tab, button, before, *, also=None):
    """Press *button* and return the panes it wrote, waiting for the thread."""
    button.click()
    deadline = time.time() + _BUDGET_S
    while time.time() < deadline:
        now = _html_values(tab)
        if any(now.get(k) != before.get(k) for k, v in now.items()):
            if also is None or also():
                return [v for k, v in now.items() if before.get(k) != v], now
        time.sleep(0.05)
    raise AssertionError(
        f"pressing {button.description!r} wrote no pane within {_BUDGET_S}s "
        "-- the handler the tab wired did not run, or it wrote nothing")


def _row(**kw):
    """A real ``qm_health.ToolHealth`` -- the type the handlers read."""
    from delfin import qm_health

    return qm_health.ToolHealth(**kw)


@pytest.fixture(autouse=True)
def _in_a_scratch_directory(tmp_path, monkeypatch):
    """Build from a scratch cwd: the status scan leaves a file where it runs."""
    monkeypatch.chdir(tmp_path)


def test_the_report_says_why_a_tool_is_broken_and_what_would_fix_it(
        tmp_path, monkeypatch):
    """``row.why`` and ``row.fix`` reach the pane (two conditionals)."""
    from delfin import qm_health

    broken = _row(name="xtb", label="xtb", level="fail", present=True,
                  why="the binary exited 127", fix="install the C library",
                  repair="install")
    monkeypatch.setattr(qm_health, "check_tools", lambda *a, **k: [broken])
    monkeypatch.setattr(qm_health, "probe_environment", lambda *a, **k: {})

    tab = _settings_tab(tmp_path, monkeypatch)
    before = _html_values(tab)
    written, _ = _after_press(tab, _button(tab, "Check tools"), before)
    assert written, "pressing 'Check tools' wrote nothing into the tab"
    report = max(written, key=len)

    assert "the binary exited 127" in report, (
        "a row's `why` no longer reaches the report -- the person is told a "
        "tool is broken and not why\n" + report[:800])
    assert "install the C library" in report, (
        "a row's `fix` no longer reaches the report -- the suggestion the "
        "check computed is dropped\n" + report[:800])


def test_the_report_ends_with_its_note(tmp_path, monkeypatch):
    """The closing note is drawn when there is one."""
    from delfin import qm_health

    fine = _row(name="xtb", label="xtb", level="ok", present=True, healthy=True)
    monkeypatch.setattr(qm_health, "check_tools", lambda *a, **k: [fine])
    monkeypatch.setattr(qm_health, "probe_environment", lambda *a, **k: {})

    tab = _settings_tab(tmp_path, monkeypatch)
    before = _html_values(tab)
    written, _ = _after_press(tab, _button(tab, "Check tools"), before)
    assert written, "pressing 'Check tools' wrote nothing into the tab"
    report = max(written, key=len)

    assert "Everything that was asked, answered." in report, (
        "the report's closing note is gone -- `note` is no longer drawn\n"
        + report[:800])


def test_the_report_names_the_environment_warnings_it_was_given(
        tmp_path, monkeypatch):
    """A warning from ``probe_environment`` is drawn under the rows."""
    from delfin import qm_health

    fine = _row(name="xtb", label="xtb", level="ok", present=True, healthy=True)
    monkeypatch.setattr(qm_health, "check_tools", lambda *a, **k: [fine])
    monkeypatch.setattr(qm_health, "probe_environment",
                        lambda *a, **k: {"warnings": ["OMP_NUM_THREADS is 1"]})

    tab = _settings_tab(tmp_path, monkeypatch)
    before = _html_values(tab)
    written, _ = _after_press(tab, _button(tab, "Check tools"), before)
    assert written, "pressing 'Check tools' wrote nothing into the tab"
    report = max(written, key=len)

    assert "OMP_NUM_THREADS is 1" in report, (
        "a condition warning no longer reaches the report\n" + report[:800])


def test_repair_prints_the_command_it_ran(tmp_path, monkeypatch):
    """A repair shows the command line, not only the tool's name."""
    from delfin import qm_health

    broken = _row(name="xtb", label="xtb", level="fail", present=True,
                  why="not found", repair="install")
    monkeypatch.setattr(qm_health, "check_tools", lambda *a, **k: [broken])
    monkeypatch.setattr(qm_health, "probe_environment", lambda *a, **k: {})
    monkeypatch.setattr(qm_health, "repair_command",
                        lambda name, action: ["micromamba", "install", "-y", "xtb"])
    monkeypatch.setattr(qm_health, "repair_tool",
                        lambda *a, **k: {"status": "ok", "lines": []})

    tab = _settings_tab(tmp_path, monkeypatch)
    before = _html_values(tab)
    _after_press(tab, _button(tab, "Check tools"), before)

    repair = _button(tab, "Repair")
    assert repair.disabled is False, "the check found a repair but left Repair off"
    mid = _html_values(tab)
    written, _ = _after_press(tab, repair, mid, also=lambda: repair.disabled is False)
    assert written, "pressing 'Repair' wrote nothing into the tab"
    report = max(written, key=len)

    assert "micromamba install -y xtb" in report, (
        "the repair no longer prints the command it ran -- a person cannot "
        "see what was executed\n" + report[:800])


def test_repair_with_nothing_to_do_touches_nothing(tmp_path, monkeypatch):
    """Pressing Repair before any check writes nothing (the empty-rows guard)."""
    from delfin import qm_health

    called = []
    monkeypatch.setattr(qm_health, "repair_tool",
                        lambda *a, **k: called.append(a) or {"status": "ok"})

    tab = _settings_tab(tmp_path, monkeypatch)
    repair = _button(tab, "Repair")
    before = _html_values(tab)
    repair.click()
    time.sleep(1.0)
    after = _html_values(tab)

    assert after == before, (
        "pressing 'Repair' with nothing checked wrote into the tab\n"
        + str([v for k, v in after.items() if before.get(k) != v])[:600])
    assert not called, "pressing 'Repair' with no rows ran a repair anyway"


def test_a_second_repair_press_while_one_runs_does_nothing(tmp_path, monkeypatch):
    """The running guard: a second press does not start a second repair."""
    from delfin import qm_health

    broken = _row(name="xtb", label="xtb", level="fail", present=True,
                  why="not found", repair="install")
    monkeypatch.setattr(qm_health, "check_tools", lambda *a, **k: [broken])
    monkeypatch.setattr(qm_health, "probe_environment", lambda *a, **k: {})
    monkeypatch.setattr(qm_health, "repair_command", lambda n, a: ["true"])

    entered = threading.Event()
    release = threading.Event()
    calls = []

    def _slow_repair(*a, **k):
        calls.append(a)
        entered.set()
        release.wait(10)
        return {"status": "ok", "lines": []}

    monkeypatch.setattr(qm_health, "repair_tool", _slow_repair)

    tab = _settings_tab(tmp_path, monkeypatch)
    _after_press(tab, _button(tab, "Check tools"), _html_values(tab))

    repair = _button(tab, "Repair")
    repair.click()
    try:
        assert entered.wait(10), "the first repair never started"

        repair.click()      # second press while the first is still in `work`
    finally:
        release.set()       # never leave the worker blocked on a failed assert
    deadline = time.time() + _BUDGET_S
    while time.time() < deadline and repair.disabled:
        time.sleep(0.05)

    assert len(calls) == 1, (
        f"a second press while a repair ran started another one ({len(calls)} "
        "repairs) -- the running guard is gone")


def _row_of(root, tool):
    """The HBox row the box draws for *tool* -- found by its own label.

    The row is ``HBox([label, install_button])``, and ``label`` is an
    ``widgets.HTML`` naming the tool. Looking the row up by its label (not by
    its button) is what lets the assertion below say which row the button is on.
    """
    for w in _walk(root):
        kids = list(getattr(w, "children", ()) or ())
        for child in kids:
            value = str(getattr(child, "value", ""))
            if isinstance(child, widgets.HTML) and f"<b>{tool}</b>" in value:
                return kids
    raise LookupError(tool)


def _descriptions_in(kids):
    return [w.description for w in kids if isinstance(w, widgets.Button)]


def test_an_uninstalled_tool_with_a_known_installer_gets_an_install_button(
        tmp_path, monkeypatch):
    """The refresh path offers Install ON THE ROW of the tool that is missing.

    The assertion is written per row, not as a count: a count of one Install
    button is also true when the button sits on the *installed* tool's row (the
    condition read backwards), which is the mutation this test exists for. So
    the missing tool's own row must carry the Install button and the installed
    tool's row must not.
    """
    from delfin.dashboard import tab_settings

    def _fake_diagnostics(*_a, **_k):
        return [
            {"name": "xtb", "status": "missing", "detail": "not on PATH"},
            {"name": "crest", "status": "ok", "detail": "6.0"},
        ]

    monkeypatch.setattr(tab_settings, "collect_runtime_diagnostics",
                        _fake_diagnostics, raising=True)
    tab = _settings_tab(tmp_path, monkeypatch)
    # The rows are drawn by the refresh handler, not at build time.
    _button(tab, "Refresh QM status").click()
    time.sleep(1.0)

    missing_row = _descriptions_in(_row_of(tab, "xtb"))
    installed_row = _descriptions_in(_row_of(tab, "crest"))

    assert "Install" in missing_row, (
        "the missing tool's row carries no Install button -- a tool that is "
        "absent and has a known installer cannot be installed from here "
        f"(its row holds: {missing_row})")
    assert "Install" not in installed_row, (
        "the INSTALLED tool's row carries an Install button -- the condition "
        f"is read backwards (its row holds: {installed_row})")


def test_no_install_button_for_a_tool_with_no_known_installer(
        tmp_path, monkeypatch):
    """A missing tool with no installer entry gets no Install button on its row."""
    from delfin.dashboard import tab_settings

    def _fake_diagnostics(*_a, **_k):
        return [{"name": "censo", "status": "missing", "detail": "not on PATH"}]

    monkeypatch.setattr(tab_settings, "collect_runtime_diagnostics",
                        _fake_diagnostics, raising=True)
    tab = _settings_tab(tmp_path, monkeypatch)
    _button(tab, "Refresh QM status").click()
    time.sleep(1.0)

    row = _descriptions_in(_row_of(tab, "censo"))
    assert "Install" not in row, (
        "a tool with no known installer got an Install button that cannot "
        f"work (its row holds: {row})")
