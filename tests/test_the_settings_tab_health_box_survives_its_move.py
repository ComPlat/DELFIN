"""The settings tab's QM health box still works through its old import path.

The section that draws the QM status rows, runs the health check and applies
its repairs was moved out of ``tab_settings.create_tab`` into
``delfin/dashboard/tool_health.py``. This file pins what a person reaches from
the tab itself, so the move is a move and not a rewrite:

* the buttons still exist, still read "Check tools" and "Repair", and are
  still WIRED -- a test that only found the description would pass on a
  button attached to nothing, so the press is performed;
* pressing "Check tools" runs the health check and writes its report into a
  pane of the tab, which is the work of the moved ``_check_tools``;
* the button is disabled while the check runs and enabled again when it ends,
  which is the shared state the section used to keep in its own closure.

Everything is driven through ``tab_settings.create_tab`` -- the old import
path. The check is the real one (``collect_runtime_diagnostics``), not a stub:
it answers from this machine's own tool discovery, which is what the tab does
for a person, and its report is asserted to be a report rather than an
exception. Nothing here needs the network, a service or a live repository.

Red on the base commit: there the section is still 228 lines inside
``create_tab``'s closure, so ``delfin/dashboard/tool_health.py`` does not
exist and the first test below fails importing it.
"""
from __future__ import annotations

import os
import subprocess
import time
from pathlib import Path

import pytest

import ipywidgets as widgets

REPO = Path(__file__).resolve().parents[1]

#: How long the real health check may take before the test calls it stuck.
_CHECK_BUDGET_S = 120


@pytest.fixture(autouse=True)
def _in_a_scratch_directory(tmp_path, monkeypatch):
    """Build the tab from a scratch cwd, never from the checkout.

    Building the tab runs the real tool status scans, and one of them leaves a
    file in the working directory. That belongs in a temporary directory; the
    suite's conftest fails a test that writes into the repository, and it is
    right to.
    """
    work = tmp_path / "cwd"
    work.mkdir()
    monkeypatch.chdir(work)
    return work


def _settings_tab(tmp_path, monkeypatch):
    """``create_tab`` on a throwaway dashboard, with the slow index query short-circuited."""
    from delfin.dashboard import tab_settings
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office", "home"):
        (tmp_path / name).mkdir(exist_ok=True)

    # The status rows ask pip for outdated packages: a network index query that
    # costs minutes on a slow index and is not the health check under test.
    # Only that one argv is answered, as an unreachable index would; every
    # other subprocess call runs for real.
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
    """``{id: value}`` for every HTML pane, so a press can be seen to write."""
    return {id(w): w.value for w in _walk(root) if isinstance(w, widgets.HTML)}


def test_the_health_box_is_now_a_module_of_its_own(tmp_path, monkeypatch):
    """The section moved out of ``create_tab`` -- and ``create_tab`` CALLS it.

    An import is not a caller, so the build is watched: ``install`` is wrapped,
    the tab is built, and the wrapper must have been reached with the QM tool
    set and the widgets the rows are drawn into.
    """
    from delfin.dashboard import tab_settings, tool_health

    assert tool_health.install.__module__ == "delfin.dashboard.tool_health"
    assert [f.name for f in (tool_health.Handlers.__dataclass_fields__ or {}).values()] == [
        "refresh_qm_status", "check_tools", "repair_tools"], (
        "the three handlers create_tab wires are the section's output")

    seen = {}
    original = tool_health.install

    def _watched(**kwargs):
        seen.update(kwargs)
        return original(**kwargs)

    # create_tab resolves the module attribute when it builds, so patching the
    # module is the seam the move created.
    monkeypatch.setattr(tab_settings.tool_health, "install", _watched)
    _settings_tab(tmp_path, monkeypatch)

    assert seen, "create_tab never called the moved section"
    # It is handed the one QM tool set the install buttons are built from,
    # rather than growing a second copy of the list.
    assert seen["_QM_TOOL_NAMES"] == {
        "xtb", "crest", "censo", "anmr", "c2anmr", "nmrplot", "std2", "stda",
        "xtb4stda", "dftb+", "mopac"}
    assert [w for w in ("qm_status_box", "check_tools_btn", "repair_tools_btn",
                        "tool_health_out") if w in seen] == [
        "qm_status_box", "check_tools_btn", "repair_tools_btn", "tool_health_out"]
    # The two names that were read from tab_settings' namespace before the move
    # must arrive as arguments, or a patch on the old path would miss them.
    assert seen["_collect_runtime_diagnostics"] is tab_settings.collect_runtime_diagnostics
    assert seen["_replace_children"] is tab_settings.replace_children
    # Nothing outside read the rows a press reuses, so nothing is returned for
    # them: the whole output is the three handlers.
    assert type(original(**{
        k: v for k, v in seen.items()})).__name__ == "Handlers"


def test_the_health_box_buttons_are_present_and_wired(tmp_path, monkeypatch):
    """Through the tab: the buttons are there, wired, and in their start state."""
    tab = _settings_tab(tmp_path, monkeypatch)

    check = _button(tab, "Check tools")
    repair = _button(tab, "Repair")
    assert check._click_handlers.callbacks, "'Check tools' is wired to nothing"
    assert repair._click_handlers.callbacks, "'Repair' is wired to nothing"
    # Repair starts disabled until a check has found something to fix.
    assert repair.disabled is True


def test_pressing_check_tools_writes_a_health_report(tmp_path, monkeypatch):
    """A press runs the real check and its report reaches a pane of the tab."""
    tab = _settings_tab(tmp_path, monkeypatch)
    check = _button(tab, "Check tools")
    before = _html_values(tab)

    # The handler starts a worker thread and returns immediately.
    check.click()

    deadline = time.time() + _CHECK_BUDGET_S
    after = before
    while time.time() < deadline:
        after = _html_values(tab)
        if after != before and check.disabled is False:
            break
        time.sleep(0.05)

    written = [v for k, v in after.items() if before.get(k) != v]
    assert written, "pressing 'Check tools' wrote nothing into the tab"
    report = max(written, key=len)
    assert "Traceback" not in report, report[:500]
    # The moved `_health_html` draws one marked line per tool of the QM set, so
    # a real report is made of marked lines; an exception message would not be.
    # Which tools are installed differs per machine, so the assertion counts
    # marked lines and does not name a tool -- naming one would pass or fail on
    # what this host happens to have installed.
    marked = report.count("&#10003;") + report.count("&#10007;")
    assert marked >= 3, (
        "the pane does not read like a tool health report (no marked tool "
        "lines in it): " + report[:500])
    assert check.disabled is False, "the check left its button disabled for good"


def test_a_monkeypatch_on_the_old_path_still_reaches_the_moved_check(
        tmp_path, monkeypatch):
    """The seam that mattered before the move is still the seam after it.

    ``tab_settings`` has always imported ``collect_runtime_diagnostics`` into
    its own namespace, so ``monkeypatch.setattr(tab_settings,
    "collect_runtime_diagnostics", ...)`` is how anything that did not want the
    real scan reached the health box. If the moved code called a private copy
    of that import, the patch would land on a name nobody reads any more and
    the real scan would run instead -- silently, and this test would still see
    a plausible report. So the stub below marks its own row with a detail the
    real scan never writes, and only a report built from the stub carries it.

    This pins the old import path, not the new module: it patches
    ``tab_settings`` and drives ``tab_settings.create_tab``.
    """
    from delfin.dashboard import tab_settings

    # The name has to be one the QM filter keeps, or the stub row would be
    # dropped for a reason that is not about the seam. The *detail* is what
    # tells the two sources apart: the real scan never says this.
    def _fake_diagnostics(*_a, **_k):
        return [{"name": "xtb", "status": "ok", "detail": "from the stub"}]

    monkeypatch.setattr(tab_settings, "collect_runtime_diagnostics",
                        _fake_diagnostics, raising=True)
    tab = _settings_tab(tmp_path, monkeypatch)

    # "Refresh QM status" is the handler that reads the diagnostics: it draws
    # the rows the box opens with. ("Check tools" asks each tool a question
    # through qm_health and never touches this import.)
    refresh = _button(tab, "Refresh QM status")
    before = _html_values(tab)
    refresh.click()

    deadline = time.time() + _CHECK_BUDGET_S
    after = before
    while time.time() < deadline:
        after = _html_values(tab)
        if any(v != before.get(k) for k, v in after.items()):
            break
        time.sleep(0.05)

    written = [v for k, v in after.items() if before.get(k) != v]
    assert written, "pressing 'Refresh QM status' wrote nothing into the tab"
    report = max(written, key=len)
    assert "from the stub" in report, (
        "a monkeypatch on the old path no longer reaches the moved health "
        "box: the rows were not built from the stubbed diagnostics\n"
        + report[:800])
