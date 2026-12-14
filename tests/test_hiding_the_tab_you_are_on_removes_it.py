"""Hiding the tab the reader is on must take it off the bar at once.

Settings rebuilds the bar with the title the reader is on
(``tab_settings`` passes ``selected_title=current_title``). When the reader
hides that very tab, the title it names is gone from the finished bar, so the
rebuild finds no index to keep. The children still have to be swapped, or the
hidden tab stays on screen until a reload -- on a build where swapping them
was conditional on an index, measured: on that build the bar kept
``['Submit Job', 'ORCA Builder', ...]`` after Submit Job was hidden, and with
the swap unconditional it read ``['ORCA Builder', ...]``.

Driven through ``create_dashboard``'s own ``rebuild_dashboard_tabs``, the
function Settings calls, in a child process like the tab-deferral tests, so
the assertion is about the product and not about a helper.
"""
import subprocess
import sys

import pytest


def _run(tmp_path, order, hide):
    from conftest import child_env
    code = (
        "import ipywidgets as w\n"
        "import delfin.dashboard as d\n"
        "d.display = lambda *a, **k: None\n"
        "tabs = []\n"
        "init = w.Tab.__init__\n"
        "def record(self, *a, **k):\n"
        "    init(self, *a, **k)\n"
        "    tabs.append(self)\n"
        "w.Tab.__init__ = record\n"
        "from delfin.user_settings import save_settings\n"
        "ORDER = %r\n"
        "save_settings({'ui': {'tabs': {'order': ORDER, 'hidden': []}}})\n"
        "ctx = d.create_dashboard(backend='local')\n"
        "bar = next(t for t in tabs if 'Submit Job' in t.titles)\n"
        "print('BEFORE', list(bar.titles))\n"
        "save_settings({'ui': {'tabs': {'order': ORDER, 'hidden': %r}}})\n"
        "ctx.rebuild_dashboard_tabs(selected_title='Submit Job')\n"
        "print('AFTER', list(bar.titles))\n"
    ) % (order, hide)
    # Run in the checkout this file lives in, so a copy of the tree is measured
    # against its own code and not against whatever directory pytest started in.
    root = str(__import__("pathlib").Path(__file__).resolve().parents[1])
    return subprocess.run([sys.executable, "-c", code], capture_output=True,
                          text=True, env=child_env(tmp_path), timeout=600,
                          cwd=root)


def _titles(stdout, key):
    for line in stdout.splitlines():
        if line.startswith(key):
            return line[len(key):].strip()
    return None


@pytest.fixture()
def literature_unchanged():
    """Building every tab builds the Literature tab, which keeps its folder in
    the checkout (literature/, git-ignored). Leave the checkout as found."""
    import shutil
    from pathlib import Path
    lit = Path(__file__).resolve().parent.parent / "literature"
    had_lit = lit.exists()
    try:
        yield
    finally:
        if not had_lit and lit.is_dir():
            shutil.rmtree(lit, ignore_errors=True)


ORDER = ['submit', 'orca_builder', 'recalc', 'agent',
         'job_status', 'calculations']


def test_hiding_the_tab_you_are_on_takes_it_off_the_bar(
        tmp_path, literature_unchanged):
    """Submit Job is on screen and is then hidden: the bar must rebuild
    without it, in this session, with no reload."""
    done = _run(tmp_path, ORDER, ['submit'])
    assert done.returncode == 0, done.stderr[-1500:]
    assert "'Submit Job'" in (_titles(done.stdout, 'BEFORE') or ''), done.stdout
    after = _titles(done.stdout, 'AFTER') or ''
    assert "'Submit Job'" not in after, (
        'the reader hid the tab they were on and the bar kept it: the rebuild '
        f'named a title that no longer exists and skipped the swap -- {after}')


def test_hiding_another_tab_keeps_the_reader_where_they_are(
        tmp_path, literature_unchanged):
    """Control: hiding a tab the reader is NOT on still swaps the children and
    keeps Submit Job on the bar, so the removal above is the hidden tab's."""
    done = _run(tmp_path, ORDER, ['calculations'])
    assert done.returncode == 0, done.stderr[-1500:]
    after = _titles(done.stdout, 'AFTER') or ''
    assert "'Submit Job'" in after, after
    assert "'Calculations'" not in after, (
        f'hiding Calculations left it on the bar -- {after}')
