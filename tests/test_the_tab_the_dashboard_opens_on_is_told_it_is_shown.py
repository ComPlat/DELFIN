"""The tab the dashboard OPENS on gets its first-show work.

A `Tab` starts on index 0, and `create_dashboard` names a tab to keep only on
a rebuild, so the `selected_index` observer -- which is what tells a tab it is
on screen -- never fires for the tab the dashboard opened on. A first-show
callable that rode only that observer was therefore never called for it.

Measured with the saved order putting the ORCA Builder first: the dashboard
opened on it with a zero-character INP preview that no field change ever
filled. These tests pin the end-to-end behaviour through `create_dashboard`,
not the helper.
"""
import subprocess
import sys

import pytest


def _run(tmp_path, order):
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
        "save_settings({'ui': {'tabs': {'order': %r, 'hidden': []}}})\n"
        "ctx = d.create_dashboard(backend='local')\n"
        "bar = next(t for t in tabs if 'ORCA Builder' in t.titles)\n"
        "print('OPERATING_TAB', bar.titles[bar.selected_index])\n"
        "refs = getattr(ctx, 'orca_builder_refs', None) or {}\n"
        "prev = refs.get('orca_preview')\n"
        "print('PREVIEW_LEN', 0 if prev is None else len(prev.value or ''))\n"
    ) % (order,)
    done = subprocess.run([sys.executable, "-c", code], capture_output=True,
                          text=True, env=child_env(tmp_path), timeout=600)
    return done


def _reading(stdout, key):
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


def test_a_builder_the_dashboard_opens_on_has_its_preview(tmp_path, literature_unchanged):
    """The ORCA Builder is the tab the bar starts on: it is on screen, so its
    deferred preview must have been rendered for it."""
    done = _run(tmp_path, ['orca_builder', 'submit', 'recalc', 'agent',
                           'job_status', 'calculations'])
    assert done.returncode == 0, done.stderr[-1500:]
    assert _reading(done.stdout, 'OPERATING_TAB') == 'ORCA Builder', done.stdout
    length = int(_reading(done.stdout, 'PREVIEW_LEN') or 0)
    assert length > 0, (
        'the dashboard opened on the ORCA Builder and its INP preview stayed '
        'empty: the tab on screen was never told it is shown')


def test_a_builder_behind_another_tab_still_waits(tmp_path, literature_unchanged):
    """Control: the lazy half must survive. With another tab on screen the
    Builder has not been shown, so its preview stays empty until it is."""
    done = _run(tmp_path, ['submit', 'orca_builder', 'recalc', 'agent',
                           'job_status', 'calculations'])
    assert done.returncode == 0, done.stderr[-1500:]
    assert _reading(done.stdout, 'OPERATING_TAB') == 'Submit Job', done.stdout
    assert _reading(done.stdout, 'PREVIEW_LEN') == '0', (
        'the Builder rendered its preview although the reader is on another '
        'tab -- the render is not lazy any more')
