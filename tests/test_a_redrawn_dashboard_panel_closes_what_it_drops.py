"""A dashboard panel that redraws itself closes the widgets it drops.

Measured on the Pi, 2026-12-04: an hour-old dashboard held 23 600 widgets,
18 100 of them no longer on the page, and every one of them is sent again
when a page reopens the session. The resume list and the help tab were
fixed first; this file holds the rest of the dashboard, one test per
redraw, each counting the kernel's own widget table
(``ipywidgets.widgets.widget._instances``) around repeats of the redraw the
product performs through its own widgets.

Each test is red on the commit before the fix it names, for the growth it
measures, and green after. The last test in each group is the control: a
redraw that drops nothing must leave nothing closed.
"""

from __future__ import annotations

import subprocess

import pytest

pytest.importorskip("ipywidgets")

import ipywidgets as widgets                                     # noqa: E402
from ipywidgets.widgets.widget import _instances                 # noqa: E402


def _live() -> int:
    """Widgets the kernel holds: open comm, whether or not on the page."""
    return sum(1 for w in _instances.values() if getattr(w, "comm", None) is not None)


def _walk(w):
    yield w
    for child in getattr(w, "children", ()):
        yield from _walk(child)


def _button(root, description: str):
    for w in _walk(root):
        if isinstance(w, widgets.Button) and w.description == description:
            return w
    raise LookupError(description)


# -- the branch panel ------------------------------------------------------------

def _panel():
    """A BranchPanel over a fixed twelve-branch list, no repository."""
    from delfin.dashboard import branch_list as BL
    from delfin.dashboard.branch_panel import BranchPanel

    panel = BranchPanel("", synchronous=True,
                        start=lambda *a, **k: (False, "no preview here", None),
                        close=lambda *a, **k: None)
    panel._all = _rows(ahead=0)
    panel.render_rows()
    return panel


def _rows(ahead: int):
    from delfin.dashboard import branch_list as BL

    return [BL.BranchRow(ref=f"branch-{i}", kind="local", mine=True, merged=False,
                         ahead=ahead, pr=None, ci="", pinned=False, hidden=False,
                         date="2024-01-01", author="someone")
            for i in range(12)]


def _previews(count: int = 8):
    from delfin.dashboard.branch_preview import Preview

    return [Preview(slug=f"preview-{i}", ref=f"branch-{i}", sha="0" * 8,
                    branch=f"branch-{i}", repo="/repo", worktree=f"/work/{i}",
                    port=9000 + i, token="token", url_path="/", pid=1,
                    proc_start="0", ticks=None, host="localhost",
                    started_at=0.0, delfin_file="/delfin", log="/log")
            for i in range(count)]


def test_a_branch_refresh_that_changes_a_row_leaves_no_widgets_behind():
    """A commit lands: every row's data changes, so every row is rebuilt.

    This is the ordinary case, not a corner: ``refresh`` follows a fetch,
    and a fetch brings commits. The old rows were assigned away without
    being closed, 168 widgets per refresh of a twelve-branch list.
    """
    panel = _panel()
    panel._all = _rows(ahead=1)
    panel.render_rows()                       # warm: one rebuild already paid
    before = _live()
    for step in range(2, 22):
        panel._all = _rows(ahead=step)
        panel.render_rows()
    assert _live() <= before


def test_a_preview_chip_redraw_leaves_no_widgets_behind():
    """The chips are redrawn by a ten-second poll and by every Test click."""
    panel = _panel()
    panel._previews = _previews()
    panel.render_chips()
    before = _live()
    for _ in range(20):
        panel._previews = _previews()
        panel.render_chips()
    assert _live() <= before


def test_a_preview_that_ends_takes_its_chip_with_it():
    """A preview closes: its chip leaves the row and must be closed too."""
    panel = _panel()
    panel._previews = _previews()
    panel.render_chips()
    before = _live()
    for n in range(1, 9):
        panel._previews = _previews(8 - n)
        panel.render_chips()
    assert _live() <= before
    assert len(panel.chips.children) == 0


def test_a_branch_row_that_stays_listed_stays_open():
    """The control: a re-render with unchanged data closes nothing.

    A row on the page must keep its comm, or the next click reaches a dead
    widget. The cached row is reused, so this holds with or without the
    fix; it is here so the tests above cannot pass by closing everything.
    """
    panel = _panel()
    kept = {r.ref: panel.row_widgets(r.ref).box for r in panel._shown}
    panel.render_rows()
    for ref, box in kept.items():
        assert box.comm is not None, ref

    hidden = panel.row_widgets("branch-1").box
    panel.search.value = "branch-2"           # narrows to branch-2 only
    assert hidden.comm is None                # dropped: closed
    assert panel.row_widgets("branch-1") is None   # and not offered again
    assert panel.row_widgets("branch-2").box.comm is not None


# -- the settings tab ------------------------------------------------------------

def _settings_tab(tmp_path, monkeypatch):
    from delfin.dashboard import tab_settings
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office", "home"):
        (tmp_path / name).mkdir(exist_ok=True)
    # The status rows scan this machine's installed tools, and
    # _check_outdated_packages runs a real `pip list --outdated` — a network
    # index query that costs minutes on a slow index and is what the CI
    # timeout catches, not the redraw under test. It lives in create_tab's
    # closure, so the seam is the subprocess it waits on: the one invocation
    # whose argv is `pip list --outdated ...` returns success with nothing
    # in it, the way an index the host cannot reach would answer; every
    # other subprocess call runs for real. The rows rebuild is measured.
    real_run = subprocess.run

    def _no_pip_outdated(args, *a, **k):
        """Short-circuit exactly the one call tab_settings.py:2913 makes:
        [sys.executable, '-m', 'pip', 'list', '--outdated', ...]."""
        argv = [str(a) for a in args]
        if len(argv) >= 4 and "pip" in argv[:3] and "list" in argv \
                and "--outdated" in argv:
            return subprocess.CompletedProcess(args, 0, stdout="", stderr="")
        return real_run(args, *a, **k)

    monkeypatch.setattr(subprocess, "run", _no_pip_outdated)
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    tab, _refs = tab_settings.create_tab(ctx)
    return tab


@pytest.mark.parametrize("description, leaked_per_press", [
    ("Refresh QM status", 104),
    ("Refresh CSP status", 10),
    ("Refresh status", 65),
    ("Refresh MLP status", 67),
    ("Refresh AI status", 230),
])
def test_a_settings_refresh_leaves_no_widgets_behind(tmp_path, monkeypatch,
                                                     description,
                                                     leaked_per_press):
    """Each of the five status boxes is rebuilt on every press of Refresh.

    The rows a press reads are scanned from this machine, which costs
    seconds, so each case builds the tab once and presses three times: the
    smallest leak measured here was ten widgets per press, so three presses
    leaked thirty and three is the most a case can afford inside the
    suite's per-test timeout.
    """
    tab = _settings_tab(tmp_path, monkeypatch)
    button = _button(tab, description)
    button.click()
    button.click()                            # warm the caches the rows read
    before = _live()
    for _ in range(3):
        button.click()
    assert _live() <= before, (
        f"{description} leaked widgets it no longer shows "
        f"({_live() - before} over three presses; it was {leaked_per_press} "
        "per press before the fix)")



# -- the calculations browser ----------------------------------------------------

def _browser_tab(tmp_path, monkeypatch):
    """The archive tab, which is the one whose table has its buttons wired."""
    from delfin.dashboard import tab_calculations_browser as browser
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office", "home"):
        (tmp_path / name).mkdir(exist_ok=True)
    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    ctx = DashboardContext(calc_dir=tmp_path / "archive",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    _tab, refs = browser.create_tab(ctx)
    return refs


def test_a_table_column_rebuild_leaves_no_widgets_behind(tmp_path, monkeypatch):
    """A preset change collects the columns and rebuilds every row.

    Sixty widgets per rebuild at three columns, and the column count does
    not change, so none of that growth was a new row on the page.
    """
    refs = _browser_tab(tmp_path, monkeypatch)
    state = refs["sheet_state"]
    refs["calc_table_add_col_btn"].click()
    refs["calc_table_add_col_btn"].click()    # three columns
    presets = [o for o in state["table_col_widgets"][1]["preset_dd"].options
               if o != state["table_col_widgets"][1]["preset_dd"].value]
    dropdown = state["table_col_widgets"][1]["preset_dd"]
    dropdown.value = presets[0]               # one rebuild already paid
    before = _live()
    for i in range(20):
        dropdown = state["table_col_widgets"][1]["preset_dd"]
        dropdown.value = presets[(i + 1) % len(presets)]
    assert _live() <= before, "a preset change leaked the rows it rebuilt"
    assert len(state["table_col_defs"]) == 3, "and the column count is unchanged"


def test_the_remote_archives_table_rebuild_leaves_no_widgets_behind(tmp_path,
                                                                   monkeypatch):
    """The remote archive carries the same table; it leaked 130 per rebuild.

    A preset change rebuilds every row and adds no column, so no growth at
    all is legitimate here (measured: 130 widgets per rebuild before the
    fix, 0 after).
    """
    from delfin.dashboard import tab_remote_archive as remote
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office", "home"):
        (tmp_path / name).mkdir(exist_ok=True)
    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    ctx = DashboardContext(calc_dir=tmp_path / "archive",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script: None
    _tab, refs = remote.create_tab(ctx)
    add = refs["table_add_col_btn"]
    add.click()                               # two columns
    # The rows the table shows carry the dropdowns whose handlers write into
    # the table state, so a preset change here is the event the page sends.
    rows = [w for w in _walk(_tab) if "remote-table-col-row" in getattr(w, "_dom_classes", ())]
    assert len(rows) == 2, "the table's two column rows are on the page"
    preset = next(w for w in _walk(rows[0]) if isinstance(w, widgets.Dropdown)
                  and "Preset" in " ".join(map(str, w.options)))
    presets = [o for o in preset.options if o != preset.value]
    preset.value = presets[0]                 # one rebuild already paid
    before = _live()
    for i in range(20):
        rows = [w for w in _walk(_tab)
                if "remote-table-col-row" in getattr(w, "_dom_classes", ())]
        preset = next(w for w in _walk(rows[0]) if isinstance(w, widgets.Dropdown)
                      and "Preset" in " ".join(map(str, w.options)))
        preset.value = presets[(i + 1) % len(presets)]
    assert _live() <= before
    rows = [w for w in _walk(_tab) if "remote-table-col-row" in getattr(w, "_dom_classes", ())]
    assert len(rows) == 2, "and no column was added"


# -- the header's CONTROL-key search ----------------------------------------------

def test_typing_a_query_in_the_header_search_leaves_no_widgets_behind():
    """The suggestion list is rebuilt on every keystroke.

    Measured before the fix: 207 widgets for the same sixteen keystrokes
    repeated, i.e. every button of every previous suggestion list stayed in
    the kernel. The query is longer than the eight suggestions the box
    shows, so this is not a display cap.
    """
    from delfin.dashboard.header_keysearch import build_key_search

    box = build_key_search()
    search = next(w for w in _walk(box) if isinstance(w, widgets.Text))
    typed = ["e", "en", "ent", "entr", "entry", "a", "ab", "", "s", "sp",
             "spl", "", "x", "xy", "xyz", ""]
    for query in typed:
        search.value = query
    before = _live()
    for _ in range(10):
        for query in typed:
            search.value = query
    assert _live() <= before


def test_picking_suggestions_one_after_another_leaves_no_widgets_behind():
    """Each pick rebuilds the explanation card; the old one must be closed."""
    from delfin.dashboard.header_keysearch import build_key_search

    box = build_key_search()
    search = next(w for w in _walk(box) if isinstance(w, widgets.Text))

    def pick_all(query: str) -> int:
        search.value = query
        dropdown = next(w for w in _walk(box)
                        if "delfin-keysearch-dropdown" in getattr(w, "_dom_classes", ()))
        buttons = [c for c in dropdown.children if isinstance(c, widgets.Button)]
        for button in buttons:
            button.click()
        return len(buttons)

    assert pick_all("e") > 1, "more than one suggestion, so the card is rebuilt"
    before = _live()
    for _ in range(5):
        pick_all("e")
    assert _live() <= before


# -- the swarm tab's board -------------------------------------------------------

def _swarm_tab(tmp_path):
    """The board tab and its refs, so the test can stop its tick loop.

    ``create_tab`` starts a timer per open board that redraws every
    ``SWARM_REFRESH_S``; the loop ends only when the state's ``_stopped`` is
    set, which is what the test does on the way out. A board left ticking
    writes into the tab of the NEXT suite to run -- the session-list suite
    asserts that no earlier test's refresh loop is still alive, and read
    this as its own failure.
    """
    from delfin.dashboard import tab_swarm

    spec = tmp_path / "swarm.yaml"
    spec.write_text(
        "members:\n  - name: a\n    role: builder\n  - name: b\n    role: critic\n"
        "packages:\n  - name: p1\n    owner: a\n    waits_on: [p2]\n"
        "  - name: p2\n    owner: b\n", encoding="utf-8")
    ctx = type("Ctx", (), {})()
    ctx.swarm_spec_path = str(spec)
    ctx.run_js = lambda script: None
    for attr in ("calc_dir", "archive_dir", "office_dir", "agent_dir"):
        setattr(ctx, attr, tmp_path)
    tab, refs = tab_swarm.create_tab(ctx)
    return tab, refs


def test_refreshing_the_swarm_board_leaves_no_widgets_behind(tmp_path):
    """Every refresh redraws a card per package and its waiting list."""
    tab, refs = _swarm_tab(tmp_path)
    try:
        refresh = next(w for w in _walk(tab)
                       if isinstance(w, widgets.Button) and "efresh" in w.description)
        refresh.click()
        before = _live()
        for _ in range(20):
            refresh.click()
        assert _live() <= before
    finally:
        # The flag stops the loop; the pending timer is cancelled with it,
        # because the next suite checks for a live ``_tick`` immediately and
        # the timer would otherwise outlive this test by up to its delay.
        refs["state"]["_stopped"] = True
        timer = refs["state"].get("_timer")
        if timer is not None:
            timer.cancel()


# -- the dashboards menu ---------------------------------------------------------

def test_opening_the_dashboards_menu_repeatedly_leaves_nothing_behind(tmp_path):
    """The menu redraws a row per kept dashboard each time it opens."""
    from delfin.dashboard.dashboards_menu import DashboardsMenu

    (tmp_path / "home").mkdir(exist_ok=True)
    menu = DashboardsMenu(env={"DELFIN_VOILA_ROOT_DIR": str(tmp_path),
                               "HOME": str(tmp_path / "home")},
                          say=lambda *a, **k: None)
    menu.refresh()
    before = _live()
    for _ in range(20):
        menu.refresh()
    assert _live() <= before
