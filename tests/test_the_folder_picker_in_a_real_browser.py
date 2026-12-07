"""The session form's folder picker, driven in a real page.

The core of every check here is also tested without a browser
(test_the_working_directory_is_picked_like_in_a_file_manager.py); this file
is the measurement those tests stand in for. What only a page shows:

  a double-click lost to a moving page   with the box's suggestion list
                                         open, the first click of a
                                         double-click emptied it and the
                                         rows moved up under the pointer;
                                         the second click landed elsewhere
                                         and nothing was gone into
  a second click on another element      the double-click goes into the row
                                         the first press was on, wherever
                                         the second press lands
  keys                                   Enter goes in, Backspace goes up

A Voila server on a small notebook that builds the agent tab's session
list (no dashboard, no model), a headless Chromium, presses 300 ms apart
as a person makes them. Skipped wherever playwright, its browser or voila
is missing, which is most machines.
"""

from __future__ import annotations

import socket
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

import pytest
from conftest import child_env

_REPO = Path(__file__).resolve().parents[1]


def _requirements() -> str:
    try:
        import playwright.sync_api  # noqa: F401
    except Exception:
        return "playwright is not installed"
    try:
        import nbformat  # noqa: F401
        import voila  # noqa: F401
    except Exception:
        return "voila is not installed"
    return ""


pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(bool(_requirements()), reason=_requirements() or "ok"),
]

#: The notebook: the session list of the agent tab, its form opened, in a
#: home of the test's own (the child's HOME), with a probe that shows the
#: folder shown and the folder Start uses.
_CELL = r'''
import os
from pathlib import Path
me = Path.home()
for d in ("agent_workspace/run1", "projects/nmr/deep", "Zeta"):
    (me / d).mkdir(parents=True, exist_ok=True)
for i in range(40):
    (me / "projects" / f"sub{i:02d}" / "inner").mkdir(parents=True, exist_ok=True)
os.environ["DELFIN_LAUNCH_CWD"] = str(me)
os.environ.pop("DELFIN_RESUME_SESSION", None)
import ipywidgets as widgets
from delfin.dashboard import agent_sessions as AS
from delfin.agent import scheduler as S
from delfin.dashboard.context import DashboardContext
state = me / "picker-state"
state.mkdir(exist_ok=True)
AS._OPEN_SESSIONS_PATH = state / "open.json"
(state / "open.json").write_text("[]")
S._GLOBAL = S.Scheduler(path=state / "cron.json")
ws = me / "agent_workspace"
AS.default_workspace = lambda ctx: str(ws)
def build(ctx):
    st = {"active_session_id": "", "chat_messages": [], "streaming": False,
          "engine": None}
    return widgets.VBox(), {"state": st, "shutdown": lambda: None}
ctx = DashboardContext(calc_dir=state / "calc", agent_dir=str(ws),
                       repo_dir=ws)
w, refs = AS.create_tab(ctx, build=build)
form = refs["form"]
probe = widgets.HTML("")
def upd(*_):
    probe.value = ("<span id='at'>%s</span><span id='wd'>%s</span>"
                   "<span id='home'>%s</span>"
                   % (form["folder_at"](), form["workdir"].value, me))
form["workdir"].observe(upd, names="value")
form["folders"].observe(upd, names="children")
form["new"].click()
upd()
# Below the list: a probe above it would move the rows when it changes.
display(widgets.VBox([w, probe]))
'''


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


@pytest.fixture(scope="module")
def page_url(tmp_path_factory):
    import nbformat
    tmp = tmp_path_factory.mktemp("picker")
    nb = nbformat.v4.new_notebook()
    nb.cells.append(nbformat.v4.new_code_cell(_CELL))
    path = tmp / "picker.ipynb"
    nbformat.write(nb, str(path))
    env = child_env(tmp)
    env["PYTHONPATH"] = str(_REPO)
    port = _free_port()
    log = tmp / "voila.log"
    with open(log, "wb") as handle:
        proc = subprocess.Popen(
            [sys.executable, "-m", "voila", "--no-browser", f"--port={port}",
             "--Voila.ip=127.0.0.1", str(path)],
            cwd=str(tmp), env=env, stdout=handle, stderr=subprocess.STDOUT)
    url = f"http://127.0.0.1:{port}/"
    try:
        deadline = time.time() + 180
        while True:
            if proc.poll() is not None:
                pytest.skip(f"voila exited: {log.read_text()[-400:]}")
            try:
                urllib.request.urlopen(url, timeout=60).read(64)
                break
            except Exception:
                if time.time() > deadline:
                    pytest.skip(f"voila did not answer: {log.read_text()[-400:]}")
                time.sleep(1)
        yield url
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=20)
        except subprocess.TimeoutExpired:
            proc.kill()


@pytest.fixture
def page(page_url):
    from playwright.sync_api import sync_playwright
    with sync_playwright() as p:
        try:
            browser = p.chromium.launch()
        except Exception as exc:
            pytest.skip(f"no chromium for playwright: {exc}")
        pg = browser.new_page(viewport={"width": 1300, "height": 900})
        pg.goto(page_url)
        pg.wait_for_selector(".delfin-folder-row", timeout=180000)
        time.sleep(1.0)
        try:
            yield pg
        finally:
            browser.close()


def _state(pg) -> dict:
    return {k: pg.eval_on_selector("#" + k, "e => e.textContent")
            for k in ("at", "wd", "home")}


def _until(pg, pred, timeout: float = 10.0) -> dict:
    end = time.time() + timeout
    while True:
        s = _state(pg)
        if pred(s) or time.time() > end:
            return s
        time.sleep(0.2)


def _double_click_like_a_person(pg, row, *, between=None) -> None:
    """Two presses 300 ms apart at one spot; ``between`` runs after the
    first click (the page may change under the pointer then)."""
    box = row.bounding_box()
    x, y = box["x"] + 30, box["y"] + box["height"] / 2
    pg.mouse.move(x, y)
    pg.mouse.down(click_count=1)
    pg.mouse.up(click_count=1)
    if between is not None:
        between()
    pg.wait_for_timeout(300)
    pg.mouse.down(click_count=2)
    pg.mouse.up(click_count=2)


def test_it_opens_at_home_with_the_home_in_the_address_bar(page):
    s = _state(page)
    assert s["at"] == s["home"] and s["wd"] == s["home"], s
    box = page.locator(".delfin-path-input input").first
    assert box.input_value() == s["home"]


def test_a_double_click_goes_in_after_typing_a_path(page):
    home = _state(page)["home"]
    box = page.locator(".delfin-path-input input").first
    box.click()
    box.fill("")
    box.type(home + "/", delay=5)
    _until(page, lambda s: page.locator(".delfin-path-option").count() > 0)
    assert page.locator(".delfin-path-option").count() > 0
    time.sleep(1.0)                      # the last keys reach the kernel
    row = page.locator(".delfin-folder-row", has_text="projects").first
    _double_click_like_a_person(page, row)
    s = _until(page, lambda s: s["at"].endswith("/projects"))
    assert s["at"] == home + "/projects", s
    assert s["wd"] == home + "/projects", s


def test_the_second_press_goes_into_the_row_the_first_was_on(page):
    home = _state(page)["home"]
    row = page.locator(".delfin-folder-row", has_text="projects").first

    def shift():
        # Something above the list grows between the two clicks: the row
        # above "projects" is now under the pointer.
        page.evaluate("""() => { const l = document.querySelector('.delfin-folder-list');
            const d = document.createElement('div'); d.style.height = '24px';
            l.parentNode.insertBefore(d, l); }""")

    _double_click_like_a_person(page, row, between=shift)
    s = _until(page, lambda s: s["at"].endswith("/projects"))
    time.sleep(1.0)
    s = _state(page)
    assert s["at"] == home + "/projects", s
    # The click the second press ended in selected nothing else.
    assert s["wd"] == home + "/projects", s


def test_enter_goes_in_and_backspace_comes_back_to_where_one_was(page):
    home = _state(page)["home"]
    _double_click_like_a_person(
        page, page.locator(".delfin-folder-row", has_text="projects").first)
    s = _until(page, lambda s: s["at"].endswith("/projects"))
    assert s["at"] == home + "/projects", s
    page.locator(".delfin-folder-row", has_text="sub30").first.focus()
    page.keyboard.press("Enter")
    s = _until(page, lambda s: s["at"].endswith("/sub30"))
    assert s["at"] == home + "/projects/sub30", s
    _until(page, lambda s: page.evaluate(
        "() => (document.activeElement.className || '').toString()"
        ".includes('delfin-folder-row')"), timeout=5)
    page.keyboard.press("Backspace")
    s = _until(page, lambda s: s["at"].endswith("/projects"))
    assert s["at"] == home + "/projects", s
    time.sleep(1.0)
    # The folder one came from is in view in the list, the page did not
    # scroll.
    seen = page.evaluate("""() => {
        const r = document.querySelector('.delfin-folder-reveal');
        const l = document.querySelector('.delfin-folder-list');
        if (!r) return null;
        const a = r.getBoundingClientRect(), b = l.getBoundingClientRect();
        return [r.textContent.trim(), a.top >= b.top - 1 && a.bottom <= b.bottom + 1,
                window.scrollY]; }""")
    assert seen is not None and seen[0].endswith("sub30") and seen[1], seen
    assert seen[2] == 0, seen


def test_enter_in_the_address_bar_opens_the_folder_and_starts_nothing(page):
    home = _state(page)["home"]
    box = page.locator(".delfin-path-input input").first
    box.click()
    box.fill("")
    box.type("~/projects/nmr", delay=5)
    # Enter with no suggestion highlighted: the folder is opened.
    box.press("Enter")
    s = _until(page, lambda s: s["wd"] == home + "/projects/nmr")
    assert s["at"] == home + "/projects/nmr", s
    assert s["wd"] == home + "/projects/nmr", s
    time.sleep(1.5)
    crumbs = page.evaluate("() => Array.from(document.querySelectorAll("
                           "'.delfin-folder-crumb')).map(e => e.textContent.trim())")
    assert crumbs == ["~", "projects", "nmr"], crumbs
    # Still the form: no session was started.
    assert page.locator(".delfin-session-form").first.is_visible()
    # A path that is no folder says so and stays.
    box.fill(home + "/nope")
    box.press("Enter")
    _until(page, lambda s: page.locator(".delfin-folder-status").first.is_visible())
    assert "No such folder" in page.locator(".delfin-folder-status").first.inner_text()
    assert _state(page)["at"] == home + "/projects/nmr"
    assert page.locator(".delfin-session-form").first.is_visible()

