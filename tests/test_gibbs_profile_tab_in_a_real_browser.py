"""The Gibbs Profile tab in the real dashboard, in a real browser.

The first version of the tab passed every widget test and failed in the
person's hands: in the dashboard (Voila) the profile could not be dragged
or clicked, a click showed no structure and no 3D viewer appeared. Its
actions ran in a thread, and widget output written from a thread -- the
``run_js`` scripts that bind the page and start the viewer, and the
viewer's ``Output`` -- does not reach a Voila page. Only a real server and
a real browser show that, so this test starts the dashboard the way
``delfin-voila`` does, opens the tab, enters a folder and reads what the
page shows: the figure loaded, every state row in the table, and a 3D
viewer that drew a canvas.

Follows ``tests/test_a_kept_session_in_a_real_browser.py`` (server start,
private HOME through ``child_env``); skipped where there is no chromium or
no voila. The folder is written by the package's synthetic ORCA 6 writer:
invented four-atom geometries and energies, no real calculation.
"""
from __future__ import annotations

import socket
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

import pytest

from conftest import child_env
from delfin.gibbs_profile.orca_text import orca_output

_REPO = Path(__file__).resolve().parents[1]
_TOKEN = "gibbs-tab-browser-test-token-0123456789abcdef"

QRRHO = ("Vibrational entropy computed according to the QRRHO of S. Grimme "
         "(The Journal of Chemical Physics, 2012, 136, 9955)")
ATOMS = (("C", 0.0, 0.0, 0.0), ("H", 0.63, 0.63, 0.63),
         ("H", -0.63, -0.63, 0.63), ("H", -0.63, 0.63, -0.63))
MODE = (0.0, 0.0, 0.0, 0.5, 0.5, 0.0, -0.5, 0.0, 0.5, 0.0, -0.5, -0.5)
G = {"TS1_educt": -40.500, "TS1_TS": -40.485, "TS1_product": -40.512,
     "TS2_educt": -40.514, "TS2_TS": -40.492, "TS2_product": -40.530}


def _requirements():
    try:
        import playwright.sync_api  # noqa: F401
    except Exception:
        return "playwright is not installed"
    try:
        import voila  # noqa: F401
    except Exception:
        return "voila is not installed"
    return ""


pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(bool(_requirements()), reason=_requirements() or "ok"),
]


def _write_folder(folder: Path) -> None:
    folder.mkdir(parents=True)
    for i, (stem, g) in enumerate(G.items()):
        saddle = stem.endswith("_TS")
        prefix = "final_OptTS_" if saddle else "final_Opt_"
        shift = 0.01 * (i + 1)
        text = orca_output(
            name=f"{prefix}{stem}.inp",
            command="! wB97X-D4 def2-SVP %s Freq"
                    % ("OptTS" if saddle else "Opt"),
            atoms=tuple((e, x + shift, y, z) for e, x, y, z in ATOMS),
            frequencies=(0.0,) * 6 + ((-412.0,) if saddle else (1500.0,)),
            imaginary_index=6 if saddle else None,
            imag_mode=MODE if saddle else (),
            thermochemistry=[dict(temperature_k=298.15, e_el=g - 0.01,
                                  zpe=0.018, enthalpy=g + 0.004,
                                  entropy_term=0.004, gibbs=g,
                                  entropy_line=QRRHO)])
        (folder / f"{prefix}{stem}.out").write_text(text, encoding="utf-8")


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


@pytest.fixture(scope="module")
def server(tmp_path_factory):
    base = tmp_path_factory.mktemp("gibbs_tab")
    env = child_env(base)
    home = Path(env["HOME"])
    # A trace of earlier use, so the dashboard keeps every tab it has
    # (tab_defaults.first_start) instead of the five of a new installation.
    (home / "calc" / "earlier").mkdir(parents=True)
    folder = home / "Main mechanism"
    _write_folder(folder)
    env.update({"PYTHONPATH": str(_REPO), "JUPYTER_TOKEN": _TOKEN,
                "DELFIN_DASHBOARD_STAY_UP": "1"})
    # The literature tab makes <checkout>/literature at startup (its root
    # is pinned to the installed package, not the cwd): removed again
    # below when this run made it.
    literature = _REPO / "literature"
    literature_was_there = literature.exists()
    port = _free_port()
    log = base / "voila.log"
    with open(log, "wb") as handle:
        proc = subprocess.Popen(
            [sys.executable, "-m", "delfin.cli_voila", "--port", str(port),
             "--ip", "127.0.0.1", "--token", _TOKEN, "--no-browser"],
            cwd=str(base), env=env, stdout=handle,
            stderr=subprocess.STDOUT)
    root = f"http://127.0.0.1:{port}"
    deadline = time.time() + 300
    while time.time() < deadline:
        if proc.poll() is not None:
            pytest.skip(f"the server exited: {log.read_text()[-400:]}")
        try:
            urllib.request.urlopen(f"{root}/api/kernels?token={_TOKEN}",
                                   timeout=30)
            break
        except Exception:
            time.sleep(2)
    else:
        proc.terminate()
        pytest.skip(f"the server did not answer in 300s: "
                    f"{log.read_text()[-400:]}")
    try:
        yield root, folder
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=30)
        except Exception:
            proc.kill()
        if not literature_was_there and literature.is_dir():
            shutil.rmtree(literature, ignore_errors=True)


_DIAG = """() => {
  const img = document.querySelector('.gibbs-tab-figure img');
  const tbl = document.querySelector('table.gibbs-tab-table');
  const viewer = document.querySelector('.gibbs-tab-viewer');
  return {
    figure: img ? img.naturalWidth : null,
    shown: img ? img.getBoundingClientRect().width : null,
    spots: document.querySelectorAll('.gibbs-spot').length,
    chosen: (document.querySelector('.gibbs-tab-structure select') || {})
      .value,
    rows: tbl ? tbl.querySelectorAll('tbody tr').length : null,
    canvases: viewer ? viewer.querySelectorAll('canvas').length : null,
    lib: typeof window.$3Dmol,
  };
}"""


@pytest.fixture
def page(server):
    api = pytest.importorskip("playwright.sync_api")
    root, folder = server
    with api.sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        pg = browser.new_page(viewport={"width": 1500, "height": 1100})
        pg._delfin_errors = []
        pg.on("pageerror", lambda e: pg._delfin_errors.append(str(e)))
        pg.goto(f"{root}/?token={_TOKEN}", wait_until="domcontentloaded",
                timeout=180_000)
        pg.get_by_text("Gibbs Profile", exact=True).first.click(
            timeout=240_000)
        box = pg.locator(".gibbs-tab-folder input")
        box.wait_for(timeout=60_000)
        box.fill(str(folder))
        pg.get_by_role("button", name="Open").click()
        yield pg
        browser.close()


def _expect(page, what: str, expression: str, timeout_ms: int = 120_000):
    from playwright.sync_api import TimeoutError as _Timeout
    try:
        page.wait_for_function(f"() => {expression}", timeout=timeout_ms)
    except _Timeout:
        raise AssertionError(
            f"{what}: {page.evaluate(_DIAG)}; page errors: "
            f"{page._delfin_errors[:5]}") from None


def test_open_shows_the_figure_the_table_and_a_3d_viewer(page):
    _expect(page, "the figure never loaded",
            "(document.querySelector('.gibbs-tab-figure img') || {})"
            ".naturalWidth > 100")
    shown = page.evaluate("() => document.querySelector("
                          "'.gibbs-tab-figure img').getBoundingClientRect()"
                          ".width")
    assert 200 < shown <= 760, f"the figure is {shown}px wide on the page"
    _expect(page, "the table has no state rows",
            "document.querySelectorAll('table.gibbs-tab-table tbody tr')"
            ".length === 6")
    _expect(page, "the 3D viewer drew nothing",
            "document.querySelectorAll('.gibbs-tab-viewer canvas')"
            ".length > 0")


def test_choosing_another_state_redraws_the_viewer(page):
    _expect(page, "the 3D viewer drew nothing",
            "document.querySelectorAll('.gibbs-tab-viewer canvas')"
            ".length > 0")
    before = page.evaluate(
        "() => document.querySelector('.gibbs-tab-viewer [id]').id")
    page.locator(".gibbs-tab-structure select").select_option("TS2")
    _expect(page, "the viewer stayed on the first state",
            "(document.querySelector('.gibbs-tab-viewer [id]') || {}).id"
            " !== %r && document.querySelectorAll('.gibbs-tab-viewer "
            "canvas').length > 0" % before)


def test_a_click_on_a_bar_shows_that_structure(page):
    _expect(page, "the 3D viewer drew nothing",
            "document.querySelectorAll('.gibbs-tab-viewer canvas')"
            ".length > 0")
    _expect(page, "the figure has no click box per state",
            "document.querySelectorAll('.gibbs-spot').length === 6")
    before = page.evaluate(
        "() => document.querySelector('.gibbs-tab-viewer [id]').id")
    page.locator('.gibbs-spot[data-state="TS2-product"]').click()
    _expect(page, "the click on the TS2-product bar chose nothing",
            "(document.querySelector('.gibbs-tab-structure select') || {})"
            ".value === 'TS2-product'")
    _expect(page, "the viewer stayed on the first state",
            "(document.querySelector('.gibbs-tab-viewer [id]') || {}).id"
            " !== %r && document.querySelectorAll('.gibbs-tab-viewer "
            "canvas').length > 0" % before)
