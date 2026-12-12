"""Every export shows how far it is and roughly how long is left.

Input: the results-overview panel driven through its four export handlers with
a stubbed browser bridge (so nothing is really downloaded), a real table of a
few rows, and the progress helper called directly.

Output:
* a generation in progress shows a bar, a percentage and -- once there is a
  measured pace to extrapolate from -- an estimate of the remaining time;
* the bar reaches 100 % only when the artifact exists, and says so;
* CSV, XLSX, LaTeX-PDF and the LaTeX-ZIP each drive that bar, so no button
  leaves the user watching a dead status line;
* the text stays English (the tab writes English since 2026-11-20).

Why this file exists: `_progress_html` existed but no handler called it -- the
only visible progress was the transfer phase, and the 1-2 minutes of drawing
and compiling before it showed one static sentence. The user asked for an
estimate with a bar on every generation, so the tests below pin the bar, the
percentage, the estimate and its absence before there is anything to measure.
"""

from __future__ import annotations

import os

import pytest

from delfin.dashboard import tab_results_overview as tab

FOREIGN = ("angesto", "Teile", "Kein ", "moeglich", "Erst ", "erstellen",
           "wird", "werden", "Bilder", "gepackt", "Dateien", "relativ)",
           "übertragen", "geschätzt", "Sekunden", "verbleibend")


class _Ctx:
    def __init__(self, root):
        self.calc_dir = str(root)
        self.archive_dir = os.path.join(str(root), "no_archive")
        self.scripts = []

    def run_js(self, js):
        self.scripts.append(js)


def _panel(tmp_path, rows=3):
    panel = tab.ResultsOverviewPanel(_Ctx(tmp_path))
    scan = getattr(panel, "_scan_thread", None)
    if scan is not None:
        scan.join(10)
    for w in ("_show_2d", "_show_3d", "_show_3d_opt", "_show_details"):
        widget = getattr(panel, w, None)
        if widget is not None:
            widget._trait_values["value"] = False
    calc_rows = []
    for i in range(rows):
        calc = tmp_path / f"calc{i}"
        calc.mkdir(exist_ok=True)
        (calc / "initial.xyz").write_text(
            "2\n\nC 0.0 0.0 0.0\nO 1.2 0.0 0.0\n", encoding="utf-8")
        calc_rows.append({"path": str(calc), "label": f"calc{i}",
                          "values": {}})
    panel._table = {"columns": [], "rows": calc_rows}
    return panel


def _assert_english(text):
    for word in FOREIGN:
        assert word not in text, f"{word!r} in {text!r}"


def test_the_bar_starts_quiet_and_shows_no_invented_estimate(tmp_path):
    """Nothing measured yet means "estimating", not a made-up number."""
    panel = _panel(tmp_path)
    html = panel._progress_html(0, 10, "results_overview.csv", elapsed=0.0)
    assert "estimating" in html, html
    assert "width:0%" in html, html
    _assert_english(html)


def test_the_bar_carries_percentage_and_remaining_time(tmp_path):
    """Half way through a measured run: percentage, units and an estimate."""
    panel = _panel(tmp_path)
    html = panel._progress_html(5, 10, "results_overview.xlsx",
                                elapsed=20.0, stage="drawing structures")
    assert "50 %" in html, html
    assert "5/10" in html, html
    # 5 of 10 units took 20 s, so the remaining 5 are about 20 s.
    assert "20 s left" in html, html
    assert "width:50%" in html, html
    _assert_english(html)


def test_a_fractional_tick_shows_whole_units(tmp_path):
    """The compile ticker's fractional steps move the bar, not the counter."""
    panel = _panel(tmp_path)
    html = panel._progress_html(3.4, 5, "results_overview.pdf",
                                elapsed=10.0, stage="compiling with pdflatex")
    assert "3/5" in html, html
    assert "3.4" not in html, html
    assert "width:68%" in html, html


def test_the_bar_reports_full_only_when_done(tmp_path):
    """100 % is a claim about the artifact, so it is said as done."""
    panel = _panel(tmp_path)
    html = panel._progress_html(10, 10, "results_overview_latex.zip",
                                elapsed=5.0)
    assert "100 %" in html, html
    assert "width:100%" in html, html
    assert "left" not in html, html


@pytest.mark.parametrize("seconds,expected", [
    (0.0, "<1 s"), (1.0, "1 s"), (45.0, "45 s"), (120.0, "2 min"),
    (7200.0, "2.0 h"),
])
def test_the_estimate_reads_in_units_a_person_uses(seconds, expected):
    assert tab.ResultsOverviewPanel._eta_text(seconds) == expected


def test_the_csv_export_drives_the_bar(tmp_path, monkeypatch):
    panel = _panel(tmp_path)
    seen = []
    real = panel._progress_html

    def spy(done, total, filename, elapsed=0.0, stage=""):
        seen.append((done, total))
        return real(done, total, filename, elapsed=elapsed, stage=stage)

    monkeypatch.setattr(panel, "_progress_html", spy)
    panel._on_export_csv()
    assert seen, "the CSV export never drew the bar"
    assert seen[-1][0] == seen[-1][1], seen  # finished at 100 %
    assert "results_overview.csv" in panel._export_status.value


def test_the_xlsx_export_drives_the_bar(tmp_path, monkeypatch):
    panel = _panel(tmp_path)
    seen = []
    monkeypatch.setattr(
        panel, "_progress_html",
        lambda done, total, filename, elapsed=0.0, stage="":
        seen.append((done, total)) or panel.__class__._progress_html(
            panel, done, total, filename, elapsed=elapsed, stage=stage))
    panel._on_export_xlsx()
    assert seen, "the XLSX export never drew the bar"
    assert seen[-1][0] == seen[-1][1], seen


def test_the_latex_zip_export_drives_the_bar(tmp_path, monkeypatch):
    panel = _panel(tmp_path)
    seen = []
    monkeypatch.setattr(
        panel, "_progress_html",
        lambda done, total, filename, elapsed=0.0, stage="":
        seen.append((done, total)) or panel.__class__._progress_html(
            panel, done, total, filename, elapsed=elapsed, stage=stage))
    panel._on_export_zip()
    assert seen, "the LaTeX-ZIP export never drew the bar"
    assert seen[-1][0] == seen[-1][1], seen


def test_the_pdf_export_drives_the_bar_before_pdflatex_decides(
        tmp_path, monkeypatch):
    """The page-building phase must be visible even when pdflatex is missing.

    This is the longest phase and the one the user watches; if the bar only
    appeared on the compile path it would be absent exactly where the wait is.
    """
    import shutil

    panel = _panel(tmp_path)
    seen = []
    monkeypatch.setattr(
        panel, "_progress_html",
        lambda done, total, filename, elapsed=0.0, stage="":
        seen.append((done, total, stage)) or panel.__class__._progress_html(
            panel, done, total, filename, elapsed=elapsed, stage=stage))
    monkeypatch.setattr(shutil, "which", lambda _name: None)
    panel._on_export_latex()
    assert seen, "the PDF export never drew the bar"
    # One tick per page, then the build-dir write: the page phase is covered.
    assert any("page" in (stage or "") for _d, _t, stage in seen), seen


def test_a_failed_compile_never_claims_a_hundred_percent(tmp_path, monkeypatch):
    """The bar stops short when pdflatex fails, and the text names the cause.

    A bar at 100 % next to a failure message would tell the user the export
    finished when it did not. The compile path only ticks to the full total
    inside the ``if pdf:`` branch of ``_on_export_latex``, so a
    failure must leave the last drawn bar short of its total.
    """
    import shutil
    import subprocess

    panel = _panel(tmp_path)
    seen = []
    monkeypatch.setattr(
        panel, "_progress_html",
        lambda done, total, filename, elapsed=0.0, stage="":
        seen.append((done, total, stage)) or panel.__class__._progress_html(
            panel, done, total, filename, elapsed=elapsed, stage=stage))
    # pdflatex is present (so the run is attempted) but writes no PDF and no
    # log -- the silent failure that used to read "binary missing". The
    # candidate seam is stubbed too: the blanket subprocess.run stub below
    # would otherwise make the kpsewhich probe useless, the seed would report
    # a format problem, and the status would name the format instead of the
    # compile failure this test is about.
    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/pdflatex")
    fmt_file = tmp_path / "pdflatex.fmt"
    fmt_file.write_bytes(b"% dummy format for the seed\n")
    monkeypatch.setattr(tab, "_pdflatex_format_candidates",
                        lambda: [str(fmt_file)])
    monkeypatch.setattr(subprocess, "run",
                        lambda argv, cwd=None, **kw: subprocess.CompletedProcess(
                            argv, 1, b"! LaTeX Error: something broke\n", b""))
    panel._on_export_latex()

    assert seen, "the PDF export never drew the bar"
    done, total, _stage = seen[-1]
    assert done < total, f"a failed compile claimed {done}/{total}: {seen}"
    status = str(panel._export_status.value)
    assert "100 %" not in status, status
    assert "failed" in status.lower(), status
    _assert_english(status)
