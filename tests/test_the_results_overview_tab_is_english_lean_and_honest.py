"""The results-overview tab: English text, one redox reference, bounded work.

Input: a panel driven through its export handlers with a stubbed browser
bridge and a stubbed pdflatex, a custom-column source file larger than the
read cap, and a calculation scan that blocks.

Output:
* every status line and header the tab writes is English ("download
  started", "RSS PNG (relative)"), not the German it carried;
* the redox headers name the reference the stored potentials have:
  cli_calculations subtracts E_ref (the absolute Fc+/Fc potential), and the
  CLI and docx reports print "vs. Fc+/Fc" -- the headers said "vs E_ref";
* the per-export texmf tree is gone after the run (it was left in /tmp,
  one directory per PDF export);
* a custom column reads at most the cap from one file, its head and its
  tail, so "first" and "last" matches both survive;
* building the tab does not walk the calculation folders on the calling
  thread: every registered tab is built while the dashboard starts, and
  the walk took 6.3 s on the shared archive.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import threading
import time

from delfin.analysis import results_overview as ro
from delfin.dashboard import tab_results_overview as tab

FOREIGN = ("angesto", "Teile", "Kein ", "moeglich", "Erst ", "erstellen",
           "wird", "werden", "Bilder", "gepackt", "Dateien", "relativ)",
           "übertragen")


class _Ctx:
    def __init__(self, root):
        self.calc_dir = str(root)
        self.archive_dir = os.path.join(str(root), "no_archive")
        self.scripts = []

    def run_js(self, js):
        self.scripts.append(js)


def _panel(tmp_path):
    panel = tab.ResultsOverviewPanel(_Ctx(tmp_path))
    scan = getattr(panel, "_scan_thread", None)
    if scan is not None:
        scan.join(10)
    return panel


def _assert_english(text):
    for word in FOREIGN:
        assert word not in text, f"{word!r} in {text!r}"


def test_the_status_lines_are_english(tmp_path):
    panel = _panel(tmp_path)
    panel._on_export_csv()
    _assert_english(panel._export_status.value)
    assert "Build a table first" in panel._export_status.value
    panel._export_bytes("results_overview.csv", b"a;b\n", "text/csv")
    _assert_english(panel._export_status.value)
    assert "download started" in panel._export_status.value
    _assert_english(panel._progress_html(1, 2, "x.pdf"))


def test_the_xlsx_header_is_english(tmp_path):
    import io

    import openpyxl
    panel = _panel(tmp_path)
    calc = tmp_path / "c"
    calc.mkdir()
    panel._table = {"columns": [], "rows": [
        {"path": str(calc), "label": "c", "values": {}}]}
    panel._show_2d._trait_values["value"] = False
    ws = openpyxl.load_workbook(io.BytesIO(panel._table_bytes_xlsx())).active
    header = [c.value for c in ws[1]]
    assert header[-1] == "RSS PNG (relative)", header


def test_the_redox_headers_name_the_fc_reference():
    labels = {m["id"]: m["label"] for m in ro.METRICS}
    for mid in ("redox_E_ox", "redox_E_ox_2", "redox_E_ox_3",
                "redox_E_red", "redox_E_red_2", "redox_E_red_3"):
        assert "vs Fc+/Fc" in labels[mid], labels[mid]
    assert not [lab for lab in labels.values() if "vs E_ref" in lab]


def test_the_texmf_tree_is_removed_after_the_pdf_run(tmp_path, monkeypatch):
    import shutil

    seen = {}

    def fake_run(argv, cwd=None, env=None, **kwargs):
        seen["texmf"] = env["TEXMFVAR"]
        assert os.path.isdir(env["TEXMFVAR"])
        with open(os.path.join(cwd, "doc.pdf"), "wb") as fh:
            fh.write(b"%PDF-1.4\n%%EOF\n")
        return subprocess.CompletedProcess(argv, 0, b"", b"")

    monkeypatch.setattr(subprocess, "run", fake_run)
    # The export's PATH diagnosis (shutil.which) runs BEFORE subprocess.run
    # and would walk out on a compute node without pdflatex -- the stub
    # keeps the temp-tree contract testable regardless of the host.
    monkeypatch.setattr(shutil, "which",
                        lambda name: "/usr/bin/pdflatex" if name == "pdflatex" else None)
    # Second host dependency: the format seed's kpsewhich probe goes through
    # the same fake_run and finds nothing real on a compute node; fmt_problem
    # would skip pdflatex and this temp-tree contract would never observe a
    # run. Injectable candidates (see _seed_pdflatex_format) bind the test to
    # the tree's lifecycle, not the host's TeX Live.
    fmt_file = tmp_path / "pdflatex.fmt"
    fmt_file.write_bytes(b"% dummy format for the seed\n")
    monkeypatch.setattr(tab, "_pdflatex_format_candidates",
                        lambda: [str(fmt_file)])
    panel = _panel(tmp_path)
    calc = tmp_path / "c"
    calc.mkdir()
    panel._table = {"columns": [], "rows": [
        {"path": str(calc), "label": "c", "values": {}}]}
    panel._show_2d._trait_values["value"] = False
    panel._on_export_latex()
    assert seen.get("texmf"), "pdflatex was not called"
    assert not os.path.exists(seen["texmf"]), seen["texmf"]
    _assert_english(panel._export_status.value)


def test_a_custom_column_reads_head_and_tail_within_the_cap(tmp_path):
    out = tmp_path / "orca.out"
    filler = "x" * 99 + "\n"
    out.write_text("FINAL SINGLE POINT ENERGY -1.5\n" + filler * 200
                   + "FINAL SINGLE POINT ENERGY -2.5\n", encoding="utf-8")
    assert out.stat().st_size > 10_000
    text = ro._read_capped_text(str(out), cap=2000)
    assert len(text) <= 2001
    assert "-1.5" in text and "-2.5" in text

    col = {"id": "e", "label": "E", "file": "orca.out", "type": "regex",
           "pattern": r"FINAL SINGLE POINT ENERGY\s+(-?[\d.]+)"}
    old = ro.CUSTOM_COLUMN_READ_BYTES
    try:
        ro.CUSTOM_COLUMN_READ_BYTES = 2000
        first = ro.extract_custom(str(tmp_path), [dict(col, occurrence="first")])
        last = ro.extract_custom(str(tmp_path), [dict(col, occurrence="last")])
    finally:
        ro.CUSTOM_COLUMN_READ_BYTES = old
    assert first == {"e": "-1.5"} and last == {"e": "-2.5"}, (first, last)


def test_building_the_tab_does_not_wait_for_the_folder_walk(tmp_path,
                                                            monkeypatch):
    release = threading.Event()
    walkers = []

    def slow_walk(roots):
        walkers.append(threading.current_thread())
        release.wait(5)
        return [{"path": str(tmp_path / "c1"), "label": "c1",
                 "rel": "c1", "root": str(tmp_path)}]

    monkeypatch.setattr(tab, "list_calculations", slow_walk)
    start = time.monotonic()
    panel = tab.ResultsOverviewPanel(_Ctx(tmp_path))
    built_in = time.monotonic() - start
    release.set()
    scan = getattr(panel, "_scan_thread", None)
    if scan is not None:
        scan.join(10)
    assert built_in < 2.0, f"the constructor waited {built_in:.1f} s"
    assert walkers and walkers[0] is not threading.main_thread()
    assert [label for label, _p in panel._calc_select.options] == ["c1"]
