"""The PDF export names the real reason pdflatex failed, and finds the format.

Input: the results-overview panel driven through ``_on_export_latex`` with a
stubbed ``subprocess.run``, and (in the last test) the real pdflatex on this
machine when it happens to exist.

Output:
* a missing binary is reported as "not on PATH", not as "produced no log
  (binary missing or not executable?)" -- a wrong diagnosis in the one place
  a user reads to decide what to do;
* when pdflatex writes no ``doc.log``, its own exit code and the last lines of
  stderr/stdout reach the status line instead of a guess;
* the per-export TEXMFVAR holds the installation's ``pdflatex.fmt``, so the
  run does not depend on a writable HOME.

Why this file exists (measured on the reporting machine, 2026-12-08):
``kpsewhich -var-value TEXMFVAR`` returned ``~/.texlive2020/texmf-var``, a
directory that does not exist and whose parent is read-only. kpathsea looks
for a prebuilt format only under TEXMFVAR, so ``pfdfatex`` exited 1 with
"I can't find the format file `pdflatex.fmt'!" and mktexfmt's rebuild failed
with "mkdir(~/.texlive2020) failed ... Read-only file system". No doc.log was
written, and the tab therefore reported the "no log" branch -- whose parent
text guesses at a missing binary. pdflatex was in fact installed
(TeX Live 2020) and a valid format file sat in
``/usr/share/texlive/texmf-var/web2c/pdftex/pdflatex.fmt``. Seeding the temp
TEXMFVAR with that file made the same document compile (rc=0, PDF written)
while ``-cnf-line=openin_any=p`` stayed in force.

Each test names a string that must be PRESENT, so a status line that says
only "failed" fails here too; the argv test keeps the security pins
(``-no-shell-escape``, ``openin_any=p``) that the hostile-input suite owns.
"""

from __future__ import annotations

import os
import shutil
import subprocess

from delfin.dashboard import tab_results_overview as tab


def _pdflatex_on_path(monkeypatch):
    """Pretend pdflatex is on PATH, so the export reaches subprocess.run.

    The export checks ``shutil.which("pdflatex")`` before it calls pdflatex;
    on a host without TeX (CI, compute nodes) that check ends the export
    early and a stubbed ``subprocess.run`` is never reached. The tests that
    pin what happens AFTER the check bind to the stub, not to the host.
    """
    monkeypatch.setattr(
        shutil, "which",
        lambda name: "/usr/bin/pdflatex" if name == "pdflatex" else None)


class _Ctx:
    def __init__(self, root):
        self.calc_dir = str(root)
        self.archive_dir = os.path.join(str(root), "no_archive")

    def run_js(self, _js):
        return None


def _panel_with_one_row(tmp_path):
    """A panel whose table has one row, so the export reaches pdflatex."""
    panel = tab.ResultsOverviewPanel(_Ctx(tmp_path))
    scan = getattr(panel, "_scan_thread", None)
    if scan is not None:
        scan.join(10)
    calc = tmp_path / "calc"
    calc.mkdir(exist_ok=True)
    (calc / "initial.xyz").write_text(
        "2\n\nC 0.0 0.0 0.0\nO 1.2 0.0 0.0\n", encoding="utf-8")
    panel._table = {"columns": [], "rows": [
        {"path": str(calc), "label": "calc", "values": {}}]}
    panel._show_2d._trait_values["value"] = False
    for attr in ("_show_3d", "_show_3d_opt"):
        w = getattr(panel, attr, None)
        if w is not None:
            w._trait_values["value"] = False
    return panel


def test_a_missing_binary_is_reported_as_not_on_path(tmp_path, monkeypatch):
    """No pdflatex on PATH means exactly that -- say it, and only that.

    The old code turned every missing-log failure into "binary missing or not
    executable?", which is the wrong advice when the binary is there and its
    format file is not.
    """
    monkeypatch.setattr(shutil, "which", lambda _name: None)
    panel = _panel_with_one_row(tmp_path)
    panel._on_export_latex()
    status = panel._export_status.value
    assert "not on PATH" in status, status
    assert "produced no log" not in status, status


def test_no_log_reports_the_exit_code_and_stderr(tmp_path, monkeypatch):
    """pdflatex' own words beat a guess when it never wrote doc.log."""
    # The format seed is stubbed to success: this test is about the failure
    # text, and on a machine without TeX Live the seed would (correctly)
    # report its own problem instead.
    monkeypatch.setattr(tab, "_seed_pdflatex_format", lambda _tree: "")
    _pdflatex_on_path(monkeypatch)

    def fake_run(argv, cwd=None, **kwargs):
        return subprocess.CompletedProcess(
            argv, 1,
            b"I can't find the format file `pdflatex.fmt'!\n",
            b"kpathsea: Running mktexfmt pdflatex.fmt\n"
            b"mktexfmt: mkdir(/home/x/.texlive2020/) failed: "
            b"Read-only file system\n")

    monkeypatch.setattr(subprocess, "run", fake_run)
    panel = _panel_with_one_row(tmp_path)
    panel._on_export_latex()
    status = panel._export_status.value
    assert "exited 1" in status, status
    assert "Read-only file system" in status, status
    assert "produced no log" not in status, status


def test_the_export_hands_pdflatex_a_tree_with_the_format(tmp_path,
                                                        monkeypatch):
    """TEXMFVAR is the only place kpathsea looks for pdflatex.fmt.

    Pointing it at an empty directory therefore removes the format the
    installation shipped, and pdflatex exits before it writes a log. The
    candidates are injected so this proves the wiring without this machine's
    TeX Live.
    """
    fake_fmt = tmp_path / "sysvar" / "web2c" / "pdftex" / "pdflatex.fmt"
    fake_fmt.parent.mkdir(parents=True)
    fake_fmt.write_bytes(b"FAKEFMT\n")
    monkeypatch.setattr(tab, "_pdflatex_format_candidates",
                        lambda: [str(fake_fmt)])
    _pdflatex_on_path(monkeypatch)
    seen = {}

    def fake_run(argv, cwd=None, env=None, **kwargs):
        seen["env"] = dict(env or {})
        fmt = os.path.join(seen["env"]["TEXMFVAR"], "web2c", "pdftex",
                           "pdflatex.fmt")
        seen["fmt_present"] = os.path.isfile(fmt)
        with open(os.path.join(cwd, "doc.pdf"), "wb") as fh:
            fh.write(b"%PDF-1.4\n%%EOF\n")
        return subprocess.CompletedProcess(argv, 0, b"", b"")

    monkeypatch.setattr(subprocess, "run", fake_run)
    panel = _panel_with_one_row(tmp_path)
    panel._on_export_latex()
    assert seen.get("fmt_present"), (
        "the temp TEXMFVAR holds no pdflatex.fmt: kpathsea cannot find the "
        f"format in {seen.get('env', {}).get('TEXMFVAR')}")


def test_the_format_seed_copies_a_found_file_into_the_temp_tree(tmp_path):
    """The seed decision, proven without this machine's TeX Live.

    A missing candidate is skipped, the first existing one is carried in as a
    symlink or a copy, and the destination is exactly where kpathsea looks
    for it (TEXMFVAR/web2c/pdftex/pdflatex.fmt).
    """
    src = tmp_path / "sysvar" / "web2c" / "pdftex" / "pdflatex.fmt"
    src.parent.mkdir(parents=True)
    src.write_bytes(b"FAKEFMT\n")
    texmf = tmp_path / "export-texmf"

    problem = tab._seed_pdflatex_format(
        str(texmf),
        candidates=[str(tmp_path / "absent" / "pdflatex.fmt"), str(src)])

    assert problem == "", problem
    dest = texmf / "web2c" / "pdftex" / "pdflatex.fmt"
    assert dest.is_file(), dest
    assert dest.read_bytes() == b"FAKEFMT\n"


def test_the_format_seed_reports_when_no_candidate_exists(tmp_path):
    """No format anywhere is a named problem, not a silent empty tree."""
    problem = tab._seed_pdflatex_format(
        str(tmp_path / "texmf"),
        candidates=[str(tmp_path / "absent" / "pdflatex.fmt")])
    assert "pdflatex.fmt" in problem, problem
    assert "TEXMFSYSVAR" in problem, problem


def test_the_security_pins_survive_in_the_argv(tmp_path, monkeypatch):
    """The shell-escape ban and the openin restriction stay in the call."""
    calls = []

    def fake_run(argv, cwd=None, **kwargs):
        calls.append(list(argv))
        with open(os.path.join(cwd, "doc.pdf"), "wb") as fh:
            fh.write(b"%PDF-1.4\n%%EOF\n")
        return subprocess.CompletedProcess(argv, 0, b"", b"")

    monkeypatch.setattr(subprocess, "run", fake_run)
    # The export's diagnosis walks out early when shutil.which reports the
    # binary missing -- which is TRUE on the compute nodes (no pdflatex
    # there) and would make this argv contract untestable outside a
    # TeX-Live machine. The stub binds the test to the argv, not the host.
    _pdflatex_on_path(monkeypatch)
    # The format seed is the second host dependency: without a real TeX Live
    # its kpsewhich probe finds nothing, fmt_problem makes the export skip
    # pdflatex entirely, and this argv pin never sees a pdflatex call. The
    # seed's candidates are injectable for exactly this (tab_results_overview
    # _seed_pdflatex_format docstring), so point it at a dummy format file.
    fmt_file = tmp_path / "pdflatex.fmt"
    fmt_file.write_bytes(b"% dummy format for the seed\n")
    monkeypatch.setattr(tab, "_pdflatex_format_candidates",
                        lambda: [str(fmt_file)])

    panel = _panel_with_one_row(tmp_path)
    panel._on_export_latex()
    argv = [a for a in calls if a and a[0] == "pdflatex"][0]
    assert "-no-shell-escape" in argv, argv
    assert "-cnf-line=openin_any=p" in argv, argv
    assert "-shell-escape" not in argv, argv


def test_the_real_pdflatex_compiles_under_the_export_environment(tmp_path):
    """End to end on this machine, when pdflatex is installed.

    This is the check that would have caught the reported bug: the export
    environment, not a stub. It is skipped where pdflatex is absent -- the
    sibling tests above then carry the contract on their own.
    """
    import pytest

    if shutil.which("pdflatex") is None:
        pytest.skip("pdflatex not installed here; the stub tests carry it")

    panel = _panel_with_one_row(tmp_path)
    panel._on_export_latex()
    status = panel._export_status.value
    # A successful compile starts the PDF download; a failure names a cause.
    assert "failed" not in status or "not on PATH" in status, status
    if "failed" in status:
        pytest.fail("the export environment cannot compile a trivial "
                    f"document: {status}")
