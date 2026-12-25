"""The folder job-status section runs from its own module, reached through the tab.

The part of ``tab_calculations_browser.create_tab`` that decides which
calculation folders are running, queued or finished (local job file,
``squeue``, the backend's live jobs, the user's processes, finished output
files) is now ``delfin/dashboard/calculations_browser/job_status.py``.  The
browser keeps a call-time delegation for each of the five names its body still
calls.  This file holds:

* the listing a reader sees still marks running, queued and finished folders
  and a failed ORCA output as before (the control: it does not depend on where
  the code lives);
* a patch on the new module reaches the listing;
* the browser no longer defines the section, and the new module imports
  nothing from the browser (an import-time cycle);
* the folder listing renders the same widget tree as on ``origin/main``.
"""

from __future__ import annotations

import ast
import re
import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest

from delfin.dashboard.context import DashboardContext
from tests.support.render_equality import _context, _repo, render

REF = "origin/main"
_DASHBOARD = Path(__file__).resolve().parents[1] / "delfin" / "dashboard"
_MODULE = _DASHBOARD / "calculations_browser" / "job_status.py"
_BROWSER = _DASHBOARD / "tab_calculations_browser.py"

_MOVED = (
    "calc_orca_terminated_normally",
    "_calc_job_status_is_running",
    "_calc_job_status_is_pending",
    "_calc_job_status_activity_rank",
    "calc_collect_slurm_status_dirs",
    "calc_collect_running_process_dirs",
    "calc_collect_local_job_status_dirs",
    "calc_folder_has_completed_results",
)
_DELEGATED = (
    "calc_orca_terminated_normally",
    "_calc_job_status_is_running",
    "_calc_job_status_is_pending",
    "calc_collect_local_job_status_dirs",
    "calc_folder_has_completed_results",
)


class _Backend:
    """A job backend with a job file and no live jobs."""

    def __init__(self, jobs):
        self._jobs = jobs

    def _load_jobs(self):
        return {"jobs": self._jobs}

    def list_jobs(self):
        return []


@pytest.fixture
def listing(tmp_path, monkeypatch):
    from delfin.dashboard import tab_calculations_browser
    from delfin.dashboard.calculations_browser import job_status

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    for name in ("calc", "archive", "office", "home"):
        (tmp_path / name).mkdir()
    monkeypatch.setenv("DELFIN_VOILA_ROOT_DIR", str(tmp_path))
    calc = tmp_path / "calc"
    for name in ("Done", "Run", "Queued", "Plain"):
        (calc / name).mkdir()
    (calc / "Done" / "job.out").write_text(
        "...\n****ORCA TERMINATED NORMALLY****\n", encoding="utf-8")
    (calc / "broken.out").write_text("aborted\n", encoding="utf-8")
    jobs = [
        {"job_id": 1, "status": "RUNNING", "job_dir": str(calc / "Run")},
        {"job_id": 2, "status": "PENDING", "job_dir": str(calc / "Queued" / "a")},
    ]
    # Neither the scheduler nor the real process table of this host: the
    # listing must depend only on the folders and the job file above.
    monkeypatch.setattr(job_status.shutil, "which", lambda _name: None)
    monkeypatch.setattr(job_status, "_recent_user_processes", lambda _user: "")

    ctx = DashboardContext(calc_dir=calc, archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.backend = _Backend(jobs)
    ctx.run_js = lambda script, **_kwargs: None
    _widget, refs = tab_calculations_browser.create_tab(ctx)

    def options():
        refs["calc_list_directory"]()
        return [str(o[0] if isinstance(o, tuple) else o)
                for o in refs["calc_file_list"].options]

    return SimpleNamespace(options=options, calc=calc, module=job_status)


def _marks(options):
    """``{name: icon}`` for each listed entry."""
    out = {}
    for option in options:
        icon, _, name = option.rpartition(" ")
        out[name] = icon
    return out


def test_the_listing_marks_each_folder_by_its_job_status(listing):
    marks = _marks(listing.options())
    assert marks["Run"] == "🔵"
    assert marks["Queued"] == "🟠"
    assert marks["Done"] == "✅"
    assert marks["Plain"] == "📂"
    assert marks["broken.out"] == "❌"


def test_a_patch_on_the_new_module_reaches_the_listing(listing, monkeypatch):
    plain = (listing.calc / "Plain").resolve()
    monkeypatch.setattr(listing.module, "calc_collect_local_job_status_dirs",
                        lambda ctx: {plain: "RUNNING"})
    marks = _marks(listing.options())
    assert marks["Plain"] == "🔵"
    assert marks["Run"] != "🔵"


def test_a_live_process_turns_its_folder_running(listing, monkeypatch):
    """The process overlay: a queued folder with a live ORCA process in it,
    and a folder with no job record at all, are both shown running."""
    cwd = {"4242": listing.calc / "Queued" / "a", "4343": listing.calc / "Plain"}
    monkeypatch.setenv("USER", "someone")
    monkeypatch.setattr(listing.module, "_recent_user_processes",
                        lambda _user: "4242 orca job.inp\n4343 xtb mol.xyz\n"
                                      "4444 bash\n")
    monkeypatch.setattr(listing.module.os, "readlink",
                        lambda path: str(cwd[path.split("/")[2]]))
    marks = _marks(listing.options())
    assert marks["Queued"] == "🔵"
    assert marks["Plain"] == "🔵"


def test_the_status_helpers_keep_their_answers():
    from delfin.dashboard.calculations_browser import job_status as js
    assert js._calc_job_status_activity_rank("r") == 2
    assert js._calc_job_status_activity_rank(" pd ") == 1
    assert js._calc_job_status_activity_rank("COMPLETED") == 0
    assert js._calc_job_status_activity_rank(None) == 0


def test_squeue_output_maps_to_top_level_folders(tmp_path, monkeypatch):
    from delfin.dashboard.calculations_browser import job_status as js
    root = tmp_path.resolve()
    (root / "A" / "deep").mkdir(parents=True)
    stdout = (f"17|R|{root / 'A' / 'deep'}\n"
              f"x|PD|{root / 'A'}\n"
              "18|R|N/A\n"
              f"19|R|{tmp_path.parent}\n"
              "garbage\n")
    monkeypatch.setattr(js.shutil, "which", lambda _name: "/bin/squeue")
    monkeypatch.setenv("USER", "someone")
    monkeypatch.setattr(js.subprocess, "run", lambda *a, **k: SimpleNamespace(
        returncode=0, stdout=stdout))
    assert js.calc_collect_slurm_status_dirs(root) == [
        (root / "A", 17, "R"), (root / "A", 0, "PD")]


def test_the_browser_no_longer_defines_the_section_only_delegates():
    tree = ast.parse(_BROWSER.read_text(encoding="utf-8"))
    create_tab = next(n for n in tree.body
                      if isinstance(n, ast.FunctionDef) and n.name == "create_tab")
    nested = {n.name: n for n in create_tab.body if isinstance(n, ast.FunctionDef)}
    assert not (set(_MOVED) - set(_DELEGATED)) & set(nested)
    for name in _DELEGATED:
        body = nested[name].body
        assert len(body) == 1 and isinstance(body[0], ast.Return), name
        assert ast.unparse(body[0]).startswith("return _job_status."), name
    module = ast.parse(_MODULE.read_text(encoding="utf-8"))
    defined = {n.name for n in module.body if isinstance(n, ast.FunctionDef)}
    assert set(_MOVED) <= defined


def test_the_new_module_does_not_import_the_browser():
    tree = ast.parse(_MODULE.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = [getattr(node, "module", None) or ""]
            names += [a.name for a in node.names]
            assert not any("tab_calculations_browser" in n for n in names), names


_SCOPE = re.compile(r"calc-scope-\d+")
#: The folder listing (left pane): where the job-status section's answers
#: show. The right pane may change on purpose in a later commit (the Calc NMR
#: panel gained Charge/Mult fields) without the move having changed anything.
_LISTING = "2/0"


def test_the_page_renders_identically():
    """The listing renders as on the base. ``calc_scope_id`` comes from
    ``id(state)``, a per-interpreter address;
    it alone is normalised, as in the alignment move's render test."""
    from delfin.agent import quality
    with tempfile.TemporaryDirectory(prefix="delfin-render-pair-") as tmp:
        base = quality.export_rev(_repo(None), REF, Path(tmp) / "from-ref")
        ctx = _context(Path(tmp))
        shared = Path(tmp) / "cwd"
        shared.mkdir()
        sides = [_SCOPE.sub("calc-scope-<volatile>",
                            render(str(t), module="delfin.dashboard.tab_calculations_browser",
                                   factory="create_tab", ctx=ctx, cwd=str(shared),
                                   section=_LISTING))
                 for t in (base, Path.cwd())]
    assert sides[0] == sides[1]
