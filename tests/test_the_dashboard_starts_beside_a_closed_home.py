"""The dashboard's start cell runs in a home beside one it may not read.

With an account per person on the Pi, a person's dashboard runs in
/home/<person>/agent_workspace, and the start cell looks upward for a
checkout (<dir>/delfin/__init__.py). At /home it asks about
/home/delfin/__init__.py -- the agent account's home, closed (0700) -- and
Path.exists() raised PermissionError: "There was an error when executing
cell [1]" for every person (2026-11-30, first login after the move).
A folder that cannot be read is no checkout, and the search goes on.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import child_env

NOTEBOOK = Path(__file__).resolve().parents[1] / "delfin" / "notebooks" / "delfin_dashboard.ipynb"


def _search_part() -> str:
    cell = json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"][0]
    code = "".join(cell["source"])
    return code.split("from delfin.dashboard import")[0]


@pytest.mark.skipif(os.name == "nt" or getattr(os, "geteuid", lambda: 0)() == 0,
                    reason="needs POSIX permissions and a non-root user")
def test_a_closed_neighbour_home_is_no_checkout_and_no_error(tmp_path):
    home = tmp_path / "home"
    closed = home / "delfin"                     # another account's home
    closed.mkdir(parents=True)
    (closed / "secret").write_text("x")
    work = home / "anna" / "agent_workspace"
    work.mkdir(parents=True)
    closed.chmod(0)
    try:
        code = _search_part() + f"print('searched', [p for p in sys.path if p.startswith({str(tmp_path)!r})])\n"
        done = subprocess.run([sys.executable, "-I", "-c", code], cwd=str(work),
                              env=child_env(tmp_path),
                              capture_output=True, text=True, timeout=60)
    finally:
        closed.chmod(0o700)
    assert done.returncode == 0, done.stderr
    assert "searched []" in done.stdout          # nothing found, nothing raised


def test_a_checkout_above_is_still_found(tmp_path):
    repo = tmp_path / "repo"
    (repo / "delfin").mkdir(parents=True)
    (repo / "delfin" / "__init__.py").write_text("")
    work = repo / "sub" / "deeper"
    work.mkdir(parents=True)
    code = _search_part() + "print(sys.path[0])\n"
    done = subprocess.run([sys.executable, "-I", "-c", code], cwd=str(work),
                          env=child_env(tmp_path),
                          capture_output=True, text=True, timeout=60)
    assert done.returncode == 0, done.stderr
    assert Path(done.stdout.strip()) == repo


@pytest.mark.skipif(os.name == "nt" or getattr(os, "geteuid", lambda: 0)() == 0,
                    reason="needs POSIX permissions and a non-root user")
def test_the_agent_and_the_dashboard_skip_a_closed_neighbour_home(tmp_path, monkeypatch):
    """The same search in three more places: where the agent works
    (tab_agent: "Engine error: Permission denied: '/home/delfin/__init__.py'"),
    the dashboard's root, and the agent client's own-repo check."""
    from delfin.agent import api_client
    from delfin.dashboard import tab_agent
    import delfin.dashboard as dashboard
    home = tmp_path / "home"
    closed = home / "delfin"
    closed.mkdir(parents=True)
    work = home / "anna" / "agent_workspace"
    work.mkdir(parents=True)
    closed.chmod(0)
    try:
        assert tab_agent._agent_workspace_from_launch(str(work), None) == work
        monkeypatch.chdir(work)
        monkeypatch.setitem(sys.modules, "delfin", None)     # not importable: the cwd search runs
        try:
            assert dashboard._find_delfin_root() is None
        finally:
            monkeypatch.undo()
        assert api_client._is_delfin_workspace(closed) is False
    finally:
        closed.chmod(0o700)
