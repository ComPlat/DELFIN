"""A shell command of a DELFIN session whose code lives under ``/tmp``
imports the WHOLE ``delfin`` package, not the helper's directory alone.

The bubblewrap shell cage (``api_client._bash_isolation_argv``) replaces
``/tmp`` with a fresh tmpfs and binds back what its helper needs: the
``landlock_exec`` helper and its interpreter. It bound the helper's own
directory, ``<root>/delfin/agent``, and nothing else of the package. A real
run's code copy lives under ``/tmp`` (``realrun._one``: the side's code is a
``git archive`` in ``delfin-realrun-code-*``, on the run's ``PYTHONPATH``),
so inside that run's shell ``delfin`` was a namespace package holding the
one directory ``agent``: every ``delfin-agent`` subcommand an agent called
died while building its parser, at ``import delfin.common``
(``ModuleNotFoundError``, measured in a real run of a CLI feature, which
therefore never reached the feature's code).

What this pins, measured by running the session's own cage:

* with the package copied under ``/tmp`` and on ``PYTHONPATH`` -- the real
  run's layout -- a caged command imports ``delfin`` as a regular package
  from that copy and imports ``delfin.common`` from it;
* the package stays read-only in the cage, the workspace stays writable,
  and a write outside the workspace is still refused or never reaches the
  host;
* the bind rule itself (``shell_sandbox._tmp_binds_for_the_helper``):
  the package root under ``/tmp`` read-only, nothing for a path outside
  ``/tmp`` (the ``/`` bind shows it), and nothing for a package inside a
  writable root (a read-only bind there would take the write away from
  that part of the workspace).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

import delfin
from conftest import requires_a_working_sandbox
from delfin.agent import api_client as A
from delfin.agent import shell_sandbox

#: Run inside the copy (``python -P``, ``PYTHONPATH`` = the copy): builds the
#: session's bash argv exactly as the bash tool does under ``--isolate`` and
#: runs it, printing the command's exit code and output.
_DRIVER = r"""
import json, os, subprocess, sys
from pathlib import Path
import delfin
copy = sys.argv[1]
assert os.path.realpath(delfin.__file__).startswith(copy), delfin.__file__
from delfin.agent import api_client as A
A.set_bash_isolation_override("bwrap")
ws = Path(sys.argv[2])
perms = A.KitToolPermissions(workspace=ws, mode="default")
argv = A._bash_isolation_argv(sys.argv[3], ws, perms)
r = subprocess.run(argv, cwd=str(ws), capture_output=True, text=True, timeout=240)
print(json.dumps({"rc": r.returncode, "out": r.stdout, "err": r.stderr[-3000:],
                  "bwrap": argv[:1] == ["bwrap"]}))
"""


@pytest.fixture
def code_under_tmp():
    """The running ``delfin`` package copied below ``/tmp`` (a real run's
    code copy sits there), and a workspace and a HOME beside it."""
    if not shell_sandbox._bwrap_functional():
        pytest.skip("bubblewrap does not run here: the tmpfs /tmp cage is "
                    "what this measures")
    top = Path(tempfile.mkdtemp(prefix="delfin-cagepkg-", dir="/tmp"))
    try:
        code = top / "code"
        shutil.copytree(Path(delfin.__file__).resolve().parent, code / "delfin",
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        (top / "ws").mkdir()
        (top / "home").mkdir()
        yield top
    finally:
        shutil.rmtree(top, ignore_errors=True)


def _caged(top: Path, command: str) -> dict:
    import json
    code = top / "code"
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "LANG": "C.UTF-8",
           "HOME": str(top / "home"), "PYTHONPATH": str(code),
           "OMP_NUM_THREADS": "1"}
    p = subprocess.run([sys.executable, "-P", "-c", _DRIVER, str(code),
                        str(top / "ws"), command],
                       cwd=str(top / "ws"), env=env, capture_output=True,
                       text=True, timeout=300)
    assert p.returncode == 0, p.stderr[-3000:]
    res = json.loads(p.stdout.strip().splitlines()[-1])
    assert res["bwrap"], "the session did not build the bubblewrap cage"
    return res


@requires_a_working_sandbox
def test_a_caged_command_imports_delfin_common_from_the_tmp_copy(code_under_tmp):
    py = sys.executable
    res = _caged(code_under_tmp,
                 f"{py} -c 'import delfin, delfin.common; "
                 f"print(delfin.__file__); print(delfin.common.__file__)'")
    pkg = str(code_under_tmp / "code" / "delfin")
    assert res["rc"] == 0, res["err"]
    lines = res["out"].split()
    assert lines == [f"{pkg}/__init__.py", f"{pkg}/common/__init__.py"], res


@requires_a_working_sandbox
def test_the_package_stays_read_only_and_the_workspace_writable(code_under_tmp):
    pkg = code_under_tmp / "code" / "delfin"
    # Outside /tmp and outside every root: the interpreter's own prefix,
    # read-only through the "/" bind. (A path under /tmp would land in the
    # cage's fresh tmpfs and never reach the host -- checked below too.)
    outside = Path(sys.prefix) / f"planted-{code_under_tmp.name}"
    beside = code_under_tmp / "home" / "planted"
    try:
        res = _caged(code_under_tmp,
                     f"touch {pkg}/planted; echo pkg=$?; "
                     f"touch {outside}; echo out=$?; "
                     f"touch {beside}; "
                     "echo ok > made.txt; echo ws=$?")
        assert "pkg=1" in res["out"] and "out=1" in res["out"], res
        assert "ws=0" in res["out"], res
        assert not (pkg / "planted").exists()
        assert not outside.exists()
        assert not beside.exists()
        assert (code_under_tmp / "ws" / "made.txt").read_text() == "ok\n"
    finally:
        if outside.exists():
            outside.unlink()


def test_the_bind_rule_names_the_package_root_under_tmp():
    helper = "/tmp/delfin-x/code/delfin/agent/landlock_exec.py"
    binds = shell_sandbox._tmp_binds_for_the_helper(helper, ["/tmp/delfin-x/ws"])
    pairs = [binds[i:i + 3] for i in range(0, len(binds), 3)]
    assert ["--ro-bind", "/tmp/delfin-x/code/delfin",
            "/tmp/delfin-x/code/delfin"] in pairs, binds
    assert all(p[0] == "--ro-bind" and p[1] == p[2] for p in pairs), binds
    assert not any(p[1].endswith("/delfin/agent") for p in pairs), binds


def test_the_bind_rule_leaves_paths_outside_tmp_to_the_root_bind():
    binds = shell_sandbox._tmp_binds_for_the_helper(
        "/opt/x/delfin/agent/landlock_exec.py", [])
    assert "/opt/x/delfin" not in binds, binds
    assert all(b == "--ro-bind" or b.startswith("/tmp") or b == "/tmp"
               for b in binds), binds


def test_the_bind_rule_does_not_shadow_a_writable_root():
    # A DELFIN checkout under /tmp used as the session's workspace: its
    # package is visible through the writable root, and a read-only bind of
    # it would make that part of the workspace unwritable.
    binds = shell_sandbox._tmp_binds_for_the_helper(
        "/tmp/wt/delfin/agent/landlock_exec.py", ["/tmp/wt"])
    assert "/tmp/wt/delfin" not in binds, binds
    assert "/tmp/wt/delfin/agent" not in binds, binds
