"""The post-write notes and the bash IO2 gate verdict moved out of
``delfin/agent/api_client.py`` into ``delfin/agent/local_tools/write_notes.py``.

Input: both modules.  Semantics: every moved name is the same object
through the old path (``from delfin.agent.api_client import X`` keeps
working), the new module imports without importing api_client, the moved
code still runs where it is now (a patch on the new home bites), and the
gate verdict stays inside the safety frame: the self-modification guard
and the swarm spec both protect the new path.

Red on the base: ``delfin.agent.local_tools.write_notes`` does not exist,
and neither protected list names it.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import child_env

import delfin.agent.api_client as api
from delfin.agent.local_tools import write_notes

MOVED = (
    "_syntax_regression_note", "_diagnostics_note", "_diag_check_detailed",
    "_decode_exact", "_PayloadHit", "_io2_sbatch_gate_verdict",
)
NEW_PATH = "delfin/agent/local_tools/write_notes.py"


@pytest.mark.parametrize("name", MOVED)
def test_the_old_path_hands_out_the_same_object(name):
    assert getattr(api, name) is getattr(write_notes, name)
    assert getattr(write_notes, name).__module__ == write_notes.__name__


def test_the_new_module_imports_alone(tmp_path):
    root = Path(write_notes.__file__).resolve().parents[3]
    code = ("import sys; import delfin.agent.local_tools.write_notes as w; "
            "print('delfin.agent.api_client' in sys.modules)")
    out = subprocess.run([sys.executable, "-c", code], cwd=root, text=True,
                         capture_output=True, check=True,
                         env=dict(child_env(tmp_path), PYTHONPATH=str(root)))
    assert out.stdout.strip() == "False", out.stdout + out.stderr


def test_a_patch_on_the_new_home_bites_the_old_name(tmp_path, monkeypatch):
    class _Result:
        diagnostics = []
        note = "diagnostics unavailable: drill"

    monkeypatch.setattr(write_notes, "_diag_check_detailed",
                        lambda path, ws, old: _Result())
    note = api._diagnostics_note(tmp_path / "x.py", tmp_path, "")
    assert note == "\n\nDiagnostics after this edit: diagnostics unavailable: drill"


def test_the_gate_verdict_still_decides(monkeypatch):
    from delfin import hpc_io_check

    def _boom(cmd, env=None):
        raise RuntimeError("drill")

    monkeypatch.setattr(hpc_io_check, "sbatch_gate", _boom)
    may_run, err, warn = api._io2_sbatch_gate_verdict("sbatch job.sh")
    assert may_run is False and warn == ""
    assert json.loads(err)["code"] == "io_check_refused"
    may_run, err, warn = api._io2_sbatch_gate_verdict("ls")
    assert may_run is True and err is None
    assert warn.startswith("hpc_io_check could not run (RuntimeError: drill)")


def test_the_other_moved_helpers_answer_as_before(tmp_path):
    assert api._decode_exact(b"caf\xc3\xa9") == "café"
    assert api._decode_exact(b"\xff") is None
    assert api._decode_exact(None) is None
    hit = api._PayloadHit("refused", tmp_path)
    assert hit == "refused" and hit.path == tmp_path
    p = tmp_path / "m.py"
    assert api._syntax_regression_note(p, "x = 1\n", "x = (\n").startswith(
        "\n\nWARNING: m.py no longer parses as Python")
    assert api._syntax_regression_note(p, "x = 1\n", "x = 2\n") == ""


def test_the_self_modification_guard_protects_the_new_path():
    perms = api.KitToolPermissions(workspace="/tmp")
    assert NEW_PATH in api._DEFAULT_PATH_PROTECTED_GLOBS
    assert perms.matches_path_protected(NEW_PATH) is True


def test_a_swarm_spec_cannot_claim_the_new_path():
    from delfin.agent.swarm.spec import PROTECTED_GLOBS, SpecError, validate_spec
    assert NEW_PATH in PROTECTED_GLOBS
    with pytest.raises(SpecError, match="protected"):
        validate_spec({"goal": "g", "packages": [
            {"name": "A", "owned": ["delfin/agent/local_tools/**"]}]})
