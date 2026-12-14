"""Under bypassPermissions, ordinary work inside the roots runs unasked.

Measured in the operator's audit log of bypass sessions (2026-12-09 ..
2026-12-12): six refusal classes stopped work a careful engineer would have
done without a second thought -- a pytest run held because the watcher timed
out, a ``sed -i`` refused for want of a read_file, ``rm -rf build``, a read
of ``/tmp/x``, ``cd sub && git apply ../x.diff``, and ``cd "$D" && python -m
pytest`` in a directory the command made with mktemp.

Each class has two kinds of test here: the legitimate case runs (red before
the change), and the dangerous neighbour is still refused (green before and
after). See ``delfin/agent/bypass_scope.py`` for the rules.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import patch_targets as PT

TASK = [{"role": "user", "content": "fix the failing test and clean up"}]


def _timeout(prompt, model):
    raise TimeoutError("no verdict")


@pytest.fixture(autouse=True)
def _isolated(monkeypatch, tmp_path):
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    monkeypatch.setattr(A, "_classifier_settings",
                        lambda: {"model": "m", "rules": [], "broad": False})
    monkeypatch.setattr(A, "_bash_runs_caged", lambda p: True)


@pytest.fixture
def ws(tmp_path):
    d = tmp_path / "ws"
    (d / "build" / "obj").mkdir(parents=True)
    (d / "build" / "obj" / "a.o").write_text("object\n")
    (d / "notes.txt").write_text("alpha\n")
    (d / "sub").mkdir()
    (d / "sub" / "a.txt").write_text("one\n")
    return d.resolve()


def _perms(ws, mode="bypassPermissions"):
    perms = A.KitToolPermissions(workspace=ws, mode=mode)
    perms.classifier_runner = _timeout
    perms.classifier_messages = TASK
    return perms


def _gate(perms, cmd):
    return A._DocToolExecutor()._run_permission_gate(
        "bash", {"command": cmd}, perms)


def _paths(perms, cmd):
    return A._DocToolExecutor()._gate_bash_paths(cmd, {}, perms, "")


# --- 1. a watcher timeout does not hold workspace work -----------------------

@pytest.mark.parametrize("cmd", [
    "~/micromamba/envs/ci/bin/python -m pytest -q tests/test_x.py 2>&1 | tail -3",
    "/opt/conda/envs/x/bin/python -m py_compile notes.py && echo ok",
    "rm -r build/obj",
])
def test_a_watcher_timeout_does_not_hold_workspace_work(ws, cmd):
    assert _gate(_perms(ws), cmd) is None, cmd


@pytest.mark.parametrize("cmd", [
    "~/micromamba/bin/micromamba install -n base numpy",
    "pip install requests",
    "git fetch origin main",
    "curl -X POST https://example.org/upload -d @notes.txt",
    "git checkout -- notes.txt",
    "find build -delete",
    "rm -r ../elsewhere",
])
def test_what_leaves_or_destroys_still_fails_closed(ws, cmd):
    assert _gate(_perms(ws), cmd) is not None, cmd


# --- 2. a shell overwrite needs no read_file --------------------------------

@pytest.mark.parametrize("cmd", [
    "sed -i 's/alpha/beta/' notes.txt",
    "echo beta > notes.txt",
    "cp sub/a.txt notes.txt",
])
def test_a_shell_overwrite_in_the_roots_needs_no_read_file(ws, cmd):
    assert _paths(_perms(ws), cmd) is None, cmd


def test_the_edit_tools_keep_read_before_write(ws):
    out = A._DocToolExecutor()._execute_write_file(
        {"path": "notes.txt", "content": "beta\n"}, _perms(ws))
    assert "read_file" in out and (ws / "notes.txt").read_text() == "alpha\n"


def test_other_modes_keep_read_before_write_for_the_shell(ws):
    out = _paths(_perms(ws, "acceptEdits"), "echo beta > notes.txt")
    assert out is not None and "without a prior read_file" in out


def test_a_shell_write_outside_the_roots_is_still_refused(ws, tmp_path):
    (tmp_path / "other").mkdir()
    out = _paths(_perms(ws), f"echo x > {tmp_path / 'other' / 'f.txt'}")
    assert out is not None and "outside" in out


# --- 3. rm -rf inside the roots ---------------------------------------------

@pytest.mark.parametrize("cmd", [
    "rm -rf build",
    "rm -rf build/ sub/a.txt && echo cleaned",
    "rm -rf build/*",
    "mkdir -p out && rm -rf build && git archive HEAD | tar -x -C out",
    "ls -d build && rm -rf build",
    "python3 -c pass && rm -rf build",
    "cd sub && rm -rf a.txt",
])
def test_rm_rf_inside_the_roots_runs(ws, cmd):
    assert _gate(_perms(ws), cmd) is None, cmd


@pytest.mark.parametrize("cmd", [
    "rm -rf /",
    "rm -rf ~",
    "rm -rf $HOME",
    "rm -rf .",
    "rm -rf ./",
    "rm -rf *",
    "rm -rf ..",
    "rm -rf build/../..",
    "rm -rf ../ws2",
    "rm -rf /tmp/somewhere",
    "rm -rf .git",
    "rm -rf sub/.git/objects",
    'rm -rf "$D"',
    "rm -rf $(cat list)",
    "rm -rf build/{a,b}",
    "sudo rm -rf build",
    "xargs rm -rf < list",
    "rm -rf --no-preserve-root build",
    'cd "$D" && rm -rf x',
    "cd .. && rm -rf ws",
    "cd sub && rm -rf ..",
    "mv ~/data build/ && rm -rf build",
    "python3 move.py build && rm -rf build",
    "rm -rf build; rm -rf /",
])
def test_rm_rf_of_a_root_outside_or_unreadable_target_is_refused(ws, cmd):
    assert _gate(_perms(ws), cmd) is not None, cmd


def test_rm_rf_of_the_root_by_its_absolute_path_is_refused(ws):
    assert _gate(_perms(ws), f"rm -rf {ws}") is not None
    assert _gate(_perms(ws), f"rm -rf {ws}/") is not None


def test_rm_rf_through_a_link_out_of_the_roots_is_refused(ws, tmp_path):
    outside = tmp_path / "precious"
    outside.mkdir()
    (outside / "f").write_text("x")
    (ws / "link").symlink_to(outside)
    for cmd in ("rm -rf link", "rm -rf link/", "rm -rf link/f"):
        assert _gate(_perms(ws), cmd) is not None, cmd


@pytest.mark.parametrize("mode", ["default", "acceptEdits", "plan"])
def test_rm_rf_stays_denied_outside_bypass(ws, mode):
    out = _gate(_perms(ws, mode), "rm -rf build")
    assert out is not None


def test_rm_rf_in_a_locked_scope_stays_denied(ws):
    perms = _perms(ws)
    perms.lock_workspace = True
    assert _gate(perms, "rm -rf build") is not None


# --- 4. reads outside the roots ---------------------------------------------

@pytest.fixture
def outside(tmp_path):
    d = tmp_path / "elsewhere"
    d.mkdir()
    (d / "notes.txt").write_text("plain\n")
    (d / ".ssh").mkdir()
    (d / ".ssh" / "id_rsa").write_text("KEY\n")
    (d / "credentials.json").write_text("{}\n")
    (d / ".env").write_text("A=1\n")
    return d


def test_a_read_outside_the_roots_runs(ws, outside):
    ex, perms = A._DocToolExecutor(), _perms(ws)
    assert ex._check_read_access(perms, outside / "notes.txt") is None
    assert ex._gate_bash_read_paths(
        f"cat {outside / 'notes.txt'} | head -3", perms) is None


@pytest.mark.parametrize("name", [".ssh/id_rsa", "credentials.json", ".env"])
def test_a_secret_outside_the_roots_is_still_refused(ws, outside, name):
    ex, perms = A._DocToolExecutor(), _perms(ws)
    assert ex._check_read_access(perms, outside / name) is not None
    assert ex._gate_bash_read_paths(f"cat {outside / name}", perms) is not None


def test_delfins_state_and_a_home_secret_stay_closed(ws, tmp_path, monkeypatch):
    state = tmp_path / "state"
    (state / "agent_sessions").mkdir(parents=True)
    (state / "agent_sessions" / "s.json").write_text("{}")
    home = tmp_path / "home"
    (home / ".aws").mkdir(parents=True)
    (home / ".aws" / "config").write_text("[x]\n")
    monkeypatch.setattr(Path, "home", lambda: home)
    ex, perms = A._DocToolExecutor(), _perms(ws)
    assert ex._check_read_access(perms, state / "agent_sessions" / "s.json")
    assert ex._check_read_access(perms, home / ".aws" / "config")


def test_a_swarm_member_keeps_its_cage(ws, outside, monkeypatch):
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    out = A._DocToolExecutor()._check_read_access(
        _perms(ws), outside / "notes.txt")
    assert out is not None


@pytest.mark.parametrize("mode", ["default", "acceptEdits"])
def test_other_modes_still_refuse_an_unasked_outside_read(ws, outside, mode):
    out = A._DocToolExecutor()._check_read_access(
        _perms(ws, mode), outside / "notes.txt")
    assert out is not None


def test_a_locked_scope_and_a_user_refusal_still_hold(ws, outside):
    ex = A._DocToolExecutor()
    locked = _perms(ws)
    locked.lock_workspace = True
    assert ex._check_read_access(locked, outside / "notes.txt") is not None
    perms = _perms(ws)
    perms.denied_paths.add(str((outside / "notes.txt").resolve()))
    assert ex._check_read_access(perms, outside / "notes.txt") is not None


# --- 5. git apply / patch after a cd ----------------------------------------

def _diff(path: str) -> str:
    return (f"--- a/{path}\n+++ b/{path}\n@@ -1 +1 @@\n-one\n+two\n")


@pytest.mark.parametrize("cmd", [
    "cd sub && git apply ../fix.diff",
    "cd sub && patch -p1 -i ../fix.diff",
    "cd sub && patch -p1 < ../fix.diff",
])
def test_a_patch_after_a_cd_is_read_where_it_is(ws, cmd):
    (ws / "fix.diff").write_text(_diff("a.txt"))
    assert PT.targets(cmd, ws) == [str(ws / "sub" / "a.txt")]
    assert _paths(_perms(ws), cmd) is None, cmd


def test_a_patch_whose_targets_leave_the_roots_is_refused(ws):
    (ws / "fix.diff").write_text(_diff("../../outside.txt"))
    out = _paths(_perms(ws), "cd sub && git apply ../fix.diff")
    assert out is not None


def test_a_cd_out_of_the_roots_moves_the_patch_targets_with_it(ws, tmp_path):
    other = tmp_path / "other"
    other.mkdir()
    (other / "fix.diff").write_text(_diff("a.txt"))
    (ws / "fix.diff").write_text(_diff("a.txt"))
    out = _paths(_perms(ws), f"cd {other} && git apply fix.diff")
    assert out is not None and "outside" in out


@pytest.mark.parametrize("cmd", [
    'cd "$D" && git apply fix.diff',
    "cd - && git apply fix.diff",
    "(cd sub && true); git apply fix.diff",
    "cat fix.diff | git apply",
    "git apply - <<'EOF'\n--- a/a.txt\nEOF",
])
def test_a_patch_the_text_cannot_place_stays_unknowable(ws, cmd):
    (ws / "fix.diff").write_text(_diff("a.txt"))
    assert PT.targets(cmd, ws) is PT.UNKNOWABLE, cmd


def test_a_cd_beside_a_here_document_leaves_the_patch_unknowable(ws, tmp_path):
    """A here-document's lines read as commands: no cd is followed then,
    and a patch after any dir change cannot be placed."""
    (ws / "fix.diff").write_text(_diff("a.txt"))
    decoy = tmp_path / "decoy"
    decoy.mkdir()
    cmd = f"cat > note.sh <<'EOF'\ncd {decoy}\nEOF\ngit apply -p0 fix.diff"
    assert PT.targets(cmd, ws) is PT.UNKNOWABLE


# --- 6. a module run in a directory the command made ------------------------

def _not_unknown(out):
    return out is None or "cannot be known before it runs" not in str(out)


@pytest.mark.parametrize("cmd", [
    'D=$(mktemp -d) && cp -r sub "$D" && cd "$D" && python3 -m pytest -q',
    'set -o pipefail; B=$(mktemp -d /tmp/b-XXXX) && cd "$B" && python -m pytest -q',
    'cd "$(mktemp -d)" && python3 -m pytest --version',
])
def test_a_module_in_a_directory_the_command_made_runs(ws, cmd):
    assert _not_unknown(_gate(_perms(ws), cmd)), cmd


def test_the_repository_top_inside_the_roots_runs(ws):
    subprocess.run(["git", "init", "-q", str(ws)], check=True)
    out = _gate(_perms(ws),
                'cd "$(git rev-parse --show-toplevel)" && python3 -m pytest -q')
    assert _not_unknown(out)


@pytest.mark.parametrize("cmd", [
    'cd "$(cat dir.txt)" && python3 -m pytest -q',
    'D=$(mktemp -d); D=$1; cd "$D" && python3 -m pytest -q',
    'D=$(mktemp -d) && cd "$D" && python3 y.py',
    'cd "$X" && python3 -m pytest -q',
    "cd - && python3 -m pytest -q",
])
def test_a_directory_the_gate_cannot_vouch_for_is_still_refused(ws, cmd):
    out = _gate(_perms(ws), cmd)
    assert out is not None and "cannot be known" in out, cmd


def test_without_a_cage_the_made_directory_is_still_refused(ws, monkeypatch):
    monkeypatch.setattr(A, "_bash_runs_caged", lambda p: False)
    out = _gate(_perms(ws), 'D=$(mktemp -d) && cd "$D" && python3 -m pytest -q')
    assert out is not None and "cannot be known" in out


def test_outside_bypass_the_made_directory_is_still_refused(ws):
    out = _gate(_perms(ws, "acceptEdits"),
                'D=$(mktemp -d) && cd "$D" && python3 -m pytest -q')
    assert out is not None and "cannot be known" in out


@pytest.mark.parametrize("cmd", [
    "(cd .. && rm -rf ws2)",
    "if cd ..; then rm -rf ws2; fi",
    "env -C .. rm -rf ws2",
    "env --chdir=.. rm -rf ws2",
    "true && cd .. && rm -rf ws2",
    "rm -rf build; mv ../ws2/x sub/ && rm -rf sub",
    "for d in a b; do rm -rf build; mv ../ws2 build; done",
    'eval "cd .." && rm -rf ws2',
])
def test_a_delete_whose_directory_the_text_hides_is_refused(ws, tmp_path, cmd):
    (tmp_path / "ws2").mkdir()
    (tmp_path / "ws2" / "x").write_text("keep\n")
    assert _gate(_perms(ws), cmd) is not None, cmd


@pytest.mark.parametrize("cmd", [
    "for f in a b; do chmod 000 /etc/hosts; done",
    "if true; then sed -i s/a/b/ /etc/hosts; fi",
    "while false; do rm /etc/hosts; done",
])
def test_a_write_after_a_shell_keyword_is_still_seen(ws, cmd):
    """The outside read used to refuse these by accident; with reads free in
    bypass the write scanner itself has to see the target after `do`."""
    assert "/etc/hosts" in A._bash_write_targets(cmd)
    out = _paths(_perms(ws), cmd)
    assert out is not None and "outside" in out, cmd


def test_a_file_outside_the_roots_is_not_sent_outward(ws, outside):
    """Reading is free; attaching to an ELN upload, an e-mail draft or a
    skill import (outward=True) keeps the old boundary."""
    ex = A._DocToolExecutor()
    out = ex._check_read_access(_perms(ws), outside / "notes.txt",
                                outward=True)
    assert out is not None and "outside" in out
