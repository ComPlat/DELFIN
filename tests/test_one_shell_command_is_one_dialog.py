"""One shell command is one dialog, and that dialog shows the command.

Measured on main (scripted chat on a pty, default mode): ``rm x`` was asked
twice (the command, then its target); ``mkdir -p d && cd d && xtb ... >
xtb.out`` twice, once per target; a live ``rm f && rmdir d`` three times.
The write dialog read only ``bash -> calc.py``.

Rule (write_dialog): a yes to the command dialog answers its writes, since
that dialog names them; without a command dialog the targets are asked once,
together, with ``$ <command>``, the list and a cheap diff. What must still
refuse or ask on its own -- outside the roots, protected paths, calc files,
files refused earlier, read-before-write -- is untouched.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import api_client as A


class _Asker:
    def __init__(self, answer=True):
        self.answer = answer
        self.calls: list[tuple[str, dict, str]] = []

    def __call__(self, name, args, preview):
        self.calls.append((name, dict(args), preview))
        return self.answer


@pytest.fixture
def ws(tmp_path):
    perms = A.KitToolPermissions(workspace=tmp_path, mode="default")
    asker = _Asker()
    perms.confirm_callback = asker
    ex = A._DocToolExecutor.__new__(A._DocToolExecutor)
    return ex, perms, asker, tmp_path


def _read(perms, path):
    """The read baseline the shell's read-before-write rule asks for."""
    perms.read_tracker[str(path.resolve())] = path.stat().st_mtime


def _error(out) -> str:
    if out is None:
        return ""
    return str(json.loads(out).get("error") or "")


def test_a_command_with_two_write_targets_gives_exactly_one_dialog(ws):
    ex, perms, asker, root = ws
    cmd = "mkdir -p run && cd run && echo hi > out.txt"
    assert ex._gate_bash_write_targets(cmd, {}, perms) is None
    assert len(asker.calls) == 1, [c[2] for c in asker.calls]
    preview = asker.calls[0][2]
    assert preview.startswith("[SHELL WRITE]")
    assert f"$ {cmd}" in preview
    assert "run" in preview and "run/out.txt" in preview


def test_a_yes_to_the_command_answers_its_writes(ws):
    ex, perms, asker, root = ws
    (root / "x.txt").write_text("x\n")
    _read(perms, root / "x.txt")
    assert ex._gate_bash_write_targets(
        "rm x.txt && rmdir sub", {}, perms, approved=True) is None
    assert asker.calls == []


def test_one_command_through_the_whole_gate_is_one_dialog(ws):
    ex, perms, asker, root = ws
    ex = A._DocToolExecutor()
    (root / "x.txt").write_text("x\n")
    _read(perms, root / "x.txt")
    out = ex.execute("bash", {"command": "rm x.txt"}, perms)
    assert len(asker.calls) == 1, [c[2] for c in asker.calls]
    assert asker.calls[0][2].startswith("$ rm x.txt")
    assert "writes: x.txt" in asker.calls[0][2]
    assert not (root / "x.txt").exists(), out


def test_a_refusal_closes_every_target_and_says_who_refused(ws):
    ex, perms, asker, root = ws
    asker.answer = False
    err = _error(ex._gate_bash_write_targets(
        "touch a.txt b.txt", {}, perms))
    assert "user denied" in err and "a.txt" in err and "b.txt" in err
    assert len(asker.calls) == 1
    for name in ("a.txt", "b.txt"):
        assert perms.action_denied_earlier(
            "write", str((root / name).resolve()))


def test_outside_the_roots_is_still_refused_without_a_dialog(ws, tmp_path_factory):
    ex, perms, asker, root = ws
    other = tmp_path_factory.mktemp("elsewhere") / "f.txt"
    err = _error(ex._gate_bash_write_targets(
        f"echo x > {other}", {}, perms, approved=True))
    assert err.startswith("blocked:")
    assert asker.calls == []


def test_a_file_refused_earlier_stays_refused_after_a_yes(ws):
    ex, perms, asker, root = ws
    target = (root / "keep.txt").resolve()
    perms.record_denied_action("write", str(target))
    err = _error(ex._gate_bash_write_targets(
        "touch keep.txt", {}, perms, approved=True))
    assert "already refused" in err
    assert asker.calls == []


def test_read_before_write_still_holds_after_a_yes(ws):
    ex, perms, asker, root = ws
    (root / "cfg.py").write_text("A = 1\n")
    err = _error(ex._gate_bash_write_targets(
        "sed -i 's/A/B/' cfg.py", {}, perms, approved=True))
    assert "read_file" in err


def test_a_calc_file_is_still_asked_after_a_yes(ws):
    ex, perms, asker, root = ws
    calc = root / "calc"
    calc.mkdir()
    perms.is_confirm_write_path = lambda p: str(p).startswith(str(calc))
    assert ex._gate_bash_write_targets(
        "touch calc/new.inp", {}, perms, approved=True) is None
    assert len(asker.calls) == 1
    assert "CALC EDIT" in asker.calls[0][2]


def test_the_sed_preview_is_a_diff_of_the_change(ws):
    ex, perms, asker, root = ws
    f = root / "calc.py"
    f.write_text("def add(a, b):\n    return a - b\n")
    _read(perms, f)
    assert ex._gate_bash_write_targets(
        "sed -i 's/a - b/a + b/' calc.py", {}, perms) is None
    preview = asker.calls[0][2]
    assert "-    return a - b" in preview
    assert "+    return a + b" in preview
    assert f.read_text().endswith("a - b\n"), "the preview must not write"


def test_a_sed_preview_cannot_run_or_write_anything(ws, tmp_path_factory):
    ex, perms, asker, root = ws
    f = root / "a.txt"
    f.write_text("x\n")
    _read(perms, f)
    spill = tmp_path_factory.mktemp("spill") / "w.txt"
    ex._gate_bash_write_targets(
        f"sed -i -e 's/x/y/w {spill}' a.txt", {}, perms)
    assert not spill.exists()


def test_an_overwrite_shows_what_it_replaces(ws):
    ex, perms, asker, root = ws
    f = root / "result.txt"
    f.write_text("old line\n")
    _read(perms, f)
    ex._gate_bash_write_targets("python3 analyze.py > result.txt", {}, perms)
    preview = asker.calls[0][2]
    assert "overwrites result.txt" in preview and "- old line" in preview


def test_an_append_shows_no_overwrite(ws):
    ex, perms, asker, root = ws
    f = root / "NOTES.md"
    f.write_text("# notes\n")
    _read(perms, f)
    ex._gate_bash_write_targets("echo extra >> NOTES.md", {}, perms)
    assert "overwrites" not in asker.calls[0][2]


def test_the_command_line_is_masked(ws):
    ex, perms, asker, root = ws
    token = "ghp_" + "A" * 36
    ex._gate_bash_write_targets(
        f"curl -H 'Authorization: token {token}' x > out.txt", {}, perms)
    assert token not in asker.calls[0][2]


def test_acceptedits_still_asks_nothing_for_a_workspace_write(ws):
    ex, perms, asker, root = ws
    perms.mode = "acceptEdits"
    assert ex._gate_bash_write_targets(
        "mkdir -p d && touch d/a d/b", {}, perms) is None
    assert asker.calls == []


def test_the_command_dialog_names_the_files_it_writes():
    from delfin.agent import write_dialog as WD
    preview = WD.command_preview("mkdir -p d && echo x > d/out.txt")
    assert preview.startswith("$ mkdir -p d")
    writes = preview.split("writes: ", 1)[1]
    assert sorted(writes.split(", ")) == ["d", "d/out.txt"]
    assert WD.command_preview("ls -la") == "$ ls -la"
