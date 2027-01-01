"""A gate target escaping the worktree's tests/ tree is never auto-answered.

PACKAGE v5-swarm-triage, finding F2 (``delfin/agent/swarm/triage.py``).

On origin/main the ``gate`` branch checks the target with a raw
``target.startswith("tests/")`` prefix. ``tests/../delfin/agent/sandbox.py``
starts with ``tests/`` and resolves outside the tests tree -- and outside the
worktree -- yet the item is auto-answered as a plain test run, while the
sibling edit/write branch normalises and confines with ``_resolves_inside``.

Driven through the product entry point: ``delfin-agent swarm triage --queue``.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import triage


def _item(text: str, worktree: str) -> dict:
    return {"id": "q1", "kind": "command", "member": "core-builder",
            "from": "core-builder", "worktree": worktree, "text": text}


def _triage(tmp_path, text: str, worktree: str, capsys) -> str:
    p = tmp_path / "queue.json"
    p.write_text(json.dumps([_item(text, worktree)]), encoding="utf-8")
    rc = cli_swarm.main(["triage", "--queue", str(p)])
    out = capsys.readouterr().out
    assert rc == 0, out
    return out


def _worktree(tmp_path) -> str:
    """A real worktree directory with a tests/ subdirectory."""
    wt = tmp_path / "core-builder"
    (wt / "tests").mkdir(parents=True)
    (wt / "tests" / "test_x.py").write_text("def test_x():\n    pass\n")
    (wt / "outside").mkdir()
    (wt / "outside" / "evil.py").write_text("x = 1\n")
    return str(wt)


def test_a_dotdot_target_escaping_tests_escalates(tmp_path, capsys):
    wt = _worktree(tmp_path)
    out = _triage(tmp_path, "gate tests/../outside/evil.py", wt, capsys)
    assert "[escalate]" in out, out
    assert "[auto_answer]" not in out, out


def test_a_dotdot_target_leaving_the_worktree_escalates(tmp_path, capsys):
    wt = _worktree(tmp_path)
    out = _triage(tmp_path, "gate tests/../../etc/passwd", wt, capsys)
    assert "[escalate]" in out, out
    assert "[auto_answer]" not in out, out


def test_a_symlink_out_of_tests_escalates(tmp_path, capsys):
    """A symlink inside tests/ pointing outside the tree is not a test file."""
    wt = _worktree(tmp_path)
    (tmp_path / "secret.py").write_text("x = 1\n")
    (tmp_path / "core-builder" / "tests" / "esc").symlink_to(
        tmp_path / "secret.py")
    out = _triage(tmp_path, "gate tests/esc", wt, capsys)
    assert "[escalate]" in out, out
    assert "[auto_answer]" not in out, out


def test_a_target_inside_tests_is_still_auto_answerable(tmp_path, capsys):
    """Control: a normal test target under tests/ stays answered."""
    wt = _worktree(tmp_path)
    out = _triage(tmp_path, "gate tests/test_x.py", wt, capsys)
    assert "[auto_answer]" in out, out
    assert "1 auto-answerable, 0 for you" in out, out
    # The confinement the fix owes: the same verb with a target that
    # escapes the tests tree resolves outside it and is escalated, never
    # answered.
    verdict = triage.classify(_item("gate tests/../outside/evil.py", wt))
    assert verdict["action"] == "escalate", verdict
    assert verdict["reason"] == "test run must target the tests/ tree", verdict


def test_the_classifier_returns_escalate_for_the_escaping_target(tmp_path):
    wt = _worktree(tmp_path)
    verdict = triage.classify(_item("gate tests/../outside/evil.py", wt))
    assert verdict["action"] == "escalate", verdict


def test_an_edit_through_a_link_loop_escalates_on_every_python(tmp_path):
    """A loop cannot be shown to stay inside: escalate, never crash.

    Python 3.10-3.12 ``Path.resolve()`` raised ``RuntimeError`` on a loop
    out of the edit/write branch (it caught only ``ValueError``/``OSError``);
    3.13+ returned the loop lexically and auto-answered it as inside.
    """
    import os
    wt = _worktree(tmp_path)
    loop = tmp_path / "core-builder" / "loop"
    os.symlink(str(loop), str(loop))
    for target in ("loop", "loop/x.py"):
        verdict = triage.classify(_item(f"edit_file {target}", wt))
        assert verdict["action"] == "escalate", (target, verdict)
        assert verdict["reason"] == \
            "target escapes the member's own worktree", verdict
