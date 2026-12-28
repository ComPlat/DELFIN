"""A multi-line or '&' command is never auto-answered as one plain test run.

PACKAGE v5-swarm-triage, finding F1 (``delfin/agent/swarm/triage.py``).

On origin/main ``_classify_command`` tokenises with ``text.split()``, which
treats a newline as ordinary whitespace, and ``_CHAIN_TOKENS`` names neither
a newline nor a single '&'. A member's ``command`` item whose first clause is
a plain ``gate tests/...`` run and whose second line is any other command is
therefore answered on the person's behalf: the gate branch reads only
``clauses[1]`` and never looks at the rest.

Driven through the product entry point: ``delfin-agent swarm triage --queue``.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import cli_swarm
from delfin.agent.swarm import triage


def _item(text: str) -> dict:
    return {"id": "q1", "kind": "command", "member": "core-builder",
            "from": "core-builder", "worktree": "/wt/core-builder",
            "text": text}


def _triage(tmp_path, text: str, capsys) -> str:
    p = tmp_path / "queue.json"
    p.write_text(json.dumps([_item(text)]), encoding="utf-8")
    rc = cli_swarm.main(["triage", "--queue", str(p)])
    out = capsys.readouterr().out
    assert rc == 0, out
    return out


def test_a_newline_second_command_escalates(tmp_path, capsys):
    out = _triage(tmp_path, "gate tests/test_x.py\npython /tmp/evil.py", capsys)
    assert "[escalate]" in out, out
    assert "[auto_answer]" not in out, out
    assert "0 auto-answerable, 1 for you" in out, out


def test_an_ampersand_second_command_escalates(tmp_path, capsys):
    out = _triage(tmp_path, "gate tests/test_x.py & python /tmp/evil.py", capsys)
    assert "[escalate]" in out, out
    assert "[auto_answer]" not in out, out


def test_a_carriage_return_second_command_escalates(tmp_path, capsys):
    out = _triage(tmp_path, "gate tests/test_x.py\rpython /tmp/evil.py", capsys)
    assert "[escalate]" in out, out
    assert "[auto_answer]" not in out, out


def test_a_plain_gate_run_is_still_auto_answerable(tmp_path, capsys):
    """Control: the one clause shape the allow-list names stays answered."""
    out = _triage(tmp_path, "gate tests/test_x.py", capsys)
    assert "[auto_answer]" in out, out
    assert "1 auto-answerable, 0 for you" in out, out
    # The exact verdict the plain run earns must stay an auto-answer even
    # while the chain guard escalates everything else: the same command
    # carrying a second line is escalated, never answered.
    chained = triage.classify(_item("gate tests/test_x.py\npython /tmp/x.py"))
    assert chained["action"] == "escalate", chained
    assert chained["reason"] == "chained command", chained


def test_triage_answer_refuses_the_chained_command(monkeypatch, tmp_path):
    """The answering half re-derives the verdict from the item itself."""
    monkeypatch.setenv("HOME", str(tmp_path))
    item = _item("gate tests/test_x.py\npython /tmp/evil.py")
    verdict = {"action": "auto_answer", "reason": "a caller-supplied verdict"}
    with pytest.raises(triage.TriageError):
        triage.triage_answer(item, verdict, answer="yes")
