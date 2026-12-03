"""A resume is addressed by its id; demanding the type back was a dead end.

WHAT WAS MEASURED (this worktree, base commit, probe pinned to its own
code): a call carrying only ``resume_id`` + ``prompt`` — the shape wave 58's
own test docstring names as the contract — was refused BEFORE dispatch by
the required-argument gate::

    _missing_required_argument("subagent", {"resume_id": ..., "prompt": ...})
    -> "subagent_type is required for subagent, and none arrived."

and the schema-shape gate behind it refuses the same call
(``missing required field 'subagent_type'``). Meanwhile:

* the subagent dispatch already skips type validation when ``resume_id``
  is present (api_client ``_execute_subagent``);
* ``run_subagent`` overwrites the type with the STORED one
  (``subagent_type = prior.get("subagent_type") or subagent_type``)
  precisely because the resumed run must keep its own preset, tools and
  limits.

So the gates asked the caller for a value the engine then ignores, and a
generalist whose context was compacted away — the situation the resting
store exists for — no longer knows the type and cannot resume at all. The
wave-58 tests pass because every one of their resume calls happens to also
send a type; the contract named in their docstring was never posted.

RED ON THE BASELINE: ``test_a_resume_without_a_type_reaches_the_runner``
fails on the base with "subagent_type is required". GREEN AFTER: the gate
waives the field only when a resume id arrived.

CONTROL (green on both sides): a FRESH call with no type and no
resume_id is still refused — the guard did not stop checking.

Driven through the real entry point: the ``subagent`` tool dispatch
(``_DocToolExecutor.execute``) and the gate function as the chain calls
it. No model is contacted; the runner is a recorder.

STATUS: the gate fix lives in ``scratch/api_client.patch`` because
``delfin/agent/api_client.py`` is on the self-mod-guard's protected list
(``_DEFAULT_PATH_PROTECTED_GLOBS``) and neither arm nor integrator may
edit it in-session. The two gate tests below carry
``xfail(strict=False, reason="wiring pending: ...")`` -- the same pattern
as tests/test_a_stated_equation_is_checked_in_the_answer.py -- so the
defect stays measured and visible, and they turn green the moment the
patch is applied in the user's terminal. The control test
(``test_a_fresh_call_still_needs_its_type``) is green without the patch
and stays green with it: the guard relaxed for resumes only.
"""

from __future__ import annotations

import json
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from delfin.agent import subagents as SA
from delfin.agent.api_client import (KitToolPermissions, _DocToolExecutor,
                                     _malformed_arguments,
                                     _missing_required_argument)


@pytest.fixture
def stores(monkeypatch, tmp_path):
    monkeypatch.setattr(SA, "_RUNNING_DIR", tmp_path / "running")
    monkeypatch.setattr(SA, "_SESSIONS_DIR", tmp_path / "sessions")
    monkeypatch.setattr(SA, "_PENDING_DIR", tmp_path / "pending")
    monkeypatch.setattr(SA, "_TELEMETRY_PATH", tmp_path / "telemetry.jsonl")
    SA._FINISHED_SUMMARY_CACHE.clear()
    SA._NOTES.clear()
    yield tmp_path


def _perms(tmp_path):
    return KitToolPermissions(workspace=str(tmp_path), mode="default")


def _finish_a_delegate(stores) -> str:
    """Run one explore delegate to completion with a scripted client, so
    a real resting session exists in the redirected store (same seam as
    test_a_finished_subagent_rests_and_is_resumed_by_name)."""

    def _event(**kw):
        return SimpleNamespace(
            type=kw.get("type", "text_delta"), text=kw.get("text", ""),
            tool_name=kw.get("tool_name", ""), tool_input=kw.get("tool_input", ""),
            tool_output=kw.get("tool_output", ""),
            input_tokens=0, output_tokens=0)

    client = MagicMock()
    client.stream_message = MagicMock(return_value=iter([
        _event(type="text_delta",
               text="Done. The counter lives in service.py."),
        _event(type="message_delta", input_tokens=10, output_tokens=5),
    ]))
    client._permissions = None
    client.set_permissions = MagicMock()
    res = SA.run_subagent(
        subagent_type="explore",
        description="find the counter",
        prompt="Where is the counter maintained? Read one file and answer.",
        parent_client=client,
        parent_perms=_perms(stores),
    )
    assert not res.error, res.error
    return res.sa_id


@pytest.mark.xfail(strict=False, reason=(
    "wiring pending: the gate fix is scratch/api_client.patch; "
    "delfin/agent/api_client.py is self-mod-guarded and the edit needs "
    "the user's terminal. This test is the red control for that change; "
    "it turns green the moment the patch is applied."))
def test_a_resume_without_a_type_reaches_the_runner(stores):
    """The contract: id + prompt is a complete resume, through dispatch."""
    sa_id = _finish_a_delegate(stores)

    reached = {}

    def runner(**kw):
        reached.update(kw)
        return {"result": "resumed",
                "subagent_type": kw.get("subagent_type", "")}

    perms = _perms(stores)
    perms.subagent_runner = runner
    payload = json.loads(_DocToolExecutor().execute(
        "subagent",
        {"resume_id": sa_id,
         "prompt": "and which component reads that count?"},
        permissions=perms))
    assert "error" not in payload, payload
    assert reached.get("resume_from") == sa_id
    # The stored preset wins: the resumed run keeps its own tools.
    assert SA.load_subagent_session(sa_id)["subagent_type"] == "explore"


@pytest.mark.xfail(strict=False, reason=(
    "wiring pending: gate fix in scratch/api_client.patch (protected path); "
    "red control, green once applied."))
def test_the_gate_waives_the_type_only_beside_a_resume_id():
    """Gate-level statement of the same rule, both directions.

    FALSIFIED by: waiving the field unconditionally (second pair fails),
    or never waiving it (first pair fails).
    """
    prompt = "and which component reads that count, again?"
    assert _missing_required_argument(
        "subagent", {"resume_id": "abc123", "prompt": prompt}) is None
    assert _malformed_arguments(
        "subagent", {"resume_id": "abc123", "prompt": prompt}) is None
    # Control, green on the base too: without a resume id nothing is waived.
    assert _missing_required_argument("subagent", {"prompt": prompt}) is not None
    assert _malformed_arguments("subagent", {"prompt": prompt}) is not None


def test_a_fresh_call_still_needs_its_type(stores):
    """Control through the dispatch: the guard was relaxed for resumes only."""
    perms = _perms(stores)
    perms.subagent_runner = lambda **kw: {"result": "ran"}
    payload = json.loads(_DocToolExecutor().execute(
        "subagent",
        {"prompt": "a briefing with no type and no resume id at all"},
        permissions=perms))
    assert "error" in payload
    assert "subagent_type" in payload["error"]
