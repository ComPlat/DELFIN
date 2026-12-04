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

"""

from __future__ import annotations

import json

import pytest

from delfin.agent import subagents as SA
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor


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
