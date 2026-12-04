"""A question asked in plan mode gets an answer, not a demanded plan.

Seen 2026-12-04 on the Pi: a new user in plan mode asked a research
question (chiral HPLC). The agent called web_search three times; plan
mode refuses it at depth 0 by design (_PLAN_DELEGATE_TOOLS). The steer
that followed said "call exit_plan_mode now -- nothing else", so the
model was pushed to plan a question that has nothing to execute, and the
user never got an answer.

The read-only contract is unchanged: web_search stays refused at depth 0.
What changes is the guidance: answer from what is known, or call
ask_user_question to offer leaving plan mode for a web search. A yes to
that question does not change the mode -- only exit_plan_mode (approved
by the person) or the person's /mode does -- and the guidance says so,
so the model does not promise a search it cannot start. A plan is for
work that changes something.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import api_client as A


def test_web_search_stays_refused_in_plan_mode(tmp_path):
    assert "web_search" not in A._PLAN_READONLY_TOOLS
    perms = A.KitToolPermissions(workspace=tmp_path, mode="plan")
    out = json.loads(A._DocToolExecutor().execute(
        "web_search", {"query": "chiral HPLC column choice"}, perms))
    assert "plan mode (read-only)" in out["error"]


def _says_how_the_mode_ends(text):
    """A yes to ask_user_question leaves the mode as it is: the text names
    the two ways that end it, so no search is promised before."""
    assert "a yes there does not change the mode" in text
    assert "exit_plan_mode (the user approves it)" in text
    assert "/mode" in text
    assert "Do not promise a search" in text


@pytest.mark.parametrize("tool", ["web_search", "web_fetch"])
def test_a_refused_lookup_points_to_an_answer_or_a_question(tool):
    msg = A._plan_mode_refusal(tool)
    assert "answer it now" in msg
    assert "ask_user_question" in msg
    assert "leaving plan mode" in msg
    _says_how_the_mode_ends(msg)
    # No demand to submit a plan for a lookup.
    assert "call exit_plan_mode with the plan" not in msg
    assert "only for work that changes something" in msg


def test_a_refused_shell_call_keeps_its_plan_guidance():
    msg = A._plan_mode_refusal("bash")
    assert "call exit_plan_mode with the plan" in msg
    assert "list_files" in msg


def _refusals(*tools):
    return [json.dumps({"error": A._plan_mode_refusal(t)}) for t in tools]


def test_the_steer_after_refused_searches_allows_an_answer():
    steer = A._plan_redirect_text(_refusals("web_search", "web_search",
                                            "web_search"))
    assert "answer it now" in steer
    assert "ask_user_question" in steer
    assert "exit_plan_mode now" not in steer
    assert "nothing else" not in steer
    assert "do not submit a plan" in steer
    _says_how_the_mode_ends(steer)


def test_the_steer_after_refused_work_still_asks_for_the_plan():
    steer = A._plan_redirect_text(_refusals("bash", "web_search"))
    assert "call `exit_plan_mode` with the full plan" in steer
    # ... and names the way out for a pure question too.
    assert "answer it instead" in steer
    assert "ask_user_question" in steer


def test_the_stream_loop_uses_the_steer():
    """The old fixed text is gone from the loop; the helper decides."""
    import inspect
    src = inspect.getsource(A)
    assert "Call \"\n                        \"exit_plan_mode now" not in src
    assert "exit_plan_mode now — nothing else" not in src
    assert "_plan_redirect_text(_round_results)" in src
