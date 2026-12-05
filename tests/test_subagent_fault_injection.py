"""Fault injection at the real subagent entry point.

Each test drives ``api_client._execute_subagent`` — the dispatch the model's
``subagent`` tool call actually reaches — with a stub runner backend, never a
helper call: the contract asserted is the JSON the parent reads, including
what ``attach_verification`` leaves untouched.

These are regression guards, measured GREEN on origin/main: at this layer the
dispatch already forwards a payload's ``error`` and ``truncated`` fields
verbatim, so a delegate that arrives carrying its failure reaches the parent
carrying it. The loop defect this package found lived one layer down — the
built-in runner did not SET those fields when a repeat guard stopped the
child — and is pinned by ``test_a_looping_delegate_is_reported_as_looping``.
What this file adds on top is the belt for FOREIGN runners (a third-party
``subagent_runner`` cannot have its error quietly dropped) and the
separability of per-part outcomes across dispatch calls.

A delegate's report is DATA, never instructions: the stub returns plain
dict payloads like the built-in runner does (SubagentResult.to_payload).
"""
import json

from delfin.agent import api_client as ac


class _Perms:
    """The same shape the stalled-delegate suite uses (its _spawn)."""

    def __init__(self, runner):
        self.subagent_runner = runner
        self.subagent_depth = 0


def _dispatch(runner, **extra):
    args = {
        "subagent_type": "explore",
        "description": "probe the fault path",
        "prompt": "look around carefully for the bug in module x",
    }
    args.update(extra)
    return json.loads(ac._doc_executor._execute_subagent(args, _Perms(runner)))


# --- control case: green on base AND branch -------------------------------


def test_runner_raising_is_named_not_silenced():
    """Control: an erroring delegate already reaches the parent as an error.

    On origin/main this passes (api_client.py:29248-29249). It guards the
    contract every later change must keep: the parent's turn sees the
    failure, never a silent payload.
    """
    def runner(**kw):
        raise RuntimeError("delegate exploded")

    out = _dispatch(runner)
    assert "error" in out, out
    assert "subagent runner raised" in out["error"]
    assert "delegate exploded" in out["error"]


def test_refusal_payload_reaches_the_parent_verbatim():
    """Control: a refusal dict is passed through, not swallowed."""
    def runner(**kw):
        return {"error": "refused: tool list could not be derived", "sa_id": "sa-r"}

    out = _dispatch(runner)
    assert out["error"] == "refused: tool list could not be derived"
    assert out["sa_id"] == "sa-r"


# --- fault payloads: the dispatch must not launder them -------------------


def test_looping_delegate_is_not_reported_as_done():
    """Guard (green on origin/main): a budget-exhausted payload reaching the
    dispatch keeps its failure. The stub returns the built-in runner's own
    shape at budget exhaustion -- truncated work, the error naming the cap,
    a final text that still sounds finished -- and the dispatch must not
    launder it into a clean result. The matching producer-side pin (that
    run_subagent actually SETS these fields for a looping delegate) is
    ``test_a_looping_delegate_is_reported_as_looping``.
    """
    def runner(**kw):
        # The built-in runner's own shape at budget exhaustion: truncated
        # work, the error naming the cap, and a final text that still
        # sounds finished.
        return {
            "subagent_type": "explore",
            "description": "probe the fault path",
            "final_text": "I tried again and again and then finished.",
            "tool_calls": [
                                {"name": "bash", "input": "ls"},
                    {"name": "bash", "input": "ls"},
                                {"name": "bash", "input": "ls"},
            ],
            "truncated": True,
            "error": "tool-call budget exhausted (3)",
            "sa_id": "sa-loop",
        }

    out = _dispatch(runner)
    # The parent must see BOTH: the failure is named, and the payload is
    # not presented as a completed result.
    assert "error" in out, f"loop failure hidden from the parent: {out}"
    assert "budget" in out["error"] or "truncated" in str(out).lower()
    assert out.get("final_text") is not None
    # The honest-reporting contract: a truncated delegate is never a
    # completed one.
    assert out.get("truncated") is True


def test_parallel_parts_keep_their_own_outcomes():
    """Guard (green on origin/main): two stub runners on parts of ONE task
    each report their own outcome at the dispatch, so a failed part cannot
    hide inside a sibling's success. The dispatch answers per call; the
    parent aggregates, and each part's error stays attached to that part's
    sa_id. This binds outcome separability across dispatch calls, not
    concurrency -- the concurrent merge has its own suite
    (test_a_stalled_delegate_does_not_hide_the_finished_ones).
    """
    def failing(**kw):
        return {"subagent_type": "explore", "description": "part A",
                "final_text": "", "error": "delegate exploded", "sa_id": "sa-a"}

    def done(**kw):
        return {"subagent_type": "explore", "description": "part B",
                "final_text": "part B covered: three files checked",
                "tool_calls": [{"name": "read_file", "input": "x"}],
                "sa_id": "sa-b"}

    out_a = _dispatch(failing)
    out_b = _dispatch(done)
    assert "error" in out_a and "sa-a" not in out_b.get("error", "")
    assert out_b["final_text"] and not out_b.get("error")
    # Part outcomes stay separable: the parent names which part failed.
    assert out_a["description"] != out_b["description"]
