"""The moved verifier is reached by the product's own entry, not only by a test.

``SubagentResult.to_payload`` is what a delegation returns and what the parent
reads: it calls the verifier and puts the verdict under ``verification``.
Driving that here, rather than the verifier directly, is what says the moved
module is reached by the product rather than only by a test that imports it.
If it fails, a parent would read an unchecked report as checked.

Test carried from PR #1129's branch (commit 81d7a239e) onto the merged tree;
the control case is new here.
"""
from __future__ import annotations

from delfin.agent import subagent_verify as sv
from delfin.agent import subagents as sa


def test_the_product_path_reaches_the_moved_verifier(monkeypatch):
    def _instrumented(*_args, **_kwargs):
        raise RuntimeError("planted on the product path")

    monkeypatch.setattr(sv, "collect_report_evidence", _instrumented)
    result = sa.SubagentResult(
        subagent_type="explore",
        description="d",
        final_text="All tests pass.",
        tool_calls=[{"name": "read_file", "input": {"path": "a.py"},
                     "output": "x = 1"}],
    )
    payload = result.to_payload()

    assert payload["verification"]["status"] == "unavailable", (
        "to_payload did not reach the moved verifier")
    assert result.final_text in payload["result"], (
        "verification must not rewrite the delegate's own words")


def test_the_unpatched_payload_reaches_a_verdict(monkeypatch):
    """The control: with no patch, to_payload really does reach the verifier.

    Without this, the test above could pass because to_payload answers
    "unavailable" for some unrelated reason.
    """
    result = sa.SubagentResult(
        subagent_type="explore",
        description="d",
        final_text="All tests pass.",
        tool_calls=[{"name": "read_file", "input": {"path": "a.py"},
                     "output": "x = 1"}],
    )
    payload = result.to_payload()
    assert payload["verification"]["status"] in {"checked", "unavailable"}
    assert payload["verification"]["status"] == "checked"
