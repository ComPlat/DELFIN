"""A patch on the old public path must still bite the moved verifier.

The verification cluster moved from ``subagents`` to ``subagent_verify``.
A compatibility re-export alone keeps callers working but is NOT enough for
a patch: a moved function that resolved its helpers in its OWN module's
globals would ignore a test that replaces ``subagents.collect_report_evidence``
-- silently, because the verifier catches the exception and answers
"unavailable" either way, so a test that only looks for a crash passes
whether or not the patch did anything.

The moved verifier therefore resolves the evidence collector and the two
claim scanners through ``subagents`` at call time, the seam the earlier
split tests pin. This file proves that a patch on ``subagents.<name>``
reaches the verifier through the entry point every caller uses, with a
control showing the unpatched call really checks, and that every moved
public name is the same object at both import paths.

Red on the base: ``delfin.agent.subagent_verify`` does not exist there.
"""
from __future__ import annotations

import pytest

from delfin.agent import subagents as SA

_TRACE = [{"name": "read_file", "input": {"path": "a.py"}, "output": "x = 1"}]


def _payload() -> dict:
    return {"final_text": "All tests pass.", "tool_calls": list(_TRACE)}


def _explode(*_a, **_k):
    raise RuntimeError("scanner broke")


def test_the_unpatched_call_still_checks():
    """The control: with no patch the verifier really does check.

    Without it, the tests below could pass because the verifier answers
    "unavailable" for some unrelated reason.
    """
    verdict = SA.verify_subagent_report(_payload())
    assert verdict["status"] == "checked"
    assert verdict["claims_checked"] >= 1


@pytest.mark.parametrize("name", ["collect_report_evidence",
                                  "scan_report_test_claims"])
def test_a_patch_on_the_old_path_bites_the_moved_verifier(monkeypatch, name):
    """Patch ``subagents.<name>``, call ``subagents.verify_subagent_report``."""
    monkeypatch.setattr(SA, name, _explode)
    verdict = SA.verify_subagent_report(_payload())
    assert verdict["status"] == "unavailable", (
        f"the patch on subagents.{name} did not reach the moved verifier")
    assert "could not" in verdict["notice"].lower()


@pytest.mark.parametrize("name", ["verify_subagent_report",
                                  "verify_review_findings",
                                  "attach_review_findings",
                                  "collect_report_evidence",
                                  "scan_report_test_claims",
                                  "scan_report_completion_claims"])
def test_every_moved_public_name_is_reachable_at_both_paths(name):
    from delfin.agent import subagent_verify as SV
    assert getattr(SA, name) is getattr(SV, name)
