"""A patch on the verifier must bite at the call site that uses it.

The verification cluster moved from ``subagents`` to ``subagent_verify``.
A compatibility re-export (`from .subagent_verify import
verify_subagent_report`) keeps callers working but is NOT enough for a
patch: the moved function resolves its helpers in its OWN module's
globals, so a test that replaces ``subagents.collect_report_evidence``
stops taking effect -- silently, because the verifier catches the
exception and answers "unavailable" either way. A test that greps for a
crash therefore passes whether or not the patch did anything.

Measured on the moved tree, before this file existed:

    patch on subagents.collect_report_evidence  -> status "checked"      (did not bite)
    patch on subagent_verify.collect_report_evidence
        via subagents.verify_subagent_report    -> status "unavailable"  (bit)

So the patch target moves with the code, and this file is the proof that
it bites through the OLD public entry point -- the name every caller uses.
"""
from __future__ import annotations

import pytest


from delfin.agent import subagents as SA  # noqa: F401 — patch target

_TRACE = [{"name": "read_file", "input": {"path": "a.py"}, "output": "x = 1"}]


def _payload() -> dict:
    from delfin.agent import subagent_verify as SV
    return {"final_text": "All tests pass.", "tool_calls": list(_TRACE)}


def _explode(*_a, **_k):
    from delfin.agent import subagent_verify as SV
    raise RuntimeError("scanner broke")


def test_a_patch_on_the_new_location_bites_through_the_old_entry(monkeypatch):
    from delfin.agent import subagent_verify as SV
    """Patch ``subagent_verify``, call ``subagents.verify_subagent_report``."""
    monkeypatch.setattr(SA, "collect_report_evidence", _explode)
    verdict = SA.verify_subagent_report(_payload())
    assert verdict["status"] == "unavailable", (
        "the patch on subagent_verify did not reach the call site")


def test_the_unpatched_call_still_checks(monkeypatch):
    from delfin.agent import subagent_verify as SV
    """The control: with no patch the verifier really does check.

    Without this, the test above could pass because the verifier answers
    "unavailable" for some unrelated reason.
    """
    verdict = SA.verify_subagent_report(_payload())
    assert verdict["status"] == "checked"
    assert verdict["claims_checked"] >= 1


def test_the_scanners_are_patchable_at_the_new_location(monkeypatch):
    from delfin.agent import subagent_verify as SV
    monkeypatch.setattr(SA, "scan_report_test_claims", _explode)
    verdict = SA.verify_subagent_report(_payload())
    assert verdict["status"] == "unavailable"
    assert "could not" in verdict["notice"].lower()


def test_a_patch_on_the_old_module_is_the_thing_that_does_not_bite(monkeypatch):
    from delfin.agent import subagent_verify as SV
    """Re-measured 2026-12-19, after the dedup: the patch now BITES.

    This test previously asserted the opposite — that patching
    ``subagents.collect_report_evidence`` had NO effect, because the moved
    verifier resolved its helpers in ``subagent_verify``'s own globals. Its
    own premise named the condition that would void it: the call site being
    re-routed through ``subagents``. That condition now holds. The merge
    with main's ``subagent_evidence.py`` extraction proved the bundle had
    copied main's scanners (22 byte-identical defs, AST-compared), and the
    dedup re-pointed the verifier at the parent's public namespace — the
    same seam ``test_a_patch_on_the_old_path_still_bites_the_production_chain``
    (main) pins. A patch on ``subagents.X`` now reaches the verifier and
    fails it closed: status "unavailable", not "checked".

    The measured pair, on the current tree:

        patch on subagents.collect_report_evidence
            via subagents.verify_subagent_report    -> status "unavailable"  (bites)

    This is the seam the split tests protect: patching the OLD public path
    must reach the moved code, because that is the path every caller uses.
    """
    monkeypatch.setattr(SA, "collect_report_evidence", _explode, raising=False)
    verdict = SA.verify_subagent_report(_payload())
    assert verdict["status"] == "unavailable", (
        "the patch on subagents.collect_report_evidence did not reach the "
        "verifier -- the re-routed call site is the seam main's split tests "
        "pin, and it must keep biting")


@pytest.mark.parametrize("name", ["verify_subagent_report",
                                 "verify_review_findings",
                                 "collect_report_evidence",
                                 "scan_report_test_claims",
                                 "scan_report_completion_claims"])
def test_every_moved_public_name_is_reachable_at_both_paths(name):
    from delfin.agent import subagent_verify as SV
    assert getattr(SA, name) is getattr(SV, name)
