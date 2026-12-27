"""A patch on the old path must still bite the moved routing core.

The routing cluster moved from ``subagents`` to ``subagent_routing``. A
compatibility re-export alone keeps *callers* working but is NOT enough
for a *patch*: the entry points that stayed behind
(``specialist_scores``, ``suggest_specialist``) call ``_route_tokens`` and
``_cue_tokens``; if those functions resolved their helpers in the NEW
module's globals while the entry points looked them up under the same
names, a test replacing ``subagents._cue_tokens`` would silently keep
scoring with the unpatched function — and a test that only checks "no
crash" passes either way.

The re-export in ``subagents`` is ``X as X`` and the entry points resolve
the names through THIS module's globals at call time, so a patch on the
old path is what the moved callee actually sees. This file proves it, with
a control showing the unpatched call really scores (so the tests below
cannot pass because the router answers empty for an unrelated reason), and
one test per patched name.

It also pins the seam BEFORE the routing entry points themselves move
(next split step): when ``specialist_scores`` leaves, the patch target and
the resolution module move together, and this file is what notices a step
that drops the seam.

Red on the base: ``delfin.agent.subagent_routing`` does not exist there,
so the module-level import fails at collection.
"""
from __future__ import annotations

import pytest

from delfin.agent import subagent_routing as SR
from delfin.agent import subagents as SA

#: A request the shipped registry really routes: it shares cue words with
#: ``workflow-operator`` ("runs a calculation through the adapters" is that
#: preset's own cue), so the unpatched call returns a non-empty ranking.
_REQUEST = "run a calculation through the adapters"


def _explode(*_a, **_k):
    raise RuntimeError("routing helper broke")


def test_the_unpatched_call_really_scores():
    """The control: with no patch the router answers, non-empty.

    Without it, the patch tests below could pass because
    specialist_scores returns [] for some unrelated reason and the
    RuntimeError is never needed."""
    ranked = SA.specialist_scores(_REQUEST)
    assert ranked, "the router answers empty unpatched — the seam tests prove nothing"
    name, reason = SA.suggest_specialist(_REQUEST)[:2]
    assert name == "workflow-operator", (name, reason)
    assert reason.startswith("matched")


@pytest.mark.parametrize("helper", ["_cue_tokens", "_route_tokens"])
def test_a_patch_on_the_old_path_bites_specialist_scores(monkeypatch, helper):
    """Patch ``subagents.<helper>``, call ``subagents.specialist_scores``:
    the moved helper must be the patched object at call time."""
    monkeypatch.setattr(SA, helper, _explode)
    with pytest.raises(RuntimeError, match="routing helper broke"):
        SA.specialist_scores(_REQUEST)


@pytest.mark.parametrize("helper", ["_cue_tokens", "_route_tokens"])
def test_a_patch_on_the_old_path_bites_suggest_specialist(monkeypatch, helper):
    """The same seam through the second entry point every /delegate caller
    uses (slash_commands imports suggest_specialist from subagents)."""
    monkeypatch.setattr(SA, helper, _explode)
    with pytest.raises(RuntimeError, match="routing helper broke"):
        SA.suggest_specialist(_REQUEST)


def test_the_patch_seam_is_the_old_module_not_the_new_one(monkeypatch):
    """Pin WHERE the seam sits: the entry points stayed in subagents and
    look the helpers up in subagents' globals, so the patch that bites is
    the one on the OLD path — a patch on subagent_routing._cue_tokens
    leaves the stayed-behind caller scoring unpatched.

    This is the asymmetry the next split step (moving the entry points
    themselves) has to move together: when specialist_scores leaves, its
    lookups move with it and the seam changes owner. A mutant that
    rewired the entry point to call ``SR._cue_tokens`` through the module
    would pass the patch-old-path tests by luck of identity but fail this
    one, because the old-path patch would stop biting.
    """
    assert SA._cue_tokens is SR._cue_tokens
    monkeypatch.setattr(SR, "_cue_tokens", _explode)
    # The stayed-behind entry point resolves the name in SUBAGENTS'
    # globals, where nothing was patched: it keeps scoring normally.
    assert SA.specialist_scores(_REQUEST), (
        "a patch on the NEW module leaked to the stayed-behind caller: "
        "the entry point no longer resolves through subagents")


def test_the_moved_helper_resolves_its_own_helpers_in_the_new_module(monkeypatch):
    """Inside the moved code, ``_cue_tokens`` calls ``_cue`` and
    ``_route_tokens`` from the NEW module's globals — the moved body moved
    WHOLE, so its internal wiring never reaches back through the old
    module. A split that left a ``subagents._cue`` lookup behind would
    break this and the fresh-interpreter leaf claim at once."""
    calls = []
    real_cue = SR._cue

    def spy_cue(text, limit=64):
        calls.append(text)
        return real_cue(text, limit)

    monkeypatch.setattr(SR, "_cue", spy_cue)
    SA._cue_tokens("ts-finder", "Use to find a transition state. Something else.")
    assert calls, "_cue_tokens no longer resolves _cue inside subagent_routing"
