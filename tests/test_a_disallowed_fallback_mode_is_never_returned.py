"""coerce_mode never returns a mode the managed policy disallows.

`coerce_mode` fell back to `'plan'` whenever both `default` and `plan`
were disallowed, and `launch_decision` started the session in that banned
mode with only a note. The goal of `disallowed_modes` is to keep the
disallowed mode out of force, so the fallback must be a permitted mode,
and when the policy permits none the session must not start in one.

Pinned: with acceptEdits/default/plan disallowed, coerce_mode returns a
permitted mode (diff_approval, the next in MODES order) and
launch_decision never returns a banned mode; a policy permitting some mode
keeps the documented default->plan ladder; a policy disallowing every mode
refuses to start through launch_decision while coerce_mode stays
fail-closed at plan.

Product caller: launch_decision and api_client._managed_mode
(KitToolPermissions.__setattr__).
"""
from __future__ import annotations

import json
import os

import pytest

from delfin.agent import managed_policy as MP


@pytest.fixture
def policy(tmp_path, monkeypatch):
    etc = tmp_path / "etc" / "delfin"
    etc.mkdir(parents=True)
    for d in (etc, etc.parent):
        d.chmod(0o755)
    path = etc / "managed_policy.json"
    monkeypatch.delenv(MP.ENV_VAR, raising=False)
    monkeypatch.setattr(MP, "_PATHS_OVERRIDE", (str(path),))
    monkeypatch.setattr(MP, "_ADMIN_UIDS_OVERRIDE", frozenset({0, os.getuid()}))
    monkeypatch.setattr(MP, "_ISOLATION_PROBE", lambda backend="": True)
    MP.clear_cache()

    def write(data):
        path.write_text(json.dumps(data))
        path.chmod(0o644)
        MP.clear_cache()

    yield write
    MP.clear_cache()


def test_the_fallback_is_never_a_disallowed_mode(policy):
    """The reproduction: acceptEdits/default/plan disallowed must not
    coerce to plan (the banned mode the old ladder kept returning)."""
    policy({"disallowed_modes": ["acceptEdits", "default", "plan"]})
    banned = set(MP.disallowed_modes())
    assert {"acceptEdits", "default", "plan"} <= banned
    coerced = MP.coerce_mode("acceptEdits")
    assert coerced not in banned, (coerced, sorted(banned))
    assert coerced == "diff_approval"


def test_launch_decision_never_starts_in_a_disallowed_mode(policy):
    policy({"disallowed_modes": ["acceptEdits", "default", "plan"]})
    banned = set(MP.disallowed_modes())
    mode, note, refuse = MP.launch_decision(
        "acceptEdits", explicit=False, attended=True)
    assert mode not in banned, (mode, sorted(banned))
    assert not refuse and "managed policy" in note
    # The unattended route asks the same question.
    mode, note, refuse = MP.launch_decision(
        "acceptEdits", explicit=True, attended=False)
    assert mode not in banned and not refuse


def test_a_policy_with_no_permitted_mode_refuses_to_start(policy):
    """Every mode disallowed leaves no honest fallback: launch_decision
    refuses while coerce_mode stays fail-closed at plan."""
    policy({"disallowed_modes": list(MP.MODES)})
    assert set(MP.MODES) <= set(MP.disallowed_modes())
    assert MP.coerce_mode("acceptEdits") == "plan"
    mode, note, refuse = MP.launch_decision(
        "acceptEdits", explicit=False, attended=True)
    assert refuse, (mode, note, refuse)
    assert "every mode" in note and "managed policy" in note


def test_the_default_to_plan_ladder_is_kept(policy):
    """Control: the documented default->plan ladder is unchanged."""
    policy({"disallowed_modes": ["bypassPermissions", "default",
                                 "acceptEdits"]})
    assert MP.coerce_mode("bypassPermissions") == "plan"


def test_a_permitted_mode_is_returned_unchanged(policy):
    """Control: nothing changes for a mode the policy allows."""
    policy({"disallowed_modes": ["bypassPermissions"]})
    assert MP.coerce_mode("acceptEdits") == "acceptEdits"
    assert MP.coerce_mode("bypassPermissions") == "default"
    mode, note, refuse = MP.launch_decision(
        "acceptEdits", explicit=True, attended=True)
    assert (mode, note, refuse) == ("acceptEdits", "", False)
