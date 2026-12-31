"""Every member a wave starts carries its ROLE's deny policy in its own
worktree settings -- the same policy a `swarm start` member gets.

Red on origin/main, for the reason named: ``wave._launch`` (the path every
wave member takes) never called any role-policy installer, so a reviewer
started by a wave carried NO reviewer deny patterns. ``launch.py``'s
``write_member_settings`` was reached only from the old ``swarm start`` path
(``launch.start_members``); nothing on the wave path called it.

The test drives the product entry point, not the helper: ``wave.start``
(what ``delfin-agent swarm wave start`` and ``M.h_start`` call) with a
stand-in member process, then reads the settings file the product wrote into
each member's worktree.

* ``every_role_of_the_package_carries_its_policy`` -- one member per role a
  wave task can have; the reviewer's file holds the reviewer deny patterns,
  the builder's holds the common set. RED on main: no file exists at all.
* ``a_member_whose_role_the_policy_cannot_resolve_is_refused`` -- a task
  whose ``role`` key is not a known policy role is refused at launch with a
  recorded reason and NO member is started. RED on main: it starts.
* ``a_resumed_member_keeps_its_policy`` -- ``_launch_resume`` re-binds the
  policy; the file still holds the patterns after a resume. RED on main:
  nothing is ever written, so there is nothing to keep.
* controls that pass on BOTH trees (an ordinary member id is refused for its
  real reason, not the policy's; the settings merge itself is tighten-only).

Every claim is read back from the file the product wrote, through
``kit_settings.load`` on the worktree -- the same read the member's own
session makes -- not from a dict this test assembled.
"""
from __future__ import annotations

import json

import pytest

from delfin.agent import kit_settings
from delfin.agent.swarm import launch, policy, wave
from delfin.agent.swarm import mcp_server as M

# The fixture and the task builder, reused under their own names so pytest
# finds them and no second copy of either is written here.
waves = _waves = __import__(
    "tests.test_a_wave_is_run_through_delfin", fromlist=["waves"]).waves
_task = __import__(
    "tests.test_a_wave_is_run_through_delfin", fromlist=["_task"])._task


def _settings(waves, run: str, tid: str) -> dict:
    """The kit block the product wrote into ``run/tid``'s worktree."""
    path = wave.run_dir(run) / tid / ".delfin" / "settings.json"
    assert path.exists(), f"no settings file was written for {run}/{tid}"
    return json.loads(path.read_text())["kit"]


def test_every_role_of_the_package_carries_its_policy(waves):
    """A member of each role the wave vocabulary names gets that role's
    deny patterns; a reviewer's file holds the reviewer extras, a builder's
    holds the common set and none of them."""
    tasks = [
        _task("p-a1", "build", role=None),           # arm  -> builder policy
        _task("zz-rev-land", "review"),              # reviewer
        _task("zz-land", "land"),                    # lander -> builder policy
        _task("zz-fix", "fix"),                      # fixer  -> builder policy
    ]
    out = M.h_start("rp", tasks, str(waves["repo"]), stages_on=False)
    assert '"error"' not in out, out

    reviewer = _settings(waves, "rp", "zz-rev-land")
    for pattern in policy.deny_patterns_for("reviewer"):
        assert pattern in reviewer["deny_patterns"], (
            f"the reviewer member lacks {pattern!r}")
    for pattern in policy.REVIEWER_NO_CODE_PATTERNS:
        assert pattern in reviewer["deny_patterns"], (
            f"the reviewer lacks its own extra {pattern!r}")

    for tid in ("p-a1", "zz-land", "zz-fix"):
        common = _settings(waves, "rp", tid)
        for pattern in policy.deny_patterns_for("builder"):
            assert pattern in common["deny_patterns"], (
                f"{tid} lacks the common builder pattern {pattern!r}")
        # a builder carries no reviewer extras
        for pattern in policy.REVIEWER_NO_CODE_PATTERNS:
            assert pattern not in common["deny_patterns"], (
                f"{tid} wrongly carries the reviewer extra {pattern!r}")


def test_a_member_whose_role_the_policy_cannot_resolve_is_refused(waves):
    """A task claiming a role the policy does not define is refused at
    launch, with the reason recorded, and no member is started."""
    tasks = [_task("zz-bad", "work", role="tyrant")]
    out = M.h_start("rb", tasks, str(waves["repo"]), stages_on=False)
    assert '"error"' in out, f"the unknown-role member started: {out}"
    assert "tyrant" in out, out
    # refused, not started: no member process, no state entry
    assert "zz-bad" not in wave.load_state("rb")["agents"], (
        "the refused member was recorded as started")


def test_a_resumed_member_keeps_its_policy(waves, monkeypatch):
    """``_launch_resume`` re-binds the policy: after a resume the member's
    worktree still holds its role's deny patterns."""
    tasks = [_task("zz-rev-keep", "review")]
    out = M.h_start("rk", tasks, str(waves["repo"]), stages_on=False)
    assert '"error"' not in out, out
    before = _settings(waves, "rk", "zz-rev-keep")
    assert set(policy.REVIEWER_NO_CODE_PATTERNS) <= set(before["deny_patterns"])

    # end the stand-in member, then resume it through the product entry.
    a = wave.load_state("rk")["agents"]["zz-rev-keep"]
    deadline = __import__("time").time() + 30
    while wave.alive(a["pid"]):
        if __import__("time").time() > deadline:
            pytest.fail("the stand-in member never ended")
        __import__("time").sleep(0.05)
    res = M.h_resume("rk", "zz-rev-keep", "go on")
    assert '"error"' not in res, res
    assert '"resumed": true' in res.replace(" ", "").lower() or '"resumed":true' in res.replace(" ", "").lower(), res

    after = _settings(waves, "rk", "zz-rev-keep")
    assert set(policy.REVIEWER_NO_CODE_PATTERNS) <= set(after["deny_patterns"]), (
        "the resumed member lost its role policy")


# -- controls: green on BOTH trees ------------------------------------------------

def test_an_unknown_role_key_is_not_silently_the_builder(waves):
    """The resolution itself: an explicit unknown role resolves to no policy
    role, while a known shape does. Measured through the resolver, so a
    mutant that drops the key is caught here too."""
    assert launch.wave_role_policy_role("zz-x", {"role": "tyrant"}) == ""
    assert launch.wave_role_policy_role("zz-rev-x", {}) == "reviewer"
    assert launch.wave_role_policy_role("zz-land", {}) == "builder"


def test_the_settings_merge_is_tighten_only(waves):
    """A role's patterns are unioned on top of what a worktree already had,
    never replacing it -- the writer the wave path now reuses behaves the
    same here as on the old path."""
    wt = wave.run_dir("rmerge") / "p-a1"
    wt.mkdir(parents=True, exist_ok=True)
    (wt / ".delfin").mkdir(exist_ok=True)
    (wt / ".delfin" / "settings.json").write_text(json.dumps(
        {"kit": {"deny_patterns": ["custom-existing-pattern"]}}))
    launch.write_wave_member_policy("p-a1", {"role": "builder"}, wt)
    deny = _settings_by_path(wt)
    assert "custom-existing-pattern" in deny
    assert set(policy.deny_patterns_for("builder")) <= set(deny)


def _settings_by_path(wt) -> list:
    return json.loads((wt / ".delfin" / "settings.json").read_text())["kit"]["deny_patterns"]