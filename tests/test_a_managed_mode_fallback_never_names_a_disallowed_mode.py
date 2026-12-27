"""A managed-policy mode fallback that itself names a disallowed mode.

``coerce_mode`` is the restriction layer's mode replacer: a mode the
administrator disallowed becomes the fallback, everywhere a mode is set.
The fallback chain stopped after two rungs without checking the second
one: with ``default`` banned it returned ``plan`` even when the policy
banned ``plan`` too, and ``launch_decision`` started the session in that
mode with nothing more than a note (cli:2456/2876; api_client's
``__setattr__`` holds what ``coerce_mode`` returns). A policy of
``{"disallowed_modes": ["acceptEdits", "default", "plan"]}`` — the
administrator forbidding everything but read-only-plus-diff work —
therefore ran its sessions in ``plan``, a mode the same policy forbade.

The fix walks a checked ladder (``default``, then ``plan``, then the
remaining restricted modes in increasing width; ``bypassPermissions`` is
never a fallback because a restricting layer may not widen what runs
unasked). A policy that bans every restricted mode
leaves nothing to fall back to: the session start refuses, attended or
not, instead of holding a mode the policy forbade.

Input: a policy file at the path injected through
``managed_policy._PATHS_OVERRIDE`` (the real trust overrides, as in
test_managed_policy_holds_in_the_real_gate). Output: the returned mode
is an allowed mode whenever one exists, and the start is refused when
none does.
"""

from __future__ import annotations

import itertools
import json
import os

import pytest

from delfin.agent import managed_policy as MP


@pytest.fixture
def env(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv(MP.ENV_VAR, raising=False)
    etc = tmp_path / "etc" / "delfin"
    etc.mkdir(parents=True)
    etc.parent.chmod(0o755)
    etc.chmod(0o755)
    policy = etc / "managed_policy.json"
    monkeypatch.setattr(MP, "_PATHS_OVERRIDE", (str(policy),))
    monkeypatch.setattr(MP, "_ADMIN_UIDS_OVERRIDE",
                        frozenset({0, os.getuid()}))
    monkeypatch.setattr(MP, "_ISOLATION_PROBE", lambda backend="": True)
    MP.clear_cache()
    yield {"policy": policy}
    MP.clear_cache()


def _ban(env, *modes):
    (env["policy"]).write_text(json.dumps({"disallowed_modes": list(modes)}))
    (env["policy"]).chmod(0o644)
    MP.clear_cache()


# ---------------------------------------------------------------------------
# Controls: the documented behaviour, true before and after.
# ---------------------------------------------------------------------------

def test_a_banned_mode_falls_back_to_default(env):
    _ban(env, "bypassPermissions")
    assert MP.coerce_mode("bypassPermissions") == "default"


def test_default_banned_falls_back_to_plan(env):
    # The contrast case the old chain's second rung was written for.
    _ban(env, "bypassPermissions", "default", "acceptEdits")
    assert MP.coerce_mode("bypassPermissions") == "plan"


def test_an_allowed_mode_is_kept(env):
    _ban(env, "bypassPermissions")
    assert MP.coerce_mode("default") == "default"
    assert MP.coerce_mode("plan") == "plan"


# ---------------------------------------------------------------------------
# The reproduction: the fallback may not be a banned mode.
# ---------------------------------------------------------------------------

def test_the_fallback_is_not_a_banned_mode(env):
    # Package reproduction: policy bans acceptEdits, default AND plan.
    # On the buggy tree coerce_mode('acceptEdits') returned 'plan' — a
    # mode the same policy forbids.
    _ban(env, "acceptEdits", "default", "plan")
    banned = MP.disallowed_modes()
    assert banned == frozenset({"acceptEdits", "default", "plan"})
    out = MP.coerce_mode("acceptEdits")
    assert out not in banned, (
        f"coerce_mode returned the disallowed mode {out!r}")
    # launch_decision must not start the session in a forbidden mode
    # either: whatever it returns when a start may go ahead is allowed.
    mode, note, refuse = MP.launch_decision("acceptEdits",
                                            explicit=False, attended=True)
    assert not refuse
    assert mode not in banned, f"launch_decision starts in {mode!r}: {note}"


def test_bypass_is_never_a_fallback(env):
    # bypassPermissions runs everything unasked: when a mode must be
    # REPLACED, the replacement is never bypass, even when the policy
    # leaves bypass allowed. (Requesting bypass while it is allowed is
    # kept unchanged -- that is not a fallback.)
    _ban(env, "default", "plan", "diff_approval")
    assert "bypassPermissions" not in MP.disallowed_modes()
    out = MP.coerce_mode("default")
    assert out != "bypassPermissions"
    # acceptEdits remains allowed here, and it is the honest widest
    # fallback: bash stays gated, unlike bypass.
    assert out == "acceptEdits"


def test_a_policy_with_no_allowed_fallback_refuses_the_start(env):
    # All four restricted modes banned: no mode remains that a
    # restricting layer may fall back to. The start refuses — attended,
    # from a settings file, or unattended — instead of holding a
    # forbidden mode with a note.
    _ban(env, "default", "plan", "diff_approval", "acceptEdits")
    for attended in (True, False):
        for explicit in (True, False):
            mode, note, refuse = MP.launch_decision(
                "acceptEdits", explicit=explicit, attended=attended)
            assert refuse, (f"attended={attended} explicit={explicit}: "
                            f"({mode!r}, {note!r}, False) — a start in a "
                            "mode the policy forbids")
            assert not (attended and not explicit and not refuse)


def test_the_contradiction_is_named_in_the_note(env):
    _ban(env, "default", "plan", "diff_approval", "acceptEdits")
    _, note, refuse = MP.launch_decision("acceptEdits",
                                         explicit=False, attended=True)
    assert refuse and "every fallback mode" in note, note


@pytest.mark.parametrize("requested", list(MP.MODES))
def test_for_every_ban_set_the_returned_mode_is_allowed_or_nothing_is(env,
                                                                      requested):
    # Property over all 32 disallowed_modes subsets: whenever ANY
    # ladder mode remains allowed, the returned mode is allowed; when
    # none does, launch_decision refuses. (On the buggy tree the subset
    # {acceptEdits, default, plan} returns 'plan' while diff_approval
    # was still allowed — this fails there.)
    ladder = ("default", "plan", "diff_approval", "acceptEdits")
    for r in range(len(MP.MODES) + 1):
        for combo in itertools.combinations(MP.MODES, r):
            (env["policy"]).write_text(
                json.dumps({"disallowed_modes": list(combo)}))
            MP.clear_cache()
            banned = MP.disallowed_modes()
            out = MP.coerce_mode(requested)
            assert out not in banned or all(m in banned for m in ladder), (
                f"banned={sorted(banned)}: coerce_mode({requested!r}) "
                f"returned the disallowed {out!r}")
            assert "bypassPermissions" not in banned or out != "bypassPermissions" \
                or requested == "bypassPermissions" and requested not in banned, (
                f"banned={sorted(banned)}: bypass handed out as a fallback")
            mode, note, refuse = MP.launch_decision(
                requested, explicit=False, attended=True)
            assert refuse or mode not in banned, (
                f"banned={sorted(banned)}: launch_decision({requested!r}) "
                f"starts in the disallowed {mode!r}")
