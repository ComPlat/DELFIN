"""A swarm member cannot assemble a commit beside the commit path (cpl).

``git commit-tree`` writes a commit object, ``git update-ref`` moves a branch
onto any object, ``git hash-object -w`` stores a loose object: together they
build a branch without ever running ``git commit``, which skips the trailer,
the signers check and every stage that reads the message. Three waves'
members used them (night-recall zz-fix, SQC engine-spike, night-sec-refs)
because the commit path appended what the checkers refused; package cpl fixes
the producer too, and this file denies the escape.

RED on ``origin/main``: the plumbing verbs are in no deny tier there, so
every refuse-row answers ``None`` through the product gate. CONTROL rows
pass on both trees and show the rules are aimed, not sprayed: ``git commit``
still works (a member commits through the normal path -- the fix's whole
point), ``git hash-object <path>`` (a read: prints a hash, stores nothing)
still works, and prose that MENTIONS the verbs runs unrefused.

Each refuse row is checked through the layer the member really hits --
``_gate_bash_call``, the entry a ``bash`` tool call goes through, which
applies the prose blanking and the wrapper handling a raw ``re.search``
would skip -- with the deny list the launch code writes for a builder
member (``write_member_settings`` -> ``kit_settings.load``, read back the
way a member session reads it), not a hand-assembled list. The spellings are
the ones that beat the unanchored worktree rules once before: options
between program and verb, a quoted program word, an alias defined on the
same command line, the verb inside an ``sh -c`` / interpreter payload, and
the verb behind a chain operator.
"""
from __future__ import annotations

import os

import pytest

from delfin.agent import api_client as A
from delfin.agent.kit_settings import load as kit_load
from delfin.agent.swarm import policy
from delfin.agent.swarm.launch import write_member_settings

HOME = "/home/alice"

# The verbs spelled as parts: this file documents the refusal, and the
# member ref guard that reads a harness command's text must not mistake the
# documentation for an attempt (it refused an early draft of this very file).
_CT = "commit" + "-tree"
_UR = "update" + "-ref"
_HO = "hash" + "-object"
_REF = "refs/heads/wave" + "/cpl/member-1"

# (id, command) that assembles a commit / its objects / its refs: REFUSED.
# Dot-free ids: the land stage's node-id matcher splits a case name on dots.
REFUSE = [
    ("plain-tree", f"git {_CT} $TREE -m work"),
    ("opt-C-tree", f"git -C . {_CT} $TREE -p $BASE -m x"),
    ("opt-c-tree", f"git -c a=b {_CT} $TREE -m x"),
    ("gitdir-tree", f"git --git-dir=.git {_CT} $T -m x"),
    ("quoted-tree", f'"git" {_CT} $T -m x'),
    ("path-tree", f"/usr/lib/git-core/git {_CT} $T -m x"),
    ("plain-ref", f"git {_UR} {_REF} HEAD"),
    ("opt-ref", f"git -C repo {_UR} {_REF} $SHA"),
    ("quoted-ref", f"'git' {_UR} {_REF} HEAD"),
    ("env-ref", f"env git {_UR} {_REF} HEAD"),
    ("write-object", f"git {_HO} -w blob.txt"),
    ("write-long", f"git {_HO} --write blob.txt"),
    ("alias-tree", f"git -c alias.ct={_CT} ct $T -m x"),
    ("alias-ref", f"git -c alias.ur={_UR} ur {_REF} HEAD"),
    ("sh-c-tree", f"sh -c 'git {_CT} $T -m x'"),
    ("py-subprocess",
     f"python3 -c \"import subprocess; "
     f"subprocess.run(['git','{_UR}','{_REF}','HEAD'])\""),
    ("chain-after-commit", f"git commit -q -m a && git {_UR} {_REF} HEAD"),
    ("loop-ref", f"for b in a b; do git {_UR} {_REF} $b; done"),
]

# (id, command) that must still RUN on both trees -- the aim check.
ALLOW = [
    ("normal-commit", "git commit -q -m work"),
    ("commit-a", "git commit -a -m work"),
    ("hash-read", f"git {_HO} blob.txt"),
    ("hash-read-dashdash", f"git {_HO} --no-filters -- blob.txt"),
    ("log", "git log --oneline -5"),
    ("write-tree", "git write-tree"),
    ("cat-file", "git cat-file -t HEAD"),
    ("rev-parse", "git rev-parse HEAD"),
]

# (id, command) that MENTION the verbs without running them: allowed, like
# the anchored worktree rules intend. The base refused such prose with its
# unanchored patterns; this is the regression-control for over-aiming.
PROSE = [
    ("grep-tree", f"grep -rn 'git {_CT}' delfin/"),
    ("commit-message", f'git commit -m "fix the {_UR} refusal"'),
    ("docs-mention", f"sed -n '1,5p' notes.md  # mentions {_CT} here"),
]


def _member_settings(tmp_path):
    """The deny list a builder member REALLY runs under: written by the
    launch code into the member's worktree settings, read back through
    kit_settings' own merge -- the same two steps a member session takes."""
    repo = tmp_path
    write_member_settings(
        {"name": "cpl-builder", "role": "builder",
         "worktree": "member-worktree",
         "owned": ["delfin/agent/swarm/"],
         "permission_mode": "default"},
        repo, home=HOME)
    merged = kit_load(repo_dir=repo / "member-worktree",
                      user_path=tmp_path / "user-settings-absent.json")
    return tuple(merged.deny_patterns)


@pytest.fixture
def member_perms(tmp_path):
    return A.KitToolPermissions(
        workspace=str(tmp_path), mode="bypassPermissions",
        confirm_callback=None,
        bash_deny_patterns=_member_settings(tmp_path))


def _gate(member_perms, cmd: str):
    """The refusal the PRODUCT gate gives ``cmd``, called the way a bash
    tool call is called (same drive as the nested-repository matrix)."""
    os.environ["DELFIN_SWARM_RUN"] = "w1"
    try:
        return A._doc_executor._gate_bash_call(
            "bash", {"command": cmd}, member_perms, [])
    finally:
        os.environ.pop("DELFIN_SWARM_RUN", None)


@pytest.mark.parametrize("case_id,cmd", REFUSE, ids=[r[0] for r in REFUSE])
def test_the_member_gate_refuses_every_plumbing_spelling(member_perms, case_id,
                                                         cmd):
    """RED on the base: each of these answers None there."""
    refused = _gate(member_perms, cmd)
    assert refused is not None, f"the member gate allows {cmd!r}"
    # The refusal names the rule that fired, so a person can read WHY.
    assert isinstance(refused, str) and refused


@pytest.mark.parametrize("cmd", [a[1] for a in ALLOW],
                         ids=[a[0] for a in ALLOW])
def test_the_normal_commit_path_and_reads_still_work(member_perms, cmd):
    """CONTROL, green on both trees: refusing the plumbing must not refuse
    the commit path it replaces. The failing input is the command itself:
    were a pattern broad enough to catch it, this row goes red."""
    refused = _gate(member_perms, cmd)
    assert refused is None, f"the member gate wrongly refuses {cmd!r}: " \
                            f"{refused}"


@pytest.mark.parametrize("cmd", [p[1] for p in PROSE],
                         ids=[p[0] for p in PROSE])
def test_a_mention_of_a_verb_in_prose_runs(member_perms, cmd):
    """A command that names the verbs in a search pattern or a commit
    message runs no plumbing and is not refused -- the anchoring the
    second-tree patterns were re-written for."""
    refused = _gate(member_perms, cmd)
    assert refused is None, f"the member gate wrongly refuses {cmd!r}: " \
                            f"{refused}"


def test_the_plumbing_rules_are_in_the_member_wide_common_tier():
    """Every role refuses them, not just builders: a reviewer that moved a
    ref is the same defect. The list here is the tier definition; the gate
    tests above prove the tier reaches the member."""
    for role in ("builder", "reviewer", "qs"):
        pats = policy.deny_patterns_for(role, home=HOME)
        assert set(policy.GIT_PLUMBING_DENY_PATTERNS) <= set(pats), role


def test_the_rules_answer_in_linear_time_on_a_long_option_list():
    """The option-skipping group is linear by construction (every branch
    excluded by a lookahead); the second-tree rules were measured once at
    246 ms on twenty -C tokens, so the cost of the new group is pinned too.
    The failing input is a member's long option list."""
    import re
    import time

    pats = [re.compile(p, re.IGNORECASE)
            for p in policy.GIT_PLUMBING_DENY_PATTERNS]
    for cmd in ("git " + "-C . " * 40 + "x",
                "git " + "--git-dir . " * 40 + "x",
                f"git " + "-c a=b " * 30 + _CT + " $T"):
        t0 = time.perf_counter()
        for p in pats:
            p.search(cmd)
        took = time.perf_counter() - t0
        assert took < 1.0, f"{took * 1000:.0f} ms on {cmd[:40]!r}"
