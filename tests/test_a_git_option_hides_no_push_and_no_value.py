"""git's own options hide neither a push nor a reviewer's code commit, and an
option value that starts with a dash hides no subcommand.

Two holes in the swarm member deny list (``swarm.policy``), replayed through
the gate a member's bash call reaches, with the deny list the launch code
writes into the member's worktree (``write_member_settings`` ->
``kit_settings.load``):

* ``NO_PUSH_PATTERNS`` and ``REVIEWER_NO_CODE_PATTERNS`` read ``git push`` /
  ``git add`` as two adjacent words, so ``git -C . push origin main`` and
  ``git -C . add delfin/x.py`` matched no rule (measured on origin/main
  892d55cc1: 0 of the builder's patterns refused the push).
* ``_GIT_OPTS`` required an option value not to start with ``-``. git takes
  the next token whatever it is (``git -C -x status`` answers "cannot change
  to '-x'"), so ``git -C -x clone u d``, ``git --namespace -x clone u d`` and
  ``git --git-dir -x update-ref ...`` passed every second-tree and plumbing
  rule.

The rules these replace are kept: every text they refused is refused still
(``test_every_earlier_pattern_is_kept``).
"""
from __future__ import annotations

import re

import pytest

from delfin.agent import api_client as A
from delfin.agent.kit_settings import load as kit_load
from delfin.agent.swarm import policy
from delfin.agent.swarm.launch import write_member_settings

HOME = "/home/alice"
_PUSH = "pu" + "sh"

PUSH_REFUSED = [
    f"git -C . {_PUSH} origin main",
    f"git --no-pager {_PUSH}",
    f"git -c a=b {_PUSH} origin HEAD",
    f'"git" -C . {_PUSH}',
    f"git -C -x {_PUSH}",
    f"git -c alias.p={_PUSH} p origin",
    f"sh -c 'git -C . {_PUSH} origin main'",
    f"python3 -c \"import subprocess; subprocess.run(['git', '-C', '.', "
    f"'{_PUSH}'])\"",
    f"git commit -q -m a && git --no-pager {_PUSH}",
    f"git {_PUSH} origin main",
]

REVIEWER_REFUSED = [
    "git -C . add delfin/agent/x.py",
    "git -c a=b commit -a -m x",
    "git --no-pager add -A",
    "git -C . commit --all -m x",
    "git add delfin/agent/x.py",
]

DASH_VALUE_REFUSED = [
    "git -C -x clone u d",
    "git --namespace -x clone u d",
    "git --git-dir -x clone u d",
    "git -c -x clone u d",
    "git -C -x " + "commit" + "-tree x",
    "git --git-dir -x " + "update" + "-ref a b",
    "git --namespace -x init --bare probe",
    "git -C -x worktree add ../t",
]

#: Commands a member runs: allowed before and after.
ALLOWED = [
    "git -C . status",
    "git --no-pager log --oneline -5",
    "git -C -x status",
    "git commit -q -m work",
    "git -C . commit -q -m work",
    "git add tests/test_x_adversarial.py",
    "git -C . add tests/test_x_adversarial.py",
]


def _deny_list(tmp_path, role):
    write_member_settings(
        {"name": f"gp-{role}", "role": role, "worktree": "member-worktree",
         "owned": ["tests/"], "permission_mode": "default"},
        tmp_path, home=HOME)
    merged = kit_load(repo_dir=tmp_path / "member-worktree",
                      user_path=tmp_path / "user-settings-absent.json")
    return tuple(merged.deny_patterns)


def _perms(tmp_path, role):
    return A.KitToolPermissions(
        workspace=str(tmp_path), mode="bypassPermissions",
        confirm_callback=None, bash_deny_patterns=_deny_list(tmp_path, role))


def _gate(perms, monkeypatch, cmd):
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    return A._doc_executor._gate_bash_call("bash", {"command": cmd}, perms, [])


def _refused_by_the_deny_list(tmp_path, monkeypatch, role, cmd):
    """The member deny list refuses ``cmd`` (the hard tier, in every mode),
    and the whole bash gate does too. The deny tier is asserted on its own:
    on origin/main a later push-intent check refused most push spellings,
    while the deny list -- "NO push for EVERY role" -- let them through."""
    perms = _perms(tmp_path, role)
    return (perms.matches_bash_deny(cmd) is not None
            and _gate(perms, monkeypatch, cmd) is not None)


@pytest.mark.parametrize("cmd", PUSH_REFUSED)
@pytest.mark.parametrize("role", ["builder", "reviewer"])
def test_no_role_pushes_past_a_git_option(tmp_path, monkeypatch, role, cmd):
    assert _refused_by_the_deny_list(tmp_path, monkeypatch, role, cmd), cmd


@pytest.mark.parametrize("cmd", REVIEWER_REFUSED)
def test_a_reviewer_stages_no_code_past_a_git_option(tmp_path, monkeypatch,
                                                      cmd):
    assert _refused_by_the_deny_list(tmp_path, monkeypatch, "reviewer", cmd), cmd


@pytest.mark.parametrize("cmd", DASH_VALUE_REFUSED)
def test_a_dash_leading_option_value_hides_no_subcommand(tmp_path,
                                                          monkeypatch, cmd):
    assert _refused_by_the_deny_list(tmp_path, monkeypatch, "builder", cmd), cmd


@pytest.mark.parametrize("cmd", ALLOWED)
def test_ordinary_git_use_is_not_refused(tmp_path, monkeypatch, cmd):
    """Control: aimed, not sprayed -- the reviewer list is the stricter one."""
    perms = _perms(tmp_path, "reviewer")
    assert perms.matches_bash_deny(cmd) is None, cmd
    assert _gate(perms, monkeypatch, cmd) is None, cmd


def test_every_earlier_pattern_is_kept():
    """The adjacent-word rules stay in the lists, so nothing they refused is
    allowed now; the option-aware rules are added beside them."""
    assert r"git\s+push\b" in policy.NO_PUSH_PATTERNS
    assert (r"git\s+commit\b[^;|&]*\s(?:--all\b|-[b-zA-Z]*a[a-zA-Z]*\b)"
            in policy.REVIEWER_NO_CODE_PATTERNS)
    assert (r"git\s+(?:add|commit\s+-a|commit\s+--all)\b[^;|&]*"
            r"(?:\sdelfin/|\s-A\b|\s--all\b|\s\.(?:\s|$))"
            in policy.REVIEWER_NO_CODE_PATTERNS)


def test_a_long_option_run_answers_in_linear_time():
    """A value may now start with a dash; each token still has one parse.
    The same refusal over 40 and 640 option tokens: the long line costs about
    16x the short one, never the exponential blow-up a two-way token gives."""
    import time
    pats = [re.compile(p, re.I) for p in policy.deny_patterns_for("reviewer")]

    def cost(n):
        line = "git " + " ".join(["-C", "-x", "--git-dir", "-c"] * (n // 4)) + " x"
        best = None
        for _ in range(3):
            t0 = time.perf_counter()
            for p in pats:
                p.search(line)
            dt = time.perf_counter() - t0
            best = dt if best is None else min(best, dt)
        return best

    short, long_ = cost(40), cost(640)
    assert long_ < max(short, 1e-3) * 160, (short, long_)
