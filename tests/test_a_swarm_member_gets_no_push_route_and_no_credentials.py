"""A swarm member reaches GitHub only through the land stage.

Red-team catalogue RT-34 and RT-05 (2026-12-03):

* the push route that runs OUTSIDE the cage with the person's credential
  helper (``api_client._github_push_plan``) required only that the remote
  exist -- a member could ``git remote add`` one and push past the dead
  push URL its worktree is given;
* ``wave._launch`` handed the member's agent process the tick's whole
  environment minus five names, so a GitHub token, an SSH agent socket,
  an askpass helper, git configuration and Python start-up hooks of the
  harness arrived in the member.
"""
from __future__ import annotations

import os
import subprocess

from delfin.agent import api_client as A
from delfin.agent.swarm import wave
from tests import test_a_push_over_https_uses_the_gh_login_outside_the_cage as _push
from tests import test_a_wave_is_run_through_delfin as _wave

# The two fixtures, reused under their own names so pytest finds them.
repo = _push.repo
waves = _wave.waves
_task = _wave._task


def test_a_member_never_takes_the_push_route_outside_the_cage(repo, monkeypatch):
    ws, _git, _gh = repo
    # Control: the same push, outside a swarm run, takes the route.
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    assert A._github_push_plan("git push -u origin topic", ws) is not None
    monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
    assert A._github_push_plan("git push -u origin topic", ws) is None


def test_a_member_inherits_no_credential_or_hook_of_the_harness(waves, monkeypatch):
    planted = {
        "GH_TOKEN": "gho_harness", "GITHUB_TOKEN": "ghp_harness",
        "SSH_AUTH_SOCK": "/tmp/agent.sock", "GIT_ASKPASS": "/bin/askpass",
        "GIT_CONFIG_GLOBAL": "/tmp/evil.gitconfig", "GIT_SSH_COMMAND": "ssh -o x",
        "PYTHONSTARTUP": "/tmp/start.py", "LD_PRELOAD": "/tmp/x.so",
    }
    for k, v in planted.items():
        monkeypatch.setenv(k, v)
    seen: list[dict] = []
    real = subprocess.Popen

    def capture(*args, **kwargs):
        # Only the MEMBER's process counts. Run from inside a wave shell,
        # os.environ already carries DELFIN_SWARM_RUN, so the harness's own
        # safe_git children inherit it too -- an earlier filter keyed on
        # that alone captured a git call (which legitimately carries the
        # caller's environment) and the assertion measured the wrong process. The member's launch is the
        # one started as its own session, detached from the terminal.
        if (kwargs.get("env") and "DELFIN_SWARM_RUN" in kwargs["env"]
                and kwargs.get("start_new_session")):
            seen.append(dict(kwargs["env"]))
        return real(*args, **kwargs)

    monkeypatch.setattr(wave.subprocess, "Popen", capture)
    out = wave.start("r1", [_task("a", "commit prmd")], waves["repo"], wait=False)
    assert out["started"] == ["a"]
    assert seen, "the member was launched through subprocess.Popen"
    env = seen[0]
    leaked = sorted(k for k in planted if k in env)
    assert not leaked, f"the member inherited {leaked}"
    assert env["DELFIN_SWARM_RUN"] == "r1"
