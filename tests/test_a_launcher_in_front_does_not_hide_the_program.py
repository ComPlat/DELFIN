"""A launcher that runs the rest of its words as a command does not hide
that command from the gate's rules.

``shell_words._WRAPPER_VALUE_OPTS`` names ``ionice``, ``chrt`` and
``taskset`` as such launchers (``patch_targets`` steps over them), but the
head walk (``_past_command_head``) stepped only over ``_COMMAND_WRAPPERS``:
the launcher was read as the program, and every rule reading a command's
program saw none. Measured on the base through the full gate in
bypassPermissions, for a member and a person session: ``ionice -c3 gh auth
token``, ``chrt -f 1 gh auth token``, ``taskset 1 gh auth token`` and
``setsid gh auth token`` ran, and so did ``ionice -c3 gh extension install
o/r``. Each of these launchers execs its argument list (util-linux).
"""
from __future__ import annotations

import pytest

from delfin.agent import api_client as A
from delfin.agent import shell_words as W
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

HEADS = ["ionice -c3 ", "ionice -c 3 -n 7 ", "ionice -t -c3 ", "chrt -f 1 ",
         "chrt 1 ", "taskset 1 ", "taskset -c 0 ", "setsid ", "setsid -f ",
         "/usr/bin/setsid ", "nice -n 5 setsid ",
         # taskset's mask or CPU list is a word of its own, no number the
         # head walk steps over as one (``timeout 10``).
         "taskset 0x3 ", "taskset ff ", "taskset -c 0-3 ", "taskset -c 0,1 ",
         "taskset --cpu-list 0-3 ", "taskset -a 0x1 "]
BODIES = ["gh auth token", "gh extension install o/r",
          "gh alias set t 'auth token'"]


def _gate(cmd, tmp_path, monkeypatch, member):
    if member:
        monkeypatch.setenv("DELFIN_SWARM_RUN", "r1")
        monkeypatch.setenv("DELFIN_AGENT_LABEL", "r1/a")
    else:
        monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
        monkeypatch.delenv("DELFIN_AGENT_LABEL", raising=False)
    perms = KitToolPermissions(workspace=str(tmp_path), mode="bypassPermissions")
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    return eng._run_permission_gate("bash", {"command": cmd}, perms)


@pytest.mark.parametrize("head", HEADS)
def test_the_program_behind_the_launcher_is_read(head):
    words, wrappers = W._simple_command(head + "gh auth token")
    assert words[:3] == ["gh", "auth", "token"], (head, words)


@pytest.mark.parametrize("member", [True, False])
@pytest.mark.parametrize("head", HEADS)
def test_the_full_gate_refuses_it(head, member, tmp_path, monkeypatch):
    for body in BODIES:
        assert _gate(head + body, tmp_path, monkeypatch, member), head + body


def test_a_harmless_command_behind_a_launcher_still_runs(tmp_path, monkeypatch):
    for cmd in ("ionice -c3 git status", "setsid true", "taskset 1 ls",
                "chrt -f 1 echo hi"):
        assert A._prints_a_credential(cmd) == ""
        assert _gate(cmd, tmp_path, monkeypatch, member=False) is None, cmd
