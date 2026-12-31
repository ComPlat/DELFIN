"""A ``gh alias`` or ``gh extension`` command behind a wrapper, a reserved
word or a leading redirection is read like the bare command.

``_simple_commands_quoted`` (the reader of the gh alias and extension rule)
had its own loop over a command's head: it dropped a wrapper only by its
exact name and dropped none of the wrapper's option values, reserved words
or redirections. Measured on the base through the full gate, for a member
and for a person session in bypassPermissions: 64 of 80 spellings below ran,
among them ``env -u X gh alias set t 'auth token'``,
``/usr/bin/env gh extension install o/r`` and ``{ gh alias import a.yml; }``.
The head walk is now ``shell_words._past_command_head``, the one
``_command_words`` uses.
"""
from __future__ import annotations

import pytest

from delfin.agent import api_client as A
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

BODIES = ["gh alias set t 'auth token'", "gh extension install o/r",
          "gh alias set --shell t 'gh auth token'", "gh alias import -"]

#: Heads in front of a command that bash steps over to the same gh call.
HEADS = ["/usr/bin/env ", "env -u X ", "timeout -s KILL 5 ", "{ ", "! ",
         "if true; then ", ">/dev/null ", "2>/dev/null ", "exec -a x ",
         "time -o f ", "xargs -I {} ", "then ", "do ", "stdbuf -o L ",
         "/usr/bin/timeout 5 ", "env -C /tmp "]

#: Heads the old loop already read; they must stay read.
OLD_HEADS = ["", "nice -n 5 ", "command ", "FOO=1 "]


def _spell(head: str, body: str) -> str:
    tail = "; }" if head.startswith("{") else "; fi" if head.startswith("if") else ""
    return head + body + tail


@pytest.mark.parametrize("head", HEADS + OLD_HEADS)
@pytest.mark.parametrize("body", BODIES)
def test_the_rule_reads_the_gh_call_behind_the_head(head, body, tmp_path):
    assert A._gh_alias_or_extension(_spell(head, body), str(tmp_path))


@pytest.mark.parametrize("member", [True, False])
@pytest.mark.parametrize("head", HEADS)
def test_the_full_gate_refuses_it(head, member, tmp_path, monkeypatch):
    if member:
        monkeypatch.setenv("DELFIN_SWARM_RUN", "r1")
        monkeypatch.setenv("DELFIN_AGENT_LABEL", "r1/a")
    else:
        monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
        monkeypatch.delenv("DELFIN_AGENT_LABEL", raising=False)
    perms = KitToolPermissions(workspace=str(tmp_path), mode="bypassPermissions")
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    for body in BODIES:
        cmd = _spell(head, body)
        assert eng._run_permission_gate("bash", {"command": cmd}, perms), cmd


#: Reported spellings, each passing the base: a wrapper option with its value,
#: and a quoted newline that the per-line shlex split broke.
REPORTED = ["env -u X gh extension install o/e",
            "timeout -s KILL 10 gh extension install o/e",
            "env -C /tmp gh extension install o/e",
            "env -u X gh alias set --shell co 'gh auth token'",
            "echo 'a\nb'; gh extension install o/e",
            "echo 'a\nb'; gh alias set t 'auth token'"]


@pytest.mark.parametrize("cmd", REPORTED)
def test_each_reported_spelling_is_refused(cmd, tmp_path):
    assert A._gh_alias_or_extension(cmd, str(tmp_path))
    perms = KitToolPermissions(workspace=str(tmp_path), mode="bypassPermissions")
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    assert eng._run_permission_gate("bash", {"command": cmd}, perms)


def test_an_alias_listing_behind_a_wrapper_stays_allowed(tmp_path):
    for cmd in ("env -u X gh alias list", "timeout 5 gh extension list",
                "{ gh alias list; }", ">/dev/null gh alias delete t",
                "echo 'gh extension install o/e'", "cat <<'EOF'\ngh alias set t 'auth token'\nEOF"):
        assert A._gh_alias_or_extension(cmd, str(tmp_path)) is None, cmd
