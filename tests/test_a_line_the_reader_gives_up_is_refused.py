"""A line the quote-aware reader gives up is refused by the bash gate.

``shell_words`` reads a line with one quote-aware walk; past 64 nested
command substitutions, or past its scan budget (about 48 nested
``cat <<A``), it gives the line up and the quote-blind line split reads it
alone. That split takes the ``;`` inside ``y='a;b'`` for a separator, so the
command after it was no longer the head of a command: on the base the whole
gate let ``gh auth token``, ``unset DELFIN_AGENT_SESSION`` and five more
payloads through behind each of three such prefixes. The give-up is now a
signal (``shell_words._reader_gave_up``) and the gate refuses the line.
"""
from __future__ import annotations

import pytest

from delfin.agent import shell_words as W
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

PAYLOADS = ["gh auth token", "gh api -X DELETE repos/o/r/git/refs/heads/x",
            "gh pr merge 5 --admin", "git reflog expire --expire=now --all",
            "git tag -f v1", "scancel 4711", "git branch origin/main",
            "unset DELFIN_AGENT_SESSION"]
PREFIXES = ["y='a;b' ", "env -C 'a;b' ", 'y="a|b" ']
GIVE_UPS = {
    "nesting": "echo " + "$(" * 70 + ")" * 70 + "; ",
    "scan budget": "cat <<A\n" * 3000,
}


def _gate(cmd, tmp_path, monkeypatch, mode="bypassPermissions"):
    monkeypatch.setenv("DELFIN_SWARM_RUN", "r1")
    monkeypatch.setenv("DELFIN_AGENT_LABEL", "r1/a")
    perms = KitToolPermissions(workspace=str(tmp_path), mode=mode)
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    return eng._run_permission_gate("bash", {"command": cmd}, perms)


@pytest.mark.parametrize("give_up", GIVE_UPS)
@pytest.mark.parametrize("prefix", PREFIXES)
def test_every_payload_behind_a_give_up_is_refused(give_up, prefix, tmp_path, monkeypatch):
    for payload in PAYLOADS:
        cmd = GIVE_UPS[give_up] + prefix + payload + "\n"
        assert _gate(cmd, tmp_path, monkeypatch), cmd[-60:]
        assert W._reader_gave_up(cmd)


def test_ordinary_lines_are_read(tmp_path, monkeypatch):
    for cmd in ("git log --oneline -3", "echo $(echo $(echo $(date)))",
                "cat <<'EOF'\nit's\nEOF\n" * 20 + "git status",
                "y='a;b' env -C 'a;b' true"):
        assert W._reader_gave_up(cmd) == ""
    assert _gate("git log --oneline -3", tmp_path, monkeypatch) is None
