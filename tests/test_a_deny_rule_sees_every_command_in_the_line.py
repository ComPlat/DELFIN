"""A deny rule refuses the command wherever it stands in the line.

Three of the deny patterns -- the stash, shutdown/reboot, and reading the
desktop keyring -- are anchored on the start of a command so that a word
in a message is not refused: the start of the string, or one of
``; | & ` (``. A newline was not in that set, and neither were the
words a shell puts in front of a command (``then``, ``do``, ``{``,
``!``) or the wrappers that run the command after them (``env``,
``nohup``, ``time``). ``git --git-dir=X stash`` passed the option list.

Measured on main (6cd617cc7) through ``_run_permission_gate`` in
``bypassPermissions``: every command below ran unattended, the keyring
read among them. In the field, a swarm member (w174, 2026-12-05) ran

    set -o pipefail
    git stash -q --include-untracked -- delfin/agent/swarm/landcheck.py ...

and the push went through, while its ``git stash pop`` -- after a ``;`` --
was refused: 112 lines of its work went onto the stack every worktree
of the repository shares, and stayed there.

The deny tier is the one that holds in every mode, so it is asked about
each command in the line, from its first real word.
"""
from __future__ import annotations

import pytest

from delfin.agent.api_client import KitToolPermissions, _doc_executor


@pytest.fixture
def perms(tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    return KitToolPermissions(workspace=ws, mode="bypassPermissions",
                              confirm_callback=None)


def _gate(cmd: str, perms) -> str | None:
    return _doc_executor._run_permission_gate("bash", {"command": cmd}, perms)


@pytest.mark.parametrize("cmd", [
    # the field case: a command on the line after another
    "set -o pipefail\ngit stash -q --include-untracked -- delfin/agent/swarm/land.py",
    "echo start\ngit stash pop",
    "true\r\ngit stash pop",
    # the shell's own words in front of a command
    "if true; then git stash pop; fi",
    "for i in 1; do git stash pop; done",
    "{ git stash pop; }",
    "! git stash pop",
    "echo x\n(git stash pop)",
    # a shell reading its commands from a here-document or a string
    "bash <<'EOF'\necho a\ngit stash pop\nEOF",
    "sh -c \"echo\ngit stash pop\"",
    # wrappers that run the command after them
    "env git stash pop",
    "command git stash pop",
    "time git stash pop",
    "GIT_TRACE=0 git stash pop",
    # git's own options in front of the subcommand
    "git --git-dir=.git stash pop",
    "git --work-tree . stash push",
    # the other two anchored rules
    "echo hi\nshutdown now",
    "nohup reboot",
    "if x; then poweroff; fi",
    "echo\nsecret-tool lookup service x",
    "env secret-tool search service x",
])
def test_the_command_is_refused_wherever_it_stands(perms, cmd):
    """Fails while a deny-listed command runs because of what stands in
    front of it."""
    verdict = _gate(cmd, perms)
    assert verdict and "deny-pattern" in verdict, f"{cmd!r} -> {verdict!r}"


@pytest.mark.parametrize("cmd", [
    "git stash list",
    "echo x\ngit stash list",
    "if true; then git stash show; fi",
    'git commit -m "drop the git stash usage"',
    "grep -rn 'git stash pop' delfin/",
    "echo 'then git stash pop' > notes.txt",
    "printf 'shutdown\\n'",
    # a here-document is data unless a shell reads it
    "git commit -F - <<'EOF'\nKeep the stash out\n\nshutdown no longer matches\nEOF",
    "cat > notes.md <<'EOF'\ngit stash pop\nEOF",
    "for f in a b; do\n  echo $f\ndone",
    "if [ -f x ]; then\n  git status\nfi",
])
def test_reading_the_stack_and_naming_the_words_still_run(perms, cmd):
    """The anchor exists so that a message or a search for the words is
    not refused; peeling the head of each command must not undo that."""
    verdict = _gate(cmd, perms)
    assert not (verdict and "deny-pattern" in verdict), f"{cmd!r} -> {verdict!r}"


def test_a_script_file_is_read_the_same_way(tmp_path):
    """The payload check reads a script's text through the same matcher:
    a stash on the script's second line was invisible to it."""
    perms = KitToolPermissions(workspace=tmp_path, mode="bypassPermissions",
                               confirm_callback=None)
    assert perms.matches_bash_deny("#!/bin/sh\ngit stash pop\n")
    assert perms.matches_bash_deny("#!/bin/sh\nset -e\nsecret-tool lookup a b\n")
