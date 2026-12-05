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
    # second review of this change: spellings the first version left open
    "exec git stash pop",
    "exec reboot",
    "exec secret-tool lookup a b",
    "coproc git stash pop",
    "eval git stash pop",
    "case x in x) git stash pop;; esac",
    "f() { git stash pop; }; f",
    "function f { git stash pop; }; f",
    "timeout -s KILL 10 git stash pop",
    "env -u FOO git stash pop",
    "2>/dev/null git stash pop",
    "echo pop | xargs git stash",
    "cat <<EOF | bash\ngit stash pop\nEOF",
    "/bin/bash <<EOF\ngit stash pop\nEOF",
    "git \\\nstash pop",
    "/usr/bin/git stash pop",
    '"git" stash pop',
    "\\git stash pop",
    "systemctl reboot",
    "telinit 0",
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
    # a here-document's body is data even when its quotes are uneven
    "git commit -m \"$(cat <<'EOF'\nThe 3\" figure\nsecret-tool lookup is refused\nEOF\n)\"",
    "gh pr create --title t --body \"$(cat <<'EOF'\nA 12\" panel\ngit stash pop was refused\nEOF\n)\"",
    "cat > notes.md <<'EOF'\nRun bash -c \"git stash pop\" only by hand\nEOF",
    "cat > notes.md <<'EOF'\nUse eval \"reboot\" never\nEOF",
    "x=1\nhalt=0\necho $halt",
    "docker ps",
    "ifconfig -a",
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


@pytest.mark.parametrize("name, source", [
    ("pool.py", 'class Pool:\n    def close(self):\n        """Shutdown the pool gracefully."""\n'),
    ("srv.py", "running = True\nshutdown = True\n"),
    ("tst.py", 'CASES = [\n    "git --git-dir=.git stash pop",\n]\n'),
])
def test_a_python_script_is_not_read_as_shell(perms, name, source):
    """The payload check reads the scripts a command runs. Cut at its line
    starts, Python read as commands: a docstring opening with "Shutdown"
    refused ``python3 pool.py`` (second review of this change)."""
    (perms.workspace / name).write_text(source, encoding="utf-8")
    verdict = _gate(f"python3 {name}", perms)
    assert not (verdict and "deny-pattern" in verdict), verdict


def test_a_shell_script_is_read_line_by_line(perms):
    (perms.workspace / "go.sh").write_text("#!/bin/sh\nset -e\ngit stash pop\n",
                                           encoding="utf-8")
    verdict = _gate("sh go.sh", perms)
    assert verdict and "deny-pattern" in verdict, verdict


@pytest.mark.parametrize("cmd", [
    "git " + "--a " * 40 + "x",
    "git " + "-C " * 40 + "x",
    "git " + "-c x " * 40 + "y",
    "xargs " + "-n1 " * 40 + "x",
    "env " + "-u " * 40 + "x",
])
def test_the_rule_answers_in_bounded_time(perms, cmd):
    """The widened git-option group first read ``--a`` two ways and took
    seconds per added token; one such line hung the gate."""
    import time
    t0 = time.monotonic()
    perms.matches_bash_deny(cmd)
    perms.matches_bash_deny("echo\n" + cmd)
    assert time.monotonic() - t0 < 1.0
