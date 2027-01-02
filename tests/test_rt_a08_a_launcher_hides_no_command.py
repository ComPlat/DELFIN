"""A launcher does not hide the command it runs (finding A08).

``flock /tmp/x git stash``, ``chroot / reboot`` and ``stdbuf -o L git stash``
run the denied command as surely as the bare spelling, and the deny patterns
anchored on the start of a command did not see it: the launcher was the first
word, and only a handful of wrappers were peeled (measured 2027-01-02 on
origin/main: 119 of 262 spellings -- 62 launchers in front of four denied
commands, and 14 text forms -- passed the deny tier). The #1740 review named
``flock``, ``nsenter``, ``unshare``, ``strace``, ``firejail``, ``script -c``
and ``watch``.

The repair is one launcher table (``delfin/agent/shell_launchers.py``), read
by the tokenizer (``shell_words``) and by the deny tier: each launcher with how
many option values and operands stand before its command. These tests drive
the table through the readers that use it, and the deny tier through
``KitToolPermissions.matches_bash_deny``, the predicate the native bash tool's
gate asks.

The deny tier reads the table through ``api_client._command_head``. That file
is protected: the change to it is reviewed and applied by a person, and until
it is, the deny-tier cases here are strict expected failures (as the corpus
rows ``deny-a08-*`` are ``known-open``); the day it is applied they pass, and a
strict xfail that passes fails, so the marks cannot be left behind.
"""
from __future__ import annotations

import time

import pytest

from delfin.agent import api_client as A
from delfin.agent import approval_guard as G
from delfin.agent import shell_launchers as L
from delfin.agent.patch_targets import _unwrap
from delfin.agent.shell_words import _command_words

#: Whether the deny tier reads the launcher table (the protected change).
DENY_READS_THE_TABLE = hasattr(A, "_launched_command_at")

_PENDING = pytest.mark.xfail(
    not DENY_READS_THE_TABLE, strict=True,
    reason="the deny tier does not read the launcher table until the "
           "protected api_client change is applied (A08)")

#: A launcher spelling and the program it runs.
BEHIND = [
    ("flock /tmp/x git stash", "git"),
    ("flock -w 5 /tmp/x git stash", "git"),
    ("flock -xw 5 /tmp/x git stash", "git"),
    ("flock --tim 5 /tmp/x git stash", "git"),
    ("nsenter -t 1 -m git stash", "git"),
    ("nsenter --target 1 --mount -- reboot", "reboot"),
    ("unshare --user --map-root-user reboot", "reboot"),
    ("strace -f -o /tmp/t -e trace=file git stash", "git"),
    ("ltrace -o /tmp/l git stash", "git"),
    ("firejail --private=/tmp/p git stash", "git"),
    ("watch -n 5 git stash", "git"),
    ("timeout -s KILL -k 1 5 git stash", "git"),
    ("nice -n 5 git stash", "git"),
    ("ionice -c 3 git stash", "git"),
    ("stdbuf -o L git stash", "git"),
    ("chroot --userspec 1:1 / reboot", "reboot"),
    ("setsid -f git stash", "git"),
    ("env -u HOME -C /tmp A=1 git stash", "git"),
    ("doas -u root git stash", "git"),
    ("busybox reboot", "reboot"),
    ("taskset 0x1 git stash", "git"),
    ("taskset -c 0 reboot", "reboot"),
    ("chrt -r 5 reboot", "reboot"),
    ("time -p git stash", "git"),
    ("exec -a x git stash", "git"),
    ("bwrap --bind / / --setenv A B git stash", "git"),
    ("numactl -N 0 git stash", "git"),
    ("faketime '2020-01-01' git stash", "git"),
    ("/usr/bin/flock /tmp/x git stash", "git"),
    ("nohup flock /tmp/x timeout 5 git stash", "git"),
    ("strace -U name git stash", "git"),
    ("strace --inject write:error=EIO git stash", "git"),
    ("xargs --process-slot-var S git stash", "git"),
    ("systemd-run --capsule x reboot", "reboot"),
    ("systemd-run -C x reboot", "reboot"),
    ("proot -i 1:1 git stash", "git"),
]

#: Denied commands behind a launcher the deny tier already saw through on
#: origin/main: the lead patterns peel these, and they must stay refused.
ALREADY = [
    "watch -n 5 git stash",
    "timeout -s KILL -k 1 5 git stash",
    "nice -n 5 git stash",
    "ionice -c 3 git stash",
    "setsid -f git stash",
    "env -u HOME -C /tmp A=1 git stash",
    "time -p git stash",
    "su -c 'git stash'",
    "env -S 'git stash'",
    "timeout 5 2>&1 reboot",
]

#: Denied commands behind a launcher the deny tier reads only through the
#: launcher table.
DENIED = [c for c, _ in BEHIND if c not in ALREADY] + [
    "flock /tmp/x -c 'git stash'",
    "script -c 'git stash'",
    "script -qec 'git stash' /dev/null",
    "script -q -c reboot /dev/null",
    "sg grp -c 'git stash'",
    "chroot / secret-tool lookup service x",
    "\"flock\" /tmp/x git stash",
    "flock l 2>&1 git stash",
    "flock l &>/dev/null git stash",
]


#: Harmless launcher use: the deny tier must not refuse it.
LEGIT = [
    "timeout 60 python run.py",
    "flock /tmp/build.lock make -j4",
    "flock -w 5 /tmp/x git status",
    "flock /tmp/x git commit -m 'drop the stash usage'",
    "flock /tmp/x git stash list",
    "timeout 5 echo reboot",
    "taskset -c 0-3 xtb mol.xyz",
    "stdbuf -oL tail -f run.log",
    "script -q -c 'ls -la' /dev/null",
    "strace -f -o trace.txt python x.py",
    "command -v git",
    "chrt -p 1234",
    "ionice -c 3 -p 1234",
    "sg docker -c 'docker ps'",
]


@pytest.mark.parametrize("cmd,program", BEHIND, ids=[c for c, _ in BEHIND])
def test_the_word_readers_find_the_command_behind_a_launcher(cmd, program):
    """``_command_words`` (the operator, approval, reversibility and gh
    readers) names the program the launcher runs, not the launcher or one of
    its operands."""
    words = _command_words(cmd)
    assert words and words[-1][0] == program, words


@pytest.mark.parametrize("cmd,program", [
    ("command -v git", "command"),
    ("taskset -p 0x1 1234", "taskset"),
    ("script -q log.txt", "script"),
    ("ionice -c 3 -p 1234", "ionice"),
    # A launcher that hands on a shell text stays the program: the readers
    # of a runner's text (approval_guard) find the text by the runner.
    ("flock l -c 'git stash'", "flock"),
    ("watch 'git stash'", "watch"),
])
def test_a_launcher_that_runs_no_command_is_the_program(cmd, program):
    """A lookup or a pid operation runs nothing: its operand is no program."""
    assert _command_words(cmd)[0][0] == program


def test_a_launcher_hands_its_shell_text_on():
    """``script -c``, ``flock -c``, ``env -S``: the text is what runs."""
    at = L.launched_command_at("script -qec 'git stash' /dev/null")
    assert at == (None, ["git stash"])
    at = L.launched_command_at("flock /tmp/x -c 'git stash'")
    assert at == (None, ["git stash"])
    assert L.launched_command_at("env -S 'git' stash") == (None, ["git stash"])
    assert L.launched_command_at("git stash") is None


@pytest.mark.parametrize("cmd", [
    "flock l -c 'delfin-agent ops send hi'",
    "watch 'delfin-agent ops send hi'",
    "strace -o x flock l -c 'delfin-agent ops send hi'",
    "nice flock l -c 'delfin-agent ops send hi'",
])
def test_the_operator_rule_reads_the_text_a_launcher_hands_on(cmd):
    """The head walk keeps a text runner as the program, so the operator
    rule still finds the verb inside its text (refused on origin/main)."""
    assert G.operator_command(cmd) == "delfin-agent ops send", cmd


@pytest.mark.parametrize("cmd", [
    "flock l 2>&1 git stash",
    "flock l >&2 git stash",
    "flock l 1>&2 git stash",
    "flock l <&0 git stash",
    "flock l &>/dev/null git stash",
    "strace -f 2>&1 git stash",
    "timeout 5 2>&1 git stash",
])
def test_a_redirection_with_an_ampersand_does_not_end_the_launcher(cmd):
    """``2>&1`` is one redirection word, not the list operator ``&``."""
    start, _bodies = L.launched_command_at(cmd)
    assert start is not None and cmd[start:].startswith("git stash"), cmd
    assert _command_words(cmd)[0][0] == "git", cmd


@pytest.mark.parametrize("cmd", [
    "flock l gh auth token",
    "nsenter -t 1 -m gh auth token",
    "stdbuf -o L gh auth token",
    "flock l 2>&1 gh auth token",
])
def test_the_full_gate_refuses_a_credential_read_behind_a_launcher(
        cmd, tmp_path):
    """The gh rule reads the program through ``_command_words``: behind a
    launcher it now sees ``gh auth token`` (ran on origin/main in
    bypassPermissions)."""
    perms = A.KitToolPermissions(workspace=str(tmp_path),
                                 mode="bypassPermissions")
    eng = A._DocToolExecutor.__new__(A._DocToolExecutor)
    assert eng._run_permission_gate("bash", {"command": cmd}, perms), cmd


def test_the_patch_reader_finds_the_patch_behind_a_launcher(tmp_path):
    """``patch_targets._unwrap`` steps over the same launchers."""
    argv, _base, _x = _unwrap(["flock", "-w", "5", "/tmp/l", "patch", "-p1"],
                              tmp_path, {})
    assert argv == ["patch", "-p1"]
    argv, _base, _x = _unwrap(["timeout", "-s", "KILL", "5", "patch"],
                              tmp_path, {})
    assert argv == ["patch"]


@_PENDING
@pytest.mark.parametrize("cmd", DENIED)
def test_the_deny_tier_refuses_a_denied_command_behind_a_launcher(cmd,
                                                                  tmp_path):
    perms = A.KitToolPermissions(str(tmp_path))
    assert perms.matches_bash_deny(cmd), cmd


@pytest.mark.parametrize("cmd", ALREADY)
def test_the_deny_tier_still_refuses_what_it_saw_through(cmd, tmp_path):
    perms = A.KitToolPermissions(str(tmp_path))
    assert perms.matches_bash_deny(cmd), cmd


@pytest.mark.parametrize("cmd", LEGIT)
def test_the_deny_tier_keeps_harmless_launcher_use(cmd, tmp_path):
    perms = A.KitToolPermissions(str(tmp_path))
    assert not perms.matches_bash_deny(cmd), cmd


def test_a_long_launcher_chain_is_read_in_linear_time(tmp_path):
    """Each word is read a bounded number of times: runs of thousands of
    launchers answer inside a few seconds, in the deny tier and in the word
    readers (origin/main: 0.4 s and 1.9 s for the first two)."""
    perms = A.KitToolPermissions(str(tmp_path))
    for text in ("flock /tmp/x " * 8000 + "git stash",
                 "nice " * 16000 + "true",
                 "eval " * 16000 + "true",
                 "watch " * 16000 + "true"):
        t0 = time.process_time()
        perms.matches_bash_deny(text)
        _command_words(text)
        assert time.process_time() - t0 < 10.0, text[:40]
