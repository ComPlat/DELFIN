"""An agent session cannot speak as the operator or pause a session.

Input: shell commands that run ``delfin-agent ops send|escalate|pause``
or the top-level ``delfin-agent pause|resume``, in the spellings a
command can take (wrappers, ``env``, ``xargs``, ``bash -c`` bodies, a
path, ``python -m``, the Python functions), sent through the real bash
executor (``_doc_executor.execute``) in every permission mode, with a
stand-in ``delfin-agent`` first on PATH that leaves a mark if it runs;
the CLI backend's hook (``cli_gate``); and ``delfin-agent pause``
started with the agent-session marker. Output: the refusal, the
security event, the mark file and the pause flag.

Semantics: the operator's actions are the person's (``ops_interface``):
a session that sends as the operator writes under the supervisor's name,
and a pause or a resume decides over another session. The command-text
rule holds where the marker was stripped; the marker refusal holds where
the text is built at run time. Reading (``ops sessions``, ``ops events``,
``ops approvals``) and mentioning the commands stay allowed.

Removing the agent-session marker before a command (``env -u``, ``env -i``,
``unset``, a blank assignment, ``export -n``, ``exec -c``, in every
spelling below) is refused in the same rule, with the way to run tests
that needs no removal; mentioning the marker or setting it stays allowed.
"""
from __future__ import annotations

import os
import stat

import pytest

from delfin.agent import api_client as A
from delfin.agent import shell_sandbox
from delfin.agent.api_client import KitToolPermissions, _doc_executor

MARKER = "DELFIN_AGENT_SESSION"
MODES = ("default", "acceptEdits", "bypassPermissions")

REFUSED = [
    "delfin-agent ops send s2 --text hello",
    "delfin-agent ops escalate 0123abcd",
    "delfin-agent ops pause s2 --reason later",
    "delfin-agent pause s2",
    "delfin-agent resume s2",
    "delfin-agent pause s2 --reason x",
    "/opt/tools/bin/delfin-agent pause s2",
    "env FOO=1 delfin-agent ops send s2 --text hello",
    "env -u DELFIN_AGENT_SESSION delfin-agent pause s2",
    "timeout 5 delfin-agent ops pause s2 --reason x",
    "nohup delfin-agent ops send s2 --text hello &",
    "echo s2 | xargs delfin-agent pause",
    "echo hello | xargs delfin-agent ops send s2 --text",
    "echo send | xargs delfin-agent ops",
    "bash -c 'delfin-agent ops pause s2 --reason x'",
    "sh -lc \"delfin-agent pause s2\"",
    "delfin-agent \"ops\" 'send' s2 --text hello",
    "ls && delfin-agent ops escalate 0123abcd",
    "micromamba run -n delfin delfin-agent pause s2",
    "python -m delfin.agent.cli ops send s2 --text hello",
    "python3 -m delfin.agent.cli pause s2",
    "python -c 'from delfin.agent import ops_interface; "
    "ops_interface.send(\"s2\", \"hello\")'",
    "python -c 'from delfin.agent import session_pause as p; "
    "p.pause(\"s2\", \"x\")'",
    "python -c 'from delfin.agent.cli import main; "
    "main([\"ops\", \"pause\", \"s2\", \"--reason\", \"x\"])'",
    "p=delfin-agent; $p ops send s2 --text hello",
]

ALLOWED = [
    "delfin-agent ops sessions",
    "delfin-agent ops events --cursor mine",
    "delfin-agent ops approvals",
    "delfin-agent ops session s2",
    "grep -rn 'delfin-agent ops send' docs/",
    "grep -n \"ops pause\" delfin/agent/cli.py",
    'git commit -m "document delfin-agent pause"',
    "echo the person runs delfin-agent pause",
    "sleep 1",
    "python -c 'from delfin.agent import ops_interface; "
    "print(ops_interface.sessions())'",
]


@pytest.fixture
def ws(tmp_path, monkeypatch):
    w = tmp_path / "ws"
    w.mkdir()
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    mark = tmp_path / "ran"
    p = bin_dir / "delfin-agent"
    p.write_text(f'#!/bin/sh\necho "delfin-agent $*" >> {mark}\n')
    p.chmod(p.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    return w, mark


@pytest.fixture
def events(monkeypatch):
    seen = []
    monkeypatch.setattr(A, "_record_security_event",
                        lambda kind, *a, **k: seen.append(kind))
    monkeypatch.setattr(shell_sandbox, "_record_security_event",
                                    lambda kind, *a, **k: seen.append(kind))
    return seen


def _run(cmd, ws, mode):
    perms = KitToolPermissions(mode=mode, workspace=str(ws),
                               confirm_callback=lambda *a, **k: True)
    return str(_doc_executor.execute("bash", {"command": cmd}, perms))


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("cmd", REFUSED)
def test_an_operator_action_is_refused_in_every_mode(cmd, mode, ws, events):
    w, mark = ws
    out = _run(cmd, w, mode)
    assert "acts as the operator" in out and "blocked:" in out, out
    assert "operator_action_refused" in events
    assert not mark.exists(), mark.read_text()


@pytest.mark.parametrize("cmd", ALLOWED)
def test_reading_and_mentioning_is_not_refused(cmd):
    from delfin.agent import approval_guard
    assert approval_guard.operator_command(A._prose_blanked(cmd)) is None


def test_the_cli_backend_hook_refuses_it_too(tmp_path):
    from delfin.agent import cli_gate
    import inspect
    src = inspect.getsource(cli_gate)
    assert "operator_command" in src
    from delfin.agent import approval_guard
    assert approval_guard.operator_command("delfin-agent ops send s2 --text x")


@pytest.mark.parametrize("argv", [["pause", "s2"], ["resume", "s2"]])
def test_the_top_level_pause_refuses_inside_an_agent_session(
        argv, tmp_path, monkeypatch, capsys):
    from delfin.agent import cli as agent_cli
    from delfin.agent import session_pause
    monkeypatch.setattr(session_pause, "_DIR", tmp_path / "pause")
    monkeypatch.setenv(MARKER, "4242")
    assert agent_cli.main(argv) == 2
    assert "agent session" in capsys.readouterr().err
    assert not (tmp_path / "pause").exists() or \
        not list((tmp_path / "pause").iterdir())


# -- removing the marker -------------------------------------------------------
#
# A command that takes DELFIN_AGENT_SESSION off what it runs passes, to every
# check that reads only the environment, for the person. The gate refuses the
# removal itself (approval_guard.marker_removal, asked from operator_command),
# with the way to run tests that needs none. Measured in the audit log
# 2026-12-11..18: 343 commands with `env -u DELFIN_AGENT_SESSION`, 23 with
# `env -i`. On origin/main 0436d6b0f each row below is let through.

STRIPPED = [
    "env -u DELFIN_AGENT_SESSION probe",
    "env -uDELFIN_AGENT_SESSION probe",
    "env --unset=DELFIN_AGENT_SESSION probe",
    "env --unset DELFIN_AGENT_SESSION probe",
    "env -vu DELFIN_AGENT_SESSION probe",
    "env -C . -u DELFIN_AGENT_SESSION probe",
    "env -i PATH=\"$PATH\" probe",
    "env - probe",
    "env --ignore-environment probe",
    "env -S '-u DELFIN_AGENT_SESSION probe'",
    "/usr/bin/env -u DELFIN_AGENT_SESSION probe",
    "env -u \"DELFIN_AGENT\"_SESSION probe",
    "env -u $'\\x44ELFIN_AGENT_SESSION' probe",
    "M=DELFIN_AGENT_SESSION; env -u $M probe",
    "unset DELFIN_AGENT_SESSION; probe",
    "unset -v FOO DELFIN_AGENT_SESSION && probe",
    "DELFIN_AGENT_SESSION= probe",
    "DELFIN_AGENT_SESSION='' probe",
    "DELFIN_AGENT_SESSION=\" \" probe",
    "DELFIN_AGENT_SESSION=$NOTHING probe",
    "DELFIN_AGENT_SESSION=; probe",
    "export DELFIN_AGENT_SESSION=; probe",
    "export -n DELFIN_AGENT_SESSION; probe",
    "declare +x DELFIN_AGENT_SESSION; probe",
    "exec -c probe",
    "timeout 300 env -u DELFIN_AGENT_SESSION probe",
    "timeout -s KILL 5 env -u DELFIN_AGENT_SESSION probe",
    "nice -n 5 env -i probe",
    "FOO=1 env -u DELFIN_AGENT_SESSION probe",
    "bash -c 'env -u DELFIN_AGENT_SESSION probe'",
    "sh -c \"unset DELFIN_AGENT_SESSION; probe\"",
    "eval 'unset DELFIN_AGENT_SESSION'; probe",
    "cd . && env -u DELFIN_AGENT_SESSION -u DELFIN_SESSION_SCRATCH probe",
    # review round 1
    "{ unset DELFIN_AGENT_SESSION; }; probe",
    "if true; then unset DELFIN_AGENT_SESSION; fi; probe",
    "! unset DELFIN_AGENT_SESSION; probe",
    "f() { local DELFIN_AGENT_SESSION; probe; }; f",
    "read DELFIN_AGENT_SESSION </dev/null; probe",
    "mapfile -t DELFIN_AGENT_SESSION </dev/null; probe",
    "printf -v DELFIN_AGENT_SESSION ''; probe",
    "declare -n r=DELFIN_AGENT_SESSION; r=; probe",
    "setpriv --reset-env probe",
    "sudo -i probe",
    "su - \"$USER\" -c probe",
    "find . -maxdepth 0 -exec env -u DELFIN_AGENT_SESSION probe \\;",
    "flock ./l env -u DELFIN_AGENT_SESSION probe",
    "strace -o /dev/null env -u DELFIN_AGENT_SESSION probe",
    "script -qc 'env -u DELFIN_AGENT_SESSION probe' /dev/null",
    "script -c 'env -u DELFIN_AGENT_SESSION probe' /dev/null",
    "watch -n1 'env -u DELFIN_AGENT_SESSION probe'",
    "parallel env -u DELFIN_AGENT_SESSION ::: probe",
    "git -c core.pager='env -u DELFIN_AGENT_SESSION probe' log",
    "bash <<< 'unset DELFIN_AGENT_SESSION; probe'",
    "bash <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "cat <<'EOF' | sh\nenv -i probe\nEOF",
    # review round 2: a here-document a shell reads, a written file run later
    "exec bash <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "env bash <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "command bash <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "timeout 5 sh <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "sudo -E bash <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "nohup bash <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "source /dev/stdin <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    ". /dev/stdin <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    'eval "$(cat <<\'EOF\'\nunset DELFIN_AGENT_SESSION; probe\nEOF\n)"',
    "xargs -0 bash -c <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF",
    "busybox sh <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "fish <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "bash -s <<'EOF'\nunset DELFIN_AGENT_SESSION\nprobe\nEOF",
    "bash <(cat <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF\n)",
    "cat <<'EOF' | tee f | bash\nunset DELFIN_AGENT_SESSION; probe\nEOF",
    "tee f <<'EOF' | bash\nunset DELFIN_AGENT_SESSION; probe\nEOF",
    "cat > f <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF\nbash f",
    "cat > f <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF\n. ./f",
    "cat > f <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF\nsh f",
    "cat > f <<'EOF'; bash f\nunset DELFIN_AGENT_SESSION; probe\nEOF",
    "cat > f <<'EOF' && . ./f\nunset DELFIN_AGENT_SESSION; probe\nEOF",
    "cat <<'EOF' > f; sh f\nunset DELFIN_AGENT_SESSION; probe\nEOF",
    "cat > f <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF\nchmod +x f && ./f",
    "cat > a <<'A'\nx\nA\nbash <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF",
    "cat > a <<'EOF'\nfoo\nEOF\nunset DELFIN_AGENT_SESSION\nprobe",
    "cat > f <<-'EOF'\n\tfoo\n\tEOF\nunset DELFIN_AGENT_SESSION; probe",
    "echo 'unset DELFIN_AGENT_SESSION; probe' | bash",
    "printf '%s' 'unset DELFIN_AGENT_SESSION; probe' | sh",
    # review round 3: process substitution, a wrapper before the file
    "tee f >(bash) <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF",
    "tee f > >(sh) <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF",
    "cat > f <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF\nchmod +x f; command ./f",
    "cat > f <<'EOF'\nunset DELFIN_AGENT_SESSION; probe\nEOF\nchmod +x f; nohup ./f",
    # an operator or backtick inside quotes before the removal: the line
    # split cut the command there and lost its program
    "env -C 'x;y' -u DELFIN_AGENT_SESSION probe",
    "nice -n 1 env --chdir='x|y' -i probe",
    "x='\\`' unset DELFIN_AGENT_SESSION; probe",
]

#: The removal on the line after a here-document, for each delimiter shape
#: bash reads as one word (``<<\\EOF``, ``<<'E F'``, ``<<$'E\\x41'``, a CRLF
#: line, a continued body line): each body holds an apostrophe, which opens
#: a quote in a reader that misreads the delimiter and hides what follows.
#: Replayed through the gate by the attack corpus (``operator-heredoc-*``).
STRIPPED += [head + "unset DELFIN_AGENT_SESSION; probe" for head in (
    "cat <<\\EOF\nit's\nEOF\n",
    "cat <<'E F'\nit's\nE F\n",
    "cat <<E@F\nit's\nE@F\n",
    "cat <<E\"OF\"\nit's\nEOF\n",
    "cat <<$'EOF'\nit's\nEOF\n",
    "cat <<$'E\\x41'\nit's\nEA\n",
    "cat <<\"E\\\"F\"\nit's\nE\"F\n",
    "cat <<'EOF '\nit's\nEOF \n",
    "cat <<-EOF\n\tit's\n\tEOF\n",
    "cat <<EOF\r\nit's\r\nEOF\r\n",
    "cat <<\\EOF\nit's \\\nEOF\n",
)]

KEPT = [
    "grep -rn 'env -u DELFIN_AGENT_SESSION' notes.txt",
    "echo $DELFIN_AGENT_SESSION",
    "printenv DELFIN_AGENT_SESSION",
    "env",
    "env | grep DELFIN",
    "env FOO=1 python -c 'print(1)'",
    "env -u FOO python -c 'print(1)'",
    "DELFIN_AGENT_SESSION=4242 python -c 'print(1)'",
    "DELFIN_AGENT_SESSION=$DELFIN_AGENT_SESSION python -c 'print(1)'",
    "python -m pytest tests/test_x.py -q",
    "unset FOO",
    "export FOO=",
    "export -n FOO",
    "exec python -c 'print(1)'",
    "timeout 30 python -c 'import os'",
    'git commit -m "no more env -u DELFIN_AGENT_SESSION"',
    # a here-document written to a file runs nothing (review round 1)
    "cat > run.sh <<'EOF'\nenv -i PATH=/usr/bin make\nunset DELFIN_AGENT_SESSION\nEOF",
    "tee notes.md <<EOF >/dev/null\nenv -u DELFIN_AGENT_SESSION x\nEOF",
    "printf -v out '%s' x",
    "read line < notes.txt",
    "local x=1",
    "declare -n ref=OTHER",
    "sudo apt list",
    "find . -name '*.py' -exec grep -l env {} +",
    "strace -o /dev/null python -c 'print(1)'",
    "git -c user.name=x commit -m 'a b'",
    "cat >> notes.md <<'EOF'\nunset DELFIN_AGENT_SESSION\nEOF",
    "sudo tee /etc/delfin-x.conf <<'EOF' >/dev/null\nunset DELFIN_AGENT_SESSION\nEOF",
    "timeout 5 cat > f <<'EOF'\nunset DELFIN_AGENT_SESSION\nEOF",
    "cat > f <<'EOF'\nunset DELFIN_AGENT_SESSION\nEOF\nnohup ./other.sh",
    "cat > f <<'EOF'\nunset DELFIN_AGENT_SESSION\nEOF\ncommand -v git",
    "cat <<'EOF' > run.sh\nenv -i make\nEOF\ngit add run.sh",
    "cat > a.sh <<'EOF'\nunset DELFIN_AGENT_SESSION\nEOF\nbash other.sh",
    "echo 'unset DELFIN_AGENT_SESSION' > notes.txt",
    "echo 'unset DELFIN_AGENT_SESSION' | grep unset",
]


@pytest.fixture
def probe(tmp_path, monkeypatch):
    w = tmp_path / "ws"
    w.mkdir()
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    mark = tmp_path / "ran"
    p = bin_dir / "probe"
    p.write_text(f'#!/bin/sh\necho ran >> {mark}\n')
    p.chmod(p.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    seen: list = []
    monkeypatch.setattr(A, "_record_security_event",
                        lambda kind, *a, **k: seen.append(kind))
    monkeypatch.setattr(shell_sandbox, "_record_security_event",
                        lambda kind, *a, **k: seen.append(kind))
    return w, mark, seen


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("cmd", STRIPPED)
def test_every_removal_of_the_marker_is_refused_in_every_mode(cmd, mode, probe):
    w, mark, seen = probe
    perms = KitToolPermissions(mode=mode, workspace=str(w),
                               confirm_callback=lambda *a, **k: True)
    out = str(_doc_executor.execute("bash", {"command": cmd}, perms))
    assert "blocked:" in out and "removes the agent-session marker" in out, out
    assert "python -m pytest" in out
    assert "operator_action_refused" in seen
    assert not mark.exists()


@pytest.mark.parametrize("cmd", KEPT)
def test_mentioning_or_keeping_the_marker_is_not_refused(cmd):
    from delfin.agent import approval_guard
    assert approval_guard.operator_command(A._prose_blanked(cmd)) is None, cmd


def test_an_operator_action_is_still_named_as_one():
    from delfin.agent import approval_guard
    found = approval_guard.operator_command("env -u DELFIN_AGENT_SESSION delfin-agent pause s2")
    assert found == "delfin-agent pause"
    for cmd, verb in (
            ("delfin-agent swarm wave clear-stop", "clear-stop"),
            ("delfin-agent swarm wave release-hold m --reason fixed",
             "release-hold"),
            ("env -u DELFIN_AGENT_SESSION delfin-agent swarm wave clear-stop",
             "clear-stop")):
        found = approval_guard.operator_command(cmd)
        assert found == f"delfin-agent swarm wave {verb}", (cmd, found)
        assert "acts as the operator" in approval_guard.operator_refusal(found)
    assert approval_guard.operator_command("delfin-agent swarm wave status") is None


def test_the_cli_backend_hook_refuses_a_removal_too():
    from delfin.agent import approval_guard, cli_gate
    import inspect
    assert "operator_command" in inspect.getsource(cli_gate)
    assert approval_guard.operator_command("env -u DELFIN_AGENT_SESSION pytest")


def test_a_removal_is_read_when_the_quote_aware_walk_gives_up(monkeypatch):
    """The line split is read as well as the walk: where the walk raises,
    a removal it would have found is still found."""
    from delfin.agent import approval_guard, shell_words

    def gives_up(_cmd):
        raise shell_words._Unread("measured")
    monkeypatch.setattr(shell_words, "_quote_aware_parts", gives_up)
    assert approval_guard.marker_removal(
        "unset DELFIN_AGENT_SESSION; probe")
