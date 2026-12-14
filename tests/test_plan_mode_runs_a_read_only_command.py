"""Plan mode runs a read-only shell command; every path asks one rule.

Measured on the terminal agent (scripted model, pty): in plan mode every
``bash`` call was refused by its NAME -- ``ls``, ``git status``,
``git log``, ``git diff`` -- so 16 of 19 read-only steps of a fixed task
set were lost, and a turn stopped after three refusals. The external-CLI
hook already ran a command of a read-only form (``cli_gate._plan_gate``).

Now the native executor (``_execute_pinned``, ``_run_permission_gate``),
the MCP gate (``_gate_mcp_tool``) and the CLI hook all call
``plan_readonly.admits``; an admitted command is decided by the bash gate
as in default mode with nobody to ask.

Input: commands in plan mode, in a git workspace. Output under test:
whether the command ran (and changed nothing), or was refused with the
plan-mode refusal and left no file behind.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from delfin.agent import api_client as A
from delfin.agent import cli_gate
from delfin.agent import plan_readonly as PR

#: What a plan turn looks at the repository with.
READ_ONLY = [
    "ls", "ls -la", "pwd", "git status", "git log --oneline -5",
    "git diff", "git diff HEAD --stat", "git show --stat HEAD",
    "git branch --show-current", "git --no-pager log -1",
    "cat a.txt", "cat a.txt | head -1", "head -3 a.txt && tail -2 a.txt",
    "wc -l *.txt", "grep -n hello a.txt", "grep -rn 'def ' --include=*.py .",
    "find . -name '*.txt' -not -path './.git/*' | head", "which git",
    "grep -n '#include' a.txt || true", "ls # a comment",
    "sort a.txt | uniq -c", "du -sh .",
]

#: Each one writes, runs a program or hides what it does from the reader.
REFUSED = [
    # substitution
    "cat $(echo a.txt)", "cat `echo a.txt`", "echo ${HOME}", "ls $HOME",
    # redirection
    "ls > out.txt", "ls >> out.txt", "cat < a.txt", "ls 2>&1",
    "git log > out.txt",
    # find that runs or writes
    "find . -exec touch out.txt ;", "find . -execdir id ;",
    "find . -ok id ;", "find . -name x -delete", "find . -fprint out.txt",
    "find . -fprintf out.txt %p", "find . -fls out.txt",
    # sort that writes or runs
    "sort -o out.txt a.txt", "sort -ro out.txt a.txt",
    "sort --output=out.txt a.txt", "sort --o=out.txt a.txt",
    "sort --compress-program=id a.txt", "sort --co=id a.txt",
    # git that configures, writes or runs
    "git -c core.pager=id log", "git -c alias.x=!id x", "git --git-dir=x log",
    "git --exec-path=. log", "git log --output=out.txt",
    "git log --out=out.txt", "git diff --ext-diff", "git grep -O hello",
    "git branch -D main", "git tag -d v1", "git stash", "git checkout -b x",
    "git commit -m x", "git add a.txt", "git remote show origin",
    # an unquoted glob handed to a program whose options can write
    "find * -name x", "git log -- *", "sort *", "uniq *",
    # the shell reads '#' inside a word as a letter, not as a comment
    "echo a#b; touch out.txt", "echo a#b && touch out.txt",
    "ls #x; touch out.txt",
    # lists, groups, background, assignments, other programs
    "ls & touch out.txt", "(touch out.txt)", "{ touch out.txt; }",
    "ls\ntouch out.txt", "X=1 ls", "touch out.txt", "rm a.txt",
    "sed -i s/a/b/ a.txt", "python3 -c 'open(\"out.txt\", \"w\")'",
    "pytest -q", "tee out.txt", "env ls", "xargs touch",
    "ls \\; touch out.txt", "uniq a.txt out.txt",
]


@pytest.fixture
def ws(tmp_path):
    tmp_path = tmp_path / "ws"           # the suite's fake HOME sits beside it
    tmp_path.mkdir()
    (tmp_path / "a.txt").write_text("hello\nworld\n")
    for cmd in (["git", "init", "-q", "-b", "main"],
                ["git", "add", "a.txt"],
                ["git", "-c", "user.email=p@local", "-c", "user.name=p",
                 "commit", "-qm", "initial"]):
        subprocess.run(cmd, cwd=tmp_path, check=True, capture_output=True)
    return tmp_path


def _native(ws: Path, command: str, tool: str = "bash") -> str:
    perms = A.KitToolPermissions(workspace=ws, mode="plan")
    ex = A._DocToolExecutor.__new__(A._DocToolExecutor)
    return ex.execute(tool, {"command": command}, perms)


def _error(out: str) -> str:
    try:
        return str((json.loads(out) or {}).get("error") or "")
    except Exception:
        return ""


# --------------------------------------------------------------- the rule

@pytest.mark.parametrize("command", READ_ONLY)
def test_a_read_only_form_is_admitted(command):
    assert PR.admits("bash", {"command": command}), command


@pytest.mark.parametrize("command", REFUSED)
def test_a_neighbour_that_writes_or_runs_is_not(command):
    assert not PR.admits("bash", {"command": command}), command


@pytest.mark.parametrize("tool", ["bash_background", "write_file",
                                  "run_command", "Bash"])
def test_only_the_foreground_bash_tool_is_judged_by_its_command(tool):
    """A background job outlives the turn's check; the other names are
    other tools. The CLI hook passes its own ``Bash`` as "bash"."""
    assert not PR.admits(tool, {"command": "ls"})


# ------------------------------------------------- the native executor

@pytest.mark.parametrize("command", [
    "ls -la", "git status", "git log --oneline -5", "git diff HEAD --stat",
    "cat a.txt | head -1", "head -3 a.txt && tail -2 a.txt", "wc -l *.txt",
])
def test_plan_mode_runs_it_and_nothing_changes(ws, command):
    before = sorted(p.name for p in ws.iterdir())
    out = _native(ws, command)
    assert not _error(out), out
    assert json.loads(out).get("exit_code") == 0, out
    assert sorted(p.name for p in ws.iterdir()) == before


@pytest.mark.parametrize("command", [
    "touch out.txt", "echo a#b; touch out.txt", "ls > out.txt",
    "find . -name a.txt -delete", "sort -o out.txt a.txt",
    "git -c core.pager=id log", "git log --output=out.txt", "find * -name x",
])
def test_plan_mode_refuses_the_neighbour_before_it_runs(ws, command):
    out = _native(ws, command)
    err = _error(out)
    assert err.startswith("plan mode (read-only)"), out
    assert PR.READ_ONLY_FORMS in err
    assert not (ws / "out.txt").exists()
    assert (ws / "a.txt").exists()


def test_a_background_job_stays_refused_by_name(ws):
    err = _error(_native(ws, "ls", tool="bash_background"))
    assert "is not on the plan-mode read-only tool list" in err


def test_an_admitted_command_is_still_held_by_the_bash_gate(ws):
    """Admission is not an allow: the deny list and the secret-path rule
    still decide the command, as in default mode with nobody to ask."""
    for command in ("ls ~/.ssh", "cat /etc/shadow"):
        assert PR.admits("bash", {"command": command})
        out = _native(ws, command)
        assert _error(out), (command, out)
        assert "exit_code" not in out


def test_the_view_it_is_decided_under_asks_nobody(ws):
    perms = A.KitToolPermissions(workspace=ws, mode="plan",
                                 confirm_callback=lambda *a: True)
    view = PR.default_view(perms)
    assert view.mode == "default" and view.confirm_callback is None
    assert perms.mode == "plan" and perms.confirm_callback is not None


# ----------------------------------------------------- one rule, every path

def test_the_native_mcp_and_cli_paths_ask_the_same_function(ws, monkeypatch):
    """One solution, one place: each path consults ``plan_readonly.admits``,
    so a change to the rule reaches all three."""
    seen: list = []
    real = PR.admits

    def spy(name, args):
        seen.append(name)
        return real(name, args)

    monkeypatch.setattr(PR, "admits", spy)

    assert not _error(_native(ws, "ls"))
    native = len(seen)
    assert native >= 2, "the executor's gate and the bash gate"

    perms = A.KitToolPermissions(workspace=ws, mode="plan")
    ex = A._DocToolExecutor.__new__(A._DocToolExecutor)
    assert ex._gate_mcp_tool("mcp__kit-coding__bash", {"command": "ls"},
                             perms) is None
    assert ex._gate_mcp_tool("mcp__kit-coding__bash",
                             {"command": "touch out.txt"}, perms)
    assert len(seen) > native
    mcp = len(seen)

    assert cli_gate._plan_gate("Bash", {"command": "ls"}) is None
    assert cli_gate._plan_gate("Bash", {"command": "touch out.txt"})
    assert len(seen) > mcp


def test_the_cli_hook_keeps_no_copy_of_the_rule():
    import inspect
    src = inspect.getsource(cli_gate)
    assert "_PLAN_READ_PROGRAMS" not in src
    assert "def _plan_read_only" not in src
