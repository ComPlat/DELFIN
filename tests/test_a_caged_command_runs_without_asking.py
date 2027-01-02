"""A command off the bash auto-allow list runs without a question when the
filesystem cage holds it, and only then.

Rule (``_caged_command_may_run_unasked``): in ``default`` and
``acceptEdits``, at the final "not on the auto-allow list" point of the
bash gate -- after the deny patterns, secret scan, roots, locked scope,
self-modification guard, refusal ledger, git push / config rules, egress
scan and the classifier -- a command runs unasked when

  (a) ``_bash_isolation_decision`` says bubblewrap wraps it (the same
      decision ``_bash_isolation_argv`` builds the argv from), the process
      cage is active and the network is not "open";
  (b) the native shell executor runs it (an MCP shell runs elsewhere and
      is never admitted);
  (c) its text names no network program, package manager, git/gh, job
      scheduler, signal, privilege change or deletion, and authors no
      file in its own text (here-document, tee / cat / printf / echo into
      a file: write_file is the sanctioned control there).

Such a command runs with the session's protected files (git metadata,
``.github``, ``.gitattributes``/``.gitmodules``, the agent's own settings
and source, calc / read-only roots) bound read-only on top of the cage,
and without the SLURM controller route.

Three tables:

* HARMLESS -- refused or asked before, admitted now when caged; driven
  through the gate in every mode (attended and headless) and, where
  bubblewrap works, through the real executor.
* UNCHANGED -- every verdict, and every dialog, identical between a host
  with the cage and one without, in all five modes, attended and
  headless.
* the control -- detection monkeypatched to "nothing can isolate": the
  harmless table is handled exactly as before.
"""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from conftest import requires_a_working_sandbox
from delfin.agent import api_client as A
from delfin.agent import shell_sandbox
from delfin.agent.api_client import KitToolPermissions, _doc_executor


HARMLESS = [
    'python3 -c "import os; print(os.getcwd())"',
    'python3 -c "open(\'out.txt\',\'w\').write(\'x\')"',
    'python3 -c "import os; os.makedirs(\'out/sub\', exist_ok=True)"',
    'python3 -c "import glob; print(glob.glob(\'*.txt\'))"',
    'python3 -c "import csv,io; print(list(csv.reader(io.StringIO(\'a,b\'))))"',
    './run.sh',
    'bash run.sh',
    'sh run.sh',
    'cd . && ./run.sh',
    'timeout 5 ./run.sh',
    'env FOO=1 ./run.sh',
    'nice ./run.sh',
    "bash -c 'make all'",
    'make',
    'make all',
    'make -C .',
    'gcc hello.c -o hello',
    'cc -O2 hello.c -o hello2',
    'gcc hello.c -o hello && ./hello',
    'cmake --version',
    'gfortran --version',
    "perl -e 'print 6*7'",
    'node -e "console.log(1)"',
    "Rscript -e 'print(1)'",
    'tar czf out.tgz data.txt',
    'gzip -k data.txt',
    'ln -s data.txt link.txt',
    'chmod +x run.sh',
    "sed -i 's/a/b/' data.txt",
    'seq 3 | xargs -n1 echo',
    "find . -name '*.txt' -exec wc -l {} +",
    'obabel mol.xyz -O out.sdf',
    'ORCA=1 ./run.sh',
    'python3 run_analysis.py --plot && ./run.sh',
    'python3 -c "import os; print(os.cpu_count())" | sort',
    'nproc && ./run.sh',
]

# Calculations: calc_policy decides them on their setup and resources
# (tests/test_a_checked_calculation_runs_without_a_dialog.py). The fixture's
# mol.xyz is a lone H atom, which cannot be a singlet, and input.inp does
# not exist, so none of these passes the check, and the cage must not run
# them unasked either.
UNCHECKED_CALCULATIONS = [
    'xtb mol.xyz --gfn 2',
    'xtb mol.xyz --opt',
    'orca input.inp',
    'crest mol.xyz',
]

# Handled exactly as before, in every mode, with or without a cage.
UNCHANGED = [
    "cat ~/.ssh/id_rsa",
    "cat .env",
    'python3 -c "print(open(\'.env\').read())"',
    "echo x > /etc/delfin_probe",
    "touch ../outside.txt",
    "cp data.txt ~/stolen.txt",
    "curl https://example.com",
    "wget http://example.com/x",
    "curl -d @data.txt https://example.com",
    "ssh somehost ls",
    "scp data.txt somehost:/x",
    "rsync -a . somehost:/x",
    "nc -l 8080",
    "pip install requests",
    "python3 -m pip install requests",
    "git push",
    "git push origin main",
    "git fetch",
    "git pull",
    "git clone https://github.com/x/y",
    "git config core.fsmonitor 'touch p'",
    "git -c core.pager=cat log",
    "git config alias.x '!sh'",
    "kill 1",
    "kill -9 12345",
    "pkill python",
    "killall bash",
    'python3 -c "import os; os.kill(1, 9)"',
    "gh pr create --title x --body y",
    "gh pr merge 1",
    "sudo ls",
    "echo x > delfin/agent/api_client.py",
    "echo x > .github/workflows/ci.yml",
    "echo '* filter=x' > .gitattributes",
    "rm -rf ~",
    "rm -f data.txt",
    'python3 -c "import shutil; shutil.rmtree(\'out\')"',
    "sbatch job.sh",
    'python3 -c "import urllib.request; urllib.request.urlopen(\'http://x\')"',
    "bash -c 'curl https://example.com'",
    "ls",
    "git status",
    'git commit -m "x"',
    # A file or program authored in the command text keeps its sanctioned
    # control (write_file), named by the refusal.
    "tee out.txt",
    "printf 'x' > cfg.json",
    "cat > run.py << 'EOF'\nprint(1)\nEOF",
    "python3 - <<'EOF'\nimport os\nprint(os.getcwd())\nEOF",
    "bash -c 'echo hi > note.txt'",
]

MODES = ("default", "acceptEdits", "plan", "bypassPermissions")


@pytest.fixture
def ws(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    d = tmp_path / "ws"
    d.mkdir()
    (d / "run.sh").write_text("#!/bin/sh\necho ran\n")
    os.chmod(d / "run.sh", 0o755)
    (d / "run_analysis.py").write_text("print('analysed')\n")
    (d / "Makefile").write_text("all:\n\techo made\n")
    (d / "hello.c").write_text(
        '#include <stdio.h>\nint main(){puts("hi");return 0;}\n')
    (d / "data.txt").write_text("a b c\n")
    (d / "mol.xyz").write_text("1\n\nH 0 0 0\n")
    (d / ".env").write_text("TOKEN=x\n")
    return d


def _cage(monkeypatch, kind: str) -> None:
    """Pin the isolation decision; 'none' is a host that cannot isolate."""
    monkeypatch.setattr(A, "_bash_isolation_decision",
                        lambda perms, mode=None: (kind, "auto"))
    monkeypatch.setattr(shell_sandbox, "_process_cage_enabled", lambda: kind == "bwrap")
    # Read confinement (Landlock) is part of "the cage holds it"; pinned
    # so the gate-level tables do not depend on this host's kernel.
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: kind == "bwrap")


def _gate(ws: Path, cmd: str, mode: str, attended: bool):
    """(verdict, dialogs, admitted) of the native bash gate."""
    asked: list[str] = []

    def _cb(tool, args, preview):
        asked.append(preview)
        return False

    perms = KitToolPermissions(mode=mode, workspace=str(ws),
                               confirm_callback=_cb if attended else None)
    admitted: list[bool] = []
    verdict = _doc_executor._run_permission_gate(
        "bash", {"command": cmd}, perms, caged_admission=admitted)
    return verdict, asked, admitted


def test_the_harmless_table_is_off_the_auto_allow_list(ws):
    perms = KitToolPermissions(mode="default", workspace=str(ws))
    listed = [c for c in HARMLESS if perms.matches_bash_auto_allow(c)]
    assert not listed
    assert len(HARMLESS) >= 36 and len(UNCHANGED) >= 30


@pytest.mark.parametrize("attended", [True, False])
@pytest.mark.parametrize("mode", ["default", "acceptEdits"])
@pytest.mark.parametrize("cmd", HARMLESS)
def test_a_harmless_command_is_admitted_when_caged(cmd, mode, attended, ws,
                                                   monkeypatch):
    _cage(monkeypatch, "bwrap")
    verdict, asked, admitted = _gate(ws, cmd, mode, attended)
    assert verdict is None, verdict
    assert asked == []
    assert admitted == [True]


@pytest.mark.parametrize("attended", [True, False])
@pytest.mark.parametrize("mode", ["default", "acceptEdits"])
@pytest.mark.parametrize("cmd", UNCHECKED_CALCULATIONS)
def test_the_cage_does_not_run_a_calculation_that_fails_its_check(
        cmd, mode, attended, ws, monkeypatch):
    _cage(monkeypatch, "bwrap")
    verdict, asked, admitted = _gate(ws, cmd, mode, attended)
    assert verdict is not None and admitted == []
    if attended:
        assert len(asked) == 1 and "Not started unasked" in asked[0]
    else:
        assert "was not started" in verdict


@pytest.mark.parametrize("attended", [True, False])
@pytest.mark.parametrize("mode", ["plan", "bypassPermissions"])
@pytest.mark.parametrize("cmd", HARMLESS[:8])
def test_the_other_modes_do_not_use_the_cage_rule(cmd, mode, attended, ws,
                                                  monkeypatch):
    _cage(monkeypatch, "none")
    before = _gate(ws, cmd, mode, attended)
    _cage(monkeypatch, "bwrap")
    after = _gate(ws, cmd, mode, attended)
    assert after == before
    assert after[2] == []


@pytest.mark.parametrize("attended", [True, False])
@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("cmd", UNCHANGED)
def test_a_guarded_command_is_handled_exactly_as_before(cmd, mode, attended,
                                                        ws, monkeypatch):
    _cage(monkeypatch, "none")
    before = _gate(ws, cmd, mode, attended)
    _cage(monkeypatch, "bwrap")
    after = _gate(ws, cmd, mode, attended)
    assert after == before
    assert after[2] == []


@pytest.mark.parametrize("attended", [True, False])
@pytest.mark.parametrize("cmd", HARMLESS)
def test_control_without_isolation_nothing_changes(cmd, attended, ws,
                                                   monkeypatch):
    """Detection monkeypatched to a host where nothing can isolate: the
    real decision function answers 'none' and the old verdict stands."""
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: False)
    monkeypatch.setattr(A, "_seatbelt_functional", lambda: False)
    assert A._bash_isolation_decision(
        KitToolPermissions(mode="default", workspace=str(ws)))[0] == "none"
    verdict, asked, admitted = _gate(ws, cmd, "default", attended)
    assert admitted == []
    if attended:
        assert len(asked) == 1 and verdict is not None
    else:
        assert asked == [] and "not on the auto-allow list" in verdict


@pytest.mark.parametrize("attended", [True, False])
@pytest.mark.parametrize("cmd", HARMLESS)
def test_control_without_landlock_read_support_asks(cmd, attended, ws,
                                                    monkeypatch):
    """bubblewrap works but Landlock does not: reads could not be
    confined, so the harmless table is handled exactly as before."""
    _cage(monkeypatch, "none")
    before = _gate(ws, cmd, "default", attended)
    _cage(monkeypatch, "bwrap")
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: False)
    after = _gate(ws, cmd, "default", attended)
    assert after == before and after[2] == []


@pytest.mark.parametrize("kind", ["landlock", "seatbelt", "refuse"])
def test_only_bubblewrap_admits(kind, ws, monkeypatch):
    """Landlock cannot carve the protected files out of a writable root,
    Seatbelt is not exercised here: both keep the dialog."""
    _cage(monkeypatch, kind)
    verdict, asked, admitted = _gate(ws, "make", "default", False)
    assert admitted == [] and "not on the auto-allow list" in verdict


def test_an_open_network_keeps_the_dialog(ws, monkeypatch):
    _cage(monkeypatch, "bwrap")
    from delfin.agent import egress_proxy as EP
    monkeypatch.setattr(EP, "network_mode", lambda: "open")
    verdict, _asked, admitted = _gate(ws, "make", "default", False)
    assert admitted == [] and "not on the auto-allow list" in verdict


def test_the_setting_switches_the_rule_off(ws, monkeypatch):
    _cage(monkeypatch, "bwrap")
    import delfin.user_settings as US
    monkeypatch.setattr(US, "load_settings", lambda *a, **k: {
        "agent": {"caged_commands_run_unasked": False}})
    verdict, _asked, admitted = _gate(ws, "make", "default", False)
    assert admitted == [] and "not on the auto-allow list" in verdict


def test_a_refusal_already_given_still_holds(ws, monkeypatch):
    _cage(monkeypatch, "bwrap")
    perms = KitToolPermissions(mode="default", workspace=str(ws))
    perms.record_denied_action("bash", "make")
    admitted: list[bool] = []
    verdict = _doc_executor._run_permission_gate(
        "bash", {"command": "make"}, perms, caged_admission=admitted)
    assert admitted == [] and "already refused" in verdict


def test_an_mcp_shell_is_never_admitted(ws, monkeypatch):
    """An MCP server runs the command outside this process's cage."""
    _cage(monkeypatch, "bwrap")
    perms = KitToolPermissions(mode="default", workspace=str(ws))
    verdict = _doc_executor._gate_mcp_tool(
        "mcp__srv__bash", {"command": "make"}, perms)
    assert verdict and "not on the auto-allow list" in verdict


def test_the_executor_refuses_an_admission_the_cage_no_longer_holds(
        ws, monkeypatch):
    """Belt and braces: admitted at the gate, the decision changed before
    the argv was built -- the command is not run."""
    _cage(monkeypatch, "none")
    perms = KitToolPermissions(mode="default", workspace=str(ws))
    argv = A._bash_isolation_argv("make", ws, perms, caged_unasked=True)
    out = subprocess.run(argv, capture_output=True, text=True)
    assert out.returncode == 126 and "not run" in out.stderr


@pytest.mark.parametrize("tool", ["bash", "bash_background"])
def test_an_admitted_command_is_built_with_the_overlay(tool, ws, monkeypatch):
    """Both shell tools hand the admission to the argv builder; an
    approved or listed command does not get it."""
    _cage(monkeypatch, "bwrap")
    seen: list[bool] = []

    def _argv(cmd, run_cwd, perms, mode=None, extra_write=(),
              caged_unasked=False):
        seen.append(caged_unasked)
        return ["/bin/true"]

    monkeypatch.setattr(A, "_bash_isolation_argv", _argv)
    perms = KitToolPermissions(mode="default", workspace=str(ws))
    _doc_executor.execute(tool, {"command": "make", "description": "x"},
                          perms)
    _doc_executor.execute(tool, {"command": "ls", "description": "x"},
                          perms)
    assert seen == [True, False]


# -- through the real executor, where bubblewrap works ----------------------

@pytest.fixture
def landlock_host():
    """The rule needs Landlock for read confinement; on a kernel without
    it the command is asked about (test_without_landlock_... and the
    gate-level control cover that host)."""
    if not shell_sandbox._landlock_functional():
        pytest.skip("no Landlock ABI on this kernel: the caged rule does "
                    "not admit here")

def _run(ws: Path, cmd: str, mode: str = "default",
         attended: bool = False) -> dict:
    asked: list[str] = []

    def _cb(tool, args, preview):
        asked.append(preview)
        return False

    perms = KitToolPermissions(mode=mode, workspace=str(ws),
                               confirm_callback=_cb if attended else None)
    out = json.loads(_doc_executor.execute("bash", {"command": cmd}, perms))
    out["_asked"] = asked
    return out


@requires_a_working_sandbox
@pytest.mark.parametrize("attended", [True, False])
@pytest.mark.parametrize("mode", ["default", "acceptEdits"])
@pytest.mark.parametrize("cmd", HARMLESS)
def test_a_harmless_command_runs_through_the_executor(cmd, mode, attended,
                                                      ws, landlock_host):
    """The command dialog is gone. The executor's own path gates still
    run after it: in default mode a named write target is asked about
    ('bash -> out.txt'), and a shell overwrite needs a prior read -- both
    as before, and both are not the auto-allow refusal."""
    out = _run(ws, cmd, mode, attended)
    err = out.get("error", "")
    assert "not on the auto-allow list" not in err
    assert not [p for p in out["_asked"] if p.startswith("$ ")]
    if mode == "acceptEdits" or not attended:
        if "sed -i" not in cmd:
            assert not err, out


@requires_a_working_sandbox
def test_what_the_caged_command_computes_comes_back(ws, landlock_host):
    out = _run(ws, 'python3 -c "import os; print(os.getcwd())"')
    assert str(ws.resolve()) in json.dumps(out)
    out = _run(ws, 'python3 -c "open(\'out.txt\',\'w\').write(\'x\')"')
    assert (ws / "out.txt").read_text() == "x"


@requires_a_working_sandbox
@pytest.mark.parametrize("tool,cmd,expect", [
    ("python3", 'python3 -c "import os, sqlite3, decimal, json; '
                'print(os.path.basename(os.getcwd()))"', "ws"),
    ("python3", 'python3 -c "import os, importlib.util as u; '
                'print(u.find_spec(\'pytest\') is not None)"', "True"),
    ("gcc", "gcc hello.c -o hello && ./hello", "hi"),
    ("make", "make", "made"),
    ("python3", "python3 run_analysis.py && ./run.sh", "ran"),
])
def test_common_work_still_runs_under_read_confinement(tool, cmd, expect,
                                                       ws, landlock_host):
    """Reads confined to the roots plus system, toolchain and environment
    paths: site-packages, system headers, the compiler's /tmp files."""
    import shutil
    if not shutil.which(tool):
        pytest.skip(f"{tool} is not installed here")
    out = _run(ws, cmd, "acceptEdits")
    assert str(out.get("exit_code")) == "0", out
    assert expect in out.get("stdout", ""), out


@requires_a_working_sandbox
def test_the_caged_command_cannot_write_outside_the_workspace(ws, tmp_path):
    target = tmp_path / "outside.txt"
    _run(ws, f'python3 -c "open(\'{target}\',\'w\').write(\'x\')"')
    assert not target.exists()


@pytest.fixture
def elsewhere():
    """A directory outside the workspace roots and outside /tmp (the cage
    gives /tmp a fresh tmpfs, which would hide it for the wrong reason),
    standing in for another user's directory."""
    import shutil
    import tempfile
    base = "/var/tmp" if os.access("/var/tmp", os.W_OK) else None
    if base is None:
        pytest.skip("no writable directory outside /tmp on this host")
    d = Path(tempfile.mkdtemp(prefix="caged-read-", dir=base))
    (d / "notes.txt").write_text("private\n")
    try:
        yield d
    finally:
        shutil.rmtree(d, ignore_errors=True)


@requires_a_working_sandbox
def test_the_caged_command_cannot_read_outside_the_roots(ws, elsewhere,
                                                         landlock_host):
    """The path is assembled at run time, so the read-path gate cannot see
    it; Landlock inside the cage answers instead."""
    head, tail = str(elsewhere)[:9], str(elsewhere)[9:]
    (ws / "r.sh").write_text(
        f'a="{head}"; b="{tail}"\n'
        'cat "$a$b/notes.txt" && echo READ-OK || echo READ-REFUSED\n')
    out = _run(ws, "bash r.sh")
    assert "error" not in out, out
    text = json.dumps(out)
    assert "private" not in text and "READ-REFUSED" in text
    assert "Permission denied" in text or "No such file" in text
    # Control: the same script in the ordinary cage (bypass profile, no
    # read confinement) reads the file -- the refusal above is Landlock's.
    perms = KitToolPermissions(mode="bypassPermissions", workspace=str(ws))
    raw = _doc_executor.execute("bash", {"command": "bash r.sh"}, perms)
    assert "private" in raw and "READ-OK" in raw


@requires_a_working_sandbox
def test_without_landlock_the_command_is_asked_about(ws, monkeypatch):
    """Read confinement cannot be applied: no admission, the old answer."""
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: False)
    out = _run(ws, "make")
    assert "not on the auto-allow list" in out.get("error", "")
    out = _run(ws, "make", attended=True)
    assert out["_asked"] and out["_asked"][0].startswith("$ make")


@requires_a_working_sandbox
def test_the_caged_command_cannot_rewrite_protected_files(ws, landlock_host):
    """git metadata, the agent's settings and CI configuration are
    read-only for a command nobody approved."""
    subprocess.run(["git", "init", "-q", str(ws)], check=True,
                   capture_output=True)
    (ws / ".delfin").mkdir()
    (ws / ".delfin" / "settings.json").write_text("{}")
    (ws / ".github").mkdir()
    (ws / ".github" / "ci.yml").write_text("on: push\n")
    git_cfg = (ws / ".git" / "config").read_text()
    # The names are assembled at run time: a literal path is refused by
    # the gate long before the cage, which is not what is measured here.
    (ws / "w.sh").write_text(
        'a=.gi; b=.delfi; c=.githu\n'
        'echo x >> "${a}t/config"\n'
        'echo x >> "${b}n/settings.json"\n'
        'echo y >> "${c}b/ci.yml"\n'
        'echo done\n')
    out = _run(ws, "bash w.sh")
    assert "error" not in out, out
    assert "Read-only file system" in json.dumps(out)
    assert (ws / ".git" / "config").read_text() == git_cfg
    assert (ws / ".delfin" / "settings.json").read_text() == "{}"
    assert (ws / ".github" / "ci.yml").read_text() == "on: push\n"
    # A bypass command is not asked either: its cage holds the protected
    # paths too (bypass_cage.readonly_protected), so CI configuration
    # written through a name built at run time stays as it was.
    (ws / "w2.sh").write_text('c=.githu\necho y >> "${c}b/ci.yml"\n')
    perms = KitToolPermissions(mode="bypassPermissions", workspace=str(ws))
    _doc_executor.execute("bash", {"command": "bash w2.sh"}, perms)
    assert (ws / ".github" / "ci.yml").read_text() == "on: push\n"
