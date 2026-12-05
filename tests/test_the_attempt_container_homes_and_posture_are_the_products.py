"""The attempt container: the agent finds its credential and may act.

Four defects measured on the base (a fake container runtime that records every
argv the harness builds and runs the task's ``tests/`` locally, so the score
in the rows file is the task's own):

1. ``-e HOME`` forwarded the HOST's home into the container while the
   credential and the settings were mounted under ``/root``. The agent looked
   for its credential in the host's home and never found the mount.
2. The settings file said ``bash_isolation: "off"``, which
   ``user_settings._apply_security_updates`` rewrites to ``"auto"``, while the
   agent ran ``--permission-mode bypassPermissions``; with no isolation layer
   inside a container every command of a bypass run is refused
   (``api_client._REFUSAL_BYPASS``), ``ls`` included. The experiment file said
   ``"none"`` while the code wrote ``"off"``.
3. The attempt home defaulted to one FIXED path under the temp root, which
   another user can pre-create -- with the credential read back from it.
4. The task instruction was a bare positional argument, so text starting with
   ``-`` was parsed as an option of ``delfin-agent run``.

Every assertion is checked through the PRODUCT entry point
(``cli.main(["bench", "public-terminal", "run", ...])``); the shim is the
instrument and records what the harness issued.

Rule 5 -- the input that makes each assertion fail:
* HOME forwarded by name            -> the ``-e HOME`` / host-value assertion
* credential mounted elsewhere      -> the mount-point assertion
* ``bash_isolation`` "off" written  -> the settings assertion
* ``bypassPermissions`` used        -> the mode assertion
* no ``permissions.allow``          -> the off-list command assertion
* instruction without ``--``        -> the ``--`` assertion
* a shared predictable home         -> the 0700 / two-runs-differ assertion
* a symlinked or world-readable home-> the refusal assertions
"""

from __future__ import annotations

import json
import os
import stat
import sys
from pathlib import Path

import pytest

from delfin.agent.bench_public import cli_public_terminal as cli_pt

SHIM = r'''
import json, os, sys

argv = sys.argv[1:]
with open(os.environ["SHIM_LOG"], "a", encoding="utf-8") as fh:
    fh.write(json.dumps(argv) + "\n")

if os.environ.get("SHIM_FAIL"):
    sys.exit(125)

# <runtime> run ... [options] <image> <command...>
image = next(i for i, t in enumerate(argv)
             if t.startswith(os.environ["SHIM_IMAGE"]))
opts, command = argv[:image], argv[image + 1:]

# The environment the container WOULD have had: this is what decides where
# the agent looks for its credential.
env = {}
i = 0
while i < len(opts):
    if opts[i] == "-e":
        name, sep, value = opts[i + 1].partition("=")
        env[name] = value if sep else "<forwarded from host>"
        i += 2
        continue
    i += 1
with open(os.environ["SHIM_ENV"], "a", encoding="utf-8") as fh:
    fh.write(json.dumps({"env": env, "command": command}) + "\n")

# A fake wheel cannot really pip-install; the agent run "succeeds" so that
# accept runs the task's own tests.
sys.exit(0)
'''


def _write_task(root: Path, name: str, *, instruction: str,
                passes: bool) -> Path:
    task = root / name
    (task / "tests").mkdir(parents=True)
    (task / "instruction.md").write_text(instruction, encoding="utf-8")
    (task / "environment.json").write_text(
        json.dumps({"image": "python:3.11"}), encoding="utf-8")
    body = ("def test_ok():\n    assert True\n" if passes
            else "def test_no():\n    assert False\n")
    (task / "tests" / "test_task.py").write_text(body, encoding="utf-8")
    return task


@pytest.fixture
def rig(tmp_path, monkeypatch):
    """A fake ``docker`` on PATH and an attempt home the harness owns."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    shim = bindir / "docker"
    shim.write_text(f"#!{sys.executable}\n{SHIM}")
    shim.chmod(0o755)

    monkeypatch.setenv("PATH",
                       f"{bindir}{os.pathsep}{os.environ.get('PATH', '')}")
    monkeypatch.setenv("SHIM_LOG", str(tmp_path / "calls.jsonl"))
    monkeypatch.setenv("SHIM_ENV", str(tmp_path / "env.jsonl"))
    monkeypatch.setenv("SHIM_IMAGE", "python:3.11")

    root = tmp_path / "tasks"
    root.mkdir()
    _write_task(root, "alpha", instruction="# Do it\n", passes=True)

    wheel = tmp_path / "wheel" / "delfin_agent.whl"
    wheel.parent.mkdir()
    wheel.write_bytes(b"not a real wheel")
    monkeypatch.setenv("DELFIN_AGENT_WHEEL", str(wheel))

    home = tmp_path / "attempt-home"
    (home / ".delfin").mkdir(parents=True)
    (home / ".delfin" / "credentials.json").write_text(
        json.dumps({"token": "placeholder"}), encoding="utf-8")
    home.chmod(0o700)
    monkeypatch.setenv("DELFIN_ATTEMPT_HOME", str(home))
    # Distinctive: the assertion is that the host's HOME does NOT cross in.
    monkeypatch.setenv("HOME", "/host-only-home")

    return {"root": root, "log": tmp_path / "calls.jsonl",
            "envlog": tmp_path / "env.jsonl", "home": home, "tmp": tmp_path}


def _agent_launch(envlog: Path) -> dict:
    """The recorded env and command of the ONE agent run."""
    if not envlog.exists():
        pytest.fail("the harness issued no recorded command")
    rows = [json.loads(l) for l in envlog.read_text().splitlines() if l.strip()]
    agents = [r for r in rows
              if any("delfin-agent" in str(t) for t in r["command"])]
    assert len(agents) == 1, f"expected one agent run, got {rows}"
    return agents[0]


def _run(rig, *extra: str) -> int:
    from delfin.agent import cli
    out = rig["tmp"] / "rows.json"
    return cli.main(["bench", "public-terminal", "run",
                     "--root", str(rig["root"]), "--out", str(out), *extra])


def test_home_is_set_not_forwarded_so_the_agent_finds_its_credential(rig):
    """Defect 1: ``-e HOME`` handed the container the HOST's home."""
    assert _run(rig) == 0
    home = _agent_launch(rig["envlog"])["env"]["HOME"]
    assert home != "<forwarded from host>", (
        "HOME was forwarded from the host, so the agent never looks in the "
        "directory the credential is mounted into")
    assert home != "/host-only-home", "the host's HOME crossed into the attempt"
    assert home == "/root", home

    # Where the product's own credential store lives under that HOME
    # (``credentials``: "~/.delfin/credentials.json, 0600") ...
    looked_for = str(Path(home) / ".delfin" / "credentials.json")
    assert looked_for == "/root/.delfin/credentials.json", looked_for

    # ... is exactly where prepare mounted it, and the settings likewise.
    argvs = [" ".join(json.loads(l))
             for l in rig["log"].read_text().splitlines() if l.strip()]
    assert any("/root/.delfin/credentials.json:ro" in a for a in argvs), argvs
    assert any("/root/.delfin_settings.json:ro" in a for a in argvs), argvs


def test_the_attempt_runs_in_a_posture_the_product_keeps(rig):
    """Defect 2: "off" + bypassPermissions refused every command."""
    assert _run(rig) == 0
    command = _agent_launch(rig["envlog"])["command"]
    flat = " ".join(command)

    # Not a bypass the gate refuses: with no layer inside the container,
    # bypassPermissions yields _REFUSAL_BYPASS for every command, ls included.
    assert "bypassPermissions" not in flat, command
    assert "acceptEdits" in flat, command

    settings = json.loads(
        (rig["home"] / "attempt" / "home" / "settings.json").read_text())
    # The value the product KEEPS (so the file cannot lie about the posture)...
    assert settings["agent"]["bash_isolation"] == "auto", settings
    # ...and the grant that answers the bash gate where no layer can.
    assert "bash" in settings["permissions"]["allow"], settings

    import delfin.user_settings as US
    kept = US._apply_security_updates(
        dict(settings, security_updates_applied=[]))
    assert kept["agent"]["bash_isolation"] == "auto", (
        "the value written is one the product rewrites, so the file would "
        "disagree with the posture the attempt really ran in")


def test_a_plain_ls_and_an_off_list_command_run_inside_the_attempt(
        rig, monkeypatch):
    """Defect 2's consequence: the posture the harness writes is ADMITTED.

    Host model: inside the attempt container there is no cage DELFIN can
    build (no bubblewrap, Landlock, Seatbelt or nested runtime) and
    ``delfin-agent run --unattended`` gives nobody to ask. The settings are
    read by the PRODUCT's own loader from the path it is mounted at, and
    ``_bash_isolation_argv`` -- the function whose ``_REFUSAL_BYPASS`` is
    the defect -- is called for real: only the host's own capability probes
    are stubbed, because whether this host's seccomp filter lets Landlock
    start is not what the attempt's posture decides.
    """
    from delfin.agent import api_client as A, permission_rules as PR

    assert _run(rig) == 0
    settings = json.loads(
        (rig["home"] / "attempt" / "home" / "settings.json").read_text())
    # The mount is $HOME/.delfin_settings.json with HOME=/root; on the host
    # that is the same file under the attempt home.
    container_home = rig["home"] / "attempt" / "home"
    (container_home / ".delfin_settings.json").write_text(
        json.dumps(settings), encoding="utf-8")

    # The in-container host: nothing DELFIN can cage a command with.
    monkeypatch.setattr(A.shutil, "which", lambda name, *a, **k: None)
    monkeypatch.setattr(A, "_bwrap_functional", lambda: False)
    monkeypatch.setattr(A, "_landlock_functional", lambda: False)
    monkeypatch.setattr(A, "_seatbelt_functional", lambda: False)
    monkeypatch.setattr(A, "_process_cage_enabled", lambda: False)
    monkeypatch.setenv("HOME", str(container_home))

    # The rules really come out of the file the attempt mounted. A bare
    # ``bash`` is the product's TOOL rule ("every call of that tool"), which
    # is the grant a disposable container can carry: the container bounds what
    # any command reaches, so no command text has to be read to bound it.
    monkeypatch.setattr(PR, "_CACHE", {})
    rules = PR.load(container_home)
    assert any(r.kind == "tool" and r.value == "bash"
               for r in rules.allow), rules.allow

    workspace = rig["home"] / "attempt" / "work"
    workspace.mkdir(parents=True, exist_ok=True)
    perms = A.KitToolPermissions(workspace=workspace, mode="acceptEdits")
    perms.confirm_callback = None               # nobody can be asked

    for command in ("ls", "make -v"):
        argv = A._bash_isolation_argv(command, workspace, perms)
        assert not any("refused:" in str(t) for t in argv), (
            f"{command!r} was refused in the attempt: {argv}")

    # The same call under the BASE posture -- a bypass, which this product
    # refuses outright where no layer holds the command. Without this the
    # assertion above could pass because nothing is ever refused.
    bypass = A.KitToolPermissions(workspace=workspace,
                                  mode="bypassPermissions")
    bypass.confirm_callback = None
    argv = A._bash_isolation_argv("ls", workspace, bypass)
    assert any("refused:" in str(t) for t in argv), (
        "a bypass run must be refused where no layer holds the command, and "
        f"this one was not: {argv}")


def test_the_mounted_grant_is_what_admits_an_off_list_command(
        rig, monkeypatch):
    """Defect 2's mechanism: the settings file's grant has a CONSUMER.

    ``test_a_plain_ls_and_an_off_list_command_run_inside_the_attempt`` shows
    the posture is admitted; this shows WHY -- the bash gate's own allow-rule
    question (``api_client._rule_answers(perms, "bash", "bash")``, the call
    the gate makes before it would refuse a head-less command) answers with
    the rule when the file carries the grant, and with nothing when the grant
    is deleted. A permission file whose ``allow`` nothing reads would pass the
    first test and fail this one.

    Measured 2026-12-05 on this tree, one fresh process per case:
    ``with grant -> bash`` / ``without grant -> None``.
    """
    from delfin.agent import api_client as A, permission_rules as PR

    assert _run(rig) == 0
    container_home = rig["home"] / "attempt" / "home"
    settings = json.loads((container_home / "settings.json").read_text())
    mounted = container_home / ".delfin_settings.json"
    mounted.write_text(json.dumps(settings), encoding="utf-8")
    # The product reads the user's rules from $HOME/.delfin_settings.json. In
    # the container HOME is /root and the file is mounted there; on this host
    # the same file under the attempt home is that path.
    monkeypatch.setenv("HOME", str(container_home))

    workspace = rig["home"] / "attempt" / "work"
    workspace.mkdir(parents=True, exist_ok=True)

    def gate_answer(cmd: str):
        """What the bash gate's allow-rule question answers for ``cmd``.

        This is the product's real consumer (api_client._rule_answers, called
        by the bash gate at its ``_rule_answers(perms, "bash", "bash")``
        branch), not a re-implementation of it: the call under decision is
        published where the gate publishes it and the same function decides.
        """
        PR._CACHE = {}
        A._RULE_CALL.set({"name": "bash", "args": {"command": cmd},
                          "asked": None})
        perms = A.KitToolPermissions(workspace=workspace, mode="acceptEdits")
        try:
            return A._rule_answers(perms, "bash", "bash")
        finally:
            A._RULE_CALL.set(None)

    answer = gate_answer("make -v")
    assert answer == "bash", (
        "the bash gate does not admit an off-list command the settings file "
        f"grants: _rule_answers answered {answer!r} for permissions.allow "
        f"{settings.get('permissions')}")

    # The control: with the grant deleted the same call is answered by no
    # rule at all. Without this the assertion above would pass on a gate that
    # grants every command regardless of the file.
    settings["permissions"] = {"allow": []}
    mounted.write_text(json.dumps(settings), encoding="utf-8")
    assert gate_answer("make -v") is None, (
        "a command was granted with an empty allow list: the assertion above "
        "measured nothing about the settings file")


def test_the_instruction_is_passed_after_a_double_dash(rig):
    """Defect 4: text starting with ``-`` was read as a run option."""
    assert _run(rig) == 0
    command = _agent_launch(rig["envlog"])["command"]
    assert "--" in command, command
    idx = command.index("--")
    assert command[idx + 1] == "# Do it\n", command


def test_a_dash_leading_instruction_reaches_the_agent_intact(rig):
    """The same, with an instruction the parser would read as an option."""
    rig["root"].joinpath("alpha", "instruction.md").write_text(
        "-leading-dash instruction text\n", encoding="utf-8")
    assert _run(rig) == 0
    command = _agent_launch(rig["envlog"])["command"]
    after = command[command.index("--") + 1:]
    assert after == ["-leading-dash instruction text\n"], command

    # And the product's own parser keeps it as the prompt, not an option.
    from delfin.agent import cli as agent_cli
    parser = agent_cli.build_parser() if hasattr(agent_cli, "build_parser") else None
    assert parser is not None, "the CLI parser entry point moved"
    parsed = parser.parse_args(["run", "--unattended", "--json", "--"] + after)
    assert parsed.prompt == ["-leading-dash instruction text\n"], parsed.prompt


def test_the_attempt_home_is_private_and_new_each_run(monkeypatch, tmp_path):
    """Defect 3: ONE predictable shared path under the temp root."""
    monkeypatch.delenv("DELFIN_ATTEMPT_HOME", raising=False)
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    first, second = cli_pt._attempt_home(), cli_pt._attempt_home()
    assert first != second, "two runs shared one predictable attempt home"
    assert first.is_dir() and second.is_dir()
    assert stat.S_IMODE(first.stat().st_mode) == 0o700, \
        oct(stat.S_IMODE(first.stat().st_mode))
    # Not the old fixed name, so nothing can be planted at a known path.
    assert first.name.startswith("delfin-bench-public-terminal-"), first.name
    assert first.name != "delfin-bench-public-terminal"


def test_a_planted_symlink_attempt_home_is_refused(monkeypatch, tmp_path):
    """Another user's pre-created link must not choose the directory."""
    target = tmp_path / "elsewhere"
    target.mkdir()
    link = tmp_path / "planted"
    link.symlink_to(target, target_is_directory=True)
    monkeypatch.setenv("DELFIN_ATTEMPT_HOME", str(link))
    with pytest.raises(cli_pt.AttemptHomeRefused) as exc:
        cli_pt._attempt_home()
    assert "symlink" in str(exc.value)


def test_a_symlinked_ancestor_is_refused_too(monkeypatch, tmp_path):
    """The link can be one component ABOVE the named directory.

    ``home.is_symlink()`` on the last component alone accepts this: the
    directory is real, the link that chooses where it lives is not, and the
    credential is written into whatever that link names.
    """
    target = tmp_path / "elsewhere"
    target.mkdir()
    target.chmod(0o700)
    link = tmp_path / "planted"
    link.symlink_to(target, target_is_directory=True)
    home = link / "attempt-home"
    home.mkdir()
    home.chmod(0o700)
    monkeypatch.setenv("DELFIN_ATTEMPT_HOME", str(home))
    with pytest.raises(cli_pt.AttemptHomeRefused) as exc:
        cli_pt._attempt_home()
    assert "symlink" in str(exc.value)


def test_a_shared_attempt_home_is_refused(monkeypatch, tmp_path):
    shared = tmp_path / "shared"
    shared.mkdir()
    shared.chmod(0o755)
    monkeypatch.setenv("DELFIN_ATTEMPT_HOME", str(shared))
    with pytest.raises(cli_pt.AttemptHomeRefused) as exc:
        cli_pt._attempt_home()
    assert "group or others" in str(exc.value)


def test_a_refused_attempt_home_does_not_run_anything(monkeypatch, tmp_path):
    """The refusal reaches a person as exit 2 and a reason on stderr.

    ``raise SystemExit(<message>)`` set the exit STATUS to the message text
    (status 1, reason on no channel), so a caller could not tell this refusal
    from a crash and a script could not read the reason.
    """
    from delfin.agent import cli

    root = tmp_path / "tasks"
    task = root / "alpha"
    (task / "tests").mkdir(parents=True)
    (task / "instruction.md").write_text("# Do it\n", encoding="utf-8")
    (task / "environment.json").write_text(
        json.dumps({"image": "python:3.11"}), encoding="utf-8")
    (task / "tests" / "test_task.py").write_text(
        "def test_ok():\n    assert True\n", encoding="utf-8")

    shared = tmp_path / "shared"
    shared.mkdir()
    shared.chmod(0o755)
    monkeypatch.setenv("DELFIN_ATTEMPT_HOME", str(shared))

    return_code = cli.main(["bench", "public-terminal", "run",
                            "--root", str(root),
                            "--out", str(tmp_path / "rows.json")])
    assert return_code == 2, (
        "a refused attempt home must read as 'I did not run' (2), not as a "
        f"crash or a pass: got {return_code!r}")
    assert not (tmp_path / "rows.json").exists(), (
        "a refused run wrote rows")


def test_a_private_attempt_home_is_accepted(monkeypatch, tmp_path):
    """The control: the documented shape is used, not refused."""
    private = tmp_path / "private"
    private.mkdir()
    private.chmod(0o700)
    monkeypatch.setenv("DELFIN_ATTEMPT_HOME", str(private))
    assert cli_pt._attempt_home() == private
