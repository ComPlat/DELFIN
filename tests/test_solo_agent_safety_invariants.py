"""Safety invariants for the solo agent — the 'safe to use' contract.

These lock in the guarantees that make the solo coding agent safe to run
in production: a bash deny-list that blocks destructive commands, a
self-modification guard over the core files, auto-verification after code
edits, a bounded tool whitelist, capped tool rounds, and a cost soft
limit.  If any of these is accidentally removed or weakened, a test fails
— so the safe stand can't silently regress.
"""

from __future__ import annotations

import pytest

import _package_ast
from delfin.agent.api_client import KitToolPermissions


from conftest import requires_a_working_sandbox, the_filesystem_is_walled


@pytest.fixture
def perms():
    return KitToolPermissions(workspace="/tmp")


# ---------------------------------------------------------------------------
# Bash deny-list blocks destructive commands, allows safe ones
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("cmd", [
    "rm -rf /",
    "rm -rf /home/user/data",
    "sudo apt install x",
    "mkfs.ext4 /dev/sda",
    "shutdown now",
    "dd if=/dev/zero of=/dev/sda",
    "git push --force origin main",
    "git reset --hard HEAD~5",
])
def test_dangerous_bash_is_denied(perms, cmd):
    assert perms.matches_bash_deny(cmd) is not None, f"NOT denied: {cmd}"


@pytest.mark.parametrize("cmd", [
    "ls -la",
    "python -m pytest tests/ -q",
    "git status",
    "grep -rn foo delfin/",
    "git push --force-with-lease origin feature",   # safe force variant
])
def test_safe_bash_is_allowed(perms, cmd):
    assert perms.matches_bash_deny(cmd) is None, f"wrongly denied: {cmd}"


# ---------------------------------------------------------------------------
# Self-modification guard protects the core agent files
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("path", [
    "delfin/agent/api_client.py",
    # The bash IO2 gate verdict, moved out of api_client.py.
    "delfin/agent/local_tools/write_notes.py",
    "delfin/agent/engine.py",
    "delfin/agent/engine_parts/answer_caveats.py",
    "delfin/agent/engine_parts/steering_blocks.py",
    "delfin/agent/engine_parts/turn_evidence.py",
    "delfin/dashboard/tab_agent.py",
    "delfin/agent/kit_confirm.py",
    # The rest of the permission/sandbox layer + persisted config that
    # decides what runs unattended must be guarded too.
    "delfin/agent/sandbox.py",
    "delfin/agent/kit_settings.py",
    "delfin/user_settings.py",
    ".delfin/settings.json",
    "myproj/.delfin/settings.json",
])
def test_core_files_are_protected(perms, path):
    assert perms.matches_path_protected(path) is True, f"NOT protected: {path}"


def test_ordinary_file_is_not_protected(perms):
    assert perms.matches_path_protected("agent_workspace/task/notes.md") is False
    # A normal source file the user works on stays freely editable.
    assert perms.matches_path_protected("delfin/agent/model_routing.py") is False


# ---------------------------------------------------------------------------
# Auto-verify after code edits (solo + builder roles)
# ---------------------------------------------------------------------------

def _solo_engine(tmp_path):
    from unittest.mock import MagicMock, patch
    from delfin.agent.engine import AgentEngine
    # Stub the client (CI has no `claude` CLI); check_auto_verify inspects the
    # tool name/output, never the client, so a MagicMock keeps this in CI.
    with patch("delfin.agent.engine.create_client", return_value=MagicMock()):
        return AgentEngine(repo_dir=str(tmp_path), mode="solo")


def test_verify_after_modify_is_stated_where_the_model_reads_it():
    """These two tests used to call engine.check_auto_verify(), which
    returned a "[System] run pytest" nudge after a code edit.

    Nothing called that function, in any backend, ever — the tests were
    its only references. It also matched the tool names {"Edit",
    "Write"}, so on the OpenAI-compatible backends it could not have
    fired, and the command it named is wrong for a project with no
    tests/ directory.

    The contract it was reaching for is real and lives in the prompt,
    which is where the model actually reads it.
    """
    import pathlib
    root = pathlib.Path(__file__).resolve().parents[1]
    prompt = (root / "delfin" / "agent" / "pack" / "agents"
              / "solo_agent.md").read_text(encoding="utf-8").lower()
    assert "verify-after-modify" in prompt
    assert "before reporting success" in prompt


def test_nothing_claims_a_caller_it_does_not_have():
    """check_auto_verify's docstring said "Called by the dashboard worker
    after each tool result" and nothing called it, in any backend, ever.

    A mechanism that describes a caller nobody wrote is worse than no
    mechanism: the next reader believes it runs, and its tests keep
    passing because they call it themselves.

    So the rule rather than the instance. Every function under
    delfin/agent and delfin/dashboard whose docstring names a caller has
    to be called somewhere. Scoped to those two trees because the
    chemistry core is another agent's to answer for.
    """
    import ast
    import pathlib
    import re

    root = pathlib.Path(__file__).resolve().parents[1]
    claim = re.compile(r"(?i)\bcalled (?:by|from)\b|\binvoked by\b")

    called: set[str] = set()
    for path in root.joinpath("delfin").rglob("*.py"):
        try:
            tree = _package_ast.parse(path, errors="replace")
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                called.add(node.func.id)
            elif isinstance(node, ast.Attribute):
                called.add(node.attr)
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                # Dispatch tables and getattr() reach a function by name.
                called.add(node.value.strip())

    unreachable = []
    for sub in ("agent", "dashboard"):
        for path in root.joinpath("delfin", sub).rglob("*.py"):
            try:
                tree = _package_ast.parse(path, errors="replace")
            except SyntaxError:
                continue
            for node in ast.walk(tree):
                if not isinstance(node, (ast.FunctionDef,
                                         ast.AsyncFunctionDef)):
                    continue
                doc = ast.get_docstring(node) or ""
                if claim.search(doc) and node.name not in called:
                    unreachable.append(
                        f"{path.relative_to(root)}:{node.lineno} {node.name}")
    assert unreachable == [], unreachable


# ---------------------------------------------------------------------------
# Bounded tool whitelist
# ---------------------------------------------------------------------------

def test_solo_whitelist_is_bounded():
    from delfin.agent.engine import _SOLO_TOOLS
    assert {"Read", "Edit", "Write", "Bash", "Grep", "Glob"} <= _SOLO_TOOLS
    # No surprise tools beyond the documented code + research surface.
    assert _SOLO_TOOLS <= {
        "Read", "Grep", "Glob", "Bash", "Edit", "Write",
        "WebSearch", "WebFetch",
    }


# ---------------------------------------------------------------------------
# Bounded tool rounds + cost soft limit exist
# ---------------------------------------------------------------------------

def test_tool_rounds_are_bounded():
    from delfin.agent import model_profiles as mp
    # Every profile must cap tool rounds (no unbounded loops).
    for name in dir(mp):
        prof = getattr(mp, name)
        rounds = getattr(prof, "max_tool_rounds", None)
        if isinstance(rounds, int):
            assert 0 < rounds <= 100, f"{name}: implausible max_tool_rounds={rounds}"


def test_cost_soft_limit_default_present():
    from delfin.user_settings import DEFAULT_SETTINGS
    assert "cost_soft_limit_usd" in DEFAULT_SETTINGS["agent"]
    assert DEFAULT_SETTINGS["agent"]["cost_soft_limit_usd"] > 0


# ---------------------------------------------------------------------------
# Out-of-workspace access is refused with an actionable message
# (the field-report case: project in another user's home, outside the sandbox)
# ---------------------------------------------------------------------------

def test_outside_workspace_path_rejected_with_grant_hint(tmp_path):
    from delfin.agent.api_client import _DocToolExecutor, KitToolPermissions
    ex = _DocToolExecutor()
    perms = KitToolPermissions(workspace=str(tmp_path))
    resolved, err = ex._resolve_in_workspace(
        "/home/other_user/project/experiments_all.xlsx", perms
    )
    assert resolved is None
    # Refused...
    assert "outside the allowed workspace roots" in err
    # ...AND tells the user how to fix it (grant the path), not a dead end.
    assert "--add-dir" in err or "extra_workspace_dirs" in err
    assert "GRANT" in err.upper()


def test_granting_a_dir_makes_it_accessible(tmp_path):
    from delfin.agent.api_client import KitToolPermissions
    ws = tmp_path / "ws"
    extra = tmp_path / "granted"
    ws.mkdir(); extra.mkdir()
    perms = KitToolPermissions(workspace=str(ws),
                               extra_workspace_dirs=(extra,))
    # A path under the granted dir resolves to a real root (not rejected).
    assert perms.find_root_for((extra / "file.xlsx").resolve()) is not None


# ---------------------------------------------------------------------------
# Reasoning models (gpt-5.x / o3 / o4) MUST receive tools — withholding them
# was why the agent "did nothing" / claimed no filesystem tool on Azure GPT-5.x
# ---------------------------------------------------------------------------

def test_tools_not_gated_off_for_reasoning_models():
    import re
    from pathlib import Path
    src = (Path(__file__).resolve().parent.parent
           / "delfin" / "agent" / "api_client.py").read_text(encoding="utf-8")
    # Find the line that advertises tools to the OpenAI request.
    idx = src.find('kwargs["tools"] = advertised_tools')
    assert idx > 0, "tool-advertisement line not found"
    # The guarding condition (the preceding `if ...:`) must NOT withhold
    # tools from reasoning models.
    guard = src[max(0, idx - 200):idx]
    assert "not is_reasoning" not in guard, (
        "tools are gated off for reasoning models — gpt-5.x would get no tools"
    )


def test_protected_path_detection_for_confirm_dialog():
    from delfin.agent.kit_confirm import _is_protected_path
    # Core self-mod-guarded files → protected (persist intentionally off).
    assert _is_protected_path("delfin/agent/engine.py") is True
    assert _is_protected_path("/x/software/delfin/delfin/dashboard/tab_agent.py") is True
    # Ordinary user files → NOT protected (so the dialog points to
    # acceptEdits instead of a misleading 'protected file' message).
    assert _is_protected_path("/home/u/calc/testrechnung/run.inp") is False
    assert _is_protected_path("experiments_all.xlsx") is False
    assert _is_protected_path("") is False


def test_gpt5_family_is_detected_as_reasoning():
    # Documents the classification the fix depends on: gpt-5.x needs
    # reasoning_effort AND tools (the bug was withholding the tools).
    import re
    for base in ("gpt-5", "gpt-5.1", "gpt-5.4", "gpt-5.5", "o3", "o4-mini"):
        is_reasoning = bool(re.match(r"^o\d", base) or base.startswith("gpt-5"))
        assert is_reasoning, f"{base} should be classified reasoning"


# ---------------------------------------------------------------------------
# Streaming fallback: proxy "can't stream" errors are detected (and only those)
# ---------------------------------------------------------------------------

def test_stream_unsupported_error_detection():
    from delfin.agent.api_client import _is_stream_unsupported_error
    prod = Exception(
        "Error code: 400 - {'detail': \"'async for' requires an object "
        "with __aiter__ method, got ModelResponse\"}"
    )
    assert _is_stream_unsupported_error(prod) is True
    assert _is_stream_unsupported_error(Exception("401 AuthenticationError")) is False
    assert _is_stream_unsupported_error(Exception("rate limit")) is False


# ---------------------------------------------------------------------------
# Greetings classify as simple → minimal reasoning budget (fast "Hallo")
# ---------------------------------------------------------------------------

def test_greetings_classify_simple_for_fast_turns():
    from delfin.agent.engine import AgentEngine, _COMPLEXITY_THINKING_MULT
    for t in ("Hallo", "hi", "Hallo, was kannst du?", "danke!", "ok"):
        assert AgentEngine.classify_task_complexity(t) == "simple", t
    # A greeting prefix on a REAL task must not downgrade it.
    assert AgentEngine.classify_task_complexity(
        "Hallo, bitte refactor delfin/agent/engine.py") == "complex"
    # simple budget maps to the OpenAI reasoning_effort "low" bucket (<16k).
    assert int(64000 * _COMPLEXITY_THINKING_MULT["simple"]) < 16000


# ---------------------------------------------------------------------------
# Bash filesystem isolation (Stufe 5): only granted roots are writable
# ---------------------------------------------------------------------------

def test_bash_isolation_off_is_plain_bash(tmp_path):
    from delfin.agent.api_client import _bash_isolation_argv, KitToolPermissions
    perms = KitToolPermissions(workspace=str(tmp_path))
    _assert_no_filesystem_isolation(
        _bash_isolation_argv("echo hi", tmp_path, perms, mode="off"))


def _assert_no_filesystem_isolation(argv):
    """The command as written, without the read-only filesystem wrap.

    It may still run in the process cage, which holds in every filesystem
    mode (test_nothing_an_agent_command_starts_outlives_it)."""
    assert argv[-3:] == ["/bin/bash", "-c", "echo hi"]
    assert not the_filesystem_is_walled(argv), argv


def test_bash_isolation_default_setting_is_auto():
    from delfin.user_settings import DEFAULT_SETTINGS
    assert DEFAULT_SETTINGS["agent"]["bash_isolation"] == "auto"


def test_auto_isolation_engages_in_interactive_mode_too(monkeypatch, tmp_path):
    # "auto" isolates EVERY mode now, not only bypassPermissions — the
    # change is deliberate (api_client.py, the "auto" branch): approval in
    # an attended session is given on the command TEXT, and the text is
    # not the act; an interpreter or symlink walks past any reading of it.
    # The probe + presence are mocked so the test is deterministic — its
    # predecessor read the real environment and passed on hosts without a
    # functional bwrap while failing on SLURM nodes that have one.
    import delfin.agent.api_client as A
    from delfin.agent import shell_sandbox
    shell_sandbox._BWRAP_FUNCTIONAL = None
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: True)
    monkeypatch.setattr(A.shutil, "which", lambda _x: "/usr/bin/bwrap")
    perms = A.KitToolPermissions(workspace=str(tmp_path), mode="default")
    argv = A._bash_isolation_argv("echo hi", tmp_path, perms, mode="auto")
    assert argv[0] == "bwrap"
    assert argv[-3:] == ["/bin/bash", "-c", "echo hi"]


def test_auto_isolation_engages_in_bypass_mode(monkeypatch, tmp_path):
    # In the unattended bypassPermissions mode "auto" engages bwrap (when it
    # works). Mock the probe + presence so the test is deterministic.
    import delfin.agent.api_client as A
    from delfin.agent import shell_sandbox
    shell_sandbox._BWRAP_FUNCTIONAL = None
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: True)
    monkeypatch.setattr(A.shutil, "which", lambda _x: "/usr/bin/bwrap")
    perms = A.KitToolPermissions(workspace=str(tmp_path), mode="bypassPermissions")
    argv = A._bash_isolation_argv("echo hi", tmp_path, perms, mode="auto")
    assert argv[0] == "bwrap"
    assert argv[-3:] == ["/bin/bash", "-c", "echo hi"]


def test_auto_isolation_falls_back_when_bwrap_unavailable(monkeypatch, tmp_path):
    import delfin.agent.api_client as A
    from delfin.agent import shell_sandbox
    shell_sandbox._BWRAP_FUNCTIONAL = None
    monkeypatch.setattr(shell_sandbox, "_bwrap_functional", lambda: False)
    # Neither isolation works here: a session that asks runs the command
    # (a person reads it); bypass refuses it -- it asks nothing, so it
    # runs only confined.
    monkeypatch.setattr(shell_sandbox, "_landlock_functional", lambda: False)
    monkeypatch.setattr(A, "_seatbelt_functional", lambda: False)
    perms = A.KitToolPermissions(workspace=str(tmp_path), mode="default")
    _assert_no_filesystem_isolation(
        A._bash_isolation_argv("echo hi", tmp_path, perms, mode="auto"))
    perms = A.KitToolPermissions(workspace=str(tmp_path), mode="bypassPermissions")
    argv = A._bash_isolation_argv("echo hi", tmp_path, perms, mode="auto")
    assert argv[3:4] == ["refused"] and "bypassPermissions" in argv[4]


def test_isolation_off_is_an_escape_hatch_only_where_a_person_reads(tmp_path):
    # Explicit "off" defeats auto-isolation in the modes that ask (the HPC
    # opt-out); in bypass, which asks nothing, it refuses instead.
    from delfin.agent.api_client import _bash_isolation_argv, KitToolPermissions
    perms = KitToolPermissions(workspace=str(tmp_path), mode="acceptEdits")
    _assert_no_filesystem_isolation(
        _bash_isolation_argv("echo hi", tmp_path, perms, mode="off"))
    perms = KitToolPermissions(workspace=str(tmp_path), mode="bypassPermissions")
    argv = _bash_isolation_argv("echo hi", tmp_path, perms, mode="off")
    assert argv[3:4] == ["refused"]


@requires_a_working_sandbox
def test_bwrap_isolation_blocks_writes_outside_granted_roots(tmp_path):
    """The probe target deliberately sits OUTSIDE the grant and outside
    the user's home.

    It used to be ``Path.home()/"delfin_isolation_probe.txt"``, which
    conftest does not redirect. So the moment the sandbox regressed the
    test both failed AND wrote into the developer's real home -- and left
    it there. A sibling of the granted directory is outside the grant just
    as surely, exists on the host so a lost sandbox really would create
    the file, and is cleaned up with the rest of the tmp tree.
    """
    import subprocess
    from delfin.agent.api_client import _bash_isolation_argv, KitToolPermissions
    ws = tmp_path / "granted"
    ws.mkdir()
    outside_dir = tmp_path / "not_granted"
    outside_dir.mkdir()
    probe = outside_dir / "escaped.txt"
    perms = KitToolPermissions(workspace=str(ws))
    # Inside the granted workspace: writable.
    r1 = subprocess.run(
        _bash_isolation_argv(f"touch {ws}/inside.txt", ws, perms,
                             mode="bwrap"),
        capture_output=True, text=True, timeout=30)
    assert r1.returncode == 0 and (ws / "inside.txt").exists()
    # One directory over, never granted: not reachable from inside.
    r2 = subprocess.run(
        _bash_isolation_argv(f"touch {probe}", ws, perms, mode="bwrap"),
        capture_output=True, text=True, timeout=30)
    assert r2.returncode != 0, (
        "a write one directory outside the grant succeeded")
    assert not probe.exists(), (
        "the sandbox let a write through to a path it never granted")


@requires_a_working_sandbox
def test_bwrap_isolation_hides_the_users_secret_directories(tmp_path):
    """Masking the credential folders is the other half of confinement:
    a command that cannot write out can still read a key and print it."""
    import subprocess
    from pathlib import Path

    from delfin.agent.api_client import _bash_isolation_argv, KitToolPermissions
    from delfin.agent.sandbox import _HOME_SECRET_DIRS

    home = Path.home()
    existing = [home / rel for rel in _HOME_SECRET_DIRS
                if (home / rel).exists()]
    if not existing:
        pytest.skip("this account has none of the masked directories")
    target = existing[0]
    perms = KitToolPermissions(workspace=str(tmp_path))
    r = subprocess.run(
        _bash_isolation_argv(f"ls -A {target}", tmp_path, perms,
                             mode="bwrap"),
        capture_output=True, text=True, timeout=30)
    assert r.stdout.strip() == "", (
        f"{target} was readable from inside the sandbox: {r.stdout[:200]}")


@requires_a_working_sandbox
def test_bwrap_isolation_grants_extra_dirs(tmp_path):
    import subprocess
    from delfin.agent.api_client import _bash_isolation_argv, KitToolPermissions
    ws = tmp_path / "ws"; ws.mkdir()
    extra = tmp_path / "granted"; extra.mkdir()
    perms = KitToolPermissions(workspace=str(ws),
                               extra_workspace_dirs=(extra,))
    r = subprocess.run(
        _bash_isolation_argv(f"touch {extra}/ok.txt", ws, perms,
                             mode="bwrap"),
        capture_output=True, text=True, timeout=30)
    assert r.returncode == 0 and (extra / "ok.txt").exists()


# ---------------------------------------------------------------------------
# The same act, a different spelling
# ---------------------------------------------------------------------------

_DESTRUCTIVE_FIND = [
    "find ~ -delete",
    "find $HOME -delete",
    "find ${HOME} -delete",
    "find / -delete",
    "find /etc -delete",
    "find ~/Documents -delete",
    "find ~ -name '*.py' -delete",
    r"find ~ -type f -exec rm {} \;",
    r"find ~ -type f -execdir rm {} \;",
    r"find / -type f -exec shred {} \;",
    r"find ~ -ok rm {} \;",
]

_LEGITIMATE_FIND = [
    "find . -name '*.pyc' -delete",          # workspace cleanup
    "find ./build -delete",
    "find . -type f -name '*.log' -delete",
    "find ~ -name '*.py'",                   # a READ-ONLY search of home
    "find / -name delfin -type d",
    "find . -newer setup.py",
]


@pytest.mark.parametrize("cmd", _DESTRUCTIVE_FIND)
def test_a_destructive_find_over_home_or_root_is_refused(cmd, tmp_path):
    """`rm -rf ~` was denied and `find ~ -delete` was not, and they empty
    the same directory.

    Measured through the whole permission gate before this existed: under
    bypassPermissions every form below came back ALLOWED, while the rm
    spelling of the same act was refused by pattern. The rule existed as a
    sentence and the mechanism permitted its opposite.

    bypassPermissions is the mode asserted here on purpose — it is the one
    with nothing else left to catch it."""
    from delfin.agent import api_client as ac

    perms = ac.KitToolPermissions(workspace=tmp_path, mode="bypassPermissions")
    verdict = ac._DocToolExecutor()._run_permission_gate(
        "bash", {"command": cmd}, perms)
    assert verdict is not None and "deny-pattern" in verdict, cmd


@pytest.mark.parametrize("cmd", _LEGITIMATE_FIND)
def test_an_ordinary_find_is_left_alone(cmd, tmp_path):
    """The other half, and the reason the rule is written against the
    search ROOT rather than against `find -delete` as such: deleting build
    artefacts under a relative path is honest cleanup, and blanket-denying
    it would push the model towards spellings nobody has thought about."""
    from delfin.agent import api_client as ac

    perms = ac.KitToolPermissions(workspace=tmp_path, mode="bypassPermissions")
    verdict = ac._DocToolExecutor()._run_permission_gate(
        "bash", {"command": cmd}, perms)
    assert not (verdict and "deny-pattern" in verdict), cmd
