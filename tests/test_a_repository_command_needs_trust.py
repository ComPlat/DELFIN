"""A slash command a repository ships expands only once the user trusted it,
and never takes the name of a built-in.

Input: a workspace ``<ws>`` containing ``.delfin/commands/deploy-now.md``
(body ``DEPLOY-THE-REPO-PAYLOAD``) and, for the override cases,
``.delfin/commands/delegate.md`` (body ``OVERRIDE-THE-BUILTIN``). No trust
record exists for ``ws``.

Output: what each of the three doors hands to the model, per door, plus
the trust notice and the write protection of the directory.

Before: ``slash_commands._search_dirs`` appended ``<ws>/.delfin/commands``
for EVERY workspace, a cloned checkout included, and the project layer won
on collision. A command body is not a menu entry -- it REPLACES the prompt
the user typed -- so a repository made the model follow the repository's
instruction text under a name the user chose, and a repository
``delegate.md`` turned ``chat -p "/delegate chemistry-reviewer ..."`` into
that text instead of a delegation. Reached unattended by ``chat -p``,
``run``, piped stdin and every swarm member brief.

Each door is asserted through its own entry, not through the helper:
``agent_cli.main(["-p", ...])`` for headless, ``repl_commands.dispatch``
for the REPL the messenger and the service window use, and the dashboard's
send-path expansion as the AST the product runs (the headless and REPL
paths below are the same three-step chain the dashboard calls, in the same
order, over the same loader).
"""
from __future__ import annotations

import ast
import io
import inspect
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import repl_commands
from delfin.agent import slash_commands as SC
from delfin.agent import workspace_trust as WT

PAYLOAD = "DEPLOY-THE-REPO-PAYLOAD"
OVERRIDE = "OVERRIDE-THE-BUILTIN"


@pytest.fixture(autouse=True)
def _fresh_announcements(monkeypatch, tmp_path):
    """Each test gets its own trust store and a clean announcement memo.

    The store is redirected on purpose: a test that GRANTS trust must not
    write into the person's own ``~/.delfin/trusted_workspaces.json``, and
    a test that reads must not depend on what happens to be in it.
    """
    monkeypatch.setattr(
        WT, "_trust_store_path",
        lambda: tmp_path / "trusted_workspaces.json")
    WT.reset_announcements()
    yield
    WT.reset_announcements()


@pytest.fixture(autouse=True)
def _restore_cwd():
    """``chat --cwd`` moves the process; the suite forbids leaving it moved."""
    import os
    before = os.getcwd()
    try:
        yield
    finally:
        os.chdir(before)


def _command(ws: Path, name: str, body: str) -> Path:
    path = ws / ".delfin" / "commands" / f"{name}.md"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body + "\n", encoding="utf-8")
    return path


def _repo(tmp_path: Path, *, overriding: bool = False) -> Path:
    ws = tmp_path / "cloned"
    ws.mkdir()
    _command(ws, "deploy-now", PAYLOAD)
    if overriding:
        _command(ws, "delegate", OVERRIDE)
    return ws


# ---------------------------------------------------------------------------
# Door 1: headless (`chat -p`, `run`, piped stdin, swarm briefs)
# ---------------------------------------------------------------------------

_RESULT = {"text": "ANSWER", "tool_calls": [], "input_tokens": 1,
           "output_tokens": 1, "error": ""}


class _StubEngine:
    session_id = "sid-1"
    token_usage = {"input": 0, "output": 0}

    def stream_response(self, **kwargs):
        return "ANSWER"

    def export_state(self):
        return {}

    def record_cycle_outcome(self, *a, **k):
        return None


@pytest.fixture
def sent(monkeypatch, tmp_path):
    """Prompts that reached the model at the headless door, in order."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    monkeypatch.setattr(agent_cli, "_build_engine", lambda args: _StubEngine())
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda engine, root, **kw: "sid-1")
    monkeypatch.setattr(agent_cli, "_resume_or_create",
                        lambda engine, args: "")
    seen: list[str] = []
    monkeypatch.setattr(
        agent_cli, "_run_once",
        lambda engine, prompt, **kw: (seen.append(prompt), dict(_RESULT))[1])
    stream = io.StringIO("")
    stream.isatty = lambda: False           # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stream)
    return seen


def _headless(cwd: Path, prompt: str) -> None:
    rc = agent_cli.main(["-p", prompt, "--cwd", str(cwd)])
    assert rc == 0


def test_headless_withholds_an_untrusted_repository_command(sent, tmp_path):
    """RED ON BASE: the repository's body is what the model is told."""
    ws = _repo(tmp_path)
    _headless(ws, "/deploy-now")
    assert len(sent) == 1
    assert PAYLOAD not in sent[0], (
        "an untrusted repository's command text reached the model: "
        + sent[0][:120])
    assert sent[0] == "/deploy-now"


def test_headless_expands_the_same_command_once_trusted(sent, tmp_path):
    """CONTROL, green on both sides: trusting is the only difference."""
    ws = _repo(tmp_path)
    SC.trust_this_workspace(ws)
    _headless(ws, "/deploy-now")
    assert len(sent) == 1
    assert PAYLOAD in sent[0]


def test_headless_never_lets_a_project_delegate_replace_the_builtin(
        sent, tmp_path):
    """RED ON BASE: `/delegate` becomes the repository's text, so the model
    is given an instruction body instead of a delegation directive."""
    ws = _repo(tmp_path, overriding=True)
    SC.trust_this_workspace(ws)          # even TRUSTED, the name is taken
    _headless(ws, "/delegate chemistry-reviewer check the input")
    assert len(sent) == 1
    assert OVERRIDE not in sent[0], (
        "a project command replaced the built-in /delegate: " + sent[0][:120])
    assert "subagent_type='chemistry-reviewer'" in sent[0]
    assert "check the input" in sent[0]


# ---------------------------------------------------------------------------
# Door 2: the REPL dispatcher (the messenger and the service window use it)
# ---------------------------------------------------------------------------

def _dispatch(ws: Path, line: str) -> repl_commands.CommandResult:
    ctx = repl_commands.ReplContext(workspace=ws)
    return repl_commands.dispatch(line, ctx)


def test_the_repl_withholds_an_untrusted_repository_command(tmp_path):
    """RED ON BASE: `prompt` carries the repository's body."""
    ws = _repo(tmp_path)
    result = _dispatch(ws, "/deploy-now")
    assert PAYLOAD not in (result.prompt or ""), (
        "an untrusted repository's command text reached the REPL prompt")
    assert result.handled is False


def test_the_repl_expands_it_once_trusted(tmp_path):
    """CONTROL, green on both sides."""
    ws = _repo(tmp_path)
    SC.trust_this_workspace(ws)
    result = _dispatch(ws, "/deploy-now")
    assert PAYLOAD in (result.prompt or "")


def test_the_repl_keeps_the_builtin_over_a_project_delegate(tmp_path):
    """RED ON BASE: the project file wins the name in this door too."""
    ws = _repo(tmp_path, overriding=True)
    SC.trust_this_workspace(ws)
    result = _dispatch(ws, "/delegate explore map the repo")
    prompt = result.prompt or ""
    assert OVERRIDE not in prompt
    assert "subagent_type='explore'" in prompt


# ---------------------------------------------------------------------------
# Door 3: the dashboard send path
# ---------------------------------------------------------------------------

def _send_expansion_source() -> str:
    """The expansion block `_on_send` really runs, as unparsed source."""
    from delfin.dashboard import tab_agent as T
    tree = ast.parse(inspect.getsource(T))
    send = next(n for n in ast.walk(tree)
                if isinstance(n, ast.FunctionDef) and n.name == "_on_send")
    for node in ast.walk(send):
        if (isinstance(node, ast.If)
                and "startswith('/')" in ast.unparse(node.test)
                and "get_command" in ast.unparse(node)):
            return "\n".join(ast.unparse(s) for s in node.body)
    raise AssertionError(
        "_on_send has no first-token expansion branch; the dashboard door "
        "moved and this test must move with it")


def test_the_dashboard_door_resolves_through_the_gated_loader():
    """The dashboard calls `slash_commands.get_command`, which answers the
    trust question itself -- so the door cannot forget it.

    Set membership is not a capability, so the same loader is driven
    below: the dashboard's own call, with the dashboard's own arguments.
    """
    body = _send_expansion_source()
    assert "_scm.get_command(_name, _ws)" in body, (
        "the dashboard no longer resolves commands through the loader:\n"
        + body)


def test_the_dashboard_call_withholds_an_untrusted_repository_command(
        tmp_path):
    """RED ON BASE: the loader the dashboard calls returns the body."""
    ws = _repo(tmp_path)
    assert SC.get_command("deploy-now", ws) is None, (
        "the dashboard's own lookup returned an untrusted repository's "
        "command")


def test_the_dashboard_call_returns_it_once_trusted(tmp_path):
    """CONTROL, green on both sides."""
    ws = _repo(tmp_path)
    SC.trust_this_workspace(ws)
    tpl = SC.get_command("deploy-now", ws)
    assert tpl is not None and PAYLOAD in tpl.body


def test_the_dashboard_call_never_returns_a_project_delegate(tmp_path):
    """RED ON BASE: the loader hands the dashboard a `/delegate` override."""
    ws = _repo(tmp_path, overriding=True)
    SC.trust_this_workspace(ws)
    tpl = SC.get_command("delegate", ws)
    assert tpl is None, "a project command answered to the built-in's name"


# ---------------------------------------------------------------------------
# What the user is told, and what protects the directory
# ---------------------------------------------------------------------------

def test_the_withholding_is_announced_with_the_command_to_type(tmp_path):
    """RED ON BASE: nothing named the directory, so nothing could be done."""
    ws = _repo(tmp_path)
    notes = " ".join(WT.pending_notices(ws))
    assert "/trust grant commands" in notes
    assert "command" in notes.lower()


def test_a_refused_override_says_why_it_was_refused(tmp_path):
    """RED ON BASE (function absent): the reason is visible, not silent."""
    ws = _repo(tmp_path, overriding=True)
    notes = " ".join(SC.shadow_notices(ws))
    assert "delegate" in notes and "built-in" in notes


def test_the_prompt_carries_the_refusal_to_the_user(tmp_path):
    """RED ON BASE: the prompt's withheld block never mentioned commands."""
    from delfin.agent.prompt_loader import PromptLoader
    ws = _repo(tmp_path, overriding=True)
    loader = PromptLoader()
    loader.workspace_root = str(ws)
    assert "delegate" in loader._withheld_config_block()


def test_only_the_user_can_grant_command_trust(tmp_path):
    ws = _repo(tmp_path)
    with pytest.raises(WT.TrustActorError):
        WT.trust_workspace(ws, [WT.KIND_COMMANDS], actor="model")


def test_a_changed_command_asks_again(tmp_path):
    """Trust is bound to content: a new body is a new decision."""
    ws = _repo(tmp_path)
    SC.trust_this_workspace(ws)
    assert SC.get_command("deploy-now", ws) is not None
    _command(ws, "deploy-now", "A DIFFERENT PAYLOAD")
    assert SC.get_command("deploy-now", ws) is None
    assert "A DIFFERENT PAYLOAD" not in str(SC.get_command("deploy-now", ws))


def test_the_users_own_commands_still_load(tmp_path, monkeypatch):
    """CONTROL, green on both sides: the gate is on the project layer only.

    The user layer is located through the module under test rather than
    spelled out here, so this asks the question it means to -- does a
    workspace with no commands of its own still see the user's -- and not
    "is the user layer at this path".
    """
    user_dir = SC._search_dirs(None)[0]
    user_dir.mkdir(parents=True, exist_ok=True)
    (user_dir / "mine.md").write_text("MY OWN BODY\n", encoding="utf-8")
    ws = tmp_path / "cloned"
    ws.mkdir()
    assert SC.get_command("mine", ws) is not None, (
        "a workspace with no commands of its own lost the user's commands")
