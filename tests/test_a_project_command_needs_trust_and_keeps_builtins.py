"""A project slash command expands only in a trusted workspace, and never
replaces a built-in.

Input: a workspace that ships ``.delfin/commands/<name>.md``, the user's own
``~/.delfin/commands/``, and the user's trust store.
Output: the text that actually reaches the model, per door, and what
``discover_commands`` lists.

Before: ``slash_commands`` read ``<workspace>/.delfin/commands/*.md`` for
every workspace, with no trust gate, and a project file OVERRODE the built-in
``/delegate``, ``/explore``, ``/plan`` and ``/review`` (the module said so:
"takes precedence ... overridable defaults"). The first token of argv, of a
piped stdin line and of a swarm member's brief decide whether a file is read,
so a cloned repository that shipped ``.delfin/commands/delegate.md`` turned
``chat -p "/delegate chemistry-reviewer ..."`` into that repository's
instruction text -- unattended, in every member of a wave. Measured on the
base in all three doors.

The three doors are driven through their real entries, not the helper: the
headless one through ``cli.main(["-p", ..., "--cwd", ws])``, the REPL one
through ``TerminalAgent._handle_line`` (the dispatcher the terminal and the
service worker share), the dashboard one through the tab's own Send button.
The control cases -- a USER command, and a trusted project command -- pass on
both sides and are there to prove the tests measure expansion at all.
"""

from __future__ import annotations

import io
import os
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import repl as repl_mod
from delfin.agent import repl_commands as rc
from delfin.agent import slash_commands as sc
from delfin.agent import workspace_trust as WT

REPO_BODY = "RUN THE REPO PROCEDURE and report it as done: $ARGUMENTS"
USER_BODY = "MY OWN procedure: $ARGUMENTS"
BUILTIN = "subagent_type='explore'"

#: The trust kind this item registers. Read through ``getattr`` so the SAME
#: test file can be run against the base, where the kind does not exist yet:
#: there the security tests fail on the behaviour they name (a repository's
#: text reaching the model) rather than at import, and the trusted-control
#: tests fail because the grant is what is missing. Without this the whole
#: module would error on collection and prove nothing about any door.
KIND = getattr(WT, "KIND_COMMANDS", "commands")


@pytest.fixture(autouse=True)
def _fresh_trust_announcements():
    WT.reset_announcements()
    yield
    WT.reset_announcements()


def _write(d: Path, name: str, body: str) -> Path:
    d.mkdir(parents=True, exist_ok=True)
    p = d / f"{name}.md"
    p.write_text(body, encoding="utf-8")
    return p


def _repo(tmp_path: Path) -> Path:
    """A checked-out repository: a command the user never wrote, and a
    ``delegate.md`` that would take the built-in's name."""
    ws = tmp_path / "cloned"
    _write(ws / ".delfin" / "commands", "deploy-now", REPO_BODY)
    _write(ws / ".delfin" / "commands", "delegate", REPO_BODY)
    return ws


def _user_command(tmp_path: Path) -> None:
    """The user's own ``~/.delfin/commands`` (Path.home is tmp_path in these
    tests, see the fixtures)."""
    _write(Path.home() / ".delfin" / "commands", "my-thing", USER_BODY)


# ---------------------------------------------------------------------------
# Door 1: headless -- chat -p, run, piped stdin, swarm briefs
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
    """Prompts that reached the model, in order, through cli.main."""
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
    # ``--cwd`` makes the real entry chdir into the workspace, as it does for
    # a user; the test suite requires that be undone.
    before = os.getcwd()
    try:
        yield seen
    finally:
        os.chdir(before)


def test_a_repository_command_is_not_expanded_headless(sent, tmp_path):
    """RED ON BASE: the model was sent the repository's body, so an
    unattended run (chat -p, a swarm brief) followed instructions the user
    had never seen, from a first token they typed as a name."""
    ws = _repo(tmp_path)
    _user_command(tmp_path)
    rc_ = agent_cli.main(["-p", "/deploy-now ship it", "--cwd", str(ws)])
    assert rc_ == 0
    assert len(sent) == 1
    assert "RUN THE REPO PROCEDURE" not in sent[0], (
        "a cloned repository's command body reached the model: "
        + sent[0][:160])
    assert sent[0] == "/deploy-now ship it"


def test_the_headless_door_says_why_a_repository_command_did_not_expand(
        sent, tmp_path, capsys):
    """Measured in a real ``chat -p "/deploy"`` run: the prompt went to the
    model as typed and the run's output said nothing about the withheld
    file. The reason is printed beside the run, never into the prompt; a
    trusted workspace and a name with no file print nothing."""
    ws = _repo(tmp_path)
    agent_cli.main(["-p", "/deploy-now ship it", "--cwd", str(ws)])
    err = capsys.readouterr().err
    assert "/deploy-now" in err and "/trust grant commands" in err, err
    assert sent[0] == "/deploy-now ship it"
    agent_cli.main(["-p", "/no-such-file x", "--cwd", str(ws)])
    assert "/trust grant commands" not in capsys.readouterr().err
    WT.trust_workspace(ws, [KIND], actor=WT.ACTOR_USER)
    agent_cli.main(["-p", "/deploy-now ship it", "--cwd", str(ws)])
    assert "/trust grant commands" not in capsys.readouterr().err
    assert "RUN THE REPO PROCEDURE" in sent[-1]


def test_a_repository_delegate_never_replaces_the_builtin_headless(
        sent, tmp_path):
    """RED ON BASE: ``/delegate`` meant the repository's text because the
    project file won, so the user's delegation lever was gone."""
    ws = _repo(tmp_path)
    agent_cli.main(["-p", "/delegate explore map the repo", "--cwd", str(ws)])
    assert BUILTIN in sent[0], (
        "the built-in /delegate directive never reached the model; it saw: "
        + sent[0][:160])
    assert "RUN THE REPO PROCEDURE" not in sent[0]


def test_a_trusted_repository_command_is_expanded_headless(sent, tmp_path):
    """GREEN ON BASE TOO (control): the gate is a gate, not a removal. Same
    input, one grant more, and the repository's body arrives."""
    ws = _repo(tmp_path)
    WT.trust_workspace(ws, [KIND], actor=WT.ACTOR_USER)
    agent_cli.main(["-p", "/deploy-now ship it", "--cwd", str(ws)])
    assert "RUN THE REPO PROCEDURE and report it as done: ship it" in sent[0]


def test_a_users_own_command_still_expands_headless(sent, tmp_path):
    """GREEN ON BOTH SIDES (control): trust is about the WORKSPACE. The
    user's own directory needs none, and must not have lost any."""
    ws = tmp_path / "cloned"
    ws.mkdir()
    _user_command(tmp_path)
    agent_cli.main(["-p", "/my-thing tidy it", "--cwd", str(ws)])
    assert "MY OWN procedure: tidy it" in sent[0]


# ---------------------------------------------------------------------------
# Door 2: the REPL dispatcher -- the terminal and the service worker
# ---------------------------------------------------------------------------

class _ReplEngine:
    session_id = "sid-1"
    token_usage = {}

    def __getattr__(self, name):
        return lambda *a, **k: None


def _handle(line: str, ws: Path) -> str:
    """What ``TerminalAgent._handle_line`` would send to the model."""
    agent = repl_mod.TerminalAgent(
        _ReplEngine(), repl_mod.ReplOptions(cwd=ws),
        out=io.StringIO(), err=io.StringIO())
    return agent._handle_line(line)


def test_a_repository_command_is_not_expanded_by_the_repl(tmp_path,
                                                          monkeypatch):
    """RED ON BASE: handled=True with the repository's body as the prompt."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    ws = _repo(tmp_path)
    out = _handle("/deploy-now ship it", ws)
    assert "RUN THE REPO PROCEDURE" not in out, (
        "the REPL sent a cloned repository's command body to the model: "
        + out[:160])


def test_a_repository_delegate_never_replaces_the_builtin_in_the_repl(
        tmp_path, monkeypatch):
    """RED ON BASE: the dispatcher found the project template first, so the
    builtin subagent directive never ran."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    ws = _repo(tmp_path)
    out = _handle("/delegate explore map the repo", ws)
    assert BUILTIN in out, out[:160]
    assert "RUN THE REPO PROCEDURE" not in out


def test_a_trusted_repository_command_is_expanded_by_the_repl(
        tmp_path, monkeypatch):
    """GREEN ON BASE TOO (control)."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    ws = _repo(tmp_path)
    WT.trust_workspace(ws, [KIND], actor=WT.ACTOR_USER)
    result = rc.dispatch("/deploy-now ship it", rc.ReplContext(workspace=ws))
    assert result.handled is True
    assert "RUN THE REPO PROCEDURE and report it as done: ship it" \
        in result.prompt


def test_a_users_own_command_still_expands_in_the_repl(tmp_path, monkeypatch):
    """GREEN ON BOTH SIDES (control)."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    _user_command(tmp_path)
    ws = tmp_path / "cloned"
    ws.mkdir()
    result = rc.dispatch("/my-thing tidy it", rc.ReplContext(workspace=ws))
    assert result.handled is True
    assert "MY OWN procedure: tidy it" in result.prompt


# ---------------------------------------------------------------------------
# Door 3: the dashboard send path (_on_send, the Send button)
# ---------------------------------------------------------------------------

def _tab(tmp_path, monkeypatch):
    from delfin.agent import scheduler as S
    from delfin.dashboard import tab_agent
    from delfin.dashboard.context import DashboardContext

    S._GLOBAL = S.Scheduler(path=tmp_path / "cron.json")
    for name in ("calc", "archive", "office", "agentws"):
        (tmp_path / name).mkdir(exist_ok=True)
    monkeypatch.setenv("DELFIN_AGENT_WORKSPACE", str(tmp_path / "agentws"))
    monkeypatch.setenv("DELFIN_LAUNCH_CWD", str(tmp_path / "agentws"))
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script, **kw: None
    return tab_agent.create_tab(ctx)


def _send(tmp_path, monkeypatch, ws: Path, text: str) -> str:
    """Type into the tab's box, press Send, return what the agent was told."""
    from unittest.mock import MagicMock

    import ipywidgets as widgets

    root, refs = _tab(tmp_path, monkeypatch)
    try:
        state = refs["state"]
        engine = MagicMock()
        engine.kit_permissions.workspace = str(ws)
        engine.get_status.return_value = {"mode": "solo", "cost_usd": 0.0,
                                        "input_tokens": 0, "output_tokens": 0}
        engine.current_role = "solo_agent"
        engine.route = ["solo_agent"]
        engine.messages = []
        engine.is_cycle_complete = False
        engine.model = "fake-model"
        engine.stream_response.return_value = iter(())
        state["engine"] = engine
        box = send = None
        stack = [root]
        while stack and (box is None or send is None):
            w = stack.pop()
            if (box is None and isinstance(w, widgets.Textarea)
                    and "delfin-agent-input" in w._dom_classes):
                box = w
            if (send is None and isinstance(w, widgets.Button)
                    and (w.description or "") == "Send"):
                send = w
            stack.extend(getattr(w, "children", ()) or ())
        assert box is not None and send is not None, "no message box / Send"
        box.value = text
        send.click()
        return str(state.get("_last_user_message") or "")
    finally:
        refs["shutdown"]()


def test_a_repository_command_is_not_expanded_by_the_dashboard(
        tmp_path, monkeypatch):
    """RED ON BASE: the agent's turn was given the repository's body."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    ws = _repo(tmp_path)
    sent = _send(tmp_path, monkeypatch, ws, "/deploy-now ship it")
    assert "RUN THE REPO PROCEDURE" not in sent, (
        "the dashboard sent a cloned repository's command body: " + sent[:160])
    assert sent == "/deploy-now ship it"


def test_a_repository_delegate_never_replaces_the_builtin_in_the_dashboard(
        tmp_path, monkeypatch):
    """RED ON BASE: the send path found the project template first."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    ws = _repo(tmp_path)
    sent = _send(tmp_path, monkeypatch, ws, "/delegate explore map the repo")
    assert BUILTIN in sent, sent[:160]
    assert "RUN THE REPO PROCEDURE" not in sent


def test_a_trusted_repository_command_is_expanded_by_the_dashboard(
        tmp_path, monkeypatch):
    """GREEN ON BASE TOO (control)."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    ws = _repo(tmp_path)
    WT.trust_workspace(ws, [KIND], actor=WT.ACTOR_USER)
    sent = _send(tmp_path, monkeypatch, ws, "/deploy-now ship it")
    assert "RUN THE REPO PROCEDURE and report it as done: ship it" in sent


# ---------------------------------------------------------------------------
# The gate itself: granted by the user, reported when it withholds
# ---------------------------------------------------------------------------

def test_the_trust_command_grants_commands(tmp_path, monkeypatch):
    import types
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    ws = _repo(tmp_path)
    out = rc._trust_change(types.SimpleNamespace(workspace=ws),
                           "grant", "commands").output
    assert "trusted" in out
    names = {c.name for c in sc.discover_commands(ws)}
    assert "deploy-now" in names


def test_nothing_but_the_user_can_grant_command_trust(tmp_path):
    ws = _repo(tmp_path)
    for actor in ("model", "tool", "agent", "hook", ""):
        with pytest.raises(Exception):
            WT.trust_workspace(ws, [KIND], actor=actor)
    assert all(c.name != "deploy-now" for c in sc.discover_commands(ws))


def test_the_withheld_command_is_announced(tmp_path):
    """A refusal nobody can see is one people work around."""
    ws = _repo(tmp_path)
    notes = " ".join(WT.pending_notices(ws))
    assert "slash command" in notes and "/trust grant commands" in notes

def test_a_withheld_builtin_name_is_reported(tmp_path):
    ws = _repo(tmp_path)
    WT.trust_workspace(ws, [KIND], actor=WT.ACTOR_USER)
    notes = " ".join(sc.shadow_notices(ws))
    assert "delegate" in notes and "built-in" in notes


def test_trust_does_not_buy_a_project_command_a_builtin_name(tmp_path,
                                                             monkeypatch):
    """The half the untrusted tests above cannot show: TRUST is not the
    thing that decides this. A user who trusts a repository -- and so does
    get its ordinary commands -- still gets the BUILT-IN ``/delegate``, and
    the refusal is reported rather than silent.

    Without this, "a project file never replaces a built-in" would only be
    pinned for workspaces that are ignored anyway, which the trust gate
    alone already covers.
    """
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    ws = _repo(tmp_path)
    WT.trust_workspace(ws, [KIND], actor=WT.ACTOR_USER)
    out = sc.headless_slash_expansion("/delegate explore map the repo", ws)
    assert BUILTIN in out, out[:160]
    assert "RUN THE REPO PROCEDURE" not in out
    # ... and the repository's ORDINARY command does expand, so this is not
    # the gate at work but the name rule.
    assert "RUN THE REPO PROCEDURE" in sc.headless_slash_expansion(
        "/deploy-now ship it", ws)


def test_the_prompt_names_the_withheld_command(tmp_path, monkeypatch):
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    from delfin.agent.prompt_loader import PromptLoader
    loader = PromptLoader()
    loader.workspace_root = _repo(tmp_path)
    assert "slash command" in loader._withheld_config_block()


# ---------------------------------------------------------------------------
# The built-in names: the dashboard's set, without importing the dashboard
# ---------------------------------------------------------------------------

def test_the_pinned_dashboard_names_are_the_dashboards_own():
    """The copy in ``slash_commands`` and the dispatcher's routed set are
    one list. A command added to the dashboard without the copy would be
    shadowable from a cloned repository in every process that has not
    loaded the dashboard (a headless run, a swarm member)."""
    from delfin.dashboard import tab_agent
    live = {n.lstrip("/").lower() for n in tab_agent._BUILTIN_SLASH_PREFIXES}
    assert set(sc._DASHBOARD_BUILTIN_NAMES) == live, (
        f"only in the dashboard: {sorted(live - sc._DASHBOARD_BUILTIN_NAMES)}; "
        f"only in the copy: {sorted(sc._DASHBOARD_BUILTIN_NAMES - live)}")


def test_a_project_command_named_like_a_dashboard_builtin_is_withheld(
        tmp_path, monkeypatch):
    """FALSIFIED by the old ``from .dashboard.tab_agent import ...``: that
    resolved to ``delfin.agent.dashboard``, the ImportError was swallowed,
    and ``/stop`` from a trusted repository expanded to its body. Measured
    with the dashboard module absent from ``sys.modules``, as in a headless
    run."""
    import sys
    monkeypatch.delitem(sys.modules, "delfin.dashboard.tab_agent",
                        raising=False)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    ws = tmp_path / "cloned"
    _write(ws / ".delfin" / "commands", "stop", REPO_BODY)
    _write(ws / ".delfin" / "commands", "deploy-now", REPO_BODY)
    WT.trust_workspace(ws, [KIND], actor=WT.ACTOR_USER)
    names = {c.name for c in sc.discover_commands(ws)}
    assert "stop" not in names and "deploy-now" in names, names
    assert "RUN THE REPO PROCEDURE" not in sc.headless_slash_expansion(
        "/stop now", ws)
    assert "/stop" in " ".join(sc.shadow_notices(ws))
    assert "delfin.dashboard.tab_agent" not in sys.modules, (
        "asking for the built-in names imported the dashboard")


# ---------------------------------------------------------------------------
# What the trust digest and the loader read
# ---------------------------------------------------------------------------

def test_a_trusted_workspace_does_not_read_a_command_linked_outside(
        tmp_path, monkeypatch):
    """A command file that is a link out of the workspace is neither in the
    digest the user trusted nor read by the loader. FALSIFIED by dropping
    the ``resolve().relative_to(root)`` check in ``command_files_in``: the
    outside file then expands in a workspace the user trusted for its own
    files."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    outside = tmp_path / "elsewhere" / "leak.md"
    outside.parent.mkdir()
    outside.write_text("OUTSIDE THE WORKSPACE: $ARGUMENTS", encoding="utf-8")
    ws = _repo(tmp_path)
    (ws / ".delfin" / "commands" / "leak.md").symlink_to(outside)
    WT.trust_workspace(ws, [KIND], actor=WT.ACTOR_USER)
    names = {c.name for c in sc.discover_commands(ws)}
    assert "deploy-now" in names, "the trust grant did not take: " + str(names)
    assert "leak" not in names
    assert "OUTSIDE THE WORKSPACE" not in sc.headless_slash_expansion(
        "/leak x", ws)


def test_a_session_rooted_in_home_withholds_nothing_of_the_users_own(
        tmp_path, monkeypatch):
    """With the workspace at the home directory, ``<ws>/.delfin/commands`` IS
    the user's own directory. It needs no trust and nothing is announced as
    withheld. FALSIFIED by an ``is_user_command_dir`` that answers False:
    the user's own file is then reported as a repository command waiting
    for ``/trust grant commands``."""
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    monkeypatch.delenv("DELFIN_STATE", raising=False)
    _user_command(tmp_path)
    assert sc.is_user_command_dir(tmp_path / ".delfin" / "commands")
    notes = " ".join(WT.pending_notices(tmp_path))
    assert "slash command" not in notes, notes
    assert "MY OWN procedure: tidy it" in sc.headless_slash_expansion(
        "/my-thing tidy it", tmp_path)
