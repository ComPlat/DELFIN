"""An attended start says, in its banner, that the audit chain was edited.

Input: the product entry point ``cli.main(["chat", ...])`` on an interactive
stdin, with a real keyed audit chain under a private ``HOME`` that is then
edited the way a same-account process without the key would edit it. Only the
presentation boundary (``repl.TerminalAgent``), the model call and the session
save are stubbed: the launch guard, the grants, the engine construction, the
session open, the posture decision, the isolation start notes and the audit
verify all run for real.

Why this test exists. ``cmd_run`` (one-shot/headless) consults
``security_posture.start_refusal``, which refuses an unattended start when the
audit layer is TAMPERED. ``cmd_chat`` never called it -- correctly, a person is
at the keyboard and the session should start -- but the result was that the
*same host* that was refused headless started a terminal session in total
silence over edited evidence. One banner line, from the same layer/verify path,
is the fix.

The control case (same flags, intact chain) must show no warning line, so the
assertion can fail: without it, ``"TAMPERED" in banner`` would pass on any
host where the banner happens to contain the word.
"""

from __future__ import annotations

import io
import json
import types
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli

MARKER = "DELFIN_AGENT_SESSION"


class _Engine:
    """AgentEngine stand-in: the attributes the interactive start-up reads."""

    def __init__(self, **kwargs):
        self.session_id = "sid-new"
        self.client = None
        self.provider = "test"
        self.mode = "solo"
        self.kit_permissions = types.SimpleNamespace()
        self.bound = None

    def get_status(self):
        return {}

    def export_state(self):
        return {}

    def record_cycle_outcome(self, *a, **k):
        return None

    def set_kit_permission_mode(self, mode):
        return True

    def set_kit_confirm_callback(self, cb):
        self.bound = cb
        return True


class _Agent:
    """repl.TerminalAgent stand-in: captures the banner it was handed."""

    banners: list[str] = []

    def __init__(self, engine, broker=None, opts=None):
        _Agent.banners.append(getattr(opts, "banner", "") if opts else "")

    def run(self, *a, **k):
        return 0

    def leave_held(self):
        import contextlib
        return contextlib.nullcontext()

    def leave_stages(self):
        return None


@pytest.fixture
def wired(monkeypatch, tmp_path):
    import delfin.agent.engine as engine_mod
    from delfin.agent import (api_client, episodes, eval_loop, session_end,
                              session_report, session_store)

    home = tmp_path / "home"
    home.mkdir()
    project = tmp_path / "project"
    project.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.delenv(MARKER, raising=False)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))

    monkeypatch.setattr(engine_mod, "AgentEngine", _Engine)
    monkeypatch.setattr("delfin.agent.repl.TerminalAgent", _Agent)
    monkeypatch.setattr(agent_cli, "_run_once",
                        lambda engine, prompt, **kw: {"text": "ANSWER"})
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda e, r, **kw: "sid-saved")
    monkeypatch.setattr(agent_cli, "_persisted_default_mode",
                        lambda ws: ("", ""))
    monkeypatch.setattr(eval_loop, "maybe_run_scheduled", lambda *a, **k: None)
    monkeypatch.setattr(agent_cli, "_resume_or_create",
                        lambda engine, args: "")
    monkeypatch.setattr(session_store, "latest_session",
                        lambda *a, **k: {"session_id": "sid-latest"})
    monkeypatch.setattr(session_store, "acquire_session_lock",
                        lambda sid: home / "lock")
    monkeypatch.setattr(session_store, "release_session_lock",
                        lambda sid: None)
    monkeypatch.setattr(session_store, "consume_crash_recovery_note",
                        lambda sid: None)
    monkeypatch.setattr(session_report, "write_session_report",
                        lambda *a, **k: None)
    monkeypatch.setattr(session_end, "learn_at_session_end",
                        lambda *a, **k: None)
    monkeypatch.setattr(session_end, "index_at_session_end",
                        lambda *a, **k: None)
    monkeypatch.setattr(episodes, "save_episode", lambda *a, **k: None)
    monkeypatch.setattr(episodes, "build_episode_from_state",
                        lambda *a, **k: {})
    monkeypatch.setattr(api_client, "_BASH_ISOLATION_OVERRIDE", "")
    _Agent.banners = []

    stream = io.StringIO()
    stream.isatty = lambda: True          # type: ignore[method-assign]
    monkeypatch.setattr("sys.stdin", stream)
    monkeypatch.chdir(project)
    return {"home": home, "project": project}


def _chain_of(log: Path, n: int = 3) -> None:
    from delfin.agent import audit_log as AL
    from delfin.agent import trust_store
    trust_store.forget_cached_keys()
    log.parent.mkdir(parents=True, exist_ok=True)
    for i in range(n):
        AL.append(AL.make_record(tool="bash", decision="auto",
                                 command=f"echo {i}"), log_path=log)


def _damage_one_line(log: Path) -> None:
    """A same-length in-place edit: keeps sizes and line counts, breaks the MAC
    and the chain link on the next line -- positive evidence of an edit."""
    lines = log.read_bytes().rstrip(b"\n").split(b"\n")
    lines[1] = lines[1].replace(b"echo 1", b"echo X")
    log.write_bytes(b"\n".join(lines) + b"\n")


def _banner(wired) -> str:
    rc = agent_cli.main(["--cwd", str(wired["project"])])
    assert rc == 0, "the attended start itself failed"
    assert _Agent.banners, "the terminal agent was never built"
    return _Agent.banners[-1]


# -- the claim ---------------------------------------------------------------

def test_an_attended_start_warns_in_the_banner_over_an_edited_chain(wired):
    log = wired["home"] / ".delfin" / "audit.log"
    _chain_of(log)
    _damage_one_line(log)

    banner = _banner(wired)

    assert "TAMPERED" in banner, banner
    assert "audit log" in banner, banner
    assert "delfin-agent audit verify" in banner, banner
    assert "unattended start would be REFUSED" in banner, banner
    # exactly one warning line for this finding
    assert banner.count("TAMPERED") == 1, banner


def test_an_attended_start_on_an_intact_chain_shows_no_warning(wired):
    """The control: same flags, same banner assembly, clean chain -- no line."""
    log = wired["home"] / ".delfin" / "audit.log"
    _chain_of(log)

    banner = _banner(wired)

    assert "TAMPERED" not in banner, banner
    assert "audit verify" not in banner, banner


def test_the_warning_names_the_file_a_rotated_edit_came_from(wired):
    """The banner line is built from the same merged report the refusal uses,
    so an edit hidden in the rotated file is named there too (a fresh active
    log alone must not read as a clean host)."""
    from delfin.agent import audit_log as AL
    log = wired["home"] / ".delfin" / "audit.log"
    _chain_of(log)
    _damage_one_line(log)
    # the escape route: push the damaged bytes into a past week's rotated file
    lines = log.read_bytes().rstrip(b"\n").split(b"\n")
    rec = json.loads(lines[0])
    rec["ts"] = "2000-01-01T00:00:00Z"
    lines[0] = json.dumps(rec, ensure_ascii=False).encode()
    log.write_bytes(b"\n".join(lines) + b"\n")
    AL.append(AL.make_record(tool="bash", decision="auto",
                             command="echo after"), log_path=log)

    banner = _banner(wired)

    assert "TAMPERED" in banner, banner
    assert "audit-" in banner, banner       # the rotated file is named
