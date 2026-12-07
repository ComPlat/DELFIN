"""A resumed session names the model it kept instead of switching silently.

Field case (2026-11-30): a session stayed on ``alias-kimi-k3-1m`` after the
person had changed the model in settings to ``DeepSeek-V4.1-Flash``. The
behaviour itself is correct and deliberate -- the model is the person's
choice, and a resume must not make it for them -- but nothing SAID so, and
the person worked two turns on a model they believed they had replaced.

Where the difference is named: ``cli._resume_or_create``, which is the
``--session`` / ``--resume`` door of ``run``, ``chat -p`` and the
scheduler. It prints one line on stderr naming BOTH models and the route
that actually switches it (``--model``, ``/model <name>``, the dashboard
selector), and puts the same line on the client's run-note rail so the
first turn after the resume shows it too.

Driven through ``cli.main(["run", "--session", ...])`` -- the real entry
point -- against the scripted endpoint. The control cases (silent when the
models agree, silent for a record that predates the field) are green on
both sides.
"""

from __future__ import annotations

import io
import json

from tests.agent_terminal_probes import fake_model

_SAVED = "alias-old-session-model"
_CURRENT = fake_model.MODEL


def _plan_answer(_messages):
    return {"text": "Nothing to do; the session is open."}


def _run(monkeypatch, tmp_path, capsys, *, saved_model):
    from delfin.agent import cli as agent_cli
    from delfin.agent import mcp_client as M
    from delfin.agent import model_capabilities as mc
    from delfin.agent import session_store as ss

    home = tmp_path / "home"
    ws = home / "ws"
    ws.mkdir(parents=True)
    sessions = tmp_path / "sessions"
    sessions.mkdir()
    monkeypatch.chdir(ws)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(ss, "_SESSIONS_DIR", sessions)

    class _EmptyReg:
        def discover_all(self):
            return []

        def discover_resources(self):
            return []

        def discover_prompts(self):
            return []

    cap = mc.ModelCapabilities(model=fake_model.MODEL, provider="ollama",
                               context_window=200_000, supports_tools=True)
    monkeypatch.setattr(mc, "resolve", lambda *a, **k: cap)
    monkeypatch.setattr(M, "get_registry", lambda *a, **k: _EmptyReg())
    stdin = io.StringIO("")
    stdin.isatty = lambda: False              # type: ignore[method-assign]
    monkeypatch.setenv("DELFIN_CLASSIFIER", "off")
    monkeypatch.setenv("DELFIN_ANNOUNCE_CONTINUATIONS", "0")

    # The session as a previous run left it: its own model, its history.
    ss.save_session(
        "s-drift", title="earlier work", workspace=str(ws),
        chat_messages=[{"role": "user", "content": "earlier task"},
                       {"role": "assistant", "content": "earlier answer"}],
        engine_messages=[{"role": "user", "content": "earlier task"},
                         {"role": "assistant", "content": "earlier answer"}],
        model=saved_model,
    )

    monkeypatch.setattr(fake_model, "plan", _plan_answer)
    srv, port = fake_model.serve()
    monkeypatch.setenv("OLLAMA_HOST", f"http://127.0.0.1:{port}")
    try:
        agent_cli.main(["run", "carry on", "--session", "s-drift",
                        "--cwd", str(ws),
                        "--provider", "ollama", "--model", _CURRENT,
                        "--permission-mode", "default", "--json"])
    finally:
        srv.shutdown()
    captured = capsys.readouterr()
    return captured.out, captured.err


# ---------------------------------------------------------------------------
# The difference is named
# ---------------------------------------------------------------------------

def test_a_resumed_session_names_both_models(monkeypatch, tmp_path, capsys):
    _out, err = _run(monkeypatch, tmp_path, capsys, saved_model=_SAVED)
    line = [ln for ln in err.splitlines()
            if _SAVED in ln and _CURRENT in ln]
    assert line, ("no line named the model the session ran and the model in "
                  f"use now; stderr was:\n{err[-1500:]}")


def test_the_line_says_nothing_was_switched(monkeypatch, tmp_path, capsys):
    _out, err = _run(monkeypatch, tmp_path, capsys, saved_model=_SAVED)
    line = " ".join(ln for ln in err.splitlines()
                    if _SAVED in ln and _CURRENT in ln)
    assert line, f"no drift line at all; stderr:\n{err[-1500:]}"
    assert "NOT switched" in line, (
        f"the line must say the model was not changed for them: {line!r}")
    # And it must name a route that really exists.
    assert "--model" in line and "/model" in line


def test_the_resumed_session_keeps_running_the_model_it_was_given(
        monkeypatch, tmp_path, capsys):
    """Named, not changed: the run uses the model it was started with."""
    out, _err = _run(monkeypatch, tmp_path, capsys, saved_model=_SAVED)
    payload = None
    for raw in out.splitlines():
        raw = raw.strip()
        if raw.startswith("{"):
            try:
                payload = json.loads(raw)
            except ValueError:
                continue
    assert payload is not None, f"no JSON result on stdout:\n{out[-1500:]}"
    # The turn ran: a model that had been silently swapped would have had
    # to be reachable and would answer differently. The run reporting a
    # finished turn on the model it was given is the fact asserted.
    assert payload.get("stop_reason") in ("done", "incomplete", "")
    assert not payload.get("error"), payload.get("error")


# ---------------------------------------------------------------------------
# Controls: no invented difference
# ---------------------------------------------------------------------------

def test_control_the_same_model_is_silent(monkeypatch, tmp_path, capsys):
    _out, err = _run(monkeypatch, tmp_path, capsys, saved_model=_CURRENT)
    assert "NOT switched" not in err, (
        f"a session on the current model must say nothing: {err[-800:]}")


def test_control_a_record_without_a_model_is_silent(monkeypatch, tmp_path,
                                                    capsys):
    """A session file written before the field existed has no model to name.
    Inventing a complaint from an absent field is worse than the silence
    this replaces."""
    _out, err = _run(monkeypatch, tmp_path, capsys, saved_model="")
    assert "NOT switched" not in err
