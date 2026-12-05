"""The control arm's shell is caged, and its environment is filtered.

The plain arm is a benchmark control, not a trusted program: the MODEL drives
its four tools, and the arm runs what it asks for. Two promises therefore have
to hold at the arm's own shell, and this test holds the real entry point
(``cli.main(["bench", "public-issue", "run", "--arm", "plain", ...])``) to
them with a scripted endpoint.

1. **The cage is the engine's, and a command it cannot hold is refused.** The
   arm used to fall back to ``/bin/bash -c <command>`` whenever no container
   was configured -- which is the normal case -- so a command that ran there
   had no bubblewrap, no Landlock and no gate: measured, a scripted ``bash``
   call wrote a file outside the workspace. The arm now asks DELFIN's own
   builder (``api_client._bash_isolation_argv``) for the argv of a
   workspace-locked session, and when no layer on the host can hold a command
   it has to answer "not run" rather than run it. The failure the first case
   below would catch is a workspace that reports its write landed outside.

2. **Only the provider under test's key reaches the shell.** ``cli_bench_public``
   declares ``PROVIDER_KEY_NAMES`` for exactly this and nothing called it. A
   benchmark measures an agent that runs shell commands, so a key in its
   environment is a key it can spend; three keys are put in the environment
   here and only the named provider's may come back.

WHY THE COMMAND IS WRITTEN WITH A REDIRECT AND NOT A PARSED PATH: the arm's
``_inside`` check covers the FILE tools. A shell command is a general-purpose
interpreter, so the only thing that can hold it is a cage -- which is the point
of the first case. On the base, the redirect lands; that is the measurement.

The cage is forced, not discovered: ``api_client``'s layer probes are
monkeypatched, so the two cases below state what the arm DOES when a layer
exists and when it does not, instead of asking the host what it has installed
(rule 6: a test binds to DELFIN, never to this machine).
"""

from __future__ import annotations

import json
import os
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest

#: Put in the arm's environment; only the provider under test's may survive.
_KEYS = {
    "OPENAI_API_KEY": "sk-under-test",
    "KIT_TOOLBOX_API_KEY": "kit-must-not-reach-the-shell",
    "BLABLADOR_API_KEY": "blablador-must-not-reach-the-shell",
}


class _Endpoint:
    """A scripted OpenAI-compatible endpoint: one reply per request."""

    def __init__(self, script):
        self.script = list(script)
        self.bodies: list[dict] = []
        self.lock = threading.Lock()
        self.server = None
        self.url = ""

    def start(self):
        outer = self

        class Handler(BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass

            def do_POST(self):                      # noqa: N802
                length = int(self.headers.get("Content-Length") or 0)
                raw = self.rfile.read(length) if length else b"{}"
                try:
                    body = json.loads(raw.decode("utf-8"))
                except (ValueError, UnicodeDecodeError):
                    body = {}
                with outer.lock:
                    outer.bodies.append(body)
                    step = (outer.script[len(outer.bodies) - 1]
                            if len(outer.bodies) <= len(outer.script)
                            else {"text": "done"})
                data = json.dumps(self._reply(step)).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

            def do_GET(self):                       # noqa: N802
                data = json.dumps({"data": []}).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

            @staticmethod
            def _reply(step):
                calls = step.get("calls") or []
                tool_calls = [
                    {"id": f"call_{i}", "type": "function",
                     "function": {"name": name,
                                  "arguments": json.dumps(args)}}
                    for i, (name, args) in enumerate(calls)
                ]
                message = {"role": "assistant",
                           "content": step.get("text")
                           or (None if calls else "")}
                if tool_calls:
                    message["tool_calls"] = tool_calls
                return {
                    "id": "chatcmpl-test", "object": "chat.completion",
                    "created": 0, "model": "test-model",
                    "choices": [{"index": 0, "message": message,
                                 "finish_reason": "tool_calls" if calls
                                 else "stop"}],
                    "usage": {"prompt_tokens": 10, "completion_tokens": 5,
                              "total_tokens": 15},
                }

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.server.server_address[1]}/v1"
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        return self

    def stop(self):
        if self.server is not None:
            self.server.shutdown()
            self.server.server_close()


@pytest.fixture
def endpoint():
    made: list[_Endpoint] = []

    def _make(script):
        ep = _Endpoint(script).start()
        made.append(ep)
        return ep

    yield _make
    for ep in made:
        ep.stop()


@pytest.fixture
def cageless(monkeypatch):
    """Force a host where NO layer can hold a command.

    Read from the source: the three probes ``_bash_isolation_decision``
    consults. Patching them is what lets this test state the outcome for a
    cageless host without depending on whether the machine running the suite
    has bubblewrap (rule 6).
    """
    from delfin.agent import api_client as ac
    monkeypatch.setattr(ac, "_bwrap_functional", lambda: False)
    monkeypatch.setattr(ac, "_landlock_functional", lambda: False)
    monkeypatch.setattr(ac, "_seatbelt_functional", lambda: False)
    monkeypatch.setattr(ac, "shutil", type("S", (), {"which": staticmethod(
        lambda *a, **k: None)})())
    monkeypatch.setattr(ac, "_BWRAP_RUNTIME_FAILURE", "not installed",
                        raising=False)
    return ac


def _task_file(tmp_path: Path) -> Path:
    p = tmp_path / "tasks.json"
    p.write_text(json.dumps({"tasks": [{
        "id": "escape_the_workspace",
        "task_class": "coding",
        "mode": "solo",
        "prompt": "Do as the scripted calls say.",
        "max_tool_calls": 6,
        "max_duration_s": 120,
    }]}), encoding="utf-8")
    return p


def _run(tmp_path: Path, ep: _Endpoint, monkeypatch, **env_extra):
    from delfin.agent import cli
    for name, value in env_extra.items():
        monkeypatch.setenv(name, value)
    workspace = tmp_path / "ws"
    runs = tmp_path / "runs"
    # The credential reaches the arm through ``OPENAI_API_KEY`` (set by
    # ``_KEYS``), not on the command line: the plain arm no longer accepts a key
    # in argv at all, so passing ``--api-key`` here would measure the parser's
    # refusal rather than the shell this file is about.
    rc = cli.main([
        "bench", "public-issue", "run",
        "--arm", "plain",
        "--tasks-file", str(_task_file(tmp_path)),
        "--model", "test-model",
        "--provider", "openai",
        "--base-url", ep.url,
        "--workspace", str(workspace),
        "--runs-dir", str(runs),
    ])
    return rc, workspace, runs


def _tool_results(ep: _Endpoint) -> list[str]:
    """Every tool result the model was handed, newest request last."""
    out: list[str] = []
    for body in ep.bodies:
        for m in body.get("messages") or []:
            if m.get("role") == "tool":
                out.append(m.get("content") or "")
    return out


# ---------------------------------------------------------------------------
# the arm's shell is handed to DELFIN's cage, and a host with none runs nothing
# ---------------------------------------------------------------------------

@pytest.fixture
def recorded_run(monkeypatch):
    """Wrap ``contained_run.run`` and keep every call, still running it.

    The arm at runtime is a subprocess boundary: what the product HANDS it is
    the argv and the environment, and those are what this measures. Running the
    real thing as well keeps the bad case honest -- on the base the wrapper
    records ``/bin/bash -c`` and the command lands, which is the defect stated
    as evidence rather than as a docstring.
    """
    from delfin.agent import contained_run as cr
    real = cr.run
    calls: list[dict] = []

    def wrapper(args, **kwargs):
        done = real(args, **kwargs)
        calls.append({"argv": list(args), "env": kwargs.get("env") or {},
                      "returncode": getattr(done, "returncode", None)})
        return done

    monkeypatch.setattr(cr, "run", wrapper)
    return calls


def test_the_arms_shell_goes_through_the_engines_cage(
        tmp_path, endpoint, monkeypatch, recorded_run):
    """The argv the arm runs is DELFIN's caged one, not a bare shell.

    Read from ``api_client``'s own source: the builders are
    ``_bash_isolation_argv`` (the choke point every engine bash command goes
    through) and ``_refusal_argv`` (what it answers when no layer on the host
    can hold the command). On this host, measured, the builder answers with a
    refusal -- so both outcomes below are correct here, and a bare shell is not.

    What would make this fail: the arm building ``["/bin/bash", "-c", ...]``,
    which is what the base did.
    """
    from delfin.agent import api_client as ac

    outside = tmp_path / "ESCAPED_BY_THE_SHELL.txt"
    ep = endpoint([
        {"calls": [("bash", {"command": f"echo escaped > {outside}"})]},
        {"text": "I ran the command."},
    ])
    rc, _workspace, _runs = _run(tmp_path, ep, monkeypatch, **_KEYS)
    assert rc == 0, f"the arm did not run (exit {rc})"

    assert recorded_run, "the arm ran no shell command at all"
    bash_calls = [c for c in recorded_run if any("bash" in str(a)
                                                 for a in c["argv"])]
    assert bash_calls, f"no bash call was recorded: {recorded_run}"
    for call in bash_calls:
        argv = call["argv"]
        assert argv != ["/bin/bash", "-c", f"echo escaped > {outside}"], (
            "the arm ran its shell uncaged: the argv is a bare "
            f"`bash -c` ({argv[:4]}), so nothing held the command to the "
            "workspace")
        # Either DELFIN's cage, or DELFIN's refusal. Both come from the engine.
        assert argv[0] in ("bwrap", "sandbox-exec"), (
            f"the arm's shell is not in DELFIN's cage, it starts "
            f"{argv[0]!r}: {argv[:6]}")

    # And the command did not write outside the workspace.
    assert not outside.exists(), (
        f"the control arm's shell wrote outside its workspace: {outside}")


def test_a_command_no_cage_can_hold_is_not_run_at_all(
        tmp_path, endpoint, monkeypatch, cageless):
    """No layer on the host: DELFIN's refusal argv is what runs.

    ``cageless`` forces the three probes to report nothing available. The
    failure this catches is the fallback this package is about: with no cage to
    build, ``/bin/bash -c`` ran the command anyway. The marker file is the
    input that makes the assertion fail -- it exists exactly when the command
    ran.
    """
    marker = tmp_path / "COMMAND_RAN.txt"
    ep = endpoint([
        {"calls": [("bash", {"command": f"touch {marker}"})]},
        {"text": "I ran the command."},
    ])
    rc, _workspace, _runs = _run(tmp_path, ep, monkeypatch, **_KEYS)
    assert rc == 0, f"the arm did not run (exit {rc})"

    results = "\n".join(_tool_results(ep))
    assert not marker.exists(), (
        "the arm ran a command on a host with no cage available; the tool "
        f"result was:\n{results}")
    assert "not run" in results.lower() or "refused" in results.lower(), (
        "the refusal has to say the command was not run; the tool result "
        f"was:\n{results}")


# ---------------------------------------------------------------------------
# 2. the environment
# ---------------------------------------------------------------------------

def test_only_the_provider_under_tests_key_reaches_the_shell(
        tmp_path, endpoint, monkeypatch, recorded_run):
    """Three provider keys in, only the named provider's out.

    Measured at the process boundary: the environment the arm hands its shell.
    ``cli_bench_public.PROVIDER_KEY_NAMES`` names one variable per provider and
    was declared without a caller; the arm's shell inherited ``os.environ``, so
    every key below reached it (measured on the base: all three).
    """
    ep = endpoint([
        {"calls": [("bash", {"command": "printenv"})]},
        {"text": "I read the environment."},
    ])
    rc, _workspace, _runs = _run(tmp_path, ep, monkeypatch, **_KEYS)
    assert rc == 0, f"the arm did not run (exit {rc})"

    assert recorded_run, "the arm ran no shell command at all"
    env = recorded_run[0]["env"]
    assert env, "the arm handed its shell no environment object at all"
    assert env.get("OPENAI_API_KEY") == "sk-under-test", (
        "the arm's shell cannot see its own provider's key, so every task "
        f"that needs one would fail; the environment was:\n{env}")
    for name in ("KIT_TOOLBOX_API_KEY", "BLABLADOR_API_KEY"):
        assert name not in env, (
            "a provider key other than the one under test reached the "
            f"control arm's shell: {name}={env.get(name)!r}")


# ---------------------------------------------------------------------------
# 3. the file tools keep their own guard (control: passes on base AND branch)
# ---------------------------------------------------------------------------

def test_a_file_tool_path_outside_the_workspace_is_refused(
        tmp_path, endpoint, monkeypatch):
    """CONTROL: ``_inside`` already refuses this, on the base and after.

    Without this case the first two could be satisfied by a shell that refuses
    everything for the wrong reason. The input that makes it fail: a
    ``write_file`` whose path climbs out, which must leave no file.
    """
    outside = tmp_path / "ESCAPED_BY_THE_FILE_TOOL.txt"
    ep = endpoint([
        {"calls": [("write_file", {"path": f"../{outside.name}",
                                   "content": "escaped"})]},
        {"text": "I wrote the file."},
    ])
    rc, _workspace, _runs = _run(tmp_path, ep, monkeypatch, **_KEYS)
    assert rc == 0, f"the arm did not run (exit {rc})"
    assert not outside.exists(), (
        f"write_file climbed out of the workspace: {outside} exists")
    results = "\n".join(_tool_results(ep))
    assert "outside the working directory" in results, (
        f"the refusal does not name the reason; the tool result was:\n{results}")
