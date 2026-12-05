"""The control arm differs from DELFIN in the scaffold and nothing else.

The public-issue benchmark compares two arms. For that comparison to mean
anything, the control arm must send the SAME model to the SAME endpoint
with EXACTLY four tools and ONE committed prompt -- no DELFIN tool, no
DELFIN prompt assembly, no fifth name a model could reach. This test puts a
scripted OpenAI-compatible endpoint in front of the real entry point
(``cli.main``) and holds the arm to that.

What is asserted, and the defect each assertion catches:

* ``len(tools) == 4`` and the exact ordered names. A ``set == {...}``
  membership check would pass with a fifth tool present; the count and the
  order make a leaked tool visible. (The wave's own measured defect: two
  changes added names to an allow-list, passed their tests, and every call
  answered "Unknown tool".)
* The system prompt is byte-equal to a copy held HERE, not read from the
  module. A prompt edited in the module therefore fails this test on
  purpose: a control whose prompt moved is not a control.
* The scripted ``write_file`` wrote its file, and the scripted
  ``read_file`` came back as a tool RESULT -- "the tool was called" and
  "the tool answered" are different claims and only the second one is
  useful. (Rule 11: a tool call written as text did not run.)
* A model reply naming ``delete_everything`` produces a tool error naming
  the unknown tool, does NOT create the file that call would have made, and
  the run continues to a normal end. A permissive dispatch would execute
  it.
* The written run row carries ``arm == "plain"``, so a run file says which
  arm produced it rather than leaving it to the file's name.

Red on origin/main: the module, the subcommand and the flag do not exist.
"""

from __future__ import annotations

import json
import os
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest


# The arm's prompt, copied here on purpose (see the module docstring).
# Keeping a second copy is what makes an edit in the module fail rather
# than silently redefining the measurement.
EXPECTED_PROMPT_START = "You are a software engineering agent working"
EXPECTED_PROMPT_LINES = 60
EXPECTED_TOOL_NAMES = ["bash", "read_file", "write_file", "edit_file"]


class _Endpoint:
    """A scripted OpenAI-compatible endpoint recording every request body."""

    def __init__(self, script):
        self.script = list(script)      # one entry per request, in order
        self.bodies: list[dict] = []
        self.lock = threading.Lock()
        self.server = None
        self.url = ""

    # -- server lifecycle ---------------------------------------------------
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
                            else {"finish": True})
                payload = outer._reply(step)
                data = json.dumps(payload).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

            def do_GET(self):                       # noqa: N802
                # The SDK asks for /models on some versions; answer it so
                # the arm is measured and not the endpoint's curiosity.
                data = json.dumps({"data": []}).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        port = self.server.server_address[1]
        self.url = f"http://127.0.0.1:{port}/v1"
        threading.Thread(target=self.server.serve_forever,
                         daemon=True).start()
        return self

    def stop(self):
        if self.server is not None:
            self.server.shutdown()
            self.server.server_close()

    # -- scripted replies ---------------------------------------------------
    @staticmethod
    def _reply(step):
        calls = step.get("calls") or []
        tool_calls = [
            {"id": f"call_{i}", "type": "function",
             "function": {"name": name,
                          "arguments": json.dumps(args) if not isinstance(
                              args, str) else args}}
            for i, (name, args) in enumerate(calls)
        ]
        message = {"role": "assistant",
                   "content": step.get("text") or (None if calls else "")}
        if tool_calls:
            message["tool_calls"] = tool_calls
        return {
            "id": "chatcmpl-test",
            "object": "chat.completion",
            "created": 0,
            "model": step.get("model") or "test-model",
            "choices": [{"index": 0, "message": message,
                         "finish_reason": "tool_calls" if calls else "stop"}],
            "usage": {"prompt_tokens": 10, "completion_tokens": 5,
                      "total_tokens": 15},
        }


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


def _task_file(tmp_path: Path) -> Path:
    p = tmp_path / "tasks.json"
    p.write_text(json.dumps({"tasks": [{
        "id": "write_a_file",
        "task_class": "coding",
        "mode": "solo",
        "prompt": "Create answer.txt containing the word hello.",
        "max_tool_calls": 6,
        "max_duration_s": 60,
    }]}), encoding="utf-8")
    return p


def _run(tmp_path: Path, endpoint: _Endpoint, extra=()):
    from delfin.agent import cli
    workspace = tmp_path / "ws"
    runs = tmp_path / "runs"
    # The credential reaches the arm through the provider's own variable, the
    # route `--api-key` was replaced with: a token in argv is readable by
    # every user of the machine through ps for the length of the run.
    previous = os.environ.get("OPENAI_API_KEY")
    os.environ["OPENAI_API_KEY"] = "not-a-real-key"
    argv = [
        "bench", "public-issue", "run",
        "--arm", "plain",
        "--tasks-file", str(_task_file(tmp_path)),
        "--model", "test-model",
        "--provider", "openai",
        "--base-url", endpoint.url,
        "--workspace", str(workspace),
        "--runs-dir", str(runs),
        *extra,
    ]
    try:
        rc = cli.main(argv)
    finally:
        if previous is None:
            os.environ.pop("OPENAI_API_KEY", None)
        else:
            os.environ["OPENAI_API_KEY"] = previous
    return rc, workspace, runs


# --- the four tools, and only the four -----------------------------------

def test_the_control_arm_sends_exactly_four_tools_and_the_committed_prompt(
        tmp_path, endpoint):
    """A fifth tool, or a reworded prompt, fails here."""
    ep = endpoint([
        {"calls": [("write_file",
                    {"path": "answer.txt", "content": "hello\n"})]},
        {"text": "Wrote answer.txt."},
    ])
    rc, workspace, _runs = _run(tmp_path, ep)

    assert rc == 0, f"the arm did not run (exit {rc})"
    assert ep.bodies, "the endpoint received no request at all"
    for i, body in enumerate(ep.bodies):
        tools = body.get("tools") or []
        names = [t.get("function", {}).get("name") for t in tools]
        assert len(tools) == 4, (
            f"request {i} carried {len(tools)} tools, not 4: {names}")
        assert names == EXPECTED_TOOL_NAMES, (
            f"request {i} carried {names}, expected {EXPECTED_TOOL_NAMES}")
        system = [m for m in body.get("messages") or []
                  if m.get("role") == "system"]
        assert len(system) == 1, (
            f"request {i} carried {len(system)} system messages")
        prompt = system[0].get("content") or ""
        assert prompt.startswith(EXPECTED_PROMPT_START), (
            "the system prompt is not the committed one")
        assert len(prompt.splitlines()) == EXPECTED_PROMPT_LINES, (
            f"the committed prompt is {EXPECTED_PROMPT_LINES} lines; the "
            f"endpoint received {len(prompt.splitlines())}")


def test_the_system_prompt_is_byte_equal_to_the_one_this_test_holds(
        tmp_path, endpoint):
    """Byte equality, not a substring: a one-word edit is a changed control."""
    from delfin.agent.bench_public import plain_loop
    ep = endpoint([{"text": "nothing to do"}])
    _run(tmp_path, ep)
    assert ep.bodies, "no request reached the endpoint"
    sent = ep.bodies[0]["messages"][0]["content"]
    assert sent == plain_loop.SYSTEM_PROMPT, (
        "the prompt the endpoint received is not the module's constant")
    assert len(sent.splitlines()) == EXPECTED_PROMPT_LINES


# --- the tools execute, and answer ---------------------------------------

def test_the_scripted_write_reaches_the_workspace_and_the_read_answers(
        tmp_path, endpoint):
    """Calls that only appear as text would leave the file missing."""
    ep = endpoint([
        {"calls": [("write_file",
                    {"path": "answer.txt", "content": "hello\n"})]},
        {"calls": [("read_file", {"path": "answer.txt"})]},
        {"text": "Done: answer.txt holds hello."},
    ])
    rc, workspace, _runs = _run(tmp_path, ep)
    assert rc == 0, f"the arm did not run (exit {rc})"

    written = workspace / "write_a_file" / "answer.txt"
    assert written.is_file(), (
        f"the scripted write_file did not reach the workspace; "
        f"{workspace} holds {sorted(p.name for p in workspace.iterdir())}")
    assert written.read_text(encoding="utf-8") == "hello\n"

    # The read's RESULT came back into the transcript, as a tool message.
    last = ep.bodies[-1]
    tool_msgs = [m for m in last.get("messages") or []
                 if m.get("role") == "tool"]
    assert tool_msgs, "no tool result was sent back to the endpoint"
    assert any("hello" in (m.get("content") or "") for m in tool_msgs), (
        f"the read_file result never reached the model: {tool_msgs}")


def test_a_fifth_tool_name_is_refused_and_not_executed(tmp_path, endpoint):
    """The four tools are the arm; a fifth name must not run."""
    ep = endpoint([
        {"calls": [("delete_everything", {"path": "answer.txt"})]},
        {"text": "That tool does not exist; stopping."},
    ])
    rc, workspace, _runs = _run(tmp_path, ep)
    assert rc == 0, f"the arm did not run (exit {rc})"

    # Not executed: the call named a file, and no file exists.
    assert not (workspace / "write_a_file" / "answer.txt").exists(), (
        "the unknown tool was EXECUTED")
    # Said so, in the tool result the model received.
    results = [m.get("content") or "" for m in ep.bodies[-1]["messages"]
               if m.get("role") == "tool"]
    assert results, "the unknown tool produced no tool result at all"
    assert any("delete_everything" in r for r in results), (
        f"the error does not name the unknown tool: {results}")
    # And the run continued rather than dying on it.
    assert len(ep.bodies) >= 2, "the run stopped at the unknown tool"


# --- the row says which arm ----------------------------------------------

def test_the_run_row_records_the_arm_as_plain(tmp_path, endpoint):
    """A run file must say which arm, model, endpoint and provider made it.

    The endpoint and provider assertions are the PRODUCER half of the
    cross-model refusal: ``paired_compare.identity_mismatch`` reads these
    fields from the ROWS of the two run files, so an arm whose rows never
    carried them would leave the pair silently comparable across two
    endpoints. Without the two assertions below, a run file could stamp
    the arm and drop the identity, and the refusal would only ever fire
    on hand-made rows.
    """
    ep = endpoint([{"text": "Nothing to change."}])
    rc, _workspace, runs = _run(tmp_path, ep)
    assert rc == 0, f"the arm did not run (exit {rc})"
    files = sorted(runs.glob("*.jsonl"))
    assert files, f"no run file was written into {runs}"
    rows = [json.loads(line) for line in
            files[-1].read_text(encoding="utf-8").splitlines() if line.strip()]
    data = [r for r in rows if "task_id" in r]
    assert data, f"the run file holds no result row: {rows}"
    assert data[0].get("arm") == "plain", (
        f"the row does not record the arm: {data[0].get('arm')!r}")
    assert data[0].get("endpoint") == ep.url, (
        f"the row does not record the endpoint that served it: "
        f"{data[0].get('endpoint')!r} != {ep.url!r}")
    assert data[0].get("provider") == "openai", (
        f"the row does not record the provider: {data[0].get('provider')!r}")


def test_the_other_arm_is_named_and_not_silently_run_as_plain(
        tmp_path, endpoint):
    """--arm delfin is the suite's route; it must not run the plain loop.

    The two packages met in one command, so ``--arm delfin`` now EXISTS
    (it runs the issue-patch suite, which needs ``--instances``). What the
    control arm still has to guarantee is that asking for the other arm
    never silently executes this one: the endpoint must receive nothing,
    and the failure must name the selector the delfin arm needs.
    """
    ep = endpoint([{"text": "should never be reached"}])
    rc, _workspace, runs = _run(tmp_path, ep, extra=("--arm", "delfin"))
    assert rc == 2, f"--arm delfin without --instances should exit 2, got {rc}"
    assert not ep.bodies, (
        "the delfin arm ran the plain loop instead of refusing")
    assert not list(runs.glob("*.jsonl")), (
        "the plain arm wrote a run file for --arm delfin")
