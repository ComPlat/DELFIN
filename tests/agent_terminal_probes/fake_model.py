"""A scripted OpenAI-compatible endpoint, for driving the terminal offline.

Input: HTTP requests in the shape the ``ollama`` provider sends
(``POST /v1/chat/completions`` streamed or not, ``POST /api/show``,
``GET /api/tags``, ``GET /v1/models``). Output: replies chosen by a
marker in the LAST user message, so a test states the model's behaviour
in the prompt it types:

    do-bash <command>      one ``bash`` tool call, then a text answer
    do-bash-secret         a ``bash`` call carrying FAKE_SECRET in a header
    do-write <path> <text> one ``write_file`` tool call, then a text answer
    do-xyz <path>          one ``write_file`` call writing a water molecule
                           in XYZ format (a structure the chat draws in 3D)
    do-webfetch <url>      one ``web_fetch`` tool call, then a text answer
    do-md                  a markdown answer (heading, list, code block)
    do-slow                ~30 s of streamed text, for interrupt tests
    do-delay <s>           headers at once, then <s> seconds before the
                           first token (a connected endpoint prefilling)
    do-hold <s>            <s> seconds before the response headers (a
                           queued endpoint), then a short answer
    do-fail500 / do-fail401   the endpoint answers with that HTTP status
    do-cut                 the stream stops mid-answer, with no
                           ``finish_reason`` and no ``[DONE]``: the shape
                           a dropped connection leaves behind
    do-split               one tool call whose name and arguments are
                           spread over several chunks, the way a slow
                           provider streams them
    do-tool <name> <json>  one tool call of ANY name with the JSON object
                           as arguments, then a text answer; the generic
                           marker for tool families the carve kit drives
                           (a per-marker shortcut is only for the markers
                           above, which predate it)
    do-tools <json list>   several calls in one round: a JSON list of
                           {"tool": name, "args": {...}} objects
    anything else          "received L lines, C chars; last line: ..."

``POST /v1/messages`` answers in the Anthropic Messages shape (a
``content_block_delta`` stream and ``event:``-framed SSE), so the same
scripted steps drive the Anthropic client. It is the ONE fake endpoint
for every provider: a second fake would let the providers be measured
against different behaviours, which is the thing the contract suite is
asking about.

Every chat request is appended as one JSON line to ``$FAKE_MODEL_LOG``
when that is set, so a test can assert what reached the model (a pasted
block arriving whole, a cancelled turn never arriving) rather than
reading it back off the screen.

A test that replaces :func:`plan` may also answer
``{"tools": [{"tool": name, "args": dict}, ...]}`` -- one response carrying
several calls, the parallel calls a backend sends in one round -- and add
``"say": text`` to a tool step, streamed as content before the call(s), or
``"think": text`` to any streamed step, sent first as ``reasoning_content``
(the channel a reasoning model's thinking arrives on).

Rejected: a monkeypatched client inside the child. It skips the HTTP
layer, the streaming parser and the wait indicator, which are the parts
of a turn a terminal user actually experiences.
"""

from __future__ import annotations

import json
import os
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

MODEL = "fake-model"
FAKE_SECRET = "sk-live-FAKE0123456789abcdef"  # secret-guard: allow (synthetic DELFIN test sample)


def _last(messages: list[dict], role: str) -> dict | None:
    for msg in reversed(messages):
        if msg.get("role") == role:
            return msg
    return None


def _text_of(msg: dict | None) -> str:
    if not msg:
        return ""
    content = msg.get("content")
    if isinstance(content, list):
        return "".join(str(p.get("text", "")) for p in content
                       if isinstance(p, dict))
    return str(content or "")


def plan(messages: list[dict]) -> dict:
    """What to answer: {"text": str} | {"tool": name, "args": dict}
    | {"status": int} | {"slow": True}."""
    if messages and messages[-1].get("role") == "tool":
        # Only a size: an answer quoting the result would put tool output
        # on screen as ANSWER text, and a test about how the terminal draws
        # the result could no longer tell the two apart.
        return {"text": f"Tool finished ({len(_text_of(messages[-1]))} "
                        "chars came back)."}
    user = _text_of(_last(messages, "user"))
    # The engine may append notes after the typed text; the marker is the
    # first one in the message.
    for line in user.splitlines():
        s = line.strip()
        if s == "do-bash-secret":
            # A credential the user never typed, so any copy of it on the
            # screen was put there by the terminal, not echoed from input.
            # At the END of a short command: a middle-truncated headline
            # keeps the tail, so this is where a narrow line still shows it.
            return {"tool": "bash", "args": {"command": (
                'curl -sH "Authorization: Bearer ' + FAKE_SECRET + '" x')}}
        if s.startswith("do-webfetch "):
            return {"tool": "web_fetch", "args": {"url": s[12:].strip()}}
        if s.startswith("do-bash "):
            return {"tool": "bash", "args": {"command": s[8:]}}
        if s.startswith("do-write "):
            _, path, *rest = s.split(" ", 2)
            return {"tool": "write_file",
                    "args": {"path": path, "content": (rest[0] if rest else "")
                             + "\n"}}
        if s.startswith("do-xyz "):
            return {"tool": "write_file",
                    "args": {"path": s[7:].strip() or "water.xyz",
                             "content": "3\nwater\nO 0.000 0.000 0.117\n"
                                        "H 0.000 0.757 -0.467\nH 0.000 -0.757 -0.467\n"}}
        if s == "do-remember" or s.startswith("do-remember "):
            # The call the live failure showed: a person said "merk dir
            # das", the model chose type=finding outside a swarm run.
            return {"tool": "remember",
                    "args": {"text": "Der Anwender ist ein schneller "
                                     "Kaffee-Trinker.",
                             "type": "finding"}}
        if s == "do-md":
            return {"text": "# Result\n\n- **first** point\n- second point\n\n"
                            "```python\nprint('hi')\n```\n"}
        if s == "do-slow":
            return {"slow": True}
        if s.startswith(("do-delay ", "do-hold ")):
            word, _, secs = s.partition(" ")
            try:
                wait = max(0.0, min(120.0, float(secs)))
            except ValueError:
                wait = 0.0
            key = "delay" if word == "do-delay" else "hold"
            return {"text": f"answered after {secs.strip()} s", key: wait}
        if s in ("do-fail500", "do-fail401"):
            return {"status": int(s[7:])}
        if s.startswith("do-fail") and s[7:].isdigit():
            return {"status": int(s[7:])}
        if s == "do-cut":
            return {"text": "the answer that never finished", "cut": True}
        if s == "do-split":
            return {"tool": "bash", "args": {"command": "echo split"},
                    "split": True}
        if s.startswith("do-tool "):
            return _tool_marker(s[8:])
        if s.startswith("do-tools "):
            return _tools_marker(s[9:])
    typed = typed_part(user)
    lines = typed.splitlines() or [""]
    return {"text": f"received {len(lines)} lines, {len(typed)} chars; "
                    f"last line: {lines[-1][:40]}"}


# Blocks the engine appends after what was typed (context status, file
# references, the CPU budget). Counting them would make "received N lines"
# describe the harness instead of the input.
_APPENDED = ("\n\nFiles referenced:", "\n\n# Context status",
             "\n\nThis session may use")


def typed_part(user: str) -> str:
    cut = len(user)
    for mark in _APPENDED:
        at = user.find(mark)
        if at != -1:
            cut = min(cut, at)
    return user[:cut]


def _tool_marker(rest: str) -> dict:
    """``do-tool <name> <json-args>`` -> one scripted tool call.

    Fail closed: bad JSON, a missing arguments object or a missing name
    is an answer that SAYS the marker was malformed, never a silent text
    reply the scenario would score as a pass.
    """
    name, sep, args = rest.strip().partition(" ")
    if not name or not sep:
        return {"text": "malformed do-tool marker: expected "
                        "'do-tool <name> <json-args>'"}
    try:
        parsed = json.loads(args)
    except ValueError as exc:
        return {"text": f"malformed do-tool arguments: {exc}"}
    if not isinstance(parsed, dict):
        return {"text": "malformed do-tool marker: arguments must be "
                        "a JSON object"}
    return {"tool": name, "args": parsed}


def _tools_marker(rest: str) -> dict:
    """``do-tools <json list>`` -> several calls in one round.

    The list shape is ``[{"tool": name, "args": {...}}, ...]`` -- the
    same objects ``plan`` may return under ``"tools"`` when a test
    replaces it. Fail closed like :func:`_tool_marker`.
    """
    rest = rest.strip()
    try:
        parsed = json.loads(rest)
    except ValueError as exc:
        return {"text": f"malformed do-tools marker: {exc}"}
    if not isinstance(parsed, list) or not parsed:
        return {"text": "malformed do-tools marker: expected a non-empty "
                        "JSON list of {tool, args} objects"}
    calls = []
    for item in parsed:
        if not isinstance(item, dict) or not isinstance(item.get("tool"), str) \
                or not isinstance(item.get("args"), dict):
            return {"text": "malformed do-tools marker: every entry must "
                            "be {\"tool\": name, \"args\": {...}}"}
        calls.append({"tool": item["tool"], "args": item["args"]})
    return {"tools": calls}


class _Handler(BaseHTTPRequestHandler):
    def log_message(self, *_args) -> None:     # keep the pty clean
        pass

    def _json(self, code: int, body: dict) -> None:
        data = json.dumps(body).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self) -> None:                   # noqa: N802
        if self.path.startswith("/api/tags"):
            self._json(200, {"models": [{"name": MODEL}]})
        elif self.path.startswith("/v1/models"):
            self._json(200, {"object": "list",
                             "data": [{"id": MODEL, "object": "model"}]})
        else:
            self._json(404, {"error": "not found"})

    def do_POST(self) -> None:                  # noqa: N802
        length = int(self.headers.get("Content-Length") or 0)
        try:
            body = json.loads(self.rfile.read(length) or b"{}")
        except ValueError:
            body = {}
        if self.path.startswith("/api/show"):
            self._json(200, {"model_info": {"fake.context_length": 32768},
                             "capabilities": ["completion", "tools"]})
            return
        if not self.path.endswith("/chat/completions"):
            if self.path.rstrip("/").endswith("/messages"):
                self._anthropic(plan(body.get("messages") or []))
                return
            self._json(404, {"error": "not found"})
            return
        messages = body.get("messages") or []
        step = plan(messages)
        log = self.server.log_path or os.environ.get("FAKE_MODEL_LOG")
        if log:
            with open(log, "a", encoding="utf-8") as fh:
                fh.write(json.dumps({"last_user": _text_of(
                    _last(messages, "user")), "plan": step,
                    "n_messages": len(messages),
                    # Whether the request carried a tool surface at all. A
                    # round asked to ANSWER without tools is otherwise
                    # indistinguishable in this log from one that could
                    # have called them again, and "the harness withdrew
                    # the tools" is a property of the wire, not of the
                    # messages.
                    "tools_advertised": bool(body.get("tools")),
                    "tool_result": (_text_of(messages[-1])
                                    if messages and messages[-1].get("role")
                                    == "tool" else None)}) + "\n")
        if "status" in step:
            self._json(step["status"], {"error": {
                "message": f"scripted HTTP {step['status']}",
                "type": "scripted"}})
            return
        if step.get("hold"):
            time.sleep(step["hold"])
        if body.get("stream"):
            self._stream(step)
        else:
            self._whole(step)

    # -- answers -----------------------------------------------------------

    @staticmethod
    def _calls(step: dict) -> list[dict]:
        """The step's tool calls in the wire shape, in order: one for
        ``tool``, several for ``tools``, none for a text step."""
        if "tools" in step:
            pairs = [(c["tool"], c["args"]) for c in step["tools"]]
        elif "tool" in step:
            pairs = [(step["tool"], step["args"])]
        else:
            pairs = []
        return [{"id": f"call_{i + 1}", "type": "function",
                 "function": {"name": name, "arguments": json.dumps(args)}}
                for i, (name, args) in enumerate(pairs)]

    def _whole(self, step: dict) -> None:
        msg: dict = {"role": "assistant", "content": step.get("text", "")}
        finish = "stop"
        calls = self._calls(step)
        if calls:
            msg = {"role": "assistant", "content": step.get("say"),
                   "tool_calls": calls}
            finish = "tool_calls"
        if step.get("slow"):
            time.sleep(30)
            msg["content"] = "slow answer done"
        self._json(200, {"id": "x", "object": "chat.completion",
                         "created": 0, "model": MODEL,
                         "choices": [{"index": 0, "message": msg,
                                      "finish_reason": finish}],
                         "usage": {"prompt_tokens": 100,
                                   "completion_tokens": 10,
                                   "total_tokens": 110}})

    def _chunk(self, delta: dict, finish=None, usage=None) -> None:
        body = {"id": "x", "object": "chat.completion.chunk", "created": 0,
                "model": MODEL,
                "choices": [{"index": 0, "delta": delta,
                             "finish_reason": finish}]}
        if usage is not None:
            body["usage"] = usage
        self.wfile.write(b"data: " + json.dumps(body).encode() + b"\n\n")
        self.wfile.flush()

    def _split_calls(self, calls: list[dict]) -> None:
        """One tool call per chunk, in name-then-arguments pieces.

        A provider streams the function name first and the arguments as a
        JSON string that arrives in fragments; a client that treats each
        chunk as a whole call makes a nameless call with half an argument
        string. ``split`` scripts exactly that, so the contract can ask
        whether the fragments are assembled.
        """
        for i, call in enumerate(calls):
            fn = call.get("function") or {}
            name = str(fn.get("name") or "")
            args = str(fn.get("arguments") or "")
            self._chunk({"tool_calls": [{
                "index": i, "id": call.get("id"), "type": "function",
                "function": {"name": name, "arguments": ""}}]})
            for j in range(0, len(args), 7):
                self._chunk({"tool_calls": [{
                    "index": i,
                    "function": {"arguments": args[j:j + 7]}}]})

    def _stream(self, step: dict) -> None:
        self.send_response(200)
        self.send_header("Content-Type", "text/event-stream")
        self.end_headers()
        usage = {"prompt_tokens": 100, "completion_tokens": 10,
                 "total_tokens": 110}
        try:
            self._chunk({"role": "assistant"})
            if step.get("delay"):
                time.sleep(step["delay"])
            if step.get("think"):
                self._chunk({"reasoning_content": step["think"]})
            calls = self._calls(step)
            if calls:
                if step.get("say"):
                    self._chunk({"content": step["say"]})
                if step.get("split"):
                    self._split_calls(calls)
                else:
                    self._chunk({"tool_calls": [dict(c, index=i)
                                                for i, c in enumerate(calls)]})
                self._chunk({}, finish="tool_calls", usage=usage)
            elif step.get("slow"):
                for i in range(60):
                    self._chunk({"content": f"word{i} "})
                    time.sleep(0.5)
                self._chunk({}, finish="stop", usage=usage)
            else:
                text = step.get("text", "")
                for i in range(0, len(text), 16):
                    self._chunk({"content": text[i:i + 16]})
                if step.get("cut"):
                    # The connection dies mid-answer: a frame is written and
                    # cut off before its terminating blank line, and no
                    # ``[DONE]`` sentinel follows. Both a clean close after
                    # the last frame and a close inside one are shapes a real
                    # drop produces; the half frame is the one that cannot be
                    # mistaken for a legitimate end of stream.
                    partial = (b'data: {"id": "x", "object": '
                               b'"chat.completion.chunk", "created": 0, '
                               b'"model": "fake-model", "choices": [{"index": '
                               b'0, "delta": {"content": "and then')
                    self.wfile.write(partial)
                    self.wfile.flush()
                    self.close_connection = True
                    return
                self._chunk({}, finish="stop", usage=usage)
            self.wfile.write(b"data: [DONE]\n\n")
            self.wfile.flush()
        except (BrokenPipeError, ConnectionResetError):
            pass                                # the client walked away

    # -- the Anthropic Messages shape ---------------------------------------

    def _event(self, name: str, body: dict) -> None:
        payload = f"event: {name}\ndata: {json.dumps(body)}\n\n".encode()
        self.wfile.write(payload)
        self.wfile.flush()

    def _anthropic(self, step: dict) -> None:
        """Stream one scripted step in the Messages API's own event shape.

        The same ``step`` the OpenAI route answers, so a contract asserted
        for one provider is asserted against the same script for the other.
        """
        if "status" in step:
            self._json(step["status"], {"type": "error", "error": {
                "type": "scripted_error",
                "message": f"scripted HTTP {step['status']}"}})
            return
        if step.get("hold"):
            time.sleep(step["hold"])
        self.send_response(200)
        self.send_header("Content-Type", "text/event-stream")
        self.end_headers()
        calls = self._calls(step)
        try:
            self._event("message_start", {
                "type": "message_start",
                "message": {"id": "msg_fake", "type": "message",
                            "role": "assistant", "model": MODEL,
                            "content": [], "stop_reason": None,
                            "usage": {"input_tokens": 100,
                                      "output_tokens": 1,
                                      # The live API states these on every
                                      # message, so the faithful script
                                      # does too. Omitting them is the
                                      # defect the contract records as a
                                      # strict xfail: the SDK models a
                                      # missing field as None, and
                                      # ``api_client`` adds it straight
                                      # out of the response.
                                      "cache_creation_input_tokens": 0,
                                      "cache_read_input_tokens": 0}}})
            self._event("content_block_start", {
                "type": "content_block_start", "index": 0,
                "content_block": {"type": "text", "text": ""}})
            text = step.get("say") or step.get("text", "")
            for i in range(0, len(text), 16):
                self._event("content_block_delta", {
                    "type": "content_block_delta", "index": 0,
                    "delta": {"type": "text_delta", "text": text[i:i + 16]}})
            self._event("content_block_stop",
                        {"type": "content_block_stop", "index": 0})
            for i, call in enumerate(calls):
                fn = call.get("function") or {}
                self._event("content_block_start", {
                    "type": "content_block_start", "index": i + 1,
                    "content_block": {"type": "tool_use", "id": call.get("id"),
                                      "name": fn.get("name", ""),
                                      "input": {}}})
                # The arguments arrive as a JSON STRING in fragments; this is
                # the same split the OpenAI route scripts.
                args = str(fn.get("arguments") or "")
                for j in range(0, len(args), 7):
                    self._event("content_block_delta", {
                        "type": "content_block_delta", "index": i + 1,
                        "delta": {"type": "input_json_delta",
                                  "partial_json": args[j:j + 7]}})
                self._event("content_block_stop",
                            {"type": "content_block_stop", "index": i + 1})
            if step.get("cut"):
                self.wfile.flush()
                self.close_connection = True
                return
            self._event("message_delta", {
                "type": "message_delta",
                "delta": {"stop_reason": "tool_use" if calls else "end_turn"},
                "usage": {"output_tokens": 10}})
            self._event("message_stop", {"type": "message_stop"})
        except (BrokenPipeError, ConnectionResetError):
            pass


def serve(port: int = 0, log_path: str = "") -> tuple[ThreadingHTTPServer, int]:
    """Start the endpoint on 127.0.0.1 in a daemon thread; (server, port)."""
    server = ThreadingHTTPServer(("127.0.0.1", port), _Handler)
    server.log_path = log_path
    server.daemon_threads = True
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server, server.server_address[1]


if __name__ == "__main__":
    _srv, _port = serve(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    print(_port, flush=True)
    threading.Event().wait()
