#!/usr/bin/env python
"""One prompt, one answer, no model: the smallest SDK example.

Starts the agent worker the way the TUI does, speaks the session protocol
(JSON-RPC 2.0, one object per line) to it over its pipes, sends one prompt
and prints what the turn streamed back.

``--fake`` runs the scripted engine (``delfin.agent.service.fake_engine``)
instead of a model, so the example runs anywhere, with no key and no
network. Without it the worker builds the real engine and needs a
configured provider.

Run from the repository root:

    python examples/sdk/one_shot.py --fake
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


def worker_process(fake: bool, cwd: Path) -> subprocess.Popen:
    """The worker, as the window starts it: one session over the protocol."""
    cmd = [sys.executable, "-m", "delfin.agent.service.worker",
           "--cwd", str(cwd)]
    if fake:
        cmd += ["--fake"]
    return subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            text=True)


def send(stdin, msg_id: int, method: str, params: dict) -> None:
    stdin.write(json.dumps({"jsonrpc": "2.0", "id": msg_id,
                            "method": method, "params": params}) + "\n")
    stdin.flush()


def response(proc, msg_id: int) -> dict:
    """The answer to this request: notifications (worker.ready, session.info,
    the streamed turn events) come between a request and its answer, so
    read until the line with this id arrives."""
    for line in proc.stdout:
        message = json.loads(line)
        if message.get("id") == msg_id and "method" not in message:
            return message
    raise ConnectionError("the worker closed the connection")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fake", action="store_true",
                        help="scripted turns, no model and no key needed")
    parser.add_argument("--cwd", default="",
                        help="the session's workspace (default: here)")
    parser.add_argument("--prompt", default="hello there",
                        help="the one prompt to send")
    args = parser.parse_args()

    workspace = Path(args.cwd or Path.cwd()).resolve()
    proc = worker_process(args.fake, workspace)

    # hello: the worker answers with the session's own record.
    send(proc.stdin, 1, "initialize", {"protocolVersion": 1})
    init = response(proc, 1)
    session = init["result"]["session"]
    print(f"session {session['sessionId'][:8]} in {session['workspace']} "
          f"(provider: {session['provider']})")

    # One prompt; the answer is the turn's text events.
    send(proc.stdin, 2, "session.prompt", {"text": args.prompt})
    for line in proc.stdout:
        event = json.loads(line)
        if event.get("method") != "event":
            continue
        params = event["params"]
        if params["type"] == "text.delta":
            print(params["delta"], end="", flush=True)
        elif params["type"] == "turn.ended":
            print()
            break
        elif params["type"] == "session.ended":
            break

    send(proc.stdin, 3, "session.shutdown", {"ifIdle": True})
    proc.stdin.close()
    code = proc.wait()
    print(f"exit: {code}")
    return code


if __name__ == "__main__":
    sys.exit(main())
