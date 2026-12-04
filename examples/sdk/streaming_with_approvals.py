#!/usr/bin/env python
"""Streaming with approvals: a turn that asks, and the answer that waits.

The scripted engine plays an ``edit`` turn when the prompt names one: a
file edit whose diff needs approval before it runs (fake_engine.py's
``edit`` script). This example streams the answer's text as it arrives,
answers ``permission.asked`` through ``permission.reply`` -- the same
message the window sends -- and prints what the turn did.

The answer is the KEY the question offered: ``permission.asked`` carries
``options``, each with a ``key`` (the terminal's keys: "y" approves once).
A reply with a key that was not offered changes nothing -- the turn would
wait forever -- so this example picks from the options it was given.

``--fake`` runs the scripted engine, so the approval round-trip runs with
no model, no key and no network.

    python examples/sdk/streaming_with_approvals.py --fake
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path


def worker_process(fake: bool, cwd: Path) -> subprocess.Popen:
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
    """The answer to this request, skipping the notifications the worker
    sends between a request and its answer."""
    for line in proc.stdout:
        message = json.loads(line)
        if message.get("id") == msg_id and "method" not in message:
            return message
    raise ConnectionError("the worker closed the connection")


def offered_key(event: dict) -> str:
    """The key that approves once, from the options the event offered."""
    options = event.get("options") or []
    keys = [str(o.get("key") or "") for o in options if isinstance(o, dict)]
    return "y" if "y" in keys else (keys[0] if keys else "")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fake", action="store_true",
                        help="scripted turns, no model and no key needed")
    parser.add_argument("--cwd", default="",
                        help="the session's workspace (default: here)")
    parser.add_argument("--prompt", default="edit the file",
                        help="a prompt naming an edit (the scripted turn)")
    args = parser.parse_args()

    workspace = Path(args.cwd or Path.cwd()).resolve()
    proc = worker_process(args.fake, workspace)

    send(proc.stdin, 1, "initialize", {"protocolVersion": 1})
    init = response(proc, 1)
    print(f"session {init['result']['session']['sessionId'][:8]} ready")

    send(proc.stdin, 2, "session.prompt", {"text": args.prompt})
    answered = False
    msg_id = 2
    for line in proc.stdout:
        event = json.loads(line)
        if event.get("method") != "event":
            continue
        params = event["params"]
        kind = params["type"]
        if kind == "text.delta":
            print(params["delta"], end="", flush=True)
        elif kind == "permission.asked" and not answered:
            key = offered_key(params)
            print(f"\n[permission asked: {params.get('kind', 'tool')}, "
                  f"offering {' '.join(sorted({str(o.get('key', '')) for o in params.get('options') or [] if isinstance(o, dict)}))}]")
            # The same reply the window sends: one of the offered keys.
            send(proc.stdin, 3, "permission.reply",
                 {"requestId": params["requestId"], "choice": key})
            answered = True
        elif kind == "turn.ended":
            print(f"\nturn ended (approved: {answered})")
            break

    msg_id += 1
    send(proc.stdin, 4, "session.shutdown", {"ifIdle": True})
    proc.stdin.close()
    return proc.wait()


if __name__ == "__main__":
    sys.exit(main())
