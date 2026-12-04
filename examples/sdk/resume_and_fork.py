#!/usr/bin/env python
"""Resume and fork: a session saved, then continued two ways.

The scripted engine plays a turn and the worker saves it
(``--fake-save``, the same store a real session uses). This example
resumes that session under its own id, then forks it -- the fork continues
under a NEW id while the original stays where it was
(``session_store.fork_session``, reached by the worker's ``--fork-session``).

``--fake`` runs the scripted engine: no model, no key, no network.

    python examples/sdk/resume_and_fork.py --fake
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def worker(fake: bool, cwd: Path, extra: list[str], env: dict) -> subprocess.Popen:
    cmd = [sys.executable, "-m", "delfin.agent.service.worker",
           "--cwd", str(cwd), *extra]
    if fake:
        cmd += ["--fake"]
    return subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            text=True, env=env)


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


def run_prompt(proc, prompt: str, msg_id: int) -> None:
    """One prompt, streamed to stdout until the turn ends."""
    send(proc.stdin, msg_id, "session.prompt", {"text": prompt})
    for line in proc.stdout:
        event = json.loads(line)
        if event.get("method") == "event" and event["params"]["type"] in (
                "text.delta", "turn.ended"):
            if event["params"]["type"] == "text.delta":
                print(event["params"]["delta"], end="", flush=True)
            else:
                print()
                break


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fake", action="store_true",
                        help="scripted turns, no model and no key needed")
    parser.add_argument("--cwd", default="",
                        help="the session's workspace (default: here)")
    parser.add_argument("--prompt", default="hello there",
                        help="the prompt the first session answers")
    args = parser.parse_args()

    workspace = Path(args.cwd or Path.cwd()).resolve()

    # The worker resolves every sink from $HOME (state_paths.py reads it
    # at import), so run as documented the two sessions land in the
    # operator's real ~/.delfin/agent_sessions -- measured, that is the
    # defect. A temporary state home keeps the person's store untouched:
    # the scratch dir is removed at the end, after its own line says
    # where the state was.
    state_home = Path(tempfile.mkdtemp(prefix="sdk-example-state-"))
    print(f"state home for this run: {state_home}")
    env = dict(os.environ)
    env["HOME"] = str(state_home)
    env["DELFIN_SCRATCH_STATE"] = str(state_home)

    # 1. A scripted session, saved to the store at its end.
    saved = worker(args.fake, workspace, ["--fake-save"], env)
    send(saved.stdin, 1, "initialize", {"protocolVersion": 1})
    init = response(saved, 1)
    session_id = init["result"]["session"]["sessionId"]
    run_prompt(saved, args.prompt, 2)
    send(saved.stdin, 3, "session.shutdown", {})
    saved.stdin.close()
    saved.wait()
    print(f"saved session {session_id[:8]}")

    # 2. Resume it: same id, same store, the history kept.
    resumed = worker(args.fake, workspace, ["--resume", session_id], env)
    send(resumed.stdin, 1, "initialize", {"protocolVersion": 1})
    resumed_init = response(resumed, 1)
    resumed_id = resumed_init["result"]["session"]["sessionId"]
    print(f"resumed as {resumed_id[:8]} "
          f"(same id: {resumed_id == session_id})")
    send(resumed.stdin, 2, "session.shutdown", {})
    resumed.stdin.close()
    resumed.wait()

    # 3. Fork it: a copy under a new id; the original stays.
    forked = worker(args.fake, workspace,
                    ["--resume", session_id, "--fork-session"], env)
    send(forked.stdin, 1, "initialize", {"protocolVersion": 1})
    forked_init = response(forked, 1)
    forked_id = forked_init["result"]["session"]["sessionId"]
    print(f"forked as {forked_id[:8]} "
          f"(new id: {forked_id != session_id})")
    send(forked.stdin, 2, "session.shutdown", {})
    forked.stdin.close()
    # The scratch state home is the example's own: the person's real
    # ~/.delfin keeps none of it, whatever the run did above.
    shutil.rmtree(state_home, ignore_errors=True)
    return forked.wait()


if __name__ == "__main__":
    sys.exit(main())
