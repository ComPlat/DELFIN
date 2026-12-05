#!/usr/bin/env python
"""Over the service: a session hosted by the agent service, not this process.

The service (``delfin-agent service``) hosts sessions that outlive the
window that opened them. This example starts a service of its own under a
temporary runtime directory, connects with ``ServiceClient`` -- DELFIN's
own service client, the same one the TUI uses -- asks it to host a
scripted session (``session.create`` with ``fake: true``), sends one
prompt through the service (FORWARDED to the worker), and reads the
answer's events off the same connection. Then it shuts the service down.

``--fake`` needs no model and no key: the hosted session runs the scripted
engine (the worker's ``--fake`` path, started by the service).

    python examples/sdk/over_the_service.py --fake
"""

from __future__ import annotations

import argparse
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from delfin.agent.service.client import ServiceClient, ServiceError


def start_service(runtime: Path, home: Path, log) -> subprocess.Popen:
    """The service, on its own runtime dir and HOME (tests/tui_service.py's
    ServiceProcess does the same for the suite)."""
    env = dict(os.environ)
    env["HOME"] = str(home)
    env["DELFIN_RUNTIME_DIR"] = str(runtime)
    env.pop("DELFIN_LIFELINE_PID", None)
    return subprocess.Popen(
        [sys.executable, "-m", "delfin.agent.service.supervisor",
         "--idle-exit", "60"],
        stdin=subprocess.DEVNULL, stdout=log, stderr=log, env=env,
        start_new_session=True)


def socket_path(runtime: Path):
    return runtime / f"delfin-{os.getuid()}" / "agent.sock"


def wait_until_up(proc: subprocess.Popen, sock, timeout: float = 20.0) -> None:
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if proc.poll() is not None:
            raise RuntimeError(f"the service exited ({proc.returncode})")
        try:
            ServiceClient(sock, timeout=1.0).close()
            return
        except (OSError, ServiceError, TimeoutError):
            time.sleep(0.1)
    raise TimeoutError("the service did not come up")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fake", action="store_true", default=True,
                        help="scripted turns, no model and no key needed")
    parser.add_argument("--prompt", default="hello there",
                        help="the one prompt to send")
    args = parser.parse_args()

    tmp = Path(tempfile.mkdtemp(prefix="sdk-service-example-"))
    runtime, home = tmp / "runtime", tmp / "home"
    home.mkdir(parents=True)
    # The supervisor mkdirs its delfin-<uid>/ inside DELFIN_RUNTIME_DIR
    # (rundir.ensure_runtime_dir) -- os.mkdir does not create parents, so
    # the parent must already exist, the way tests/tui_service.py does it.
    runtime.mkdir(parents=True)
    log = open(tmp / "service.log", "wb")
    proc = start_service(runtime, home, log)
    try:
        wait_until_up(proc, socket_path(runtime))
        # The client greets the service on connect (its hello carries the
        # protocol version and this window's name).
        with ServiceClient(socket_path(runtime), client="sdk-example") as svc:
            print(f"service up: protocol {svc.hello['protocolVersion']},"
                  f" mayAct={svc.hello['mayAct']}")
            # The service starts a worker for the session (fake: the
            # scripted engine, the worker's own --fake path).
            try:
                created = svc.request("session.create",
                                      {"cwd": str(tmp), "fake": True,
                                       "fakeDelay": 0.003, "keep": False},
                                      timeout=60)
            except ServiceError as refused:
                if refused.code == -32003:  # NOT_ALLOWED
                    # The service answers only the user's connections: a
                    # process started by an agent session's own worker may
                    # watch, not act (supervisor._from_an_agent). Run this
                    # example from a terminal to take the whole route.
                    print("refused: an agent session's own process may "
                          "watch, not act - run from a terminal")
                    return 0
                raise
            sid = created["sessionId"]
            print(f"hosted session {sid[:8]} over the service")

            # A prompt goes to the service, which forwards it to the
            # worker; the answer streams back as events on this socket.
            start = len(svc.events)
            svc.request("session.prompt", {"sessionId": sid,
                                           "text": args.prompt})
            _, end = svc.wait_for(lambda e: e.get("type") == "turn.ended"
                                  and e.get("session") == sid,
                                  after=start, timeout=60)
            text = "".join(e.get("delta", "") for e in svc.events[start:end]
                           if e.get("type") == "text.delta"
                           and e.get("session") == sid)
            print(text.strip()[:200])
            print(f"turn ended: the service hosted and answered ({end - start} events)")
            svc.request("session.shutdown", {"sessionId": sid})
        # The session is gone; end the service the same way a window does.
        with ServiceClient(socket_path(runtime), client="sdk-example") as svc:
            svc.request("service.shutdown", timeout=30)
        proc.wait(timeout=60)
        return 0
    finally:
        if proc.poll() is None:
            proc.send_signal(signal.SIGTERM)
        log.close()
        # The example's scratch dir is its own: whatever happened above --
        # a hosted turn, a refusal, or a failure -- the temporary
        # sdk-service-example-* directory does not outlive the process.
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
