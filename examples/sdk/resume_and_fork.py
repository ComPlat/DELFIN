#!/usr/bin/env python
"""Sessions that outlive the program: save one, resume it, fork it.

``agent.session().save()`` writes the conversation through the product's
own ``session_store`` — the same record ``delfin-agent --resume`` reads.
``Session.resume(id)`` reopens it with its messages, and ``fork()`` copies
it under a fresh id while the original stays where it was.

The sessions land in this user's DELFIN state directory. Run with
``--home DIR`` to point them at a directory of your own (what the test
suite does, so it never touches a real one).

    python examples/sdk/resume_and_fork.py --home /tmp/sdk-demo-home
"""

from __future__ import annotations

import argparse
import os
import sys
import tempfile
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", default="",
                        help="the directory the agent works in "
                             "(default: a temporary one)")
    parser.add_argument("--home", default="",
                        help="HOME for the session store (default: the "
                             "environment's)")
    args = parser.parse_args(argv)

    if args.home:                       # before delfin resolves its sinks
        home = Path(args.home).expanduser()
        (home / ".delfin").mkdir(parents=True, exist_ok=True)
        os.environ["HOME"] = str(home)

    from delfin.agent.sdk import Agent, Session

    workspace = Path(args.workspace
                     or tempfile.mkdtemp(prefix="sdk-sessions-"))
    workspace.mkdir(parents=True, exist_ok=True)
    (workspace / "notes.md").write_text("# notes\n", encoding="utf-8")

    agent = Agent(workspace, backend="fake")
    first = agent.run("summarise this workspace", timeout_s=120)
    sid = agent.session().save(title="sdk example")
    print(f"saved session {sid[:8]} (turn ok: {first.ok})")

    resumed = Session.resume(sid, workspace=workspace, backend="fake")
    print(f"resumed session {resumed.session_id[:8]}: same conversation, "
          f"{len(resumed.agent._driver.engine.messages)} messages")

    forked = resumed.fork()
    print(f"forked to {forked.session_id[:8]}: the original {sid[:8]} "
          f"keeps its own record")

    same = (forked.session_id != sid
            and forked.agent._driver.engine.messages
            == resumed.agent._driver.engine.messages)
    return 0 if (same and first.ok) else 1


if __name__ == "__main__":
    sys.exit(main())
