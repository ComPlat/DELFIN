#!/usr/bin/env python
"""Streaming with approvals: answer the agent's questions while it works.

``stream()`` runs the turn on its own thread, so a ``permission.asked``
event reaches the program *while the turn is waiting on it* — that is the
difference to ``run()``, which has no moment to ask and therefore lets the
gate decide inside its own rules.

The scripted engine asks when the prompt names an edit. Answer with a key
the request itself offered (its ``options`` list them); a key never shown
must not mean yes, so only offered keys are used here.

    python examples/sdk/streaming_with_approvals.py
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", default="",
                        help="the directory the agent works in "
                             "(default: a temporary one)")
    parser.add_argument("--prompt", default="please edit the energy parser",
                        help="a prompt the scripted turn answers with a question")
    args = parser.parse_args(argv)

    from delfin.agent.sdk import Agent

    workspace = Path(args.workspace
                     or tempfile.mkdtemp(prefix="sdk-streaming-"))
    workspace.mkdir(parents=True, exist_ok=True)

    agent = Agent(workspace, backend="fake")   # mode "default": the gate asks
    asked = 0
    answered = False
    types: list[str] = []
    for event in agent.stream(args.prompt, timeout_s=120):
        types.append(event.type)
        if event.type == "text.delta":
            print(event.text, end="", flush=True)
        elif event.type == "permission.asked":
            asked += 1
            keys = [str(o.get("key") or "") for o in event.get("options") or []
                    if isinstance(o, dict)]
            print(f"\n[asked: {event.get('tool', '?')} — offering "
                  f"{' '.join(keys)}]", flush=True)
            choice = "y" if "y" in keys else (keys[0] if keys else "")
            if choice:
                answered = agent.approve(event["requestId"], choice)

    print(f"\nturn ended: asked {asked}, answered with an offered key: "
          f"{answered}")
    ok = asked > 0 and answered and "permission.resolved" in types
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
