#!/usr/bin/env python
"""One prompt, one answer: the smallest SDK program.

``Agent(workspace, backend="fake")`` builds the agent on the scripted
engine (the same stand-in the TUI is tested against): no key, no network,
nothing touched outside the workspace. ``run()`` is the whole turn in one
call; the ``Result`` carries the text, the tool calls and the usage.

    python examples/sdk/one_shot.py

Options: ``--workspace DIR`` (default: a temporary directory of this run's
own) and ``--prompt TEXT``.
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
    parser.add_argument("--prompt", default="summarise this workspace",
                        help="the one prompt to send")
    args = parser.parse_args(argv)

    from delfin.agent.sdk import Agent, SDKError, tool_names

    if args.workspace:
        workspace = Path(args.workspace).expanduser()
        if not workspace.is_dir():
            # The SDK's own rule: a workspace must exist. A program says so
            # and exits non-zero; it does not invent the user's directory.
            print(f"no such workspace: {workspace}", file=sys.stderr)
            return 2
    else:
        workspace = Path(tempfile.mkdtemp(prefix="sdk-one-shot-"))
        (workspace / "README.md").write_text("# demo\n", encoding="utf-8")

    try:
        agent = Agent(workspace, backend="fake")
        result = agent.run(args.prompt, timeout_s=120)
    except SDKError as refused:
        print(f"refused: {refused}", file=sys.stderr)
        return 2

    print(result.text.strip()[:400])
    print(f"tools called: {sorted(set(tool_names(result)))}")
    print(f"session: {result.session_id[:8]}  ok: {result.ok}")
    return 0 if result.ok else 1


if __name__ == "__main__":
    sys.exit(main())
