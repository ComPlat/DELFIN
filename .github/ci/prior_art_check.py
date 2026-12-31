#!/usr/bin/env python3
"""Prior art and twin environment flags, for every pull request.

Input
    ``--range A..B``: the change to check (on a ``pull_request`` checkout of
    the merge ref: ``HEAD^1..HEAD``, the base and the merge result).
    ``PR_BODY`` (environment): the pull request's description, where a
    deliberate second definition or flag is named under ``## Prior art``. It
    is read from the environment, never spliced into a command line, because
    the text is anyone's to write. Every ``Prior art`` section counts, not
    only the first.
    ``PR_TITLE`` (environment, same rule): a ``Batch: #a #b ...`` title marks
    a merge-train batch, whose description carries the ``## Prior art``
    section of each member pull request (``merge_train_batch.sh`` copies
    them); the report names the members.

Output
    The report of ``delfin.agent.ci_prior_art.check`` on stdout (INFO lines,
    then one ``FAIL:`` line per finding) and its exit code: 0 clean, 1 a
    finding (or an allowlist row without a reason), 2 the check could not run.

What it fails on
    * a PUBLIC function or class the range adds that resembles one ``delfin/``
      already has, unless the description names the existing one under
      ``## Prior art`` or ``.github/ci/prior-art-allow.txt`` accepts it;
    * a new ``DELFIN_*``/``WEDDELL_*``/``LOOP_*`` flag that shares two or more
      rare name parts with an existing flag (a likely second name for one
      setting), under the same two exceptions.
    Underscore helpers and second readers of an existing flag are printed,
    never failed.

The logic lives in ``delfin/agent/ci_prior_art.py`` (stdlib and pyyaml, tested
against fixture repositories with real git revisions); this file is the
parser over its answer, the place and style of ``pr_hygiene.py``.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--range", required=True, dest="rev_range",
                    help="A..B, the change to check")
    ap.add_argument("--root", default=str(ROOT),
                    help="the repository (default: this checkout)")
    args = ap.parse_args(argv)
    sys.path.insert(0, str(Path(args.root).resolve()))
    from delfin.agent import ci_prior_art

    started = time.monotonic()
    try:
        code = ci_prior_art.run(Path(args.root), args.rev_range,
                                os.environ.get("PR_BODY", ""),
                                pr_title=os.environ.get("PR_TITLE", ""))
    except ci_prior_art.CheckError as exc:
        print(f"prior-art check: {exc}")
        return 2
    print(f"prior-art check: {time.monotonic() - started:.1f} s")
    return code


if __name__ == "__main__":
    sys.exit(main())
