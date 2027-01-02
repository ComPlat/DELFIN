#!/usr/bin/env python3
"""Dead code and proof of effect, for every pull request.

Input
    ``--range A..B``: the change to check (on a ``pull_request`` checkout of
    the merge ref: ``HEAD^1..HEAD``, the base and the merge result).
    ``--only dead-code|proof``: run one of the two checks (default: both).
    ``--body-file FILE``: the pull request's description, for a local run
    (the merge train's gate before it builds a batch). Without it the
    description is ``PR_BODY`` (environment), never a part of a command
    line: the text is anyone's to write. ``PR_TITLE`` (environment): a
    ``Batch: #a #b ...`` title marks a merge-train batch. ``PR_NUMBER``
    (environment) or ``--pr N``: the pull request's number.

Output
    The two reports on stdout (INFO lines, then one ``FAIL:`` line per
    finding) and the exit code: 0 clean, 1 a finding, 2 a check could not
    run.

What it fails on
    * dead code: a function, class, public method, module or terminal-client
      export that something names and nothing calls, unless
      ``tests/fixtures/uncalled_symbols.txt`` holds it
      (``delfin.agent.quality.uncalled_report`` over
      ``commit_metrics.uncalled``, the stricter tier of the
      caller ratchet ``tests/test_every_capability_has_a_caller.py``); a row
      of that list whose symbol is called again or gone;
    * proof of effect: a description without a ``## Proof of effect``
      section naming the entry path, the real run, the evidence and the
      artifact; a test named there that is not in the tree; a section that
      mentions none of the changed code. Documentation-only and test-only
      changes are exempt (``delfin/agent/ci_proof_of_effect.py``).

One command for the merge train's local gate, per pull request:

    python3 .github/ci/effect_check.py --range origin/main..HEAD \
        --tree <checkout of the head> --body-file <description> --pr <number>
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
    ap.add_argument("--tree", default=None,
                    help="the checkout to examine (default: --root): its files "
                    "for the census, its git for the range")
    ap.add_argument("--only", choices=("dead-code", "proof"),
                    help="run one of the two checks")
    ap.add_argument("--body-file", help="the description, instead of PR_BODY")
    ap.add_argument("--pr", type=int, default=None, help="the pull request's number")
    args = ap.parse_args(argv)
    root = Path(args.root).resolve()
    sys.path.insert(0, str(root))
    from delfin.agent import ci_proof_of_effect, quality
    from delfin.agent.ci_prior_art import CheckError

    body = os.environ.get("PR_BODY", "")
    if args.body_file:
        try:
            body = Path(args.body_file).read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            print(f"effect check: --body-file cannot be read ({exc})")
            return 2
    title = os.environ.get("PR_TITLE", "")
    number = args.pr
    if number is None:
        raw = os.environ.get("PR_NUMBER", "")
        number = int(raw) if raw.isdigit() else 0
    tree = Path(args.tree or root).resolve()
    started = time.monotonic()
    codes = []
    try:
        if args.only != "proof":
            code, lines = quality.uncalled_report(tree)
            print("\n".join(lines))
            codes.append(code)
        if args.only != "dead-code":
            codes.append(ci_proof_of_effect.run(tree, args.rev_range, body,
                                                pr_title=title, pr_number=number))
    except CheckError as exc:
        print(f"effect check: {exc}")
        return 2
    print(f"effect check: {time.monotonic() - started:.1f} s")
    return max(codes)


if __name__ == "__main__":
    sys.exit(main())
