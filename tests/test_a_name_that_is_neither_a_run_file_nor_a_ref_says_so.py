"""A name that is neither a run file nor a ref is answered as such.

THE DEFECT THIS CLOSES, MEASURED. `bench gate <positional>` carries two
questions and decides which one by what the positional is: an existing file is
a finished run to judge; a git ref is a branch to measure. The first version
answered the second half with a SPELLING rule -- "not a file, and not ending in
.json/.jsonl, therefore a ref" -- so a typo of a run file name reached the
spend path and the person was told to re-run with `--yes`. That is a
confirmation prompt for a ref that does not exist, and the person who follows
it learns nothing about their typo.

The question is not what the name looks like, it is whether anything answers
for it. `_is_branch_form` now asks git, with the same recipe the measurement
uses before it builds a worktree (`rev-parse --verify --quiet <ref>^{commit}`),
and falls back to the older verb -- which already says "no run file" -- when
nothing does.

WHAT IS ASSERTED, AND WHAT WOULD MAKE IT FAIL

  1. A typo of a run file (`runs/x.jsoon`, a suffix nobody recognises) is NOT a
     branch form: `cli.main` answers "no run file" with exit 2 and never
     mentions `--yes`. Fails if the suffix rule comes back, because the message
     would then be the spend confirmation.
  2. A name that DOES resolve -- this repository's own `HEAD` -- is still
     routed to the gate, so the check is not a blanket "nothing is a branch".
     It is the control that keeps (1) from being satisfied by refusing
     everything. Its refusal is the `--yes` one, which is the gate answering.
  3. An existing run file keeps its old meaning (covered in
     tests/test_the_foundation_gate_decides_a_landing.py, repeated here as the
     control for the routing decision itself).

Every case drives `cli.main`, the entry point the console script runs. No model
is called: the typo case never reaches a measurement, and the HEAD case is
refused before one because `--yes` is absent.

RED ON `origin/main`: `bench_gate` does not exist there, so `bench gate HEAD`
is answered by the old verb as "no run file" and case (2) fails on the message
it expects.
"""

from __future__ import annotations

import io
from contextlib import redirect_stderr, redirect_stdout

from delfin.agent import cli


def _main(argv: list[str]) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    try:
        with redirect_stdout(out), redirect_stderr(err):
            rc = cli.main(argv)
    except SystemExit as exc:
        rc = exc.code if isinstance(exc.code, int) else 2
    return int(rc), out.getvalue(), err.getvalue()


def test_a_typo_of_a_run_file_is_not_a_branch_and_never_asks_to_spend():
    """The defect itself: `runs/x.jsoon` must not reach the spend prompt."""
    rc, out, err = _main(["bench", "gate", "runs/x.jsoon"])
    said = out + err
    assert rc == 2, (rc, said)
    assert "--yes" not in said, (
        "a name that is neither a run file nor a ref was answered with the "
        f"spend confirmation instead of the typo: {said!r}")
    assert "no run file" in said.lower(), (
        "the answer does not name the real problem (no such run file), so the "
        f"person cannot see their typo: {said!r}")


def test_a_name_that_is_a_real_ref_still_reaches_the_gate():
    """CONTROL: a name git answers for is still the branch form.

    Fails if `_is_branch_form` becomes a blanket "no file means no branch":
    then a real branch name would be answered "no run file" and the gate could
    never be asked for at all.
    """
    rc, out, err = _main(["bench", "gate", "HEAD"])
    said = out + err
    assert rc == 2, (rc, said)
    assert "--yes" in said, (
        "a real ref did not reach the gate's spend confirmation, so the branch "
        f"form is unreachable: {said!r}")
    assert "no run file" not in said.lower(), said


def test_an_existing_run_file_keeps_the_old_meaning():
    """CONTROL: the older verb is not repurposed by the routing change.

    Fails if the routing swallows a positional that names a real file, which
    would change what `bench gate <run.json>` has always meant.
    """
    rc, out, err = _main(["bench", "gate", "CONTROL.txt"])
    said = out + err
    # CONTROL.txt exists in this repository, so the positional IS a file; the
    # old verb then answers about its contents, not about a branch.
    assert "no results in" in said.lower() or "run file" in said.lower(), said
    assert "--yes" not in said, (
        f"an existing file was routed to the branch form: {said!r}")
