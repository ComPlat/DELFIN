"""The deny rule's answer must not scale with the length of one line.

``matches_bash_deny`` is asked about every command, in every mode, before
anything runs. It reads the here-documents in a line to decide whether a shell
will read them (``_deny_views`` -> ``_shell_read_heredoc_bodies`` ->
``_line_feeds_a_shell``), and that last step walked the line's segments once
per here-document start: 4000 starts against 8000 segments, 0.276 s of the
0.58 s one 16 kB line cost.

That is the 1.0 s bound CI failed on
``test_a_deny_rule_sees_every_command_in_the_line.py::test_the_rule_answers_in_bounded_time[cmd8]``
while the same line answered in 0.58 s alone -- a slow path on a shared runner,
not a hung gate. A bound tightened does not fix it; the scan has to stop being
quadratic.

Two tests, and they are deliberately different:

* the behavioural one is the property, and it fails on main today -- a person
  applies the fix, recorded in ``patches/api_client.heredoc-scan.patch``;
* the equivalence one is green on both sides and is the control for it. A scan
  made fast by answering differently is not a fix, and this is what says so.

The fix is a patch and not an edit here because ``_line_feeds_a_shell`` lives
in ``delfin/agent/api_client.py``, the agent's own safety layer, which this
branch may not write.
"""

from __future__ import annotations

import re
import time

import pytest


@pytest.mark.xfail(
    strict=True,
    reason=(
        "known gap, with its fix in patches/api_client.heredoc-scan.patch: the "
        "here-document scan lives in the agent's own safety layer "
        "(delfin/agent/api_client.py), which this branch may not write. "
        "Until a person applies that patch, one 16 kB line of heredoc "
        "markers takes ~0.58 s against a 1.0 s bound, which a loaded runner "
        "turns into the CI failure cmd8 reported. Strict: applying the patch "
        "turns this into an XPASS failure, which forces the marker's removal "
        "instead of leaving a stale gap on record."),
)
def test_one_line_of_heredoc_markers_does_not_cost_quadratic_time():
    """4000 starts on one line cost time proportional to starts x segments.

    Input: the line cmd8 uses -- ``cat `` then ``<<a;`` 4000 times, which is
    one opening line carrying 4000 here-document starts and no shell anywhere
    in it, so there is no body to read and the answer is simply "no".
    Output: two calls (the line, and the line behind ``echo``) well under the
    1.0 s the guard allows them.

    Measured on 8739066b8: 0.58 s.  With patches/api_client.heredoc-scan.patch
    applied through the same ``matches_bash_deny``: 0.046 s, 13x faster, on
    the same line and with the same answers.
    """
    from delfin.agent.api_client import KitToolPermissions

    perms = KitToolPermissions(workspace="/tmp", mode="bypassPermissions",
                               confirm_callback=None)
    cmd = "cat " + "<<a;" * 4000 + "\nx\na\n"
    started = time.monotonic()
    perms.matches_bash_deny(cmd)
    perms.matches_bash_deny("echo\n" + cmd)
    spent = time.monotonic() - started
    assert spent < 0.25, f"{spent:.3f} s for two calls on one 16 kB line"


def test_the_scan_still_answers_what_it_answered_before():
    """The control: a faster scan must not be a different scan.

    Input: the shapes the scan exists for -- a body a shell reads through a
    pipe, a body nothing reads, a file written by ``cat > scripts/sh``, a
    shell named later on the line, several bodies on one line, and a line
    with no here-document at all.
    Output: the same answer as the nested scan gave.

    Green on both sides, which is the point: it is what makes a change to the
    walk a fix rather than a redefinition.
    """
    from delfin.agent import api_client as api

    cases = [
        # (opening line, does a shell read a body opened on it)
        ("cat <<EOF | sh", True),
        ("cat <<EOF", False),
        ("cat > scripts/sh <<EOF", False),
        ("bash <<EOF; echo hi | sh", True),
        ("{ cat <<EOF; } | sh", True),
        ("cat <<EOF | tee x | sh", True),
        # `; sh` is a *separate* command, not a reader of this body: only a
        # pipe hands the body over.  Asserted because it is the distinction
        # the scan exists to draw, and a walk that read every later shell as
        # a reader would fail closed on every `cat <<EOF; sh`.
        ("cat <<EOF | tee x; sh", False),
        ("echo x", False),
    ]
    for line, expected in cases:
        starts = [m.start() for m in re.finditer(r"<<(?!<)", line)]
        got = api._line_feeds_a_shell(line, starts)
        assert got is expected, (line, got, expected)

    # And the offset walk handles a start that falls in a later segment, which
    # is the case a pointer walk can get wrong while a rescan cannot.
    line = "echo a; echo b; cat <<EOF | sh"
    starts = [m.start() for m in re.finditer(r"<<(?!<)", line)]
    assert api._line_feeds_a_shell(line, starts) is True
