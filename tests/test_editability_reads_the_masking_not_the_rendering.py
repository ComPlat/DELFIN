"""A command the person may edit is decided by its MASKING, never by the
rendered text.

``tc.editable_command`` answers the command back when the preview masks
nothing, and "" when it masks something (a secret is neither shown to be
edited nor replaced by its mask). Since ``redact_preview`` escapes
invisible characters, comparing the RENDERED text against the command
answers "" for any command that carries a tab, a carriage return or an
invisible character -- a Makefile heredoc with a tab, ``awk -F'<TAB>'``,
a ZWJ emoji, a ZWNJ in Persian -- so the command is no longer editable
in the REPL, the KIT dialog and the approvals service.

The comparison therefore reads the masking only: ``cli_approve.redact``
run per line, no escaping. The base's own spelling tests
(test_the_approval_shows_the_command_that_runs.py) pin the renderer;
this file pins that the renderer never decided editability.
"""

from __future__ import annotations

import pytest

from delfin.agent import cli_approve as ca
from delfin.agent import terminal_confirm as tc


def _request(command: str) -> tc.ConfirmRequest:
    """A real shell request, the way the broker builds it."""
    return tc.ConfirmRequest(
        kind=tc.CONFIRM, tool="bash",
        args={"command": command}, preview="$ " + command)


HEREDOC = "cat > Makefile <<'EOF'\nline\tone\nEOF"
AWK_TAB = "awk -F'\t' '{ print $2 }' file"
ZWJ = "echo \"family\U0001F9D1\u200d\U0001F9D2\""
ZWNJ = "echo \"\u0645\u0647\u200drost\""


@pytest.mark.parametrize("command", [HEREDOC, AWK_TAB, ZWJ, ZWNJ])
def test_a_command_with_an_escaped_character_is_still_editable(command):
    """The measured regression: escaped, so ``masked == command`` was
    False and the dialog answered "". Masking decides, not rendering."""
    req = _request(command)
    assert tc.editable_command(req) == command, command


def test_a_command_with_a_standalone_tab_is_still_editable():
    """The awk spelling, separated: the tab between words is invisible in
    the rendered text too -- the masking comparison still answers the
    command, because the masking never escapes."""
    req = _request("echo a\tb")
    assert tc.editable_command(req) == "echo a\tb"


def test_a_secret_command_is_still_not_editable():
    """Control (the base's own rule): a credential is masked, so the
    command is not offered for editing -- the masking comparison must
    keep the base's refusal, not widen it."""
    req = _request("export TOKEN=sk-live-1234 && curl x")
    assert tc.editable_command(req) == ""


def test_a_plain_command_is_editable():
    """Control that passes on the base and on the branch alike: a
    command with nothing invisible is editable either way."""
    req = _request("echo hello")
    assert tc.editable_command(req) == "echo hello"


def test_the_masking_helper_lives_beside_the_renderer():
    """The masking-only comparison is ``cli_approve.redact_masking``, one
    helper beside the renderer it contrasts with: no second spelling of
    the same rule. The helper masks a credential and never escapes."""
    masked = ca.redact_masking("export TOKEN=sk-live-1234 && curl x")
    assert "<redacted>" in masked
    assert "\\t" not in ca.redact_masking("echo a\tb")
    assert ca.redact_masking("echo a\tb") == "echo a\tb"
