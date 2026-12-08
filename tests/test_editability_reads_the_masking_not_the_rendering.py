"""A command the person may edit is decided by its MASKING, never by the
escaping of the rendered text.

``tc.editable_command`` answers the command back when the preview masks
nothing, and "" when it masks something (a secret is neither shown to be
edited nor replaced by its mask). Since ``redact_preview`` escapes
invisible characters and the backslash, comparing the preview against the
RAW command answered "" for any command that carries a tab, a backslash or
an invisible character -- a Makefile heredoc with a tab, ``awk -F'<TAB>'``,
``printf "a\\nb"``, a ZWJ emoji -- so the command was no longer editable in
the REPL, the KIT dialog and the approvals service.

The comparison is therefore made against the command's own escaped
rendering: the two differ only where a mask replaced something.
"""
from __future__ import annotations

import pytest

from delfin.agent import terminal_confirm as tc


def _request(command: str) -> tc.ConfirmRequest:
    """A real shell request, the way the broker builds it."""
    return tc.ConfirmRequest(
        kind=tc.CONFIRM, tool="bash",
        args={"command": command}, preview="$ " + command)


HEREDOC = "cat > Makefile <<'EOF'\nline\tone\nEOF"
AWK_TAB = "awk -F'\t' '{ print $2 }' file"
PRINTF_BACKSLASH = 'printf "a\\nb"'
GREP_ALTERNATION = "grep 'a\\|b' file"
ZWJ = "echo \"family\U0001F9D1\u200d\U0001F9D2\""


@pytest.mark.parametrize("command", [HEREDOC, AWK_TAB, PRINTF_BACKSLASH,
                                     GREP_ALTERNATION, ZWJ])
def test_a_command_with_an_escaped_character_is_still_editable(command):
    """The measured regression: escaped, so ``masked == command`` was
    False and the dialog answered "". Masking decides, not escaping."""
    assert tc.editable_command(_request(command)) == command, command


@pytest.mark.parametrize("command", [
    "export TOKEN=sk-live-1234 && curl x",
    "TOKEN\t=\tsk-live-1234 curl x",
])
def test_a_secret_command_is_still_not_editable(command):
    """Control (the base's own rule): a credential is masked, so the
    command is not offered for editing -- also when a TAB sits beside the
    assignment and the escaped line is withheld whole."""
    assert tc.editable_command(_request(command)) == ""


def test_a_plain_command_is_editable():
    """Control that passes on the base and on the branch alike."""
    assert tc.editable_command(_request("echo hello")) == "echo hello"
