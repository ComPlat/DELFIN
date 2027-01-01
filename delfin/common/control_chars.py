"""Removing terminal control sequences from text that will be printed.

Text that reaches a terminal can carry escape sequences: a file, a frame
comment, a CONTROL value typed by someone else. A terminal renders what it is
given, so such a sequence can move the cursor, clear the screen, retitle the
window or overwrite the line just printed. This module holds the one rule that
removes them, so the agent renderer and the WEDDELL pick command (which must not
depend on the agent package) share a single definition.
"""
from __future__ import annotations

import re

__all__ = ["strip_terminal_controls"]

# CSI sequences, OSC strings (both BEL- and ST-terminated), and the C0
# controls except tab and newline. \r goes too: a carriage return can
# overwrite the line just written, which is how output hides itself.
TERMINAL_CONTROL_RE = re.compile(
    r"\x1b\[[0-9;?]*[ -/]*[@-~]"          # CSI ... final
    r"|\x1b\][^\x07\x1b]*(?:\x07|\x1b\\)"  # OSC ... BEL | ST
    r"|\x1b[@-Z\\-_]"                      # two-character escapes
    # C0 minus \t (\x09) and \n (\x0a). \r (\x0d) is IN the class on
    # purpose: a carriage return sends the cursor back to column zero, so
    # whatever is written next overwrites the line just printed. That is
    # how output hides itself, and it is the one control character that
    # looks harmless in a diff.
    r"|[\x00-\x08\x0b-\x1f\x7f]"
)


def strip_terminal_controls(text: str) -> str:
    """Remove escape sequences and C0 controls, keeping tabs and newlines."""
    if not text:
        return ""
    return TERMINAL_CONTROL_RE.sub("", str(text))
