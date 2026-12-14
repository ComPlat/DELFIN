"""What a shell dialog may offer to remember, and the session-only grant.

Input: the pattern ``kit_settings.suggest_pattern_for_command`` derived for
the command asked about (or its exact form), and the session's
KitToolPermissions. Output: the pattern a dialog may offer (``offerable``)
and, for the session key, the grant itself (``allow``).

Semantics:

* A pattern longer than ``MAX_PATTERN`` characters is not offered. A
  heredoc's exact form ran to several hundred characters: unreadable in a
  dialog, so not a decision anyone could check, and it covers nothing but
  that one text.
* ``allow`` adds the pattern to this session's auto-allow list only.
  Nothing is written to disk; the next session asks again. It is the
  default "remember" of both dialogs (terminal ``[s]``, dashboard "Allow for
  session"); a rule for every future session stays a separate, confirmed
  choice.

Rejected: a repository-scoped rule. The settings merge takes allow
patterns from the user file only and ignores a repository's, so a rule
saved there would claim a grant that never holds.
"""
from __future__ import annotations

#: Longest pattern a dialog offers to remember.
MAX_PATTERN = 160


def offerable(pattern: str) -> str:
    """*pattern* when a dialog may offer it, else ""."""
    pattern = str(pattern or "")
    return pattern if 0 < len(pattern) <= MAX_PATTERN else ""


def allow(perms, pattern: str) -> tuple[bool, str]:
    """Let commands matching *pattern* run unasked for the rest of this
    session. Never raises."""
    pattern = offerable(pattern)
    if not pattern:
        return False, "no pattern to allow"
    if perms is None:
        return False, "this session has no permission gate"
    try:
        import re
        re.compile(pattern)
        current = tuple(getattr(perms, "bash_auto_allow_patterns", ()) or ())
        if pattern not in current:
            perms.bash_auto_allow_patterns = current + (pattern,)
    except Exception as exc:
        return False, f"not allowed for the session: {exc}"
    return True, f"allowed for this session: {pattern}"
