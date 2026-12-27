"""Notes appended to a successful write or edit result, and the IO2 gate
verdict for a bash command.

* ``_syntax_regression_note``: a Python file that parsed before the edit
  and no longer does.
* ``_diagnostics_note`` / ``_diag_check_detailed``: language diagnostics
  of the edited file minus the findings its pre-edit text already had.
* ``_decode_exact``: bytes as text only when they round-trip exactly (the
  undo journal's text side).
* ``_PayloadHit``: the script-payload scan's reason text with the file it
  refused.
* ``_io2_sbatch_gate_verdict``: the hpc_io_check decision shared by the
  foreground and the background bash route. It decides whether a command
  runs, so this module is in the self-modification guard
  (``_DEFAULT_PATH_PROTECTED_GLOBS``) and in the swarm ``PROTECTED_GLOBS``.

Moved unchanged out of :mod:`delfin.agent.api_client`, which re-exports
every name here.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Optional

from .. import edit_engine as _edit_engine


def _syntax_regression_note(path: Path, before: str, after: str) -> str:
    """A warning for the edit result when a Python file that parsed before
    the edit no longer does (the s6 report, 2026-09-21: an edit swallowed
    the tail of a method and only a later test run noticed). Reported, not
    refused: a multi-step rewrite may pass through an unparseable state."""
    regression = _edit_engine.syntax_regression(
        before, after, path.suffix in (".py", ".pyi"))
    if regression is None:
        return ""
    return (f"\n\nWARNING: {path.name} no longer parses as Python "
            f"(syntax error on line {regression.line}: {regression.message}); "
            "it parsed before this edit.")


def _diagnostics_note(path: Path, workspace, old_text: "Optional[str]") -> str:
    """LSP1: language diagnostics for the file AS IT NOW STANDS, minus
    the findings its PRE-EDIT text already had. Appended to a successful
    edit/write result the way _syntax_regression_note is — reported,
    never refused. Computed from ``old_text`` already in hand at the
    call site (the write path journals it right after via
    _capture_change); the undo journal is NOT read back.

    No try/except here on purpose: check_detailed is contractually
    never-raises, and a broad catch would only hide a wiring bug
    (wave-17 lesson 5). A missing tool surfaces as the one-line
    "diagnostics unavailable" note ONCE per session (the flag lives in
    diagnostics.py), then the block stays silent."""
    result = _diag_check_detailed(path, workspace, old_text)
    lines = []
    for d in result.diagnostics:
        sev = d.severity
        if d.line > 0:
            loc = f"{d.line}:{d.column}" if d.column else str(d.line)
        else:
            # A tool without location info (degenerate shapes, s15 note):
            # no invented "0:" prefix.
            loc = "-"
        lines.append(f"  {loc} {d.code} [{sev}] {d.message}")
    if not lines:
        if result.note:
            # The once-per-session "diagnostics unavailable: <why>" line:
            # without this the first edit would consume the note and
            # nobody would ever see it (operator ruling v2, 2026-10-18).
            return f"\n\nDiagnostics after this edit: {result.note}"
        return ""
    body = "\n".join(lines)
    return f"\n\nDiagnostics after this edit:\n{body}"


def _diag_check_detailed(path: Path, workspace, old_text: "Optional[str]"):
    """Import + call check_detailed once, so the wiring has exactly one
    place that names diagnostics.py. ImportError here is a wiring bug a
    test must see, not something to swallow."""
    from .. import diagnostics as _diag
    return _diag.check_detailed(path, workspace, old_text=old_text)


def _decode_exact(data: "Optional[bytes]") -> "Optional[str]":
    """``data`` as text that re-encodes to exactly these bytes, else None.

    The undo journal's text side can only restore what survives a
    round-trip. ``errors="replace"`` never fails, which is why it was
    used, and that is precisely the problem: it turns bytes it cannot
    read into U+FFFD and hands that over as if it were the file.
    """
    if data is None:
        return None
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError:
        return None


class _PayloadHit(str):
    """The script-payload scan's reason text, carrying the file it refused
    (``path``; None for an inline ``-c`` payload). A str, so every caller
    that formats or logs the reason is unchanged; the file is what the
    refusal names as the session's own, rather than a second parse of the
    command that may land on a different file of the same command."""

    path: "Path | None"

    def __new__(cls, text: str, path: "Path | None" = None):
        obj = super().__new__(cls, text)
        obj.path = path
        return obj


def _io2_sbatch_gate_verdict(cmd: str):
    """The IO2 Lustre check for a bash command, shared by BOTH bash routes.
    Called by :meth:`_DocToolExecutor._execute_bash` (foreground) and by
    :meth:`_DocToolExecutor._execute_bash_background`, so the two cannot
    drift: a walking submit typed into either tool reaches neither sbatch
    nor the background job registry.

    Input: the command text. Output: ``(may_run, error_json, warn_note)``
    where ``may_run`` False means do not run anything, ``error_json`` is
    the payload written as the tool result for a refusal, and
    ``warn_note`` is the message to attach when the command runs ("" when
    there is nothing to say).

    Semantics, unchanged from the foreground hook:
    - ``refuse`` -> the command must not run; the finding text is the
      result, under the same ``{error, code: io_check_refused}`` shape the
      dashboard and ``cluster_submit`` use.
    - ``warn`` -> the command runs and the warning is attached.
    - ``allow`` -> untouched.

    A crash in the checker must not take the bash tool down, and must not
    refuse an ordinary command (a bug in a checker is not a permission
    decision). It fails CLOSED only where the command can submit: an
    ``sbatch``-bearing command is refused with the checker's error, and
    anything else runs with the error noted so it stays visible.
    """
    try:
        from delfin import hpc_io_check as _io2_check
        verdict, text, may_run = _io2_check.sbatch_gate(cmd,
                                                        env=dict(os.environ))
    except Exception as exc:  # noqa: BLE001 - see the docstring
        if "sbatch" in cmd:
            return False, json.dumps({
                "error": (
                    "hpc_io_check refused: the check itself failed "
                    f"({exc.__class__.__name__}: {exc}); run the sbatch "
                    "through the dashboard submit tab or cluster_submit, "
                    "where the check is wired, or ask the person."),
                "code": "io_check_refused",
            }), ""
        return True, None, (
            "hpc_io_check could not run "
            f"({exc.__class__.__name__}: {exc}); the command ran unchecked.")
    if not may_run:
        return False, json.dumps({"error": text,
                                  "code": "io_check_refused"}), ""
    if verdict == "warn" and text:
        return True, None, text
    return True, None, ""
