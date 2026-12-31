"""One ``reason`` argument at the catalog level, for every tool that acts.

The review/approval path asks a person before a side-effecting tool runs, and
the person's question is "why is this being done?". Until now a ``reason``
argument existed only where somebody remembered to add it by hand (three tools:
``schedule_wakeup``, ``cron_create``, ``skill_propose_patch``), so for every
other acting tool the approval dialog and the event log carried the call and
not its purpose.

This module owns that argument ONCE, for the whole catalogue:

* :data:`READ_ONLY_TOOL_NAMES` names the tools that only report state. The
  acting set is DERIVED as ``catalogue names - this set``, so a tool added to
  the catalogue next month is acting from the moment it exists -- the census
  test then fails until somebody decides it, instead of silently skipping it
  (the deny-list-of-what-somebody-thought-of failure mode this repo already
  hit once, see ``api_client._external_effect_tool_names``).
* :func:`inject_reason_fields` adds the one ``reason`` property to every acting
  tool's schema, once, at catalog level. It is idempotent and never adds the
  field to a read-only tool.
* :func:`begin_call` / :func:`current_reason` / :func:`end_call` carry the
  reason a call arrived with, so the approval preview and the event log can
  show it AFTER the argument has been stripped from the dict the tool runs on.
  The tool therefore receives IDENTICAL arguments with and without a reason
  (the parity property), and the reason never reaches a tool body that does
  not declare it.

The module imports nothing from ``api_client`` or ``tool_catalog`` (only
stdlib), so ``tool_catalog`` can apply the injection at its tail without an
import cycle -- the same direction rule the catalogue itself keeps.
"""
from __future__ import annotations

import contextvars
import re
from typing import Any, Optional

#: The tool name whose optional argument carries the reason. One constant so
#: the injector, the stripper and the tests agree on the spelling.
REASON_KEY = "reason"

#: The schema of the injected field: a bare optional string. No description --
#: the approval prompt and the tool's own description say what a reason is for;
#: repeating it in every schema would cost tokens on every request for prose no
#: model reads before deciding to use the tool.
REASON_SCHEMA: dict[str, Any] = {"type": "string"}

#: Tools that only REPORT state: they read an index, a file, a table, a task
#: list or a job's status and change nothing. The acting set is every catalog
#: name MINUS this one, so a new acting tool is acting from the moment it is
#: added (and the census test fails until somebody classifies it), while a new
#: read-only tool must be named here to stay reason-free.
READ_ONLY_TOOL_NAMES: frozenset[str] = frozenset({
    # --- document / calculation index readers ---
    "search_docs", "read_section", "list_docs", "list_sections",
    "search_calcs", "get_calc_info", "calc_summary",
    # --- file / code readers ---
    "read_file", "grep_file", "list_files", "view_image", "read_document",
    "notebook_read", "find_definition", "find_references",
    # --- data compute readers (read a sheet/table, return numbers) ---
    "sum_column", "compare_tables",
    # --- task / history / session readers ---
    "task_list", "task_get", "history_search", "history_get", "session_search",
    # --- job-state readers ---
    "bash_status", "bash_output", "subagent_result",
    # --- method explainers / introspection ---
    "orca_explain", "orca_check_input", "describe_native_tool", "show_molecule",
    "workflow_candidates", "list_changes_made", "check_environment",
    "project_introspect",
    # --- lab / cluster readers ---
    "lab_devices", "lab_read", "cluster_status", "cluster_read",
    "cluster_fetch",
    # --- meta / always-allowed / question ---
    "ask_user_question", "report_verdict", "exit_plan_mode", "skill",
    "cron_list",
})


def acting_tool_names(catalogue: list[dict[str, Any]]) -> set[str]:
    """The catalog names that ACT: everything that is not a read-only report.

    Derived, not enumerated, so the set follows the catalogue: a tool added to
    the catalogue is acting until somebody names it read-only above.
    """
    names = {str((t.get("function") or {}).get("name") or "")
             for t in catalogue}
    names.discard("")
    return names - READ_ONLY_TOOL_NAMES


def inject_reason_fields(catalogue: list[dict[str, Any]]) -> int:
    """Add the one ``reason`` property to every acting tool's schema, in place.

    Idempotent: a tool that already carries the field (a hand-written one that
    has not been removed yet, or a second call) is left alone. Returns the
    number of tools the field was added to. Never raises on a malformed entry
    -- a catalog entry without a ``parameters`` dict gets one created only if
    it is acting, so the census stays complete.
    """
    acting = acting_tool_names(catalogue)
    added = 0
    for tool in catalogue:
        fn = tool.get("function") or {}
        name = str(fn.get("name") or "")
        if name not in acting:
            continue
        params = fn.get("parameters")
        if not isinstance(params, dict):
            params = {}
            fn["parameters"] = params
        props = params.get("properties")
        if not isinstance(props, dict):
            props = {}
            params["properties"] = props
        if REASON_KEY in props:
            continue
        props[REASON_KEY] = dict(REASON_SCHEMA)
        added += 1
    return added


# --- the per-call reason, carried so the tool body never sees it ------------

#: The reason the CURRENT call arrived with. Set by :func:`begin_call` right
#: before dispatch and read by the approval funnel and the event log; cleared
#: by :func:`end_call` so a later call on the same context cannot inherit it.
_CALL_REASON: "contextvars.ContextVar[Optional[str]]" = contextvars.ContextVar(
    "delfin_reason_field_current", default=None)


def _safe(text: Any, limit: int = 300) -> str:
    """A reason as text a person can read on a terminal or in a record.

    Control characters are removed, not escaped: an ESC, a CR/LF pair or an OSC
    52 sequence in the reason must not forge a line or reprogram the terminal
    of whoever approves the call (final-tier question 4). Whitespace is
    collapsed and the result is bounded, like every other reason this repo
    records (``audit_log`` cuts reasons to 300 characters).
    """
    raw = str(text or "")
    raw = re.sub(r"[\x00-\x1f\x7f]", " ", raw)
    raw = " ".join(raw.split())
    return raw[:limit]


def begin_call(name: str, arguments: Any) -> Any:
    """Strip ``reason`` from ``arguments`` and remember it for this call.

    Returns the argument dict the tool actually runs on: identical to the input
    except that the ``reason`` key is gone (the parity property). The reason is
    stored in :data:`_CALL_REASON` for the approval preview and the event log to
    read. A non-dict ``arguments`` (a tool that takes a list, say) is returned
    unchanged and no reason is captured.
    """
    _CALL_REASON.set(None)
    if not isinstance(arguments, dict):
        return arguments
    if REASON_KEY not in arguments:
        return arguments
    reason = arguments.get(REASON_KEY)
    cleaned = dict(arguments)
    cleaned.pop(REASON_KEY, None)
    _CALL_REASON.set(_safe(reason))
    return cleaned


def current_reason() -> Optional[str]:
    """The reason the current call arrived with, safe for a person, or None."""
    return _CALL_REASON.get()


def end_call() -> None:
    """Clear the captured reason so the next call starts clean."""
    _CALL_REASON.set(None)


def _patch_applied() -> bool:
    """True when the ``api_client`` wiring of this field is applied.

    ``api_client.py`` is a protected file (self-modification guard), so its
    three net-neutral hunks -- the strip in ``execute``, the preview line in
    ``_ask_confirm`` and the consumer reads -- ship as ``scratch/api_client.patch``
    for the operator to apply in the same PR (rule 13). The product-path
    tests skip with a NAMED condition until it is: they fail on the base for
    the reason they name, and the skip is not a host binding -- it is the
    patch's absence, which the operator closes. Never raises: an unreadable
    source means "not applied", and the test skips, saying so.
    """
    try:
        import inspect
        from . import api_client as _ac
        src = inspect.getsource(_ac)
    except Exception:
        return False
    return "begin_call" in src and "approval_line" in src


def approval_line() -> str:
    """The ``Reason: ...`` line the approval preview shows, or ``""``.

    Empty when the call carried no reason, so an approval without one looks
    exactly as it did before. Never raises: an approval that cannot show a
    reason still shows the call.
    """
    try:
        reason = current_reason()
        if not reason:
            return ""
        return f"\n\nReason: {reason}"
    except Exception:
        return ""