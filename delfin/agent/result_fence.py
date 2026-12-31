"""Which native tool results reach the model inside an untrusted fence.

Input: a tool name and its result text (redacted, cut to the cap).
Output: whether the agent loop fences it (:func:`needs_fence`), the fenced
text (:func:`fence`) and what the fence costs (:func:`overhead`).

Fenced by default. A result is text whose author is not the user -- a
file, a program's output, a search hit, a document, a device reading --
unless the harness wrote it itself, so the rule is the inverse of a list
of readers: every tool result is fenced as data except

* the results the harness writes (:data:`HARNESS_RESULT_TOOLS`): status
  envelopes of writes and bookkeeping, the person's own answers
  (``ask_user_question``, ``exit_plan_mode``) and the harness's own
  descriptions -- instructions to the model, which a fence would relabel
  as data;
* the results fenced where they are produced (:data:`FENCED_AT_SOURCE`):
  web pages and searches, session search hits, delegates' reports (with a
  decision hint in front of the fence), cluster reads;
* a refusal or error envelope of the harness (``{"error": ...}``), and for
  the shell tools anything but their JSON object (the gate's refusal is
  plain text; :data:`JSON_OUTPUT_TOOLS`).

A tool added later is fenced until someone names it here as the harness's
own; a reader listed nowhere can no longer hand a file to the model bare
(``read_section`` did, until it was listed). MCP results are wrapped at
the MCP dispatch (``api_client.execute_mcp_call``) and do not pass here.

A result that already opens with a fence is fenced again unless its tool
fences at the source: the opener line is text an attacker can write at
the top of a file, with a closer of the same nonce after it.
"""

from __future__ import annotations

__all__ = [
    "HARNESS_RESULT_TOOLS", "FENCED_AT_SOURCE", "JSON_OUTPUT_TOOLS",
    "needs_fence", "fence", "overhead", "was_cut",
]

#: Results the harness writes itself. Named one by one: a status envelope
#: carries paths and counts the model asked for, not text someone else
#: wrote. A tool whose result quotes a file, a process or a device is not
#: here.
HARNESS_RESULT_TOOLS: frozenset[str] = frozenset({
    # the person's own words and decisions
    "ask_user_question", "exit_plan_mode",
    # write and change status envelopes
    "write_file", "edit_file", "multi_edit", "notebook_edit", "apply_patch",
    "undo_changes", "list_changes_made",
    "create_docx", "create_pdf", "merge_pdfs", "split_pdf",
    "fill_docx_template", "fill_pdf_form", "make_plot", "edit_sheet",
    "fill_series", "draft_email", "publish_report", "report_verdict",
    "show_molecule", "view_image",
    # the session's own bookkeeping
    "remember", "forget", "remember_permission", "remember_permission_bundle",
    "task_create", "task_get", "task_list", "task_update", "task_adopt",
    "cron_create", "cron_delete", "cron_list", "schedule_wakeup",
    "push_notification", "remote_trigger", "session_message",
    "subagent_message", "enter_worktree", "exit_worktree",
    "bash_background", "bash_kill", "bash_status",
    # the harness's own texts: a tool's description, an installed skill
    # (an imported one is fenced where it is imported)
    "describe_native_tool", "skill", "skill_propose_patch", "skill_share",
})

#: Results fenced where they are produced; fencing them here again would
#: put a fence around a fence (and in front of a delegate's hint line).
FENCED_AT_SOURCE: frozenset[str] = frozenset({
    "web_fetch", "web_search", "verify_source", "session_search",
    "subagent",
    "cluster_status", "cluster_read", "cluster_run",
})

#: The shell tools answer a refusal of their own gate as plain text and
#: real output as a JSON object; only the object is the command's output.
JSON_OUTPUT_TOOLS: frozenset[str] = frozenset({"bash", "bash_output"})


def _base(fn_name: str) -> str:
    return str(fn_name or "").rsplit("__", 1)[-1]


def needs_fence(fn_name: str, text: str) -> bool:
    """Whether the loop fences this result of ``fn_name``: every tool but
    the named exemptions, not an error envelope, for the shell tools a
    JSON object."""
    base = _base(fn_name)
    if base in HARNESS_RESULT_TOOLS:
        return False
    # FENCED_AT_SOURCE is a promise, not an exemption: the tool is waived
    # only when its result demonstrably CARRIES the fence it claims. The
    # membership test alone trusted a producer that stopped marking --
    # subagent_result's stored background report and orchestrate's return
    # both reached the model as bare JSON (measured on origin/main), and
    # the loop, reading only the list, skipped them. The check reads the
    # text, so a producer cannot lose its marking silently.
    #
    # subagent_result and orchestrate are NOT on the list: their results
    # are JSON ENVELOPES built by the harness around marked prose. A fence
    # anywhere in that text can sit inside a delegate's JSON string, so
    # ``contains_fence`` would waive the whole envelope on a forged opener.
    # Those envelopes are always fenced by the loop; the prose inside is
    # marked at its producer (``mark_delegate_text``).
    from . import untrusted
    if base in FENCED_AT_SOURCE and untrusted.contains_fence(
            str(text or "")):
        return False
    head = str(text or "").lstrip()
    if not head or head.startswith('{"error"'):
        return False
    if base in JSON_OUTPUT_TOOLS and not head.startswith("{"):
        return False
    return True


def fence(fn_name: str, text: str, cap: int | None = None) -> str:
    """``text`` inside an ``untrusted`` "output" fence naming the tool,
    with a random per-call nonce (the row is written once into the history
    and re-sent as it is, so the cached prefix does not move).

    ``cap`` is the budget the loop cut ``text`` to. The fence spells an
    invisible code point out (a Unicode Tag character as ten characters)
    and holds the spelt-out body to that budget, head and tail kept
    (``untrusted.spelt_out``, the one cut every fenced route shares; the
    shape check reads the spelling back, ``untrusted.read_tag_spelling``).
    Text without such a code point is fenced exactly as without ``cap``."""
    from . import untrusted
    return untrusted.wrap_as("output", _base(fn_name), text, cap=cap)


def was_cut(seen: str, redacted: str, cap: int | None) -> bool:
    """Whether the model is shown less than the tool returned: the loop cut
    ``redacted`` to ``seen``, or the fence (``cap``: the budget of a fenced
    result, ``None`` for an unfenced one) cut the spelt-out ``seen``."""
    from . import untrusted
    return len(seen) != len(redacted) or untrusted.spelt_past(seen, cap)


def overhead(fn_name: str) -> int:
    """Characters the fence adds around a result of ``fn_name`` (opener
    with the tool name, closer, two newlines), paid from the result cap."""
    from . import untrusted
    return len(untrusted.wrap_as("output", _base(fn_name), "", note=""))
