"""What a turn hands the model besides the user's text, for every surface.

Input: the engine and the text of one turn. Output: the ``memory_context``
the engine puts into the system prompt (the project instruction files and
the greeting hint) and the user message (the text plus the verify hint).

One module because the three entry paths -- the terminal session
(``repl.run_turn``), the one-shot run (``cli.cmd_run``) and the dashboard
(``tab_agent``) -- must not each compose this themselves. They did: the
dashboard loaded ``DELFIN.MD`` / ``AGENTS.md`` and added both hints, the two
terminal paths sent none of it, so the same workspace and the same prompt
reached the model as two different requests, and the instruction file
``delfin-agent init`` scaffolds was never read by the program that wrote it.

A turn the harness starts on its own (``HarnessText``: a wake, a
continuation) gets the project rules but neither hint: both hints judge
what the user typed.

Rejected: loading the instruction files inside the engine. A sub-agent's
engine already receives them through ``subagents._inherited_context``
(capped for a child), so an engine-level load would send them twice to
every child.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

# Fact-question shapes: the user asks for exact ORCA / chemistry keyword
# names, which is where confident invention happens. German, because it
# recognises what the user writes.
_VERIFY_HINT_PATTERNS = re.compile(
    r"(?i)("
    r"welche[s]?\s+(?:exakten?\s+)?keyword|"        # "welche keyword(s)"
    r"keyword[- ]?name|"                              # "keyword-name"
    r"\bexakt(?:e|en)?\b.*\b(?:keyword|name|block)|"  # "exakte ... keyword"
    r"nutzt\s+orca|"                                  # "nutzt ORCA"
    r"in\s+orca|"                                     # "in ORCA"
    r"gibt\s+es\s+(?:ein|den|das)?\s*\b\w*\s*(?:keyword|block|flag|option)|"
    r"wie\s+hei[ßs]t\b|"                              # "wie heißt"
    r"%\w+\s*[- ]?block"                              # "%casscf-block"
    r")"
)

_VERIFY_HINT = (
    "(Factual question detected — look it up via search_docs/Read in "
    "the manual/code BEFORE answering; only mention keywords that "
    "are actually documented, none from memory.)"
)

_GREETING_HINT = (
    "The user's message is a greeting and nothing else: reply with ONE "
    "short sentence; do NOT call any tools."
)


def verify_hint(user_text: str, mode: str = "") -> str:
    """The ground-yourself line for a factual ORCA/keyword question, or "".

    ``mode`` is accepted for the dashboard's call shape and not read: the
    hint applies in every mode. Texts over 4000 characters are documents,
    not questions, and get nothing.
    """
    if not user_text or len(user_text) > 4000:
        return ""
    if _VERIFY_HINT_PATTERNS.search(user_text):
        return _VERIFY_HINT
    return ""


def greeting_hint(user_text: str) -> str:
    """The one-sentence-reply line for a bare greeting, or "".

    Judged by ``AgentEngine.is_bare_greeting`` -- the rule the engine uses
    to withhold the tool schemas -- so "hallo, prüfe die Tabelle" is work,
    not a greeting.
    """
    try:
        from .engine import AgentEngine
        if AgentEngine.is_bare_greeting(user_text or ""):
            return _GREETING_HINT
    except Exception:
        pass
    return ""


def project_instructions(engine: Any) -> str:
    """``DELFIN.MD`` / ``AGENTS.md`` from the workspace up, or "".

    Anchored at the permissions' workspace and its extra roots, as the
    dashboard always did; without a permissions object, at the process's
    working directory (``load_project_memory``'s default).
    """
    try:
        from .project_memory import load_project_memory
        perms = getattr(engine, "kit_permissions", None)
        workspace = getattr(perms, "workspace", None) if perms else None
        extra = list(getattr(perms, "extra_workspace_dirs", ()) or ()) \
            if perms else []
        return load_project_memory(
            cwd=Path(workspace) if workspace else None,
            extra_roots=extra)
    except Exception:
        return ""


def _is_harness(text: Any) -> bool:
    try:
        from .harness_rows import HarnessText
        return isinstance(text, HarnessText)
    except Exception:
        return False


#: How far back _latest_inp_text looks for the input just written:
#: assistant rows scanned, and total tool-call argument bytes parsed.
_EXPERIENCE_SCAN_ROWS = 40
_EXPERIENCE_SCAN_BYTES = 2_000_000

#: Largest input text _latest_inp_text will hand to the experience
#: parser. Advice needs only element counts and keywords, so honest
#: inputs are far under this; a jumbo argument (an unclosed %block makes
#: the parser's privacy scrub quadratic) is skipped, not parsed.
_EXPERIENCE_INPUT_BYTES = 32_000


def _latest_inp_text(engine: Any) -> str:
    """The ORCA input this conversation wrote last, or ''.

    Reads the engine's own message history: the newest ``write_file``/
    ``edit_file`` tool call decides -- if its target path ends in
    ``.inp``/``.txt`` and its content parses (with the experience
    module's own input parser) into element counts and keywords, that is
    the input being written and its text is returned; anything else
    (prose, code, unparseable arguments) means no input was just written
    and the answer is ''. Deciding on the newest write only is what
    keeps this honest: advice belongs to the input being written, not to
    one written fifty rounds ago, and it costs one JSON parse per turn.
    The scan is bounded: _EXPERIENCE_SCAN_ROWS assistant rows,
    _EXPERIENCE_SCAN_BYTES argument bytes.
    """
    import json as _json

    msgs = getattr(engine, "messages", None) or ()
    rows = 0
    for m in reversed(msgs):
        if not isinstance(m, dict) or m.get("role") != "assistant":
            continue
        rows += 1
        if rows > _EXPERIENCE_SCAN_ROWS:
            return ""
        for call in reversed(m.get("tool_calls") or ()):
            fn = (call or {}).get("function") or {}
            if fn.get("name") not in ("write_file", "edit_file"):
                continue
            raw = fn.get("arguments")
            if (not isinstance(raw, str) or not raw
                    or len(raw) > _EXPERIENCE_SCAN_BYTES):
                return ""
            try:
                args = _json.loads(raw)
            except ValueError:
                return ""
            if not isinstance(args, dict):
                return ""
            path = str(args.get("path") or "")
            if not path.lower().endswith((".inp", ".txt")):
                return ""
            content = args.get("content") or args.get("new_string") or ""
            if not isinstance(content, str):
                return ""
            if len(content) > _EXPERIENCE_INPUT_BYTES:
                return ""
            from delfin.orca_knowledge.experience import parse_input
            parsed = parse_input(content)
            if parsed["element_counts"] and parsed["simple_input_keywords"]:
                return content
            return ""
    return ""


def experience_context(engine: Any) -> str:
    """Recorded-experience advice for the input this conversation last
    wrote, or ''.

    The one product caller of ``delfin.orca_knowledge.experience``'s
    lookup: when the conversation has written an ORCA input and the user
    has set ``orca.experience_records`` to a records .jsonl (what
    ``experience.main`` writes), the few most similar recorded runs --
    each with its outcome, failed runs labelled FAILED -- go into the
    memory context, fenced as untrusted notes. No input written, no store
    configured, nothing similar: the empty string. A settings file that
    cannot be read costs nothing either: this never raises and never
    blocks the turn.
    """
    try:
        inp_text = _latest_inp_text(engine)
        if not inp_text:
            return ""
        from delfin.orca_knowledge.experience import (advice_for_input,
                                                      store_path)

        path = store_path()
        if not path:
            return ""
        text = advice_for_input(inp_text, path)
        if not text:
            return ""
        from . import untrusted
        from .project_memory import _fence_nonce
        # Recorded run outcomes are background for the input being
        # written, not the project's conventions: the notes fence, as for
        # recalled memory. Deterministic nonce (same scheme as the
        # project-instruction fence): the block stays byte-stable between
        # turns while the advice is unchanged, so the prompt prefix keeps
        # its cache.
        return untrusted.wrap_as("notes", "orca experience records", text,
                                 nonce=_fence_nonce(text))
    except Exception:
        return ""


def memory_context(engine: Any, user_text: str) -> str:
    """The project rules, then experience advice, then the greeting hint;
    "" when none applies."""
    parts = [project_instructions(engine), experience_context(engine)]
    if not _is_harness(user_text):
        parts.append(greeting_hint(user_text))
    return "\n\n".join(p for p in parts if p)


def user_message(user_text: str) -> str:
    """``user_text`` with the verify hint appended when it applies.

    A ``HarnessText`` comes back unchanged (same object, same type), so the
    engine still marks the row as harness-written.
    """
    if _is_harness(user_text):
        return user_text
    hint = verify_hint(user_text)
    return f"{user_text}\n\n{hint}" if hint else user_text


__all__ = ["experience_context", "greeting_hint", "memory_context",
           "project_instructions", "user_message", "verify_hint"]
