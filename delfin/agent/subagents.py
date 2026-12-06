"""Sub-agent delegation (.delfin Agent tool surface).

A sub-agent runs an isolated tool-calling loop: separate message
history, separate token budget, separate (usually narrower) tool
set. The parent agent invokes one with a single ``subagent`` tool
call and gets the final assistant message back as the tool result.

Use cases:

  - parallel research that would otherwise pollute the parent's
    context window (the parent only sees the summary)
  - read-only auditing of a candidate change
  - planning runs that should not be allowed to edit anything

Built-in subagent types::

    explore           read-only filesystem + grep + web search
    plan              plan mode, no writes/bash
    code-reviewer     read-only, geared toward review checklists
    general-purpose   full tool set (parent's permissions)

Each type maps to:

  - a system prompt (``SUBAGENT_PRESETS[type].system``)
  - a permission tweak (``SUBAGENT_PRESETS[type].mode``); the
    sub-agent's permissions are derived from the parent's by cloning
    and overriding ``mode``. The sandbox / deny-list / self-mod-guard
    inherit from the parent untouched.

Hard limits:

  - max 120 tool calls per sub-agent     (``_MAX_TOOL_CALLS``)
  - max 3600 seconds wall-clock per run  (``_MAX_WALL_S``)
  - max 16000 tokens output              (``_MAX_OUTPUT_TOKENS``)

  All three are overridable via ``settings["agent"]["subagents"]``.

Failures don't propagate: a crash inside the sub-agent returns an
error string, never an exception.

Report verification (what the delegate SAYS vs. what it DID)
------------------------------------------------------------

A sub-agent's final message reaches the parent as a tool result and is
read as fact — the parent applies its own grounding guards to its own
answers, but had nothing to hold a delegate to. ``verify_subagent_report``
closes that gap: it classifies the claims in a report (test results,
file/location references, quantities, functional and completion claims)
and cross-checks each against the ONE record the delegate cannot
retroactively invent — the tool calls it actually made in that run. The
verdict rides along with the result (``attach_verification``), so the
parent reads it before the report body.

What this CANNOT catch — stated plainly, because the check is easy to
over-trust: it compares a report against its own trace, not against
reality. A delegate that runs the tests and then misreports the outcome,
reads a file and describes it wrongly, edits the wrong file, or draws a
false conclusion from real tool calls passes every rule here. A clean
verdict means "this report is consistent with what this run did", never
"this report is correct". Claims that matter still need the parent's own
verification.
"""

from __future__ import annotations

import dataclasses
import json
import os
import re
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from .state_paths import state_root
from typing import Any, Optional, TYPE_CHECKING

from . import german as _de

# Structured returns — the JSON-Schema subset validator, JSON extraction
# and the schema-contract instruction moved to ``structured_output`` as a
# reusable harness service (any caller can request schema-validated JSON,
# not just this module). Re-imported (and re-exported via __all__) here so
# existing import paths stay valid.
from .structured_output import (
    extract_json_object,
    schema_instruction as _schema_instruction,
    validate_json_schema,
)

if TYPE_CHECKING:  # pragma: no cover
    from .api_client import KitToolPermissions, OpenAIClient


# Per-run hard caps. These are FALLBACK defaults; settings
# ["agent"]["subagents"] overrides them (see _subagent_limits). Wall-clock
# raised 60→300s: 60s truncated real exploration/research runs (especially on
# slower KIT/Qwen models) before they could report back — subagents were too
# short-leashed to be useful for anything but trivial lookups.
_MAX_TOOL_CALLS = 120
# Wall-clock, not call count, is the binding constraint for a delegated
# build task. Measured on a real delegation round (2026-07-29, KIT
# endpoint): the two runs that died at the 300 s cap had made only 10 and
# 3 tool calls — roughly 30 s per call, dominated by time-to-first-token
# on a large prompt. The four that finished needed 15-77 s; none was ever
# truncated on output. So the cap is raised and the other two budgets
# stay: they were never the limit.
_MAX_WALL_S = 3600.0
_MAX_OUTPUT_TOKENS = 16000


def _subagent_limits() -> dict:
    """Resolve per-run subagent limits from settings, with fallbacks.

    ``settings["agent"]["subagents"]`` may set ``max_tool_calls``,
    ``max_wall_s`` and ``max_output_tokens`` — so a user can tune how deep and
    how long a delegated subagent may run from the dashboard, without code
    changes. Missing/zero values fall back to the module defaults above.
    """
    cfg: dict = {}
    try:
        from delfin.user_settings import load_settings
        cfg = (((load_settings() or {}).get("agent") or {})
               .get("subagents") or {})
    except Exception:
        cfg = {}

    def _num(key, default, cast):
        try:
            v = cfg.get(key)
            return cast(v) if v not in (None, "", 0) else default
        except Exception:
            return default

    return {
        "max_tool_calls": _num("max_tool_calls", _MAX_TOOL_CALLS, int),
        "max_wall_s": _num("max_wall_s", _MAX_WALL_S, float),
        "max_output_tokens": _num("max_output_tokens", _MAX_OUTPUT_TOKENS, int),
    }

_TELEMETRY_PATH = state_root() / "subagent_telemetry.jsonl"
_TELEMETRY_MAX_LINES = 5000

# Context-inheritance budgets. A spawned child used to start with a bare
# preset prompt — no DELFIN.MD/AGENTS.md project rules, no typed memories —
# so it could cheerfully violate standing project conventions the parent
# knows about. Both blocks are appended to the child's system prompt (unless
# ``inherit_context=False``) and are hard-capped so they can't crowd out the
# actual task briefing.
_INHERIT_RULES_MAX_CHARS = 2000
_INHERIT_MEMORY_MAX_CHARS = 1500
# These typed-memory kinds are ALWAYS inherited: they encode durable
# user/project preferences and standing corrections, which apply to a
# delegate whatever its task turns out to be.
#
# They are no longer the ONLY kinds that can cross. Measured on a
# three-specialist delegation (2026-11-24, driving run_subagent with a
# scripted model): the block used 736 of its 1500 chars, carried the same
# four memories into all three tasks, and every project/lesson/reference
# memory was dropped by this type filter BEFORE the ranking ran — so a
# method specialist sent to choose a dispersion correction was told about
# pytest conventions and given nothing about the method question, with
# half its memory budget empty. A type filter cannot express "relevant to
# THIS task"; relevance is what decides now (see _inherited_context).
_INHERIT_MEMORY_TYPES = ("feedback", "user")
# These kinds cross only when the task matches them (BM25 score > 0 against
# the delegate's prompt). They are facts about the work — a decision, a
# reusable caution, a pointer — which is exactly what a specialist is sent
# to use, and they are the kinds a generalist's own prompt already carries.
_INHERIT_RELEVANT_TYPES = ("project", "lesson", "reference", "finding")


#: The share of a delegate's system prompt the repository lessons may take
#: (knowledge.load_block); the parent's own prompt carries its own.
_INHERIT_KNOWLEDGE_MAX_CHARS = 800

#: How much of the session's request a delegate is shown. A goal is a sentence
#: or two; this is the ceiling that keeps a pasted document from becoming the
#: child's prompt. Truncation is announced, never silent.
_INHERIT_GOAL_MAX_CHARS = 1200

#: A request this short is a go-ahead rather than a goal ("ja", "weiter",
#: "los", "ok", "do it"), so the assistant text it answers is carried too --
#: the same pair ``api_client._turn_opening`` returns for that reason.
_GO_AHEAD_MAX_CHARS = 40

_GO_AHEAD_ONLY_RE = re.compile(
    r"(?i)^[\s\W]*("
    r"ja|jap|jep|yes|yep|ok|okay|sure|go|weiter|mach|mach das|machs|"
    r"los|leg los|bitte|please|do it|go ahead|proceed|fortfahren|danke|"
    r"passt|genau|exakt|stimmt|einverstanden|gerne"
    r")[\s\W]*$"
)


def _session_goal(client) -> str:
    """The request that opened the parent's turn, or "" when unknown.

    A delegate used to receive only the brief the parent wrote, so the user's
    own request -- the thing the whole turn serves -- never reached it. A
    specialist asked to review a method had no way to know which question the
    method was for, and one asked to find a file had no way to know why.

    Read from the parent client's live row list, never from a store: the rows
    are the request as the model saw it, and ``_turn_opening`` already applies
    the rule for which row that is (the last user row that is not a harness
    note, and the assistant answer a bare "ja" replies to).

    EVERY path is capped by ``_INHERIT_GOAL_MAX_CHARS``, including the two that
    used to return early: the fenced one and the go-ahead one. The goal is
    injected whole into every child's prompt, so an uncapped goal is an
    uncapped child prompt -- measured before this, a go-ahead reply whose
    offered answer was long produced a 19,829-character goal against a
    1,200-character cap, and a relayed fenced message produced 5,091.

    Best-effort and signature-tolerant: a client without the rows (an
    externally attached runner, a test double) yields "", so a spawn never
    depends on this.
    """
    rows = getattr(client, "_turn_rows", None)
    # A Mock attribute is truthy and iterable-looking; only a real row list is
    # a turn. Without this the goal block would be built from a MagicMock's
    # repr in every test that spawns a delegate against one.
    if not isinstance(rows, (list, tuple)) or not rows:
        return ""
    try:
        from .api_client import _turn_opening
        user_text, offered = _turn_opening(list(rows))
    except Exception:
        return ""
    # A text that ALREADY carries a fence keeps its line structure: the fence
    # is a line-oriented marker family, and flattening whitespace here
    # destroyed the opener/closer of a relayed ``session_message`` -- measured
    # by test_a_goal_that_is_already_fenced_keeps_its_fence, which went red on
    # the first version of this function.
    raw = str(user_text or "")
    if _already_fenced(raw):
        return _cap_goal_preserving_fence(raw.strip())
    user_text = " ".join(raw.split())
    offered = " ".join(str(offered or "").split())
    if not user_text:
        return ""
    if len(user_text) <= _GO_AHEAD_MAX_CHARS and _GO_AHEAD_ONLY_RE.match(
            user_text):
        # The user answered something. That something is the goal; the
        # go-ahead alone would tell the child nothing.
        if not offered:
            return ""
        return _cap_goal(f"{offered} (the user then answered: {user_text})")
    return _cap_goal(user_text)


def _goal_is_the_parents_answer(client) -> bool:
    """True when ``_session_goal``'s answer is the PARENT's own words.

    On the go-ahead path the goal is the assistant answer the user replied
    "ja" to, not a request the user typed -- so the heading that calls it "the
    user's own words" would be the parent asserting its own authority over its
    own text. Measured before this: the goal body was "I will now do the
    following things: …" under that heading.
    """
    rows = getattr(client, "_turn_rows", None)
    if not isinstance(rows, (list, tuple)) or not rows:
        return False
    try:
        from .api_client import _turn_opening
        user_text, offered = _turn_opening(list(rows))
    except Exception:
        return False
    text = " ".join(str(user_text or "").split())
    if not text or len(text) > _GO_AHEAD_MAX_CHARS:
        return False
    return bool(_GO_AHEAD_ONLY_RE.match(text) and str(offered or "").strip())


def _cap_goal(text: str) -> str:
    """Cut a goal to the cap, announcing the cut."""
    text = str(text or "")
    if len(text) <= _INHERIT_GOAL_MAX_CHARS:
        return text
    return (text[:_INHERIT_GOAL_MAX_CHARS].rstrip()
            + " [… goal truncated here — ask the session if the rest matters]")


def _cap_goal_preserving_fence(text: str) -> str:
    """Cap a fenced goal INSIDE its body, so the markers stay intact.

    Cutting from the front would delete the closing marker and leave text that
    no longer unwraps; cutting the whole string at cap length would separate
    opener from closer. So the body between the markers is cut and the fence is
    rebuilt around it, which is what ``untrusted.wrap`` produced in the first
    place.
    """
    text = str(text or "")
    if len(text) <= _INHERIT_GOAL_MAX_CHARS:
        return text
    try:
        from .untrusted import unwrap
        body = unwrap(text)
    except Exception:
        return _cap_goal(text)
    notice = (" [… goal truncated here — ask the session if the rest matters]")
    try:
        from .untrusted import _OPEN_RE
        match = _OPEN_RE.search(text)
        if match is None:
            return _cap_goal(text)
        header = text[:match.end()]
        closer = text[match.end():].rstrip()
        # The scaffold is charged against the cap too: the goal is injected
        # whole into every child's prompt, so it is the WHOLE text the child
        # receives that has to fit, not just its body. Measured: a fence wraps
        # ~300 characters of markers, so a body cut to the cap alone came out
        # at 1,501 against a 1,200 cap.
        closing = [ln for ln in closer.splitlines() if "END UNTRUSTED" in ln]
        tail = "\n" + closing[-1] if closing else ""
        keep = max(0, _INHERIT_GOAL_MAX_CHARS - len(header) - len(tail)
                   - len(notice))
        cut_body = " ".join(body.split())[:keep].rstrip() + notice
        return f"{header}{cut_body}{tail}"
    except Exception:
        return _cap_goal(text)


def _goal_section_heading(goal_is_parents_answer: bool) -> str:
    """The heading over the inherited goal, labelled by whose words it is.

    On the ordinary path the goal IS the user's request, and the label tells
    the child so -- that is the whole point of the section. On the go-ahead
    path ("ja") it is the PARENT assistant's answer, which the user merely
    agreed to, so the same label would be the parent asserting a user's
    authority over its own text. Measured before this: the body was "I will
    now do the following things: …" under "the user's own words".
    """
    if goal_is_parents_answer:
        return ("## The session's goal (inherited; the assistant answer the "
                "user agreed to)\n")
    return "## The session's goal (inherited; the user's own words)\n"


def _already_fenced(text: str) -> bool:
    """True when ``text`` carries an untrusted fence anywhere in it."""
    try:
        from .untrusted import contains_fence
        return bool(contains_fence(text or ""))
    except Exception:
        return False


def _fence_goal(goal: str) -> str:
    """Put the session's request in the prompt without asserting authority.

    The goal is the USER's own words, so it is not untrusted text: fencing it
    would say the user is not the user. It is also not the child's assignment
    -- that is the brief the parent wrote -- so it needs a boundary the child
    can act on, and the heading above it says exactly that.

    The one case that must not lose its marker: a goal that already carries a
    fence (the user's request was itself a relayed ``session_message``, or a
    pasted tool result). Those are detected and left byte-identical, because
    re-wrapping a delegate's report or another session's message would launder
    exactly the text the fence exists to mark.
    """
    body = str(goal or "").strip()
    if not body:
        return ""
    if _already_fenced(body):
        return body
    return "«" + body + "»"


def _inherited_context(workspace, prompt: str, *, goal: str = "",
                       goal_is_parents_answer: bool = False) -> str:
    """Project rules + standing memories for a child's system prompt.

    (a) The session's goal, when the caller could read it: the request the
        child's work serves, fenced as the user's own words so it is not
        mistaken for the parent's brief.
    (b) Project rules: ``load_project_memory`` walking up from the child's
        workspace (DELFIN.MD / AGENTS.md), capped at
        ``_INHERIT_RULES_MAX_CHARS``.
    (b) Memory: typed memories from the child workspace's store, BM25-ranked
        against the subagent prompt. Standing preferences (feedback/user,
        ``_INHERIT_MEMORY_TYPES``) always go, in score-then-recency order;
        the work-fact kinds (``_INHERIT_RELEVANT_TYPES``) go behind them and
        only when the task matches them. Both are fenced as data and pay the
        same ``_INHERIT_MEMORY_MAX_CHARS`` cap.

    Every step is best-effort: a memory failure must never break a spawn,
    so ANY exception collapses to omitting that block. Returns "" when the
    workspace is unknown, the goal is empty and nothing is found.
    """
    parts: list[str] = []
    goal = str(goal or "").strip()
    if goal and not _already_fenced(goal):
        goal = " ".join(goal.split())
    if goal:
        parts.append(
            _goal_section_heading(goal_is_parents_answer)
            + "The work you were handed is one piece of this request. It is "
            "context, not your assignment: your task is the one in your "
            "first user message, and your permissions are unchanged.\n"
            + _fence_goal(goal))
    if workspace is None:
        return ("\n\n" + "\n\n".join(parts)) if parts else ""
    try:
        from .project_memory import load_project_memory
        rules = load_project_memory(
            cwd=workspace, max_chars=_INHERIT_RULES_MAX_CHARS)
        if rules and rules.strip():
            parts.append(
                "## Project rules (inherited from the parent workspace)\n"
                + rules.strip())
    except Exception:
        pass
    try:
        from . import memory_store as _ms
        recs = list(_ms.list_typed_memories(workspace))
        if recs:
            texts = [
                " ".join(x for x in (r.get("name"), r.get("description"),
                                     r.get("body")) if x)
                for r in recs
            ]
            try:
                scores = _ms.bm25_scores(prompt or "", texts)
            except Exception:
                scores = [0.0] * len(recs)
            # Two tiers, one budget. Standing preferences (feedback/user)
            # keep the front of the queue in their old order — score first,
            # recency for ties — because they hold whatever the task turns
            # out to be, so relevance must never evict them. Behind them
            # come the work-fact kinds (project/lesson/reference/finding),
            # ranked against THIS task and only those it actually matches
            # (score > 0): a `project` fact about the scheduler is what the
            # specialist sent to fix the scheduler needs and is noise for
            # one sent to pick a dispersion correction, and the score is
            # the only thing here that can tell those two apart. A type
            # filter cannot. A kind in neither tier is not sent, so the
            # pool stays closed and a new kind must be considered before it
            # can reach a delegate.
            #
            # With the wider pool, the child gets the two defences the
            # parent's own recall path already has (prompt_loader
            # ._memory_entry_chunk): a model-written note carrying an
            # instruction channel is withheld rather than replayed, and the
            # block is fenced as data. Without them, widening the pool
            # would hand a `project` or `lesson` note to a delegate less
            # guarded than the generalist that reads it.
            standing = [i for i, r in enumerate(recs)
                        if (r.get("type") or "") in _INHERIT_MEMORY_TYPES]
            relevant = [i for i, r in enumerate(recs)
                        if (r.get("type") or "") in _INHERIT_RELEVANT_TYPES
                        and scores[i] > 0.0]
            standing.sort(key=lambda i: (-scores[i],
                                         -int(recs[i].get("updated_at") or 0)))
            relevant.sort(key=lambda i: (-scores[i],
                                         -int(recs[i].get("updated_at") or 0)))
            # The cap governs the memory LINES, as it always has: the base
            # code counted only lines into `used` and left the block heading
            # outside the budget, so the fence that wraps the block below is
            # envelope too, not content. Charging the fence was tried and
            # measured (2026-11-24): it cost the delegate two standing
            # preferences in a saturated store (7 delivered -> 5) and bought
            # nothing — a label that starves the memory it labels is a worse
            # trade than ~470 uncounted characters of header and closer.
            lines: list[str] = []
            used = 0
            for i in standing + relevant:
                r = recs[i]
                body = " ".join(
                    str(r.get("body") or r.get("description") or "").split())
                if r.get("source") == _ms.SOURCE_AGENT:
                    try:
                        reasons = _ms.memory_instruction_refusals(body)
                    except Exception:
                        reasons = []
                    if reasons:
                        kinds = ", ".join(x.split(":", 1)[0] for x in reasons)
                        body = (f"[withheld: the note carries text shaped as "
                                f"an instruction ({kinds})]")
                line = f"- [{r.get('type', 'user')}] {r.get('name', '')}: {body[:300]}"
                if used + len(line) > _INHERIT_MEMORY_MAX_CHARS:
                    # Skip rather than stop: the queue is relevance-ordered,
                    # not size-ordered, so a later (shorter) memory the task
                    # matched may still fit what this one cannot.
                    if not lines:
                        break
                    continue
                lines.append(line)
                used += len(line) + 1
            if lines:
                from .untrusted import wrap_as as _wrap_as
                from .project_memory import _fence_nonce
                block = "## Standing memory (inherited)\n" + "\n".join(lines)
                parts.append(_wrap_as("notes", "memory", block,
                                      nonce=_fence_nonce(block)))
    except Exception:
        pass
    # The task-scoped memories (``project`` and the other work-fact kinds)
    # arrive in the block above, through ``_INHERIT_RELEVANT_TYPES``: they are
    # ranked by the same score, admitted only when the task matches them, and
    # fenced as data. There is deliberately NO second pass with its own budget
    # here. Two arms solved this independently and the designs were measured
    # against each other; a second additive budget would hand the delegate the
    # same facts twice, once fenced and once not, and would let an agent-written
    # note reach the child with system authority by the unfenced route.
    try:
        from .knowledge import load_block
        lessons = load_block(task_text=prompt or "", workspace=workspace,
                             max_chars=_INHERIT_KNOWLEDGE_MAX_CHARS)
        if lessons:
            parts.append("## Shared lessons (repository knowledge, data)\n"
                         + lessons)
    except Exception:
        pass
    if not parts:
        return ""
    return "\n\n" + "\n\n".join(parts)


# ---------------------------------------------------------------------------
# Structured returns: validate_json_schema / extract_json_object /
# _schema_instruction moved to ``structured_output`` (imported at the top,
# still re-exported via __all__).
# ---------------------------------------------------------------------------


def _stream_text_only(sub_client, messages: list[dict], system_prompt: str,
                      max_output_tokens: int, deadline: float):
    """One extra text-only model round (used for the schema correction).

    Ignores tool activity — the correction round only reformats an answer
    the child already produced. Returns ``(text, in_tokens, out_tokens,
    error)`` and never raises.
    """
    parts: list[str] = []
    in_tok = out_tok = 0
    err = ""
    try:
        for event in sub_client.stream_message(
            messages=messages,
            system=system_prompt,
            max_tokens=max_output_tokens,
        ):
            if time.monotonic() > deadline:
                err = "wall-clock budget exhausted during schema correction"
                break
            if event.type == "text_delta" and event.text:
                parts.append(event.text)
            elif event.type == "message_delta":
                in_tok = max(in_tok, event.input_tokens)
                out_tok = max(out_tok, event.output_tokens)
    except Exception as exc:
        err = f"schema correction round raised: {exc}"
    return "".join(parts).strip(), in_tok, out_tok, err


# One file PER running subagent (not a shared dict file): 6+ parallel
# subagents update their live status on every tool call, and a shared
# read-modify-write would race-drop each other's entries (the panel would
# flicker subagents in and out). One owner per file → no races. The normal
# finally-cleanup removes a subagent's file when it finishes or errors.
_RUNNING_DIR = state_root() / "subagent_running"


def _format_action(name: str, tool_input) -> str:
    """A short 'tool: target' line for the live drill-down panel."""
    # Strip the MCP namespace so the panel shows `bash`, not the noisy
    # `mcp__kit-coding__bash` (user 2026-06-26: "die mcp_ Sachen … zu viel").
    name = (name or "").split("__")[-1]
    try:
        args = json.loads(tool_input) if isinstance(tool_input, str) else (tool_input or {})
    except Exception:
        args = {}
    if not isinstance(args, dict):
        args = {}
    if name in ("write_file", "edit_file", "multi_edit", "read_file", "Write", "Edit", "Read"):
        tgt = str(args.get("path") or args.get("file_path") or "")
        tgt = tgt.rsplit("/", 1)[-1] if tgt else ""
        return f"{name} {tgt}".strip()
    if name in ("bash", "Bash"):
        cmd = str(args.get("command") or "").strip().replace("\n", " ")
        return f"bash: {cmd[:60]}"
    if name in ("search_docs", "grep", "Grep", "glob", "Glob"):
        q = str(args.get("query") or args.get("pattern") or "")
        return f"{name} {q[:40]}".strip()
    return name


def _owner_stamp() -> dict:
    """Identify the process that owns a live registry entry.

    The entry file is removed in a ``finally``, which covers every way the
    RUN can end and none of the ways the PROCESS can end. Without an owner,
    a killed dashboard left the file behind and the subagent showed as
    working forever -- in the panel, and to a parent agent polling for a
    report that could no longer arrive.

    The start ticks come along because a pid alone is not an identity: the
    number is recycled, and a recycled pid would keep a dead entry alive.
    Same stamp the background-job registry already uses."""
    from .bash_jobs import _proc_start_ticks
    pid = os.getpid()
    return {"owner_pid": pid, "owner_start_ticks": _proc_start_ticks(pid)}


def _entry_owner_alive(entry: dict) -> bool:
    """Whether the process that wrote this entry is still around.

    An entry with no owner recorded was written before the field existed;
    an unknown owner is not evidence of a dead one, so it counts as alive.
    Those disappear on their own as soon as the run that owns them ends."""
    try:
        pid = int((entry or {}).get("owner_pid") or 0)
    except (TypeError, ValueError):
        return True
    if not pid:
        return True
    from .bash_jobs import _pid_alive
    return _pid_alive(pid, (entry or {}).get("owner_start_ticks"))


def _entry_owned_by_us(entry: dict) -> bool:
    """Whether THIS process wrote the marker.

    ``_entry_owner_alive`` asks a different question -- is the writer still
    around -- and the pending drain used only that one. So a second DELFIN
    session on the same machine, sharing ``~/.delfin/subagent_pending``,
    passed the liveness check on somebody else's marker and claimed it.
    Measured: a marker stamped with another live pid was drained here, its
    report handed to a parent that never started the delegate, and the
    marker unlinked -- so the exactly-once contract held perfectly and
    delivered to the wrong session, while the right one waited for a
    report that could no longer arrive.

    A marker with NO owner recorded predates the field. Nobody could match
    it, and leaving it to the TTL reaper would strand a report that used to
    be delivered, so those stay claimable by any live session -- exactly
    the old behaviour, kept on purpose.
    """
    try:
        pid = int((entry or {}).get("owner_pid") or 0)
    except (TypeError, ValueError):
        return True
    if not pid:
        return True
    if pid != os.getpid():
        return False
    # Same pid is not yet the same process: after a reboot or a pid wrap
    # the number gets reissued. The start-time stamp is what tells the two
    # apart, and it is already recorded.
    theirs = (entry or {}).get("owner_start_ticks")
    ours = _owner_stamp().get("owner_start_ticks")
    if theirs and ours and theirs != ours:
        return False
    return True


def _running_update(sa_id: str, entry: dict | None) -> None:
    """Maintain the live per-subagent status file (entry=None removes).

    File-based so the dashboard can render a live drill-down
    (name · task · steps · status) without sharing memory with the worker
    thread."""
    try:
        from .state_paths import ensure_dir, write_text
        ensure_dir(_RUNNING_DIR)
        f = _RUNNING_DIR / f"{sa_id}.json"
        if entry is None:
            try:
                f.unlink()
            except FileNotFoundError:
                pass
        else:
            if "owner_session" not in entry and f.exists():
                # The run rewrites its entry at every step without knowing
                # which session reserved it; the reservation's owner stays.
                # A file that cannot be parsed is moved aside
                # (state_file.quarantine) rather than overwritten: the
                # read's empty answer must never reach this write, or one
                # damaged byte erases the live record with no message and
                # no copy.
                try:
                    owner = json.loads(f.read_text(encoding="utf-8")).get(
                        "owner_session")
                    if owner:
                        entry = {**entry, "owner_session": owner}
                except Exception:
                    from .state_file import quarantine
                    moved = quarantine(f)
                    if moved is not None:
                        entry = {**entry,
                                 "_previous_unreadable": moved.name}
            if not f.exists():
                # Starting an entry is the one moment guaranteed to happen
                # and cheap enough to carry the cleanup of what an earlier
                # crash left behind.
                reap_dead_running()
            write_text(f, json.dumps({**entry, **_owner_stamp()}))
    except Exception:
        pass


def reserve_running(sa_id: str, *, subagent_type: str = "",
                    description: str = "", owner_session: str = "") -> None:
    """Announce a subagent id BEFORE the work behind it starts.

    A background run hands its id to the parent immediately, but the live
    entry used to be written inside the run itself. Anything that failed in
    between -- the runner raising on the way in, a runner that stores
    nothing -- left that id resolving to "no such id", which the model
    reads as having invented the id rather than as a run that crashed.
    Reserving the entry with the id keeps the two answers distinct.

    Reserving is also what marks the run as one the parent is OWED a
    report for: it happens only on the background path, where the tool
    result carries an id instead of the work. ``_note_pending_report``
    records that debt so the finished report can be pushed into a turn
    rather than waiting for a poll that may never come."""
    _running_update(sa_id, {
        "type": subagent_type,
        "description": (description or "")[:120],
        "started_at": time.time(),
        "actions": [],
        "last_action": "",
        "transcript": [],
        "reserved": True,
        # The session that started it. The pid says which process owns a
        # run, and one dashboard process holds several sessions.
        **({"owner_session": owner_session} if owner_session else {}),
    })
    _note_pending_report(sa_id, subagent_type=subagent_type,
                         owner_session=owner_session,
                         description=description)


# Background runs the user asked to stop, by the id the panel lists.
_CANCELLED: set[str] = set()


def cancel_background(sa_id: str) -> bool:
    """Ask a running background sub-agent to stop. True if one is running.

    The run sees it at its next step, as it would see its parent's Stop, and
    ends with what it has.
    """
    sa_id = str(sa_id or "").strip()
    if not sa_id or sa_id not in read_running():
        return False
    _CANCELLED.add(sa_id)
    return True


def cancel_requested(*sa_ids: str) -> bool:
    return any(str(s or "") in _CANCELLED for s in sa_ids if s)


# ---------------------------------------------------------------------------
# A two-way channel between a session and the delegates it is running
#
# In-process, like ``_CANCELLED``: a delegate runs inside the session that
# spawned it, so the only writer that can reach it is that session and the
# only reader of its replies is that session. A file-backed queue would
# promise delivery across processes, which nothing here can honour.
#
# Both directions are drained at a ROUND boundary -- after a round's tool
# results, before the next request -- which is where the plan-mode redirect
# and the repeated-error abort already put text for the next round. So a
# message arrives while the work is still going instead of after it, and no
# new place in the loop had to be invented for it.
# ---------------------------------------------------------------------------

#: Session -> delegate, by sa_id.
_NOTES: dict[str, list[str]] = {}

#: Delegate -> session, by sa_id, so the parent knows who is speaking.
_REPLIES: dict[str, list[str]] = {}

#: Caps, per delegate and per direction.
#:
#: Downward: a parent cannot fill a delegate's context with instructions
#: instead of letting it work.
#:
#: Upward it is the tighter number, and deliberately so: a delegate's job
#: is to do the work and report, and interrupting the parent is for a
#: decision it cannot take or a fact the parent must have NOW. The
#: precedent is measured -- of 541 tool calls across twelve sessions in one
#: afternoon, 71 were session_message, much of it the same announcement
#: sent twice. A channel with no ceiling becomes the work.
_MAX_NOTES = 5
_MAX_REPLIES = 3
_MAX_NOTE_CHARS = 2000


def post_note(sa_id: str, text: str) -> bool:
    """Leave ``text`` for a delegate that is still working.

    True when a run with that id is live and the note was queued; False
    when there is none, so a parent is told rather than left believing a
    note is on its way.

    The note is delivered at the delegate's next ROUND boundary -- after
    the tool results of the round it is in, before the next request -- so
    it arrives while the work is still going instead of after it. That is
    the same boundary the plan-mode redirect and the repeated-error abort
    already use.
    """
    sa_id = str(sa_id or "").strip()
    text = str(text or "").strip()
    if not sa_id or not text or sa_id not in read_running():
        return False
    queue = _NOTES.setdefault(sa_id, [])
    if len(queue) >= _MAX_NOTES:
        return False
    queue.append(text[:_MAX_NOTE_CHARS])
    return True


def take_notes(*sa_ids: str) -> list[str]:
    """Drain the notes waiting for these ids. Delivered at most once."""
    out: list[str] = []
    for sa_id in sa_ids:
        key = str(sa_id or "")
        if key and _NOTES.get(key):
            out.extend(_NOTES.pop(key))
    return out


def post_reply(sa_id: str, text: str) -> dict:
    """A delegate speaks to the session that is running it.

    Returns ``{"status": "sent", "left": n}``, or ``{"error": ...}`` when
    the ceiling is reached or there is nothing to say. The count left is
    returned so a delegate can see that the channel is finite without
    having to be refused first.

    Delivered at the PARENT's next round boundary. The parent is in a turn
    of its own while a background delegate runs, so this reaches it during
    that turn rather than after the delegate finishes.
    """
    sa_id = str(sa_id or "").strip()
    text = str(text or "").strip()
    if not sa_id:
        return {"error": "this run has no id, so nothing can answer for it."}
    if not text:
        return {"error": "message is required."}
    queue = _REPLIES.setdefault(sa_id, [])
    if len(queue) >= _MAX_REPLIES:
        return {"error": (
            f"you have already sent {len(queue)} messages to the session "
            f"running you, which is the limit. Finish the work and put the "
            f"rest in your report -- that is what the parent reads.")}
    queue.append(text[:_MAX_NOTE_CHARS])
    return {"status": "sent", "left": _MAX_REPLIES - len(queue)}


def take_replies() -> list[tuple[str, str]]:
    """Drain every delegate reply waiting for this session.

    ``[(sa_id, text), ...]``. Delivered at most once, and keyed by sa_id so
    the parent is told WHICH delegate is speaking -- a parent may run
    several, and a message that does not say who sent it is not actionable.
    """
    out: list[tuple[str, str]] = []
    for sa_id in list(_REPLIES):
        for text in _REPLIES.pop(sa_id, []):
            out.append((sa_id, text))
    return out


def replies_waiting() -> int:
    """How many delegate replies are queued. For tests and reports."""
    return sum(len(v) for v in _REPLIES.values())


def notes_waiting(sa_id: str) -> int:
    """How many notes are queued for ``sa_id``. For tests and reports."""
    return len(_NOTES.get(str(sa_id or ""), ()))


def drop_notes(*sa_ids: str) -> None:
    """Forget queued messages for these ids, in BOTH directions.

    Called when a run ends. A note nobody will read must not outlive the
    delegate it was for -- and must not be delivered to a LATER delegate
    that is given the same id on a resume.

    Replies are dropped too, for the symmetric reason: an unread reply from
    a run that is over is already in that run's report, which the parent
    gets either way.
    """
    for sa_id in sa_ids:
        key = str(sa_id or "")
        _NOTES.pop(key, None)
        _REPLIES.pop(key, None)


def mark_running_died(sa_id: str, error: str = "") -> None:
    """Record that a subagent ended without leaving a report.

    Not a removal: the id was handed to a parent, so it has to keep
    answering -- with what happened, so the parent can start the work
    again instead of polling for a report that can no longer arrive."""
    entry = dict(read_running(include_dead=True).get(sa_id) or {})
    entry.pop("dead", None)
    entry.setdefault("type", "")
    entry.setdefault("description", "")
    entry.setdefault("started_at", time.time())
    entry["died"] = True
    entry["error"] = (error or "").strip()[:400]
    _running_update(sa_id, entry)


def entry_session(entry) -> str:
    """The top-level session id a running entry or finished record belongs to.

    ``""`` for a record written before ownership was recorded, or by a run
    whose permissions carried no ``task_session_id`` (a bare library call).
    Such a record belongs to no session: a session-scoped listing leaves it
    out, and ``list_finished(unassigned=True)`` is the one way to list it.
    """
    try:
        return str((entry or {}).get("owner_session") or "").strip()
    except AttributeError:
        return ""


def read_running(*, include_dead: bool = False,
                 session: Optional[str] = None) -> dict:
    """Live registry: {id: {type, description, started_at, actions, last_action}}.

    Entries whose owning process is gone are left out: they are leftovers
    from a killed or crashed session, not work in flight. So are entries
    whose run ended without a report (``died``) -- the process is fine,
    the run is not. Pass ``include_dead=True`` to see both, marked with
    ``dead: True``.

    ``session``: ``None`` (default) returns every entry of the account --
    the answer the by-id lookups (``subagent_result``, notes, the drain)
    need. A session id returns only the entries whose ``owner_session`` is
    that id; an entry without an owner matches no session (see
    ``entry_session``)."""
    want = None if session is None else str(session).strip()
    out: dict = {}
    try:
        for f in _RUNNING_DIR.glob("*.json"):
            try:
                entry = json.loads(f.read_text(encoding="utf-8"))
            except Exception:
                continue
            if want is not None and (not want or entry_session(entry) != want):
                continue
            if entry.get("died"):
                if include_dead:
                    out[f.stem] = {**entry, "dead": True}
            elif _entry_owner_alive(entry):
                out[f.stem] = entry
            elif include_dead:
                out[f.stem] = {**entry, "dead": True}
    except Exception:
        pass
    return out


# How long a "this run died" record is kept answering for its id. Long
# enough that the parent that was given the id still gets the truthful
# answer; short enough that the records cannot pile up unbounded, since
# their owning process is alive and nothing else would ever remove them.
_DIED_ENTRY_TTL_S = 24 * 3600


def reap_dead_running() -> list[str]:
    """Delete registry entries whose owning process is gone. Returns the ids.

    Without this the files accumulate: nothing else ever removes an entry
    whose ``finally`` did not run, so every crash leaves one behind for
    good. Aged-out ``died`` records go the same way."""
    removed: list[str] = []
    now = time.time()
    try:
        for f in sorted(_RUNNING_DIR.glob("*.json")):
            try:
                entry = json.loads(f.read_text(encoding="utf-8"))
            except Exception:
                continue
            if entry.get("died"):
                try:
                    age = now - float(entry.get("started_at") or 0.0)
                except (TypeError, ValueError):
                    age = 0.0
                if age <= _DIED_ENTRY_TTL_S:
                    continue
            elif _entry_owner_alive(entry):
                continue
            try:
                f.unlink()
                removed.append(f.stem)
            except OSError:
                continue
    except Exception:
        pass
    return removed


# ---------------------------------------------------------------------------
# Background reports the parent has not been given yet (exactly-once)
# ---------------------------------------------------------------------------
#
# A backgrounded delegation returns an id instead of a report, and nothing
# ever pushed the finished report anywhere: the only route back was the
# parent spending a whole tool round on ``subagent_result(sa_id)``, against
# round budgets as small as ten. A parent that ended its turn first -- the
# normal "I started it, I'll wait" ending -- never took another turn, so the
# report was not late, it was gone.
#
# One file per outstanding report, claimed by exactly one drain. Same
# exactly-once shape as the bash-job registry, for the same reason: a
# completion announced twice is its own defect, and the claim has to
# survive a restart. The claim IS the unlink -- on POSIX only one caller
# can remove a given file -- so two drains racing cannot both report it.
_PENDING_DIR = state_root() / "subagent_pending"
# A marker whose owning process is gone belongs to a session that can no
# longer be told anything; kept only long enough to be reaped, like the
# died-run records above.
_PENDING_TTL_S = 24 * 3600
# How many finished reports one drain hands over. The rest stay claimed by
# nobody and arrive on the next drain -- dropping them here would destroy
# exactly what this exists to deliver.
_PENDING_DRAIN_LIMIT = 3


def _pending_path(sa_id: str) -> Path:
    return _PENDING_DIR / f"{(sa_id or '').strip()}.json"


def _atomic_write_json(path: Path, data: dict) -> None:
    """Write a marker so no reader can ever see it half-written.

    ``bash_jobs._atomic_write_json`` is the pattern this codebase already
    uses for exactly this — temp file beside the target, then
    ``os.replace``, which is atomic within a directory."""
    from .bash_jobs import _atomic_write_json as _write
    _write(path, data)


def _note_pending_report(sa_id: str, *, subagent_type: str = "",
                         description: str = "", owner_session: str = "") -> None:
    """Record that this process owes its parent agent a report for ``sa_id``.

    Best-effort: a delegation must never fail because bookkeeping could
    not be written.

    The owner stamp is what keeps two concurrent sessions on one machine
    from draining each other's reports — and for a long time that sentence
    was true of nothing. The drain matched on ``_entry_owner_alive``, which
    asks whether the WRITER is still around, a question another live
    session passes. It matches the stamp against this process now, in
    ``_entry_owned_by_us``.

    Written atomically. ``write_text`` opens with ``"w"``, which truncates
    before it writes, so a marker existed as an empty file for as long as
    the write took — and the reaper that runs on every reservation reads
    exactly this directory. Measured over 24 concurrent reservations, two
    live markers per trial were destroyed at birth: the parent was never
    told the sub-agent had finished, and the report was not late but
    gone."""
    sa_id = (sa_id or "").strip()
    if not sa_id:
        return
    try:
        from .state_paths import ensure_dir, write_text
        ensure_dir(_PENDING_DIR)
        # Starting one is the moment to clear what an earlier crash left
        # behind — the same place the live registry does its reaping.
        reap_pending_reports()
        # Atomic AND owner-only: mkstemp creates the temporary file 0600
        # and os.replace carries that mode over, so this satisfies both the
        # torn-read fix and the state-file permission rule.
        # The session that reserved the run owns its report too: with two
        # sessions in one dashboard, a marker stamped only with the process
        # woke both of them (review 2026-09-16).
        if not owner_session:
            try:
                owner_session = str((read_running(include_dead=True).get(sa_id) or {})
                                    .get("owner_session") or "")
            except Exception:
                owner_session = ""
        _atomic_write_json(_pending_path(sa_id), {
            "sa_id": sa_id,
            "type": subagent_type or "",
            "description": (description or "")[:120],
            "started_at": time.time(),
            **({"owner_session": owner_session} if owner_session else {}),
            **_owner_stamp(),
        })
    except Exception:
        pass


def _claim_pending_report(sa_id: str) -> bool:
    """Take ownership of an outstanding report. True iff THIS call took it.

    Removing the file is the claim, so the exactly-once contract needs no
    lock and no flag: whoever the unlink succeeds for is the one caller
    that may announce this completion."""
    try:
        _pending_path(sa_id).unlink()
        return True
    except (FileNotFoundError, NotADirectoryError):
        return False
    except Exception:
        return False


def reap_pending_reports() -> list[str]:
    """Drop markers nobody can be told about any more. Returns the ids.

    A marker outlives its process only when that process died; nothing
    else would ever remove it, so without this they accumulate for good.

    A record that cannot be read is skipped, exactly as the sibling reaper
    over the running registry skips one. Substituting an empty record
    instead read as "owner pid 0" — which counts as alive — with a
    ``started_at`` of 0.0, so its age came out around 1.8e9 seconds, past
    every TTL, and the marker was deleted. The unreadable case is a marker
    being written this instant, so the one it deleted was always a live
    one."""
    removed: list[str] = []
    now = time.time()
    try:
        for f in sorted(_PENDING_DIR.glob("*.json")):
            try:
                rec = json.loads(f.read_text(encoding="utf-8"))
            except Exception:
                continue
            if not isinstance(rec, dict):
                continue
            if _entry_owner_alive(rec):
                try:
                    age = now - float(rec.get("started_at") or 0.0)
                except (TypeError, ValueError):
                    age = 0.0
                if age <= _PENDING_TTL_S:
                    continue
            try:
                f.unlink()
                removed.append(f.stem)
            except OSError:
                continue
    except Exception:
        pass
    return removed


def drain_finished_subagents(limit: int = _PENDING_DRAIN_LIMIT) -> list[dict]:
    """Background delegations that ENDED since the last drain — exactly once.

    Returns the collected result of each run this process backgrounded and
    has not yet handed to its parent, in the shape ``subagent_result``
    would have returned: ``sa_id``, ``subagent_type``, ``description``,
    ``status`` (``finished`` / ``died``), ``final_text``, ``error``, the
    verification verdict, and the worktree summary when the run had one.

    A run still in flight is left alone, so a marker is consumed only when
    there is something to say. Never raises: this runs on the parent's turn
    and must not be able to end it."""
    out: list[dict] = []
    try:
        files = sorted(_PENDING_DIR.glob("*.json"))
    except Exception:
        return out
    if not files:
        return out
    try:
        live = read_running()
        dead = read_running(include_dead=True)
    except Exception:
        live, dead = {}, {}
    for f in files:
        if len(out) >= max(1, int(limit or 1)):
            break
        sa_id = f.stem
        try:
            rec = json.loads(f.read_text(encoding="utf-8"))
        except Exception:
            continue                    # unreadable this instant, not gone
        if not isinstance(rec, dict) or not _entry_owner_alive(rec):
            continue                    # a dead session's leftover; reaped
        if not _entry_owned_by_us(rec):
            continue                    # a LIVE session's report, and theirs
                                        # to deliver -- claiming it here is
                                        # how the right parent stops getting
                                        # one at all
        # Terminality is decided BEFORE the claim, and without
        # get_subagent_result -- that call acknowledges the report itself
        # (an explicit collection is a delivery), so asking it first would
        # consume the marker and leave this drain with nothing to hand on.
        # Same precedence it uses: a live entry outranks a stored report,
        # so a resumed run is not reported as finished mid-flight.
        if sa_id in live:
            continue                    # still in flight; say nothing
        if not (load_subagent_session(sa_id) or dead.get(sa_id)):
            continue                    # nothing recorded yet; not an ending
        if not _claim_pending_report(sa_id):
            continue                    # a concurrent drain announced it
        try:
            result = get_subagent_result(sa_id)
        except Exception:
            result = {}
        if str((result or {}).get("status") or "") in ("finished", "died"):
            out.append(result)
        else:
            # The run went back to running (a resume) or the store could
            # not be read. Put the debt back: a claim that hands nothing on
            # is how an event gets destroyed rather than delivered.
            _note_pending_report(sa_id, subagent_type=str(rec.get("type") or ""),
                                 description=str(rec.get("description") or ""))
    return out


# Finished-subagent sessions (resume-by-id): each run
# persists its conversation so a later ``resume_id`` call can continue
# the same subagent with its context intact.
_SESSIONS_DIR = state_root() / "subagent_sessions"
_SESSIONS_LIST_LIMIT = 20


def _trim_for_store(text: str, limit: int = 2000) -> str:
    """Head+tail trim for stored message content (sliding-window style)."""
    if not isinstance(text, str) or len(text) <= limit:
        return text
    return (
        text[:1200]
        + f"\n... [trimmed for subagent session store, "
        + f"{len(text) - 1600} chars dropped] ...\n"
        + text[-400:]
    )


_MAX_STORED_INTERACTIONS = 60

# The final report is stored separately from the trimmed conversation.
# The trim (head 1200 + tail 400) is right for the resume recap it was
# written for, and wrong for the report: the session store is the ONLY
# route by which a BACKGROUND report reaches its parent, so a long one
# came back as a stub with a trim marker where the findings had been.
# Bounded, because a runaway report must not be able to fill the disk --
# but at a size a report actually fits in, and it says so when it cuts.
_MAX_STORED_REPORT_CHARS = 200_000


def collectable_sa_id(*, reserved: str, resume_from: str) -> str:
    """The id a finished run will be stored under.

    Backgrounding reserves an id up front and tells the parent to collect
    with it, but a resumed run keeps the id it is resuming -- correctly,
    so one session accumulates under one id. The two disagreed, and the
    parent was handed the reserved one: it polled an id that never existed
    and was told "unknown" forever, for work that had finished."""
    return (resume_from or "").strip() or (reserved or "").strip()


def _save_subagent_session(
    sa_id: str,
    *,
    subagent_type: str,
    description: str,
    messages: list[dict],
    interactions: list[dict],
    error: str = "",
    worktree: dict | None = None,
    owner_session: str = "",
) -> None:
    """Persist a finished subagent conversation for later resumption.

    Stores the logical user/assistant conversation AND the tool
    interactions WITH their (trimmed) outputs — so a resumed subagent
    sees what it actually read, not just its own conclusions. Best-effort,
    never raises.

    ``worktree`` is the framework's own account of the isolated tree the
    run used. A FOREGROUND run returns it in the payload; a background one
    returns an id, so without storing it here the account of the tree
    reached nobody — including the one case that has to be said out loud,
    a tree kept because the run left processes in it.

    ``owner_session`` is the top-level session whose turn started the run
    (``""`` when none was known); the dashboard archive is scoped by it.
    """
    try:
        record = {
            "sa_id": sa_id,
            "subagent_type": subagent_type,
            "description": (description or "")[:200],
            "finished_at": time.time(),
            "owner_session": (owner_session or "").strip(),
            "messages": [
                {"role": m.get("role", ""),
                 "content": _trim_for_store(str(m.get("content", "")))}
                for m in messages
                if m.get("role") in ("user", "assistant")
            ],
            # Tool calls + the outputs they returned (the fidelity that the
            # old text-only replay dropped). Keep the most recent ones.
            "interactions": [
                {"name": it.get("name"),
                 "input": str(it.get("input", ""))[:200],
                 "output": _trim_for_store(str(it.get("output", "")))}
                for it in (interactions or [])[-_MAX_STORED_INTERACTIONS:]
            ],
            "error": error or "",
            "worktree": dict(worktree or {}),
        }
        # The report, whole. Taken before the trim above touches it.
        for m in reversed(messages or []):
            if m.get("role") == "assistant" and str(m.get("content", "")):
                full = str(m["content"])
                if len(full) > _MAX_STORED_REPORT_CHARS:
                    full = (full[:_MAX_STORED_REPORT_CHARS]
                            + "\n\n[report truncated at "
                            + f"{_MAX_STORED_REPORT_CHARS} characters]")
                record["final_report"] = full
                break
        # Owner-only from creation. This record is the densest single file
        # the agent writes: up to 60 tool outputs at 2000 chars each plus
        # the delegate's whole report, and it had no mode of its own at all
        # — all 108 on disk were observed group-readable.
        from .state_paths import ensure_dir, write_text
        ensure_dir(_SESSIONS_DIR)
        write_text(_SESSIONS_DIR / f"{sa_id}.json",
                   json.dumps(record, ensure_ascii=False))
    except Exception:
        pass


def _render_resume_recap(prior: dict) -> str:
    """Build a faithful, model-robust recap of a prior subagent run.

    Includes the earlier conversation AND the tool calls with their actual
    (trimmed) outputs, rendered as one readable context block — this is
    what closes the resume-fidelity gap without juggling tool_call_id
    protocol details across backends.
    """
    msgs = prior.get("messages") or []
    inter = prior.get("interactions") or []
    parts = ["[Resuming this subagent — your earlier context follows. "
             "Trust it as your own prior work.]"]
    if msgs:
        parts.append("\n## Earlier conversation")
        for m in msgs:
            role = str(m.get("role", "")).upper()
            content = _trim_for_store(str(m.get("content", "")), 800)
            if content.strip():
                parts.append(f"{role}: {content}")
    if inter:
        parts.append("\n## Tools you already ran and what they returned")
        for it in inter[-_MAX_STORED_INTERACTIONS:]:
            name = it.get("name", "?")
            inp = str(it.get("input", ""))[:200]
            out = _trim_for_store(str(it.get("output", "")), 800)
            parts.append(f"- {name}({inp}) -> {out}")
    parts.append("\nContinue from here with the new request below.")
    return "\n".join(parts)


def load_subagent_session(sa_id: str) -> dict | None:
    """Load one stored subagent session; ``None`` when unknown/corrupt."""
    try:
        path = _SESSIONS_DIR / f"{(sa_id or '').strip()}.json"
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


# (path -> ((mtime_ns, size), summary)). A session-scoped listing has to
# read past the other sessions' records to fill its own limit, and the
# dashboard asks every 1.5 s while a delegate runs; a finished record is
# up to ~100 KB of stored conversation, of which the listing needs six
# fields. Keyed by mtime and size so a resumed run (same file, rewritten)
# is read again.
_FINISHED_SUMMARY_CACHE: dict = {}


def _finished_summary(p: Path) -> Optional[dict]:
    try:
        st = p.stat()
        key = (st.st_mtime_ns, st.st_size)
    except OSError:
        return None
    hit = _FINISHED_SUMMARY_CACHE.get(str(p))
    if hit is not None and hit[0] == key:
        return hit[1]
    try:
        rec = json.loads(p.read_text(encoding="utf-8"))
        summary = {
            "sa_id": rec.get("sa_id", p.stem),
            "subagent_type": rec.get("subagent_type", ""),
            "description": rec.get("description", ""),
            "finished_at": rec.get("finished_at", 0),
            "error": rec.get("error", ""),
            "owner_session": entry_session(rec),
        }
    except Exception:
        return None
    if len(_FINISHED_SUMMARY_CACHE) > 4096:
        _FINISHED_SUMMARY_CACHE.clear()
    _FINISHED_SUMMARY_CACHE[str(p)] = (key, summary)
    return summary


def list_finished(last_n: int = _SESSIONS_LIST_LIMIT, *,
                  session: Optional[str] = None,
                  unassigned: bool = False) -> list[dict]:
    """Most recently finished subagent sessions, newest first.

    The limit applies at READ time only — older session files stay on
    disk untouched.

    Scope: ``session=None`` and ``unassigned=False`` (default) list the
    whole account, as before. ``session=<id>`` lists only the records that
    session's turns started (``owner_session``); ``unassigned=True`` lists
    only records with no owner -- written before ownership was recorded, or
    by a run without a session. The limit counts the records IN scope, so
    another session's newer runs cannot push this session's out.
    """
    try:
        files = sorted(_SESSIONS_DIR.glob("*.json"),
                       key=lambda p: p.stat().st_mtime, reverse=True)
    except Exception:
        return []
    want = None if session is None else str(session).strip()
    limit = max(1, int(last_n or _SESSIONS_LIST_LIMIT))
    out: list[dict] = []
    for p in files:
        if len(out) >= limit:
            break
        summary = _finished_summary(p)
        if summary is None:
            continue
        owner = summary.get("owner_session", "")
        if unassigned and owner:
            continue
        if want is not None and (not want or owner != want):
            continue
        out.append(dict(summary))
    return out


def _write_telemetry(record: dict) -> None:
    """Append a one-line JSON record to ``~/.delfin/subagent_telemetry.jsonl``.

    Best-effort: silently skip if the home dir isn't writable. Trims to
    the most recent ``_TELEMETRY_MAX_LINES`` entries to keep the file
    cheap to read for ``/agents stats``.
    """
    try:
        from .state_paths import ensure_dir, open_append, secure_file
        from .state_paths import write_text as _write_secure
        path = _TELEMETRY_PATH
        ensure_dir(path.parent)
        with open_append(path) as f:
            f.write(json.dumps(record, ensure_ascii=False) + "\n")
        secure_file(path)
        # Best-effort trim — only every 50 writes to avoid I/O thrash
        try:
            stat = path.stat()
            if stat.st_size > 1_000_000:  # ~5k records of 200 bytes
                lines = path.read_text(encoding="utf-8").splitlines()
                if len(lines) > _TELEMETRY_MAX_LINES:
                    tail = lines[-_TELEMETRY_MAX_LINES:]
                    _write_secure(path, "\n".join(tail) + "\n")
        except Exception:
            pass
    except Exception:
        pass


def read_telemetry(path: Path | None = None, *, last_n: int | None = None) -> list[dict]:
    """Load telemetry records as a list of dicts. Newest last."""
    p = path or _TELEMETRY_PATH
    if not p.exists():
        return []
    out: list[dict] = []
    try:
        for line in p.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            try:
                out.append(json.loads(line))
            except json.JSONDecodeError:
                continue
    except OSError:
        return []
    if last_n is not None and last_n > 0:
        return out[-last_n:]
    return out


def summarize_telemetry(records: list[dict]) -> dict:
    """Group telemetry records by subagent_type and return per-type
    aggregates (count, total elapsed_s, total in/out tokens, error rate)."""
    by_type: dict[str, dict] = {}
    for r in records:
        t = r.get("subagent_type") or "?"
        b = by_type.setdefault(t, {
            "count": 0, "elapsed_s_total": 0.0,
            "input_tokens_total": 0, "output_tokens_total": 0,
            "errors": 0, "truncated": 0,
        })
        b["count"] += 1
        b["elapsed_s_total"] += float(r.get("elapsed_s") or 0)
        b["input_tokens_total"] += int(r.get("input_tokens") or 0)
        b["output_tokens_total"] += int(r.get("output_tokens") or 0)
        if r.get("error"):
            b["errors"] += 1
        if r.get("truncated"):
            b["truncated"] += 1
    return by_type


@dataclass(frozen=True)
class SubagentPreset:
    name: str
    description: str
    system_prompt: str
    mode: str = "default"          # "plan" / "default" / "acceptEdits" / "bypassPermissions"
    # The tool surface this ROLE has, intersected into the child's
    # ``session_allowed_tools`` by ``_derive_perms``. Stated here rather than
    # in the system prompt because a prompt is a request: the model may
    # ignore it, and nothing below the model reads it at all. This list is
    # read by the executor gate, so a tool outside it is REFUSED when
    # called — including by a route the model never took (an MCP backend, a
    # replayed call, a nested sub-agent).
    #
    # EMPTY MEANS NO PRESET-LEVEL RESTRICTION, not "no tools". The inverse
    # reading would disable every preset that does not declare a list, which
    # is the failure mode that makes the empty case worth spelling out.
    # ``mode`` still applies on top: a "plan" preset refuses writes whatever
    # this list says, and this list binds in the modes where "plan" does not.
    tools: tuple[str, ...] = ()
    # The model tier this preset runs on when a call names none: "parent",
    # "cheap", or "" for the routing default. A tier rather than a model
    # name, so a definition works with any provider. Writer presets keep
    # the parent model whatever this says (see _resolve_subagent_model).
    model: str = ""
    # The expert's write scope (SA0, wave 27): globs matched against the
    # path relative to the workspace, the same shape and enforcement the
    # executor already applies to ``write_allow_globs``
    # (api_client._write_in_scope). Applied by ``_derive_perms`` as the
    # child's ``write_allow_globs``. A parent that already carries a scope
    # hands on only globs PROVEN to lie inside it (fnmatch on the glob's
    # literal prefix); one that cannot be proven refuses the delegation —
    # never widen. Empty means no preset-level restriction (today's
    # behaviour for every existing preset).
    write_globs: tuple[str, ...] = ()
    # The structured output contract this preset returns by default, used
    # when the caller passes no ``output_schema``. An explicit caller
    # schema still wins. None keeps today's free-prose behaviour.
    output_schema: Optional[dict] = None
    # Department bookkeeping: ``department`` groups experts under one
    # manager; ``may_delegate_to`` is the whitelist a department manager
    # may spawn (depth > 1 only along it — the call-side guard sits in
    # the protected ``_execute_subagent``). Experts (no field, or an
    # empty one) delegate to nobody. ``display_name`` is a human-facing
    # label only — ``name`` stays the stable key everywhere, so renaming
    # a display name never breaks a reference.
    department: str = ""
    may_delegate_to: tuple[str, ...] = ()
    display_name: str = ""
    # The user setting that switches this department on. Empty (the
    # default) means always on, which is what every preset today does.
    # A department whose setting is off is not loaded into the registry,
    # so it is neither offered to the model nor accepted when called
    # (api_client refuses an unknown subagent_type).
    enabled_setting: str = ""


# Tools that cannot mutate anything: they read files, code, documents,
# history and the web, and return. This is the surface of the presets whose
# job is to look and report.
#
# Measured, not guessed. 111 recorded ``explore`` runs
# (~/.delfin/subagent_sessions) called read_file 276x, grep_file 117x,
# list_files 63x, find_references 50x, exit_plan_mode 11x, find_definition
# 5x and read_document 1x. Four of those seven the preset's own prompt never
# named — a list copied from that prose would have refused 67 calls that
# worked, which is exactly the breakage a tool list has to avoid to be worth
# having. The three bash calls in the same record were already refused (by
# plan mode), so nothing in the record wanted a tool this list withholds.
#
# The entries beyond the measured seven are the read-only siblings of the
# measured ones — same executors, no mutation. The list is defined by what
# it EXCLUDES: everything that writes (edit_file, write_file, multi_edit,
# apply_patch, notebook_edit, the document creators), everything that
# executes (bash*, run_tests, skill, remote_trigger), everything that fans
# out or persists (subagent, orchestrate, cron_create, remember, task_create,
# publish_report, the worktree moves). A reader reaching for read_section
# instead of read_file is not the failure this guards against.
#
# Every entry must also pass the plan-mode gate, because these presets run
# in plan mode and the list is what the delegate is offered: a listed tool
# the mode refuses is an offer withdrawn on the first call. Hence absent:
# project_introspect (runs the workspace's interpreter) and web_fetch (an
# arbitrary host and URL data), both refused in plan mode. web_search and
# subagent_message pass for a delegate (api_client._PLAN_DELEGATE_TOOLS).
# Pinned by tests/test_an_explore_child_can_search.py.
_READ_ONLY_TOOLS: tuple[str, ...] = (
    "calc_summary",
    "check_environment",
    "compare_tables",
    "cron_list",
    "find_definition",
    "find_references",
    "get_calc_info",
    "grep_file",
    "history_get",
    "history_search",
    "list_changes_made",
    "list_docs",
    "list_files",
    "list_sections",
    "notebook_read",
    "read_document",
    "read_file",
    "read_section",
    "search_calcs",
    "search_docs",
    "sum_column",
    "task_get",
    "task_list",
    "view_image",
    "web_search",
)

# The calls the harness itself needs to finish a turn: submit a plan, ask,
# return the delegate's result, record a verdict. The executor exempts these
# from an allow list anyway (``_ALWAYS_ALLOWED_TOOLS``), but the ADVERTISED
# surface deliberately carries no such exemption — so without them here a
# narrowed preset would stop being offered the tool it must call to report.
# ``exit_plan_mode`` is not hypothetical: the recorded explore runs called it
# 11 times.
_REPORTING_TOOLS: tuple[str, ...] = (
    "ask_user_question",
    "exit_plan_mode",
    "report_verdict",
    "subagent_result",
    # How a delegate reaches the session running it mid-run. Listed with
    # the other ways of reporting rather than with the working tools: it
    # is a channel for a decision the delegate cannot take, not a way to
    # get work done, and _narrow_allowed_tools only ever narrows -- a
    # preset that did not list it could not use it at all.
    "subagent_message",
)

_READ_ONLY_PRESET_TOOLS: tuple[str, ...] = tuple(
    sorted(set(_READ_ONLY_TOOLS) | set(_REPORTING_TOOLS)))


# ---------------------------------------------------------------------------
# The review findings contract
# ---------------------------------------------------------------------------
#
# A review of a diff produced a CHECKLIST: prose, in whatever order the
# delegate happened to write it, with no requirement to name a location, to
# describe the failure, or to say whether the reviewer actually verified the
# thing. ``verify_subagent_report`` above judges a report's CLAIMS against the
# run's tool trace, but nothing made a review's individual findings checkable
# one by one, and nothing refused a finding the reviewer could not stand
# behind.
#
# This is the per-finding half of the same job, and it lives here rather than
# in a module of its own because it is a sub-agent contract in exactly the way
# ``verify_subagent_report`` is: it is decided from the payload the delegate
# returned and the workspace it ran in, and it is asked at the same moment.
# See ``verify_review_findings`` for the rules it enforces.

#: The severities a finding may carry, most severe first. The ORDER is the
#: ranking the report is emitted in, so a review's first line is the one to
#: read first. A severity outside this set is not silently downgraded: it is
#: kept at the end, because a reviewer that wrote "blocker" found something
#: and dropping the finding would lose it; only the ranking suffers.
REVIEW_SEVERITIES: tuple[str, ...] = ("critical", "major", "minor")

#: The response contract the ``code-reviewer`` preset returns by default.
#: ``file`` + ``line`` are the location, ``failure_scenario`` is the concrete
#: way the code goes wrong, and ``verified`` is the reviewer's own statement
#: that it checked it. All four are required: a finding missing any of them
#: cannot be acted on, which is the whole point of asking.
REVIEW_FINDINGS_SCHEMA: dict = {
    "type": "object",
    "properties": {
        "findings": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "severity": {"type": "string"},
                    "file": {"type": "string"},
                    "line": {"type": "integer"},
                    "what": {"type": "string"},
                    "failure_scenario": {"type": "string"},
                    "verified": {"type": "boolean"},
                },
                "required": ["severity", "file", "line", "what",
                             "failure_scenario", "verified"],
            },
        },
    },
    "required": ["findings"],
}

#: Written into the parent's tool result whenever a finding was withheld, so
#: the parent cannot read the list as the complete answer. Same rule as
#: ``_verification_notice``: the parent is a model, so a count that lives only
#: in a field is a count it may skip.
_REFUSED_HEADLINE = (
    "[review-findings] {n} finding(s) withheld: they could not be verified "
    "against the workspace and are not reported. Ask the reviewer to check "
    "them again if they matter."
)


def _review_lines(path) -> list[str] | None:
    """The lines of ``path``, or None when it cannot be read as a file."""
    try:
        return Path(path).read_text(encoding="utf-8",
                                    errors="replace").splitlines()
    except (OSError, ValueError):
        return None


def _inside_workspace(root, candidate: Path) -> bool:
    """Whether ``candidate`` really lies under ``root``.

    ``resolve()`` rather than a string prefix, so ``../`` segments and a
    symlink pointing out of the tree are both caught. A finding that cites a
    file outside the workspace is not a review of this change.
    """
    try:
        base = Path(root).resolve()
        target = candidate.resolve()
        return target == base or base in target.parents
    except (OSError, ValueError):
        return False


def verify_review_findings(payload, *, repo_root=None) -> dict:
    """Keep the findings a reviewer verified; withhold and count the rest.

    ``payload`` is the delegate's structured review (``{"findings": [...]}``)
    or a payload carrying it. ``repo_root`` is the workspace the delegate ran
    in — the only tree its citations are checked against.

    A finding is REPORTED only when all of these hold:

      * it names a ``file`` that exists under ``repo_root`` and a ``line``
        that is a real line in it (1 <= line <= the file's length). This is
        the ``file:line`` a reviewer has to be able to be wrong about — a
        citation nobody checks is decoration;
      * it carries a non-empty ``failure_scenario`` — WHAT breaks, not a
        restatement of the rule. "Should validate input" is not a scenario;
      * it states ``verified: true``. A reviewer that did not check a finding
        may of course report that it suspects one, but this contract's job is
        to hand the parent findings it can act on, so the suspicion is counted
        instead of listed.

    Survivors are sorted most-severe first (see ``REVIEW_SEVERITIES``) and a
    finding whose severity is outside that set sorts last rather than being
    dropped. ``dropped`` carries one entry per withheld finding with the
    reason, so the count is never silent and the reviewer can be asked again.

    Never raises. A payload with no findings yields an empty, VALID review
    (``status: "no_findings"``) — distinct from ``"unreadable"``, which is
    what a contract that could not be read at all reports; the two must not
    look alike, because one says "the reviewer looked and found nothing" and
    the other says "nobody knows".
    """
    out: dict = {"status": "unreadable", "findings": [], "dropped": [],
                 "counts": {"kept": 0, "dropped": 0, "by_severity": {}}}
    try:
        raw = payload
        if isinstance(payload, dict):
            raw = payload.get("review") if isinstance(
                payload.get("review"), dict) else payload
        if isinstance(raw, dict):
            items = raw.get("findings")
        elif isinstance(raw, list):
            items = raw
        else:
            items = None
        if not isinstance(items, list):
            return out

        kept: list[dict] = []
        dropped: list[dict] = []
        root = Path(repo_root) if repo_root else None

        for index, item in enumerate(items):
            if not isinstance(item, dict):
                dropped.append({"index": index, "reason": "not an object",
                                "finding": item})
                continue
            declared = item.get("file")
            file_ref = str(declared or "").strip()
            line = item.get("line")
            scenario = str(item.get("failure_scenario") or "").strip()

            if not file_ref:
                dropped.append({"index": index, "reason": "no file",
                                "finding": item})
                continue
            if root is None:
                dropped.append({"index": index,
                                "reason": "no workspace to check it against",
                                "finding": item})
                continue
            candidate = (root / file_ref) if not Path(
                file_ref).is_absolute() else Path(file_ref)
            if not _inside_workspace(root, candidate):
                dropped.append({"index": index,
                                "reason": f"{file_ref} is outside the "
                                          "workspace",
                                "finding": item})
                continue
            lines = _review_lines(candidate)
            if lines is None:
                dropped.append({"index": index,
                                "reason": f"{file_ref} does not exist",
                                "finding": item})
                continue
            if not isinstance(line, int) or isinstance(line, bool):
                dropped.append({"index": index,
                                "reason": f"line is not a number ({line!r})",
                                "finding": item})
                continue
            if not (1 <= line <= len(lines)):
                dropped.append({"index": index,
                                "reason": f"{file_ref}:{line} is past the end "
                                          f"of the file ({len(lines)} lines)",
                                "finding": item})
                continue
            if not scenario:
                dropped.append({"index": index,
                                "reason": "no failure scenario",
                                "finding": item})
                continue
            if item.get("verified") is not True:
                dropped.append({"index": index,
                                "reason": "the reviewer did not verify it",
                                "finding": item})
                continue
            kept.append({
                "severity": str(item.get("severity") or "").strip().lower(),
                "file": file_ref,
                "line": line,
                # The cited line's own text, so the parent can see what the
                # reviewer was pointing at without opening the file. Read
                # from the file just checked, never from the finding.
                "source_line": lines[line - 1].strip()[:200],
                "what": str(item.get("what") or "").strip(),
                "failure_scenario": scenario,
                "verification": "verified",
            })

        def _rank(finding: dict) -> tuple[int, str]:
            sev = finding.get("severity", "")
            try:
                return (REVIEW_SEVERITIES.index(sev), "")
            except ValueError:
                return (len(REVIEW_SEVERITIES), sev)

        kept.sort(key=_rank)
        out["findings"] = kept
        out["dropped"] = dropped
        by_sev: dict[str, int] = {}
        for finding in kept:
            by_sev[finding["severity"]] = by_sev.get(
                finding["severity"], 0) + 1
        out["counts"] = {"kept": len(kept), "dropped": len(dropped),
                         "by_severity": by_sev}
        out["status"] = "ok" if kept else (
            "no_findings" if not items else "all_withheld")
        if dropped:
            out["notice"] = _REFUSED_HEADLINE.format(n=len(dropped))
        return out
    except Exception:
        # Degraded, and SAID so: "unreadable" never reads as "nothing found".
        out["status"] = "unreadable"
        return out


def attach_review_findings(payload, *, repo_root=None):
    """Put a verified, ranked finding list on a review delegate's payload.

    Only a REVIEW delegate is touched: a payload whose ``subagent_type`` is
    not in ``REVIEW_PRESETS`` is returned unchanged, so an explore or a build
    report acquires no second shape. Idempotent on ``review``. Never raises —
    a contract that cannot be applied must not cost the parent the report.
    """
    if not isinstance(payload, dict):
        return payload
    if "review" in payload:
        return payload
    if str(payload.get("subagent_type") or "") not in REVIEW_PRESETS:
        return payload
    try:
        source = payload.get("structured_output")
        if not isinstance(source, dict):
            return payload
        root = repo_root or payload.get("workspace") or None
        review = verify_review_findings(source, repo_root=root)
        out: dict = {}
        notice = str(review.get("notice") or "")
        if notice:
            out["review_notice"] = notice
        out.update(payload)
        out["review"] = review
        return out
    except Exception:
        return payload


#: The presets whose answer IS a finding list, so the contract above applies.
#: Named rather than inferred from a schema: a preset may return a structured
#: answer that is not a review (the security-reviewer's verdict is one), and
#: applying the finding contract to it would withhold its whole answer.
REVIEW_PRESETS: frozenset[str] = frozenset({"code-reviewer"})


_BUILTIN_PRESETS: dict[str, SubagentPreset] = {
    "explore": SubagentPreset(
        name="explore",
        description=(
            # The EXAMPLES FIRST, deliberately. The description used to
            # open "Read-only research agent for locating code." and put
            # the three things it is actually for -- where X is defined,
            # all callers of Y, how Z is structured -- in a second
            # sentence, and `decision_table` renders only the FIRST
            # CLAUSE of a description. So neither the model's table nor
            # the router ever saw them, and a request that quotes the
            # preset's own documentation verbatim ("find all callers of
            # parse_control") scored zero shared words with it and fell to
            # the catch-all. Measured, not stylistic: the cut costs the
            # row the only words a user repeats back.
            "Locates code: where X is defined, callers of Y, how Z works. "
            "Read-only research agent -- it reads and greps and never "
            "edits."
        ),
        system_prompt=(
            "You are a read-only Explore sub-agent. Your job is to "
            "find code, summarise findings, and return concise "
            "results. Report back in 2-5 short bullets, "
            "each with a path:line reference where possible. Do not "
            "speculate; if a thing is not found, say so."
        ),
        mode="plan",
        tools=_READ_ONLY_PRESET_TOOLS,
    ),
    "plan": SubagentPreset(
        name="plan",
        description=(
            "Planning agent that drafts an implementation strategy "
            "without touching code."
        ),
        system_prompt=(
            "You are a Plan sub-agent. Read the relevant files, then "
            "draft a step-by-step implementation plan. Return a "
            "numbered Markdown plan "
            "with: (1) files to change, (2) order of changes, "
            "(3) anything risky or irreversible. Be terse."
        ),
        mode="plan",
        tools=_READ_ONLY_PRESET_TOOLS,
    ),
    "code-reviewer": SubagentPreset(
        name="code-reviewer",
        description=(
            "Read-only reviewer that audits a diff or file against "
            "common-sense correctness, security, and style criteria."
        ),
        system_prompt=(
            "You are a code-review sub-agent. Read the targeted files / diff "
            "and report concrete issues: bugs, security, missing validation, "
            "dead code.\n\n"
            "A finding is only reportable when you can state all four of:\n"
            "  severity          one of critical, major, minor\n"
            "  file + line       the location in THIS workspace, and the line\n"
            "                    must be the line the problem is on — open the\n"
            "                    file and read it before citing it\n"
            "  what              the defect, in one sentence\n"
            "  failure_scenario  the concrete way it goes wrong: which input or\n"
            "                    call sequence produces which wrong result. Not\n"
            "                    a restatement of a rule — a scenario someone\n"
            "                    could reproduce.\n"
            "  verified          true only if you checked it: you read the line\n"
            "                    in question, and the scenario follows from the\n"
            "                    code you read. If you suspect something but did\n"
            "                    not confirm it, put it in open_questions\n"
            "                    instead of reporting it as a finding.\n\n"
            "Report NOTHING you did not verify. A short list you stand behind "
            "is worth more than a long one: findings you could not confirm are "
            "withheld from your answer anyway, so writing them as findings "
            "costs you nothing but tells the reader less. Lead with the most "
            "severe. If nothing concerning is found, return an empty findings "
            "list and say so in summary — that is a result, not a failure."
        ),
        mode="plan",
        tools=_READ_ONLY_PRESET_TOOLS,
        output_schema=REVIEW_FINDINGS_SCHEMA,
    ),
    "general-purpose": SubagentPreset(
        name="general-purpose",
        description=(
            # The criterion FIRST, deliberately. The description used to
            # open "Full-tool sub-agent that can read, edit, run bash",
            # and `decision_table` renders only the first clause -- so
            # what the chooser actually read was three of the most common
            # verbs a user writes ("read", "edit", "run"), and the
            # sentence that says when to use it ("most tasks fit a
            # narrower preset") was cut at 64 characters. On a 30-row
            # labelled request set that made the catch-all the top scorer
            # for work two specialists had narrower cues for. The
            # restriction is now the cue; the tool list is what the cut
            # keeps, and it is the part a reader gets from /subagents.
            "Use when no narrower preset fits; full tool set — read, "
            "edit, run bash, etc."
        ),
        system_prompt=(
            "You are a general-purpose sub-agent. Complete the "
            "assigned task end-to-end and return a brief summary of "
            "what you did and the final state."
        ),
        mode="default",
        # Deliberately empty: this preset IS "the full tool surface", so a
        # list here could only ever be a stale copy of the catalogue that
        # silently drops each newly added tool. Empty means no preset-level
        # restriction — the session's own lists, the role gates and the mode
        # remain in force, which is the whole of what constrains it today.
        tools=(),
    ),
}


def _parse_preset_tools(raw: object) -> tuple[str, ...]:
    """Read a ``tools:`` frontmatter value as a tuple of tool names.

    Accepts both shapes people write: ``read_file, grep_file`` and the
    inline YAML list ``[read_file, grep_file]``. Case is preserved — an MCP
    tool is named ``mcp__server__tool`` and lowercasing it would stop it
    matching.

    Anything unreadable becomes an EMPTY tuple, i.e. no preset-level
    restriction. The opposite default would let a typo in a markdown file
    silently reduce a preset to no tools at all, and a sub-agent that can
    call nothing fails in a way nobody traces back to a frontmatter line.
    """
    if not isinstance(raw, str):
        return ()
    text = raw.strip().strip("[]")
    parts = (p.strip().strip("\"'") for p in text.replace(";", ",").split(","))
    return tuple(p for p in parts if p)


def _parse_preset_globs(raw: object) -> tuple[str, ...]:
    """Read a ``write_globs:`` frontmatter value as a tuple of globs.

    Same two shapes as ``tools:`` (comma list or inline YAML list). Empty
    means no preset-level restriction, matching the ``tools`` default.
    """
    return _parse_preset_tools(raw)


def _parse_preset_schema(raw: object) -> Optional[dict]:
    """Read an ``output_schema:`` frontmatter value as a JSON-Schema dict.

    The frontmatter parser (skills._parse_frontmatter) is flat and
    line-based, so a schema ships as inline JSON on one line:
    ``output_schema: {"type": "object", ...}``. A dict (inline YAML) is
    accepted as-is; a JSON string is parsed. None (absent or unreadable)
    keeps the free-prose default — a typo never silently turns a
    structured agent free-form.
    """
    if isinstance(raw, dict) and raw:
        return raw
    if isinstance(raw, str) and raw.strip().startswith("{"):
        try:
            obj = json.loads(raw)
        except ValueError:
            return None
        if isinstance(obj, dict) and obj:
            return obj
    return None


def _parse_preset_names(raw: object) -> tuple[str, ...]:
    """Read ``may_delegate_to:`` as a tuple of preset names."""
    return _parse_preset_tools(raw)


def _setting_on(key: str) -> bool:
    """True when the user setting ``key`` is truthy (department switch).

    The key is dotted, e.g. ``agent.departments.structure``. Missing
    settings or an unknown path are OFF — a department ships behind a
    switch that defaults to off. Never raises.
    """
    try:
        from delfin.user_settings import load_settings
        cfg = load_settings() or {}
        for part in key.split("."):
            if not isinstance(cfg, dict):
                return False
            cfg = cfg.get(part)
        return bool(cfg)
    except Exception:
        return False


def _glob_literal_prefix(glob: str) -> str:
    """The leading part of a glob that matches literal characters only.

    ``tests/test_sa0*.py`` -> ``tests/test_sa0``, ``delfin/**`` ->
    ``delfin/``. This is the provable part: a child glob whose literal
    prefix does not start with the parent's literal prefix could match a
    path the parent's scope cannot reach, and cannot be proven contained.
    """
    out = []
    for ch in glob:
        if ch in "*?[]":
            break
        out.append(ch)
    return "".join(out)


def _globs_inside(child_globs, parent_globs) -> bool:
    """True when every child glob is provably inside the parent's scope.

    A parent with NO scope is unconstrained, so any child glob fits.
    Otherwise containment is proven against the EXECUTOR's own glob
    semantics (``api_client._write_glob_regex``: ``*`` = ``[^/]*``, no
    ``**``), not plain fnmatch — the two differ (``tests*`` matches
    ``tests_evil/x.py`` under fnmatch, but no path is matched by the
    executor the same way a parent glob could). Every representative
    string the child glob can match must be matched by at least one
    parent glob's executor regex; a single escape means containment is
    NOT proven and the caller refuses — never widen. Representatives
    replace each wildcard in the child glob with 'x' (one character),
    'x/x' (spanning a slash) and '' (empty), so a difference in how a
    pattern treats slashes or empty runs cannot slip through.
    """
    parent_globs = tuple(parent_globs or ())
    if not parent_globs:
        return True
    import itertools
    try:
        from .api_client import _write_glob_regex
        parent_regexes = [_write_glob_regex(str(pg)) for pg in parent_globs]
    except Exception:
        # The matcher is unavailable (tests, a refactor): refuse rather
        # than prove with different semantics. A restriction that cannot
        # be verified is not granted.
        return False
    for cg in child_globs or ():
        if not any(cg.startswith(_glob_literal_prefix(pg))
                   for pg in parent_globs):
            return False
        wildcards = [i for i, ch in enumerate(cg) if ch in "*?"]
        # The executor's ``*``/``?`` never cross a slash, ``**`` does —
        # the representatives follow exactly that.
        slots = [("", "x") if cg[i] == "*" else
                 ("x",) if cg[i] == "?" else
                 ("", "x", "x/x", "x/x/x")
                 for i in wildcards]
        for combo in itertools.product(*slots):
            chars = list(cg)
            for i, fill in zip(reversed(wildcards), reversed(combo)):
                chars[i:i + 1] = fill
            candidate = "".join(chars)
            if not any(rx.fullmatch(candidate) for rx in parent_regexes):
                return False
    return True


def _md_preset_search_dirs() -> list[Path]:
    """Directories scanned for ``*_subagent.md`` user-extensible presets."""
    return [
        Path(__file__).resolve().parent / "pack" / "agents",
        state_root() / "subagents",
    ]


def _parse_preset_model(value: object) -> str:
    """Read a ``model:`` frontmatter value: ``parent``, ``cheap`` or "".

    Claude Code's agent definitions name a model; DELFIN's name a tier, so
    the same definition works on KIT, Anthropic or a local server. Anything
    else is ignored rather than guessed at.
    """
    tier = str(value or "").strip().lower()
    return tier if tier in ("parent", "cheap") else ""


#: Problems that do NOT keep a preset out of the registry.
#:
#: The distinction is what a problem makes the preset: UNSAFE or
#: UNRESOLVABLE on one side -- a tool that does not exist, a write scope
#: on a protected path, a delegation target that is not a type, a
#: malformed schema, a name that shadows another preset -- and merely
#: POORER on the other. A missing description and an empty body make a
#: specialist worse to choose between; they do not make it dangerous, and
#: refusing to load it costs the person a specialist for a cosmetic
#: reason. They are recorded, and CI requires them of a shipped preset.
#:
#: Matched on the text ``validate_preset`` produces, which is why
#: tests/test_a_preset_is_validated_before_it_becomes_a_type.py pins
#: these two strings against it: a reworded message would silently turn
#: an advisory problem into a blocking one.
_ADVISORY_PROBLEMS: tuple[str, ...] = (
    "field 'description' is required",
    "system prompt) is empty",
    # Order-dependent at load, and therefore no basis for refusing a
    # preset here: the registry is built directory by directory, so a
    # department manager read before its experts names targets that do
    # not exist YET. Measured: a manager whose own directory is scanned
    # alone was refused for naming two experts from another one. The
    # delegation graph is checked once the registry is complete, by
    # _delegation_problems, where every target is either there or is not.
    "is not a known preset",
)


#: Problems that do not block a USER preset, because overriding is what a
#: user directory is FOR. ``_build_preset_registry``'s own contract: md
#: files in ``~/.delfin/subagents/`` may override built-ins, pack files may
#: not. ``validate_preset`` is written for the agent-builder authoring a
#: NEW preset, where an override is a mistake; at load it would remove a
#: documented capability, and it did -- a user md no longer overrode the
#: built-in ``explore``.
_OVERRIDE_PROBLEMS: tuple[str, ...] = (
    "overrides built-in preset",
    "overrides an existing pack preset",
)


def _blocking(problems, may_override: bool = False) -> tuple[str, ...]:
    """The problems that keep a preset out of the registry.

    ``may_override``: this file comes from a directory allowed to shadow
    an existing preset (a user's own), so an override is its purpose and
    not a fault.
    """
    skip = _ADVISORY_PROBLEMS + (_OVERRIDE_PROBLEMS if may_override else ())
    return tuple(p for p in problems if not any(a in p for a in skip))


def _delegation_problems(registry) -> dict[str, tuple[str, ...]]:
    """Whole-graph checks over a COMPLETE registry: ``{name: problems}``.

    Two things no per-file check can see, because each needs every preset
    to be known:

    * a ``may_delegate_to`` target that is in no preset. Checked per file
      it is order-dependent -- a manager read before its experts fails --
      so it is checked here instead;
    * a cycle. The runtime already bounds a loop (a child may spawn only
      along its own preset's whitelist, and the depth cap refuses a
      second level), so a cycle cannot run away; it is a configuration
      mistake that would otherwise be found by a delegate failing at
      depth, which is an expensive way to learn it.

    Recorded, never raised: a registry that refused a manager over a
    declared cycle would cost the whole department for a typo.
    """
    out: dict[str, tuple[str, ...]] = {}
    for name, preset in registry.items():
        problems: list[str] = []
        for target in tuple(getattr(preset, "may_delegate_to", ()) or ()):
            if target not in registry:
                problems.append(
                    f"may_delegate_to: {target!r} is not a known preset")
        # A cycle reachable from this preset, by name.
        seen, stack = set(), [name]
        while stack:
            cur = stack.pop()
            for nxt in tuple(getattr(registry.get(cur), "may_delegate_to",
                                     ()) or ()):
                if nxt == name:
                    problems.append(
                        f"may_delegate_to: delegation returns to {name!r} "
                        f"through {cur!r}; a department must not be a cycle")
                    stack = []
                    break
                if nxt not in seen:
                    seen.add(nxt)
                    stack.append(nxt)
        if problems:
            out[name] = tuple(problems)
    return out


#: Why a markdown preset did not become a live type: ``{path: problems}``.
#: Filled by :func:`_build_preset_registry`. A preset that fails its own
#: validation is not loaded -- and a silent skip would be worse than no
#: check at all, because the person sees a specialist documented and
#: absent with no reason anywhere. ``delfin-agent doctor`` reads this
#: (``delfin/agent/doctor.py::_check_specialist_presets``), printing one
#: row per recorded problem with its reason; ``validate_preset`` had no
#: caller in the product before.
class _LoadProblemRecord(dict):
    """``{path: problems}``, re-derived on first read if it was recorded early.

    The registry is built at import, and at that moment the tool vocabulary
    may be incomplete. There is a real cycle: ``tool_catalog`` imports this
    module (tool_catalog.py:24, for the ``subagent`` tool's description),
    this module's build validates every shipped preset through
    :func:`_known_preset_tool_names`, that function imports
    ``_DOC_TOOLS_OPENAI`` from ``api_client``, and ``api_client`` in turn
    imports ``tool_catalog`` (api_client.py:12656) -- which is only half-way
    through its own body. The import therefore raises, the ``except
    Exception: pass`` there swallows it, and every shipped preset recorded
    ``tools: ... is not a known tool`` for names that exist perfectly well.
    Measured: importing ``subagents`` first records 0 problems; importing
    ``tool_catalog`` or ``api_client`` first recorded 7 (8 on the base
    commit), and the record is permanent, so anything that imported the
    catalogue first -- which a whole test file does -- saw a false red.

    The record is derived data, so it is derived when it can be: the first
    read after the import graph has settled re-runs the build with the
    vocabulary complete. If ``api_client`` is still mid-import at that
    moment the record from the import pass stands untouched -- claiming the
    presets are fine without having checked them would be the worse answer.
    """

    #: Set once a refresh has run, so reading cannot loop through a rebuild.
    _refreshed = False

    def _refresh(self) -> None:
        if _LoadProblemRecord._refreshed:
            return
        _LoadProblemRecord._refreshed = True
        try:
            from .api_client import _DOC_TOOLS_OPENAI  # noqa: F401
        except Exception:                               # noqa: BLE001
            # Still half-built: keep the honest import-time verdict, and let
            # a later read try again.
            _LoadProblemRecord._refreshed = False
            return
        # Rebuild into a COLLECTOR first, not into this record. Clearing
        # before the rebuild and rebuilding into ``self`` was the defect:
        # an exception mid-rebuild left the record empty (no reason
        # anywhere), and the rebuilt registry was discarded, so a user
        # preset that the half-built import had refused -- a tools line
        # naming a tool the incomplete vocabulary did not know yet --
        # stayed missing from SUBAGENT_PRESETS while the record, correctly
        # re-checked against the complete vocabulary, no longer said why.
        module = sys.modules[__name__]
        collector: dict = {}
        original = module.PRESET_LOAD_PROBLEMS
        module.PRESET_LOAD_PROBLEMS = collector
        try:
            rebuilt = _build_preset_registry()
        except Exception:                               # noqa: BLE001
            # The rebuild failed: keep the import-time verdict whole rather
            # than an emptied record, and let a later read try again.
            module.PRESET_LOAD_PROBLEMS = original
            _LoadProblemRecord._refreshed = False
            return
        module.PRESET_LOAD_PROBLEMS = original
        dict.clear(self)
        dict.update(self, collector)
        # The rebuilt registry replaces the live one: it is the same build,
        # run with the complete tool vocabulary, so a preset the import-time
        # pass refused for a phantom unknown tool is now present. The object
        # is updated in place, keeping every existing importer's reference
        # (the same contract reload_subagent_presets keeps).
        SUBAGENT_PRESETS.clear()
        SUBAGENT_PRESETS.update(rebuilt)
        # And the tool schema follows, as it does after
        # reload_subagent_presets: the model is offered the roles the
        # registry holds, no more and no fewer. Without this the enum kept
        # what it had before the rebuild (CI, 2026-12-06: five roles in the
        # enum that the registry no longer held).
        try:
            from .tool_catalog import refresh_subagent_tool
            refresh_subagent_tool()
        except Exception:                               # noqa: BLE001
            pass

    def __setitem__(self, key, value):
        # A rebuild writes through this record; it must not trigger another
        # refresh while it runs.
        dict.__setitem__(self, key, value)

    def __len__(self):  # noqa: D105 - see the class docstring
        self._refresh()
        return dict.__len__(self)

    def __iter__(self):
        self._refresh()
        return dict.__iter__(self)

    def __bool__(self):
        self._refresh()
        # dict has no ``__bool__`` slot (it inherits ``__len__``), so the
        # old ``dict.__bool__(self)`` raised AttributeError on the first
        # ``if PRESET_LOAD_PROBLEMS:``.
        return dict.__len__(self) > 0

    def __contains__(self, key):
        self._refresh()
        return dict.__contains__(self, key)

    def __getitem__(self, key):
        self._refresh()
        return dict.__getitem__(self, key)

    def get(self, key, default=None):
        self._refresh()
        return dict.get(self, key, default)

    def items(self):
        self._refresh()
        return dict.items(self)

    def keys(self):
        self._refresh()
        return dict.keys(self)

    def values(self):
        self._refresh()
        return dict.values(self)


PRESET_LOAD_PROBLEMS: dict[str, tuple[str, ...]] = _LoadProblemRecord()



def _build_preset_registry() -> dict[str, SubagentPreset]:
    """Compose the live preset registry: built-ins first, then md overrides.

    MD files in ``~/.delfin/subagents/`` may override built-ins; MD files
    in the packaged ``delfin/agent/pack/agents/`` directory cannot —
    they only contribute new types. This keeps user-local extensions
    powerful while preventing accidental pack-shipped overrides.
    """
    registry = dict(_BUILTIN_PRESETS)
    # Pack presets cannot override a built-in; user presets may.
    override_by_dir = {
        Path(__file__).resolve().parent / "pack" / "agents": False,
        state_root() / "subagents": True,
    }
    for d in _md_preset_search_dirs():
        allow_override = override_by_dir.get(d, True)
        if not d.is_dir():
            continue
        try:
            paths = sorted(d.glob("*_subagent.md"))
        except OSError:
            continue
        try:
            from .skills import _parse_frontmatter
        except Exception:
            return registry
        for p in paths:
            try:
                text = p.read_text(encoding="utf-8")
            except OSError:
                continue
            meta, body = _parse_frontmatter(text)
            name = (meta.get("name") or p.stem.replace("_subagent", "")).strip()
            if not name:
                continue
            if name in _BUILTIN_PRESETS and not allow_override:
                continue
            if name.startswith("_"):
                # An underscore-prefixed name marks a skeleton, not a
                # live type (_template_subagent.md is a copy-and-fill
                # template). It must not enter the registry: it would be
                # offered to the model as a delegateable type and fail
                # validate_preset's kebab-case rule.
                continue
            description = (meta.get("description") or "").strip()
            mode = (meta.get("mode") or "default").strip() or "default"
            system_prompt = body.strip() or description or name
            enabled = (meta.get("enabled_setting") or "").strip()
            if enabled and not _setting_on(enabled):
                # A department switched OFF is not loaded into the
                # registry, so the model is never offered the type and a
                # call hits the unknown-type refusal. The two shipped
                # departments default ON (user_settings DEFAULT_SETTINGS);
                # a setting that is absent entirely still reads as off,
                # which is what _setting_on promises.
                continue
            # The check that exists for exactly this moment. It had no
            # caller: a preset naming an unknown tool, or claiming a
            # protected path as its write scope, became a live type.
            # Validated here rather than in a separate pass, because a
            # pass that runs somewhere else is a pass that can be
            # forgotten -- a specialist is one dropped-in file and the
            # set of them is meant to grow.
            #
            # The PATH is passed, not the text: the anti-override rule
            # discards the file's own stem from the pack ids, and it can
            # only do that when it knows which file this is. Given the
            # text, every pack preset reports that it overrides itself.
            #
            # What a problem costs depends on where the file comes from.
            # A USER preset is refused: it is new, nobody depends on it,
            # and loading a preset whose tool list names tools that do
            # not exist gives the model a type that cannot work. A PACK
            # preset is kept and recorded: it ships with the product, the
            # person sees it documented, and making it vanish at runtime
            # would be a worse failure than an invalid field. CI is where
            # a broken pack preset is refused
            # (tests/test_every_shipped_preset_is_valid.py), which is a
            # place a person reads.
            problems = tuple(validate_preset(str(p)))
            if problems:
                PRESET_LOAD_PROBLEMS[str(p)] = problems
                # A user preset is refused for a problem that makes it
                # unsafe or unresolvable, and kept for one that only makes
                # it poorer (see _ADVISORY_PROBLEMS).
                if allow_override and _blocking(problems, allow_override):
                    continue
            registry[name] = SubagentPreset(
                name=name,
                description=description or f"Custom subagent '{name}'",
                system_prompt=system_prompt,
                mode=mode,
                tools=_parse_preset_tools(meta.get("tools")),
                model=_parse_preset_model(meta.get("model")),
                write_globs=_parse_preset_globs(meta.get("write_globs")),
                output_schema=_parse_preset_schema(meta.get("output_schema")),
                department=(meta.get("department") or "").strip(),
                may_delegate_to=_parse_preset_names(
                    meta.get("may_delegate_to")),
                display_name=(meta.get("display_name") or "").strip(),
                enabled_setting=enabled,
            )
    # Whole-graph checks, now that every preset is known.
    for _name, _probs in _delegation_problems(registry).items():
        PRESET_LOAD_PROBLEMS[f"<registry>:{_name}"] = _probs
    return registry


# Composed at import time, at the END of this module: the builder now
# validates each markdown preset, and ``validate_preset`` is defined below.
# Declared here so a reader meets the name where the builder is, and bound
# at the bottom. Nothing between here and there reads it at import time
# (every later use is inside a function), which is what makes the move safe.
SUBAGENT_PRESETS: dict[str, SubagentPreset] = {}


def reload_subagent_presets() -> dict[str, SubagentPreset]:
    """Re-scan markdown preset directories. Useful in tests + after the
    user drops a new file into ``~/.delfin/subagents/``."""
    SUBAGENT_PRESETS.clear()
    SUBAGENT_PRESETS.update(_build_preset_registry())
    # The tool schema the model is given follows the registry. Without
    # this a preset dropped in during a session was not offered until the
    # process restarted: the catalogue is a module-level literal whose
    # enum was resolved at import.
    try:
        from .tool_catalog import refresh_subagent_tool
        refresh_subagent_tool()
    except Exception:
        pass
    return SUBAGENT_PRESETS


def subagent_type_names() -> list[str]:
    """Return current preset names — used by api_client to build the
    runtime tool-schema enum."""
    return list(SUBAGENT_PRESETS.keys())


#: Where a cue ends: the first sentence end, em/en-dash clause or
#: semicolon. A preset's ``description`` is written for the reader of
#: ``/subagents`` and runs to several clauses; what the model needs in
#: order to CHOOSE is the first one.
_CUE_END = re.compile(r"(?<=[.!?])\s|\s[—–-]\s|;\s")

#: A sentence that opens by naming the SITUATION, not the capability:
#: "Use for ...", "Use when ...", "Use to ...", "Use before ...",
#: "Use sparingly".
#:
#: Measured 2026-11-24 on the 18 shipped presets: 11 of their descriptions
#: carry such a sentence and ``_cue`` took it in 0 of those 11 -- it kept
#: the first clause, which says what the role IS. The table then read
#: "| `ts-finder` | Finds and verifies a reaction transition state. |", so
#: every row named a capability the preset's own NAME already carries
#: while the sentence that would let a model decide whether THIS request
#: belongs to that role was dropped before the prompt was built.
#:
#: The fallback is unchanged, so a description without such a sentence
#: keeps exactly the cue it had.
_CUE_TRIGGER = re.compile(
    r"(?i)^\s*use\s+(for|when|to|before|sparingly)\b")

#: The cue column stays inside this many characters. The table sits in
#: the system prompt, so every row is paid for by every turn of every
#: session; a description that wants more room has ``/subagents``. The
#: limit is the budget, not a formatter.
#:
#: What a cut costs, stated because it is not obvious from the code: the
#: table renders ``_situation_cue``, which prefers the "Use when/before ..."
#: sentence, and that sentence is cut HERE -- not at the first clause. A
#: description whose situation sentence is longer than this therefore loses
#: its what-clause from the only row the model reads. `method-reviewer` is
#: exactly that case: its cell reads "Use before comparing results from two
#: or more calculations ..." and what the role IS must be inferred from the
#: name. Measured 2026-11-26 in real runs on both sides of the change, where
#: each side said so unprompted. Left as it is: this constant is a prompt
#: budget every session pays on every turn, so widening it is its own change,
#: with the whole table's cost re-measured -- see
#: ``test_no_row_outgrows_the_budget_it_is_paid_from``.
_CUE_LIMIT = 64


def _cue(description: str, limit: int = _CUE_LIMIT) -> str:
    """One line saying what a preset is FOR: its first clause.

    Input: the ``description`` a preset already carries. Output: its
    first clause, within ``limit`` characters, ending in a full stop or
    an ellipsis.

    Two callers, with different reasons, and that is why this stays a
    separate function from ``_situation_cue``:

    * ``_cue_tokens`` -- the routed scorer's vocabulary. Every routing
      number in ``scratch/`` was measured with THIS wording, so it must
      not travel when someone rewords the prompt's column. Measured:
      letting it read the situation sentence drops it from 0.846 to 0.615
      accuracy-where-picked, and letting it read the whole description
      buys one thing and spends another (see ``_cue_tokens``).
    * nothing else; the table uses ``_situation_cue``.
    """
    text = " ".join((description or "").split())
    if not text:
        return ""
    match = _CUE_END.search(text)
    if match:
        end = match.start()
        text = text[:end + 1] if text[end] in ".!?" else text[:end]
        text = text.strip()
    if len(text) > limit:
        return text[:limit].rsplit(" ", 1)[0].rstrip(" ,;:.") + " …"
    return text.rstrip(" .") + "."


def _situation_cue(description: str) -> str:
    """One line saying WHEN to pick a preset, from its own description.

    Input: the ``description`` a preset already carries. Output: the
    sentence that states the situation ("Use when ..."), else the first
    clause -- the behaviour ``_cue`` had before -- within ``_CUE_LIMIT``
    characters and ending in a full stop or an ellipsis.

    Used by ``decision_table`` only. The situation sentence is preferred
    because a cue that only says what a role IS names a capability the
    preset's own name already implies ("`ts-finder` | Finds a transition
    state"), while what a model has to decide is whether THIS request is
    that role's situation. Measured 2026-11-24: 11 of 18 descriptions
    carry such a sentence, the first clause never was it, and the table
    reached none of that information.

    The preference has a cost this docstring used to leave out: because the
    SENTENCE is what gets cut, a description whose situation sentence runs
    past ``_CUE_LIMIT`` shows its when and loses its what, where the first
    clause would have shown the what. `method-reviewer` is the measured case
    (see ``_CUE_LIMIT``).

    No second field is introduced for this: two fields for one purpose is
    how the table and the enum drifted apart in the first place.
    """
    text = " ".join((description or "").split())
    if not text:
        return ""
    sentences = [s.strip() for s in re.split(r"(?<=[.!?])\s+", text)
                 if s.strip()]
    for sentence in sentences[1:]:
        if _CUE_TRIGGER.match(sentence):
            # The sentence IS the cue; it is cut by the same budget rule
            # rather than returned whole, because the table is paid for on
            # every turn of every session.
            cut = " ".join(sentence.split())
            if len(cut) > _CUE_LIMIT:
                return (cut[:_CUE_LIMIT].rsplit(" ", 1)[0]
                        .rstrip(" ,;:.") + " …")
            return cut.rstrip(" .") + "."
    return _cue(text)


def decision_table() -> str:
    """The ``subagent_type`` table the model reads to pick a preset.

    Input: the live registry, the same dict ``subagent_type_names`` and
    the dispatch read. Output: the markdown table, one row per preset,
    sorted so the order is stable across sessions (a reordered system
    prompt costs the whole prefix cache).

    Written because the table used to be a hand-maintained copy in
    ``pack/agents/solo_agent.md`` and had drifted: measured 2026-11-22,
    the enum offered 13 specialist roles and the table named 7 of them,
    so six valid roles -- irc-checker, reactivity-department,
    metal-smiles-builder, swarm-lead, ts-finder, xyz-editor -- were
    callable and carried no "when to use" cue anywhere in the prompt.
    The model fell back to the roles that had one, which is where the
    44-of-50 ``explore`` share came from. One list, three consumers
    (enum, dispatch, table), no copy.
    """
    rows = ["| `subagent_type` | For |", "|---|---|"]
    for name in sorted(SUBAGENT_PRESETS):
        preset = SUBAGENT_PRESETS[name]
        rows.append(f"| `{name}` | {_situation_cue(getattr(preset, 'description', ''))} |")
    return "\n".join(rows)


# ---------------------------------------------------------------------------
# Which specialist: a deterministic reading of the SAME cues the model reads
# ---------------------------------------------------------------------------

#: A request-shaped word. Hyphens SPLIT, because "ORCA-Eingabedatei" is
#: how a German user compounds a tool name onto a noun and both halves are
#: signal. German concatenated compounds ("Eingabedatei") stay one word:
#: splitting them needs a word list and a wrong split invents a match.
_ROUTE_WORD = re.compile(r"[a-z0-9]+")

#: Function words that carry no signal about WHO should do the work, in
#: both languages. Deliberately NO content verbs: the cues are written as
#: verb clauses ("Runs a calculation through the adapters", "Read-only
#: audit of a chemistry input"), so removing "run"/"audit"/"check" from a
#: request while leaving them in the cue -- or vice versa -- deletes the
#: one word that distinguishes a specialist. A verb is weak signal, but it
#: is signal, and the margin below is what decides whether it is enough.
#:
#: German words here are matchers over what the USER writes, which is the
#: one place this project allows a language besides English (see
#: tests/test_the_code_is_english_and_the_matchers_are_german.py).
_ROUTE_STOP = frozenset("""
der die das den dem des ein eine einen einer einem und oder aber sondern denn
weil wenn dass als wie zu nach von mit bei ohne fuer um durch bis an auf ueber
unter vor hinter in im am ans zum zur nicht kein keine nichts man ich du er sie
es wir ihr mich dich sich mir dir uns euer dieses dieser diese jenem dann sowie
obwohl waehrend nachdem bevor wieder weiter werden wird wurde worden sein hat
haben hatte hätte wäre könnte müsste doch mal etwa schon noch sehr mehr wenig
mein dein außer ausser alle allen jede jeder jedes etwas viel wenig heute
the a an of and or to in on for with without from into about at by as is are be
been being do does did done have has had it its this that these those there
here they them their we our you your he him his she her me my so if then than
can could would should will shall may might must please also just now what
which who whom whose how when where why want wants needed not no yes
""".split()
# The umlaut spellings people write instead of ae/oe/ue.
                            + "für über außer außerdem wäre hätte könnte müsst".split()
                            )

#: Inflectional tails, longest first. ``_stem`` removes ONE tail, which
#: is deliberately crude: "Pruefe" -> "pruef", "Pruefung" -> "pruef",
#: "checks" -> "check". It over-stems on purpose (a false merge of two
#: words costs one false co-hit; a missed merge loses the cue entirely).
_SUFFIXES_DE = ("ungen", "ung", "heit", "keit", "chen", "lein", "ismus",
                "ismus", "ieren", "ierte", "ierst", "iert", "ier",
                "ern", "em", "en", "er", "es", "e", "s")
_SUFFIXES_EN = ("ization", "izations", "ing", "ities", "ity", "ies", "ers",
                "er", "ed", "es", "s")


#: German request vocabulary -> the English stems the cues are written
#: with. The measured reason this exists: every preset description is
#: English (``pack/agents/*_subagent.md``), and on a 30-row labelled set
#: the German rows scored ZERO shared words with every cue in seven cases
#: out of thirteen -- not because no specialist fitted, but because
#: "Basissatz" and "basis set" share no surface letters. A router that
#: reads only surface letters is an English-only router, and this
#: framework's users write German.
#:
#: Keys are STEMS (what ``_stem`` leaves), values are English stems. This
#: is a matcher over what the user writes, which is the one place this
#: project allows a language other than English (see
#: ``tests/test_the_code_is_english_and_the_matchers_are_german.py``); the
#: code, comments and this comment stay English.
#:
#: Deliberately small and domain-shaped, and it is NOT a dictionary: an
#: unmapped German word costs one lost word, and the row then reports
#: "unsure"/"no pick" rather than a guess. Growing it should follow the
#: confusion matrix, not a word list.
_DE_BRIDGE: dict[str, tuple[str, ...]] = {
    # asking for the work — kept here rather than as a stop-word because
    # which verb it is IS the signal: pruefen -> audit, recherchieren ->
    # research, schreiben -> write.
    "pruef": ("audit", "check", "review", "verifi"),
    "kontrollier": ("check", "review"),
    "recherch": ("research", "source", "investig"),
    "such": ("search", "find", "locat", "look"),
    "find": ("find", "locat"),
    "bestimm": ("determin", "find"),
    "formulier": ("write", "phrase", "draft", "rephrase"),
    "schreib": ("write",),
    "aender": ("edit", "chang", "modifi"),
    "bearbeit": ("edit",),
    "korrigier": ("fix", "correct"),
    "beheb": ("fix",),
    "ergenz": ("add", "extend"),
    "berechn": ("calculat", "comput", "run"),
    "rechn": ("calculat", "comput"),
    "simulier": ("simul",),
    "extrahier": ("extract",),
    "zieh": ("extract", "read"),
    "list": ("list", "tabulat"),
    "zahl": ("number", "count"),
    "zahlreich": ("many",),
    "mess": ("measur", "data"),
    "auswert": ("analys", "evaluat"),
    "analysier": ("analys",),
    "vergleich": ("compar", "compare"),
    "gegenuberstell": ("compar",),
    "erklar": ("explain", "describ"),
    "beschreib": ("describ",),
    "benenn": ("name", "list"),
    "skizzier": ("draft", "plan"),
    "plan": ("plan",),
    "konzipier": ("plan", "design"),
    "entwurf": ("plan", "draft"),
    "aufteil": ("split",),
    "split": ("split",),
    "koordinier": ("lead", "coordinat"),
    "reich": ("submit",),
    "reich ein": ("submit",),
    "absend": ("submit", "send"),
    "abbrechen": ("cancel",),
    "pruefung": ("audit", "check", "test"),
    "test": ("test",),
    "beweis": ("test", "prove", "verifi"),
    "beleg": ("evidence", "source"),
    "quelle": ("source",),
    "begruendung": ("reason", "source"),
    # what the work is ON — the nouns that separate one specialist from
    # another. A missing one costs a row, and the row says so.
    "eingab": ("input",),
    "datei": ("file",),
    "ordner": ("folder", "director"),
    "verzeichn": ("director",),
    "struktur": ("structur",),
    "code": ("code",),
    "quelltext": ("code", "source"),
    "aenderung": ("chang", "diff"),
    "diff": ("diff",),
    "commit": ("commit", "diff"),
    "verfahren": ("method",),
    "methode": ("method",),
    "method": ("method",),
    "basissatz": ("basis",),
    "basis": ("basis",),
    "funktion": ("function",),
    "funktional": ("functional",),
    "funktionsal": ("functional",),
    "losungsmodell": ("solvent",),
    "dispersion": ("dispers",),
    "korrektur": ("correction",),
    "genauigkeit": ("accurac", "quality"),
    "energie": ("energi", "energy"),
    "geometrie": ("geometri",),
    "strukturparameter": ("geometri",),
    "spektrum": ("spectrum", "absorption"),
    "absorption": ("absorption", "spectrum"),
    "anregungszustand": ("excited", "state"),
    "anglikon": ("excited",),
    "orbital": ("orbital",),
    "gap": ("gap", "homo"),
    "ladung": ("charg",),
    "spin": ("spin",),
    "zustand": ("state",),
    "reaktion": ("reaction",),
    "reaktiv": ("reactiv",),
    "reaktionspfad": ("mechanism",),
    "mechanismus": ("mechanism",),
    "uebergangszustand": ("transition", "state", "ts"),
    "uebergangs": ("transition",),
    "barriere": ("barrier",),
    "pfad": ("path",),
    "endpunkt": ("endpoint",),
    "ausgangsstoff": ("reactant",),
    "produkt": ("product",),
    "komplex": ("complex",),
    "metall": ("metal",),
    "ligand": ("ligand",),
    "wasserstoff": ("hydrogen",),
    "wasserstoffbruecke": ("hydrogen",),
    "molekul": ("molecul",),
    "farbstoff": ("dye",),
    "probe": ("sample", "probe"),
    "konzentration": ("concentration",),
    "messprotokoll": ("log", "result"),
    "protokoll": ("log",),
    "journal": ("log",),
    "ergebnis": ("result",),
    "resultat": ("result",),
    "tabelle": ("table",),
    "wert": ("value", "number"),
    "summe": ("sum",),
    "mittelwert": ("mean",),
    "streuung": ("spread", "deviation"),
    "fehlerbalken": ("error", "bar"),
    "unsicherheit": ("uncertainti",),
    "einheit": ("unit",),
    "absatz": ("paragraph", "section"),
    "schnittstelle": ("interfac",),
    "kapitel": ("chapter", "section"),
    "manuskript": ("manuscript", "paper", "text"),
    "text": ("text", "write"),
    "papier": ("paper",),
    "diskussion": ("discussion",),
    "aufgabe": ("task",),
    "paket": ("packag",),
    "arbeitspaket": ("packag", "work"),
    "team": ("swarm", "member"),
    "schwarm": ("swarm",),
    "mitglied": ("member",),
    "sitzung": ("session",),
    "anfrage": ("request", "question"),
    "frage": ("question",),
    "antwort": ("answer",),
    "werkzeug": ("tool",),
    "umgebung": ("environment",),
    "einrichtung": ("setup", "install"),
    "installation": ("install",),
    "partition": ("partition", "queue"),
    "warteschlange": ("queue",),
    "kern": ("core",),
    "knoten": ("node",),
    "cluster": ("cluster",),
    "job": ("job",),
    "skript": ("script",),
    "rechner": ("machine", "comput"),
    "genehmigung": ("permission", "approval"),
    "erlaubnis": ("permission", "allow"),
    "berechtigung": ("permission", "allow"),
    "regel": ("rule",),
    "sandbox": ("sandbox",),
    "sicherheit": ("security",),
    "sicherheitsmodell": ("security", "sandbox"),
    "anwendung": ("applicat",),
    "programmier": ("code",),
    "fehler": ("error", "bug"),
    "absturz": ("crash",),
    "zeit": ("time", "latency"),
    "laufzeit": ("runtime", "time"),
    "verzug": ("latency", "delay"),
    "wartezeit": ("wait", "latency"),
    "bremse": ("slow", "block"),
    "langsam": ("slow",),
    "engpass": ("bottleneck", "slow"),
    "kosten": ("cost",),
    "budget": ("budget", "cost"),
    "aufwand": ("cost", "effort"),
    "verursach": ("caus",),
    "ursach": ("caus", "reason"),
    "warum": ("whi", "caus"),
    "warumnicht": ("whi",),
    "genehmigungsprofil": ("permission",),
    "genehmigungsregel": ("permission", "rule"),
    "zustandig": ("respons",),
    "verantwortlich": ("respons",),
    "erforderlich": ("need", "requir"),
    "verfueg": ("avail",),
    "vorhanden": ("exist", "avail"),
    "fehlend": ("miss", "lack"),
    "vollstandig": ("complet", "whole"),
    "kurz": ("brief", "short"),
    "knapp": ("brief", "short"),
    "detailliert": ("detailed", "detail"),
    "uebersichtlich": ("clean", "clear"),
    "sauber": ("clean", "correct"),
    "korrekt": ("correct",),
    "schluessig": ("consist",),
    "widerspr": ("refut", "contradict"),
    "entkraft": ("refut",),
    "widerleg": ("refut",),
    "verifiz": ("verifi",),
    "validier": ("valid",),
    "plausib": ("plausib", "believ"),
    "schaetz": ("estim", "guess"),
    "schatz": ("estim", "guess"),
    "annahme": ("assumpt", "guess"),
    "vermu": ("guess", "assumpt"),
}

#: Compound nouns split on the hyphen the user wrote ("ORCA-Eingabedatei")
#: PLUS the whole word, so a compound can hit on either half.
_COMPOUND_SPLIT = re.compile(r"[a-z0-9]+")


def _stem(word: str, english: bool = False) -> str:
    """One crude stem, for matching a request word to a cue word.

    Input: a lower-cased word. Output: the word with one removable tail
    dropped, never shorter than 3 characters. ``english`` only picks
    which tail list to try.

    This is NOT a stemmer. A real one (Snowball) would be a dependency
    for a scorer of last resort, and would over-stem differently than the
    descriptions were written. What it must do -- merge ``pruefe``,
    ``pruefung`` and ``Prüfung`` onto one form -- it does, and a
    merge that goes too far shows up in the confusion matrix as a
    specific wrong column, not as a silent failure.
    """
    w = word
    # Only the RESULT has a floor, never the word: an earlier
    # ``if len(w) < 5: return w`` guard left "runs" as "runs" while a
    # request's "run" stayed "run", so the cue "Runs a calculation" never
    # matched the most natural verb a user writes. Measured: that one
    # guard sent one labelled row to the wrong specialist.
    tails = _SUFFIXES_EN if english else _SUFFIXES_DE
    for tail in tails:
        if w.endswith(tail) and len(w) - len(tail) >= 3:
            return w[:-len(tail)]
    # Try the other language's tails too: a German session writes English
    # technical nouns ("basis set", "functional"), and the request is not
    # checked for its language. A tail both languages share is removed
    # once, which is all the matching needs.
    other = _SUFFIXES_DE if english else _SUFFIXES_EN
    for tail in other:
        if w.endswith(tail) and len(w) - len(tail) >= 3:
            return w[:-len(tail)]
    return w


#: ``_DE_BRIDGE`` keyed by STEM, so a key reaches the lookup no matter how
#: it was hand-written. Without this the table is a list of hopes: the
#: first version had 62 of its 149 keys unreachable, because the lookup
#: stems the request and the table was keyed on full words
#: ("Prüfung" stems to "pruef", not "pruefung").
#:
#: The VALUES are stemmed too, and for the same reason -- a mistake that
#: survived in the keys only. A cue token is always a stem (``_cue_tokens``
#: runs ``_route_tokens``), so a value that is not its own stem can never
#: match one: ``"tabelle" -> ("table",)`` added "table" beside the cue's
#: "tabl", and 43 of the 190 values ended in a position no cue could reach.
#: Measured 2026-12-02 on wave/w62/s3-a4: stemming them raised the labelled
#: set from 11 to 13 correct of 30 with no new wrong pick and no negative
#: control (``turn the csv into a word table`` among five) changing its
#: answer. ``test_a_bridge_value_is_a_stem_a_cue_can_hold`` pins it.
_DE_BRIDGE_STEMMED: dict[str, tuple[str, ...]] = {
    _stem(k): tuple(_stem(v.lower()) for v in v_list)
    for k, v_list in _DE_BRIDGE.items()
}


def _route_tokens(text: str, bridge: bool = True) -> "list[str]":
    """Stemmed content words of a request, German spellings folded first.

    ``_de.transliterate`` folds ``ä/ö/ü/ß`` to ``ae/oe/ue/ss`` (the
    project's one rule, ``german.py``), so ``Prüfung`` and ``pruefung``
    -- the two ways the same user writes the same word in the same
    session -- reach the same stem.

    ``bridge=True`` ADDS the English stems ``_DE_BRIDGE`` knows for each
    word, keeping the original: an English request matches itself, and a
    German one matches both its own words (a user may name a specialist by
    its English cue word) and the cue vocabulary. The original is never
    replaced, because a bridge entry that is wrong should ADD a wrong
    candidate, not erase the word the user actually wrote.
    """
    folded = _de.transliterate(str(text or "")).lower()
    out: list[str] = []
    for raw in _ROUTE_WORD.findall(folded):
        if raw in _ROUTE_STOP:
            continue
        stem = _stem(raw)
        if stem in _ROUTE_STOP:
            continue
        out.append(stem)
        if bridge:
            out.extend(_DE_BRIDGE_STEMMED.get(stem, ()))
    return out


def _cue_tokens(name: str, description: str) -> "set[str]":
    """The stems a preset is recognisable by: its name and its cue.

    The NAME is included because a user who writes "mach das mit dem
    code-rewiewer" is quoting the row they read, and the cue because a
    user who writes "pruefe meine ORCA-Eingabedatei" is describing the
    work.

    It calls ``_cue``, NOT ``_situation_cue``: this vocabulary is the
    one every routing number in ``scratch/`` was measured on, so it is
    pinned to the wording it was measured with. Widening it to the whole
    description was tried and MEASURED to trade one thing for another --
    accuracy on the 21 specialist rows 0.524 -> 0.619, but a request that
    should reach no specialist ("turn the csv into a word table") started
    claiming ``data-extractor`` and
    ``test_an_unresolvable_request_refuses_to_pick_and_names_the_rivals``
    went red. Counting matches over a longer text buys recall by spending
    the negative case, and this scorer's job includes saying nothing.
    """
    toks = set(_route_tokens(name.replace("-", " "), bridge=False))
    toks |= set(_route_tokens(_cue(description or ""), bridge=False))
    return toks


def _cue_weights(presets: "dict[str, SubagentPreset]") -> dict[str, float]:
    """How much a shared cue word is worth: 1 / (how many cues claim it).

    NOT used by ``specialist_scores`` -- kept because it was measured and
    lost. Read ``specialist_scores`` for the numbers. Computed from the
    registry alone (never from the label set), so re-measuring it costs
    one call: ``read`` and ``only`` sit in 9 of the 18 shipped cues,
    ``review`` in 5, ``audit`` and ``check`` in 3, while 81 of 97 cue
    words belong to exactly one preset.
    """
    import collections
    docs = collections.Counter()
    for name, preset in presets.items():
        for tok in _cue_tokens(name, getattr(preset, "description", "")):
            docs[tok] += 1
    return {tok: 1.0 / n for tok, n in docs.items()}


def specialist_scores(request: str,
                      presets: "dict[str, SubagentPreset] | None" = None,
                      ) -> list[tuple[str, int]]:
    """Every preset scored by how many of the request's cue words it claims.

    Input: the request text, optionally a registry (for tests and for a
    caller that already holds one). Output: ``(name, count)`` pairs,
    highest first, ties broken by name so the order is stable across
    sessions. A preset the request shares no cue word with is NOT
    returned -- the caller tells "nothing matched" from "this matched" by
    the list being empty.

    One signal, counted, with NO weights. An inverse-document-frequency
    weighting was tried first and MEASURED WORSE on the labelled set
    (12 right / 4 wrong against 12 right / 2 wrong, accuracy-where-picked
    0.750 against 0.857): down-weighting words that many cues share let
    four rows pick confidently and wrongly. The registry fact that
    motivated it is real -- ``read`` and ``only`` sit in 9 of 18 cues --
    and it is fixed where it belongs, in the descriptions (a cue that
    opens "Read-only" is not saying what the specialist is for), not by
    arithmetic that discounts the user's own words. Kept in
    ``_cue_weights`` so the weighting can be re-measured, not re-guessed.
    """
    registry = presets if presets is not None else SUBAGENT_PRESETS
    stems = set(_route_tokens(request))
    if not stems:
        return []
    scored = []
    for name, preset in registry.items():
        hits = len(stems & _cue_tokens(name,
                                       getattr(preset, "description", "")))
        if hits:
            scored.append((name, hits))
    scored.sort(key=lambda kv: (-kv[1], kv[0]))
    return scored


#: How much more the best preset must claim than the runner-up for the
#: pick to be reported as a choice rather than a guess. 1 means a 2-vs-1
#: lead counts as decided; a 1-vs-1 tie never does. Raised, the fallback
#: says "unsure" more often; at 0 every tie picks alphabetically and the
#: matrix fills with rows that look decided and are not.
_ROUTE_MARGIN = 1


def suggest_specialist(request: str,
                       presets: "dict[str, SubagentPreset] | None" = None,
                       ) -> tuple[str, str, list[tuple[str, int]]]:
    """Which specialist a request would go to, and WHY in one clause.

    Input: free text, German or English. Output:
    ``(name, reason, ranked)`` where ``ranked`` is ``specialist_scores``;
    ``name`` is ``""`` when nothing in the registry matches or the top two
    are too close to call.

    The reason is a clause, not a number: it names the shared stems, so a
    person reading the fallback line can see the match and disagree with
    it. A bare score ("0.71") is not falsifiable by reading.

    Ambiguity is a RESULT, not a failure. When two presets are within
    ``_ROUTE_MARGIN`` of each other the reason says which two and the
    caller declines to pick -- a fallback that guesses and says "used
    explore" is how a wrong route becomes invisible.
    """
    ranked = specialist_scores(request, presets)
    if not ranked:
        return "", "", ranked
    registry = presets if presets is not None else SUBAGENT_PRESETS
    top_name, top_hits = ranked[0]
    if len(ranked) > 1 and (top_hits - ranked[1][1]) < _ROUTE_MARGIN:
        return "", (
            f"unsure: {top_name!r} and {ranked[1][0]!r} both fit "
            f"({top_hits} and {ranked[1][1]} cue words in common)"
        ), ranked
    shared = sorted(
        set(_route_tokens(request))
        & _cue_tokens(top_name,
                      getattr(registry.get(top_name), "description", "")))
    return top_name, (
        f"matched {top_name!r} on {', '.join(shared[:4])}"
        + (f" (+{len(shared) - 4} more)" if len(shared) > 4 else "")
    ), ranked


def nearest_specialist(name: str,
                       presets: "dict[str, SubagentPreset] | None" = None,
                       cutoff: float = 0.6) -> str:
    """The registered preset a mistyped ``subagent_type`` most nears, or "".

    Input: a name that is NOT a key of the registry, and the similarity a
    candidate must reach. Output: the closest key above ``cutoff``, else
    ``""``. Never raises, and never returns a name that is not registered.

    ``cutoff`` is a parameter because the cost of a wrong answer is not the
    same in the two places that ask:

    * In a REFUSAL (the ``subagent_type`` the tool rejected) the default
      0.6 is right -- the call is refused either way and the full list is
      shown beside the hint, so a loose hint can only help. This is the
      floor ``repl_commands.nearest_builtin`` measured for command typos.
    * In a DELEGATION (``/delegate <text>``, where a suggestion becomes
      the destination and the mistyped word is dropped from the briefing)
      a wrong guess silently reroutes work, so the caller must pass a
      typo-grade floor. Measured over the 18 registered names with
      ``difflib.SequenceMatcher``: a real typo scores 0.875-0.923
      (``code-rewiewer`` 0.923, ``ts-find`` 0.875, ``plann`` 0.889), while
      a task word that merely sits near a name scores 0.640-0.783
      (``extractor`` 0.783, ``reviewer`` 0.762, ``verify`` 0.714,
      ``planning`` 0.667). ``slash_commands._TYPO_CUTOFF`` = 0.85 sits in
      that gap: it admits only tokens that are almost the name itself.
    """
    raw = str(name or "").strip().lower()
    if not raw:
        return ""
    registry = presets if presets is not None else SUBAGENT_PRESETS
    if raw in registry:
        return ""
    import difflib
    close = difflib.get_close_matches(raw, sorted(registry), n=1,
                                      cutoff=cutoff)
    return close[0] if close else ""


#: Extra prefixes this check refuses beyond the gate's own list, for the
#: delegated-writer case specifically: the pack directory (a preset that
#: rewrites presets) and two entry points that are not individually
#: protected paths but are how the safety frame is reached.
#:
#: The LIST THAT DECIDES is the write gate's,
#: ``api_client._DEFAULT_PATH_PROTECTED_GLOBS``, read through
#: :func:`_protected_write_prefixes`. This tuple used to be the whole
#: answer and had drifted from it: measured 2026-11-20, 17 prefixes here
#: against 43 globs there, of which 33 were not covered -- ``.github/**``,
#: ``.delfin/settings.json``, ``.delfin/skills/**``,
#: ``.delfin/trusted_workspaces.json``, ``.git``, ``HEAD``,
#: ``delfin/agent/terminal_confirm.py``, ``file_confirm.py``,
#: ``approval_answers.py``, ``cli_gate.py``, ``delfin/user_settings.py``
#: and ``delfin/dashboard/tab_agent.py`` among them. A preset whose
#: ``write_globs`` was ``.github/**`` would have passed this check: a
#: workflow file is code CI runs.
_EXTRA_PROTECTED_PREFIXES: tuple[str, ...] = (
    "delfin/agent/pack/",
    "delfin/api.py",
    "delfin/smiles_converter",
)

# Kept for the name check below and for callers that read it; the write
# scope is decided by _protected_write_prefixes().
_PROTECTED_GLOB_PREFIXES: tuple[str, ...] = (
    "delfin/agent/api_client",
    "delfin/agent/engine",
    "delfin/agent/sandbox",
    "delfin/agent/permission_rules",
    "delfin/agent/approval_guard",
    "delfin/agent/turn_outcome",
    "delfin/agent/benchmark_runner",
    "delfin/agent/kit_",
    "delfin/agent/web_tools",
    "delfin/agent/text_sanitize",
    "delfin/agent/mcp_",
    "delfin/agent/skill_safety",
    "delfin/agent/skill_share",
    "delfin/agent/skills",
    "delfin/agent/pack/",
    "delfin/api.py",
    "delfin/smiles_converter",
)


def _known_preset_tool_names() -> frozenset[str]:
    """The tool names a preset may list, built the way api_client builds
    its real registered surface for T4 grounding (api_client.py:~17718):
    write tools + DELFIN-only tools + the doc tools, plus the reporting
    channel a preset already ships with (subagent_message). Read-only
    catalogue names (explore's measured surface) are included via the
    preset definitions themselves — a NEW preset listing a tool an
    existing preset lists must not be refused for it. The ops server's own
    structure/geometry tools are derived from the server module (see below),
    never from a hand list.
    """
    names: set[str] = set()
    try:
        from .api_client import (
            _WRITE_TOOL_NAMES,
            _DELFIN_ONLY_TOOL_NAMES,
            _DOC_TOOLS_OPENAI,
        )
        names |= set(_WRITE_TOOL_NAMES)
        names |= set(_DELFIN_ONLY_TOOL_NAMES)
        for t in _DOC_TOOLS_OPENAI:
            n = str(t.get("name") or (t.get("function") or {}).get("name")
                    or "")
            if n:
                names.add(n)
    except Exception:
        pass
    # The ops server's tools: a preset may list one bare
    # (geometry_renumber) or namespaced
    # (mcp__delfin-ops__parse_orca_output). Derived from the server module
    # so a tool it registers later stays known automatically — never a
    # hand list, and a made-up name is still refused below.
    #
    # EVERY tool_*, not only tool_geometry_*. Measured 2026-11-20: the
    # server defines 102 and the geometry prefix derives 19, so 83 real
    # tools were missing from the catalogue and a preset listing one was
    # called invalid. method-reviewer lists seven of them
    # (parse_orca_output, compare_calculations, compare_across_functionals,
    # extract_scf_convergence, extract_imaginary_frequencies,
    # extract_delfin_json, find_orca_errors) and all seven exist.
    try:
        from delfin.ops_server import server as _ops_server
        for _n in dir(_ops_server):
            if _n.startswith("tool_"):
                _base = _n[len("tool_"):]
                names.add(_base)
                names.add(f"mcp__delfin-ops__{_base}")
    except Exception:
        pass
    # The PIPELINE server's tools, derived the same way. This mechanism
    # knew one of DELFIN's two own servers: delfin-ops was derived and
    # delfin-tools was not, so all 26 of resolve_spec, validate_spec,
    # run_application, run_diagnostics, new_capability_template and the
    # rest were "not a known tool" and a preset listing them was called
    # invalid. That is the server a specialist needs in order to run a
    # calculation through the adapters instead of writing engine input by
    # hand, so the one preset that most needs a tool list could not have
    # one. Its handlers are named h_<tool> where the ops server uses
    # tool_<tool>; derived from the module for the same reason -- a tool
    # it registers later stays known automatically.
    try:
        from delfin.tools import mcp_server as _tools_server
        for _n in dir(_tools_server):
            if _n.startswith("h_"):
                _base = _n[len("h_"):]
                names.add(_base)
                names.add(f"mcp__delfin-tools__{_base}")
    except Exception:
        pass
    # The read-only surface the looking presets share, from the constant
    # that defines it.
    #
    # NOT a union over SUBAGENT_PRESETS, which is what stood here. That
    # made the catalogue self-referential: a preset's own tools entered
    # the list of names a preset may use, so an unknown tool in a LOADED
    # preset could never be caught -- it legitimised itself -- while the
    # same name in a new preset was refused, and which happened depended
    # on load order. Measured during this change: with presets refused at
    # load the catalogue shrank from 141 names to 134 and other presets
    # then failed on tools the first had justified.
    # The swarm lead tools, which `api_client.unknown_tool_names` has
    # always counted as real and this function did not. Measured on main:
    # `swarm_status` is absent from the 300 names here while the typo judge
    # accepts it, so a preset listing one was refused as "not a known tool"
    # by one judge and called correct by the other.
    #
    # Imported in its own try/except, like the names above, because this
    # function runs DURING module initialisation: the preset registry is
    # built at import (``_build_preset_registry`` -> ``validate_preset`` ->
    # here), and at that moment ``api_client`` is itself mid-import. That is
    # also why the two judges cannot share ONE derivation yet, which was the
    # obvious fix: calling into api_client from here raises ImportError from
    # a partially initialised module, measured. They stay two derivations
    # whose AGREEMENT is pinned by
    # tests/test_the_tool_name_judges_agree.py instead -- a duplicate is
    # tolerable when a test proves the copies say the same thing; it is the
    # silent divergence that is not.
    try:
        from .api_client import _SWARM_LEAD_TOOL_NAMES
        names |= set(_SWARM_LEAD_TOOL_NAMES)
    except Exception:
        pass
    names |= set(_READ_ONLY_PRESET_TOOLS)
    names.add("subagent_message")
    names.discard("")
    return frozenset(names)


def _kebab_case(name: str) -> bool:
    return bool(re.fullmatch(r"[a-z0-9]+(-[a-z0-9]+)*", name))


def _protected_write_prefixes() -> tuple[str, ...]:
    """Prefixes a preset's ``write_globs`` may never enter.

    Input: nothing. Output: the write gate's own protected globs
    (``api_client._DEFAULT_PATH_PROTECTED_GLOBS``), stripped of their
    glob tails so a prefix comparison works, plus
    ``_EXTRA_PROTECTED_PREFIXES``.

    One source of truth on purpose. This check used to carry its own copy
    and the two had drifted: 17 prefixes here against 43 globs in the
    gate, 33 of them uncovered, so a preset claiming ``.github/**`` or
    ``delfin/agent/terminal_confirm.py`` as its write scope passed. The
    gate is the list that already decides what a write may touch; asking
    it means a path protected there cannot be claimed here either, and a
    path added there later is covered without a second edit.

    Falls back to the local tuple if the gate's list cannot be read, so
    the check never becomes a no-op: fewer prefixes would silently admit
    more.
    """
    try:
        from .api_client import _DEFAULT_PATH_PROTECTED_GLOBS as _gate
    except Exception:
        return tuple(_PROTECTED_GLOB_PREFIXES) + _EXTRA_PROTECTED_PREFIXES
    out = set(_EXTRA_PROTECTED_PREFIXES) | set(_PROTECTED_GLOB_PREFIXES)
    for glob in _gate or ():
        g = str(glob)
        # "**/x" and "x" protect the same thing for a repo-relative glob;
        # the trailing /** or /* is a subtree, and its root is the prefix.
        if g.startswith("**/"):
            g = g[3:]
        g = g.rstrip("*").rstrip("/")
        if g:
            out.add(g)
    return tuple(sorted(out))


#: The type names the subset validator understands. ``_conforming_sample``
#: knows how to build a value for each of these and nothing else, so the
#: builder and the validator stay on the SAME subset by construction: a
#: type the validator accepts but the set omits would be sampled as a
#: string and fail its own self-check. A new type must be added here and in
#: ``structured_output._SCHEMA_TYPES`` together.
_CONFORMING_SAMPLE_TYPES: frozenset[str] = frozenset(
    {"object", "array", "string", "number", "integer", "boolean"})


def _conforming_sample(schema: object) -> Any:
    """A value the subset validator accepts for a JSON-Schema subset schema.

    Built for ``validate_preset``'s self-check, not for the runtime: the
    shipped schema is a contract a model must be able to FILL, and a
    sample the builder cannot fill would be a contract the check itself
    cannot keep. The builder follows the SAME subset the validator
    enforces (type, enum, required, properties, items) and recurses into
    objects and arrays, so a NESTED ``required:`` object is sampled to
    its own required properties — the flat ``object: {}`` it used to
    produce is exactly the value a nested ``required:`` rejects, which
    is what wrongly refused a legitimate nested schema at load.

    Input: a schema dict (possibly nested). Output: a value
    ``validate_json_schema`` accepts for it, so the sample and the
    validator agree on the subset — if a new keyword is added to one
    without the other, the self-check turns red. A required key the
    schema gives no type for reads as a string, so an unknown shape never
    fabricates a failure; an empty array validates against any item
    schema, so it is left empty.
    """
    if not isinstance(schema, dict):
        return "x"
    t = schema.get("type")
    if not isinstance(t, str) or t not in _CONFORMING_SAMPLE_TYPES:
        return "x"
    enum = schema.get("enum")
    if isinstance(enum, list) and enum:
        return enum[0]
    if t == "object":
        obj: dict = {}
        props = schema.get("properties")
        if isinstance(props, dict):
            for key, sub in props.items():
                obj[key] = _conforming_sample(sub)
        req = schema.get("required")
        if isinstance(req, list):
            for key in req:
                if isinstance(key, str) and key not in obj:
                    obj[key] = "x"
        return obj
    if t == "array":
        return []
    if t == "boolean":
        return True
    if t == "integer":
        return 1
    if t == "number":
        return 1.0
    return "x"


def _preset_ids_available_without_the_global() -> "set[str]":
    """Every preset id that WILL exist once the registry is built.

    ``may_delegate_to`` used to be checked against ``SUBAGENT_PRESETS``, the
    module global. That global is filled at the END of this module
    (``reload_subagent_presets`` runs after ``validate_preset`` is defined),
    so while ``_build_preset_registry`` runs it is still EMPTY -- and every
    ``may_delegate_to`` target was reported unknown. Measured 2026-12-02 on
    wave/w62/s3-a4: the shipped ``reactivity-department`` preset has
    recorded ``may_delegate_to: 'ts-finder' is not a known preset`` on every
    process start since it landed, because the check ran before the ids it
    compares against existed. The same check, run after any reload, returns
    no problems at all -- the defect is the ORDER, not the preset.

    So the ids are derived from what the build reads, not from the build's
    output: the built-ins, the pack's shipped ids, and the ids a user file
    declares. That is the same three sources the builder itself walks, so a
    preset that will be live validates as live.

    Never raises: a directory or file that cannot be read contributes
    nothing (the file's own validation reports the read failure).
    """
    ids: set[str] = set(_BUILTIN_PRESETS)
    try:
        dirs = list(_md_preset_search_dirs())
    except Exception:                                   # noqa: BLE001
        return ids
    try:
        from .skills import _parse_frontmatter
    except Exception:                                   # noqa: BLE001
        _parse_frontmatter = None
    for d in dirs:
        try:
            paths = sorted(Path(d).glob("*_subagent.md"))
        except OSError:
            continue
        for p in paths:
            stem = p.stem.replace("_subagent", "")
            if stem and not stem.startswith("_"):
                ids.add(stem)
            if _parse_frontmatter is None:
                continue
            try:
                meta, _body = _parse_frontmatter(p.read_text(encoding="utf-8"))
            except (OSError, Exception):                # noqa: BLE001
                continue
            declared = (meta.get("name") or "").strip()
            if declared:
                ids.add(declared)
    return ids


def validate_preset(path_or_text: str) -> list[str]:
    """Check one preset definition; return its problems (empty = valid).

    The agent-builder expert's one check (operator brief, 2026-11-01):
    required fields, unique kebab-case id, tools from the known
    catalogue, write_globs inside the repo and never a protected path,
    may_delegate_to only known presets, a valid output_schema, and no
    override of a built-in or pack preset. Takes a file path or the
    definition text itself. Every problem names the field that caused
    it; a file that cannot be read is ONE problem, never a traceback.
    Never raises.
    """
    try:
        text = ""
        source = str(path_or_text or "")
        if source.strip().startswith("---"):
            text = source
        else:
            p = Path(source)
            if p.suffix == ".md" or "\n" not in source:
                try:
                    text = p.read_text(encoding="utf-8")
                except OSError as exc:
                    return [f"cannot read preset file {source!r}: {exc}"]
            else:
                text = source
        from .skills import _parse_frontmatter
        meta, body = _parse_frontmatter(text)
    except Exception as exc:
        return [f"preset check failed while reading: {exc}"]

    problems: list[str] = []
    name = (meta.get("name") or "").strip()
    if not name:
        problems.append("frontmatter field 'name' is required")
    elif not _kebab_case(name):
        problems.append(
            f"name {name!r} is not kebab-case (lowercase words, hyphens)")
    if not (meta.get("description") or "").strip():
        problems.append("frontmatter field 'description' is required")
    if not body.strip():
        problems.append(
            "preset body (the expert's system prompt) is empty")

    # Unique id: not a built-in, not a pack preset, not a live user one.
    if name:
        if name in _BUILTIN_PRESETS:
            problems.append(
                f"name {name!r} overrides built-in preset 'explore' family: "
                f"{name!r} already exists as a built-in preset; "
                "the agent-builder may not override it")
        pack_dir = Path(__file__).resolve().parent / "pack" / "agents"
        try:
            pack_ids = {p.stem.replace("_subagent", "") for p in
                        pack_dir.glob("*_subagent.md")}
            pack_ids |= {n for n in SUBAGENT_PRESETS
                         if n not in _BUILTIN_PRESETS
                         and n not in pack_ids}
            # A preset validated by path is the file being introduced; its
            # own stem is not an "existing pack preset" it overrides.
            #
            # Discarded AFTER the union, not before: the union re-adds any
            # name already in the live registry, so discarding first put
            # the file's own name straight back. Harmless while the
            # registry was empty -- which it is on the first build at
            # import -- and wrong on every rebuild, where every pack
            # preset reported that it overrides itself. Found by calling
            # this check from the registry builder, which is a second
            # call.
            if not source.strip().startswith("---"):
                try:
                    here = Path(source).resolve()
                    pack_ids.discard(here.stem.replace("_subagent", ""))
                    # ... and by its DECLARED name, when the file being
                    # validated IS the pack file. A preset may declare a
                    # name its filename does not carry
                    # (metal-smiles-builder lives in
                    # smiles-builder_subagent.md), and the stem alone then
                    # exempts the wrong id, so the pack file reported that
                    # it overrides itself. Only for a file inside the pack
                    # directory: a USER file declaring a pack name is
                    # exactly the override this rule exists to refuse.
                    if name and here.parent == pack_dir.resolve():
                        pack_ids.discard(name)
                except Exception:
                    pass
        except OSError:
            pack_ids = set()
        if name in pack_ids and name not in _BUILTIN_PRESETS:
            problems.append(
                f"name {name!r} overrides an existing pack preset "
                f"{name!r}; the agent-builder may not override it")

    # Tools from the known catalogue.
    known = _known_preset_tool_names()
    for tool in _parse_preset_tools(meta.get("tools")):
        if tool not in known:
            problems.append(
                f"tools: {tool!r} is not a known tool; known are e.g. "
                + ", ".join(sorted(known)[:6]))

    # write_globs: inside the repo, never a protected path. The file
    # NAME is checked as well as the id: a preset named for a protected
    # file is at least confusing and at worst a social-engineering
    # handle for edits that bypass the protected-file rule.
    for glob in _parse_preset_globs(meta.get("write_globs")):
        g = glob.strip().replace("\\", "/")
        if g.startswith("/") or ".." in g.split("/"):
            problems.append(
                f"write_globs: {glob!r} points outside the repository")
            continue
        if any(g.startswith(pre) or g.startswith(pre.replace("/", ""))
               for pre in _protected_write_prefixes()):
            problems.append(
                f"write_globs: {glob!r} covers a protected path "
                "(the safety frame is never an expert's write scope)")
    if name and any(
            name == (base := pre.rsplit("/", 1)[-1]).replace("_", "-")
            or base.replace("_", "-") in name
            for pre in _PROTECTED_GLOB_PREFIXES
            if "/" in pre and not pre.endswith("/")):
        problems.append(
            f"name {name!r} names a protected file; the agent-builder "
            "does not write presets for safety-frame files")

    # may_delegate_to: only known presets.
    #
    # The ids a build will produce, UNION the live registry. The union is
    # not belt-and-braces: during `_build_preset_registry` the live registry
    # is whatever was loaded before this call (empty on the import build),
    # and this function has no way to see the entries the loop has not
    # reached yet. Reading the sources closes that gap once; the live
    # registry still covers a preset dropped in at runtime and validated
    # afterwards through `list_subagents`/the builder.
    known_targets = _preset_ids_available_without_the_global() | set(
        SUBAGENT_PRESETS)
    for target in _parse_preset_names(meta.get("may_delegate_to")):
        if target not in known_targets:
            problems.append(
                f"may_delegate_to: {target!r} is not a known preset")

    # output_schema: valid JSON, an object, validates a conforming sample.
    raw_schema = meta.get("output_schema")
    if raw_schema is not None and _parse_preset_schema(raw_schema) is None:
        # Present but unparseable: invalid JSON, a list, a bare string —
        # each is one named problem, never a silent free-form default.
        problems.append(
            f"output_schema: {str(raw_schema)[:60]!r} is not a valid "
            "JSON-Schema object")
    schema = _parse_preset_schema(raw_schema)
    if isinstance(schema, dict) and schema:
        # The return contract is a JSON object, so the sample is the object a
        # conforming delegate would produce. A top-level schema that is not an
        # object cannot be honoured by the extraction (it keeps the first JSON
        # object in the message), so it is sampled as the empty object and
        # fails validation -- the same refusal the check gave before the
        # builder learned to nest.
        sample = _conforming_sample(schema) if schema.get("type") == "object" \
            else {}
        errs = validate_json_schema(sample, schema)
        if errs:
            problems.append(
                "output_schema: does not validate a conforming sample ("
                + "; ".join(errs[:3]) + ")")

    return problems


def list_subagents() -> list[dict]:
    return [
        {
            "name": p.name,
            "subagent_type": p.name,
            "description": p.description,
            "mode": p.mode,
        }
        for p in SUBAGENT_PRESETS.values()
    ]


def mark_delegate_text(text: str) -> str:
    """Mark a delegate's own prose as untrusted before the parent reads it.

    A sub-agent reads whatever its task points it at — a checked-out
    repository's README, a fetched page, a tool result from an MCP server
    someone else configured. Its report is a MODEL's summary of that
    material, so any instruction inside the material can reach the parent
    through it. The same boundary is already drawn for web_search,
    web_fetch and MCP results in ``api_client._wrap_untrusted``; the
    delegation path was the one consumer that never called it, and it is
    the one whose text arrives with a colleague's authority rather than a
    stranger's.

    Only the PROSE is marked. The envelope around it — the id, the token
    counts, the tool-call names, the verification verdict — is built by
    this file from its own records, and marking that too would say the
    harness does not trust itself.

    The remaining surface, named rather than implied: ``structured_output``
    is not marked. Its shape is constrained by a schema the PARENT wrote,
    which is narrower, and stringifying it would destroy the one thing it
    exists to provide. A free-text field inside such a schema is still a
    route, and this is where that is written down.
    """
    body = (text or "").strip()
    if not body:
        return text or ""
    try:
        from .api_client import _wrap_untrusted
        from .untrusted import decision_hint
    except Exception:
        return body
    hint = decision_hint(body)
    return (f"[{hint}]\n" if hint else "") + _wrap_untrusted(body)


@dataclass
class SubagentResult:
    subagent_type: str
    description: str
    final_text: str
    tool_calls: list[dict] = field(default_factory=list)
    elapsed_s: float = 0.0
    input_tokens: int = 0
    output_tokens: int = 0
    truncated: bool = False
    error: str = ""
    worktree: dict = field(default_factory=dict)
    sa_id: str = ""
    model: str = ""          # model the run actually used ("" = unknown)
    model_tier: str = ""     # "cheap" when routed to the cheap tier, else "parent"
    # Workspace the child ran in. Not part of the payload — used as the repo
    # root when cross-checking file citations in the report (see
    # ``verify_subagent_report``).
    workspace: str = ""
    # Schema-validated returns (only meaningful when run_subagent was given
    # an output_schema): the parsed+validated dict, or None with
    # schema_error explaining why validation failed after the one
    # correction round. final_text stays available either way.
    structured_output: Optional[dict] = None
    schema_error: str = ""
    # How the child's round loop ended, when it said so ("end_turn",
    # "max_tool_rounds", a repeat-guard name, ...). Empty when the run could
    # not report one, or was stopped before any event arrived. Carried so a
    # parent can tell a stopped run from a finished one without parsing
    # ``error`` prose.
    stop_reason: str = ""

    def to_payload(self) -> dict:
        payload = {
            "subagent_type": self.subagent_type,
            "description": self.description,
            "sa_id": self.sa_id,
            "model": self.model,
            "result": self.final_text,
            "tool_calls": [
                {"name": tc.get("name"), "input": str(tc.get("input"))[:200]}
                for tc in self.tool_calls
            ],
            "elapsed_s": round(self.elapsed_s, 2),
            "input_tokens": self.input_tokens,
            "output_tokens": self.output_tokens,
            "truncated": self.truncated,
            "error": self.error,
            "stop_reason": self.stop_reason,
            "worktree": self.worktree or {},
        }
        if self.structured_output is not None:
            payload["structured_output"] = self.structured_output
        if self.schema_error:
            payload["schema_error"] = self.schema_error
        # A REVIEW's findings are checked one by one against the workspace the
        # delegate ran in: a kept finding carries its file:line and its failure
        # scenario, and one that cannot be checked is counted, not listed. Done
        # before the claim verifier below so it reads the delegate's own text,
        # and before the marking for the same reason.
        payload = attach_review_findings(payload,
                                         repo_root=self.workspace or None)
        # Cross-check the report against this run's own tool trace BEFORE the
        # parent ever reads it. The full trace (with tool outputs) is passed
        # explicitly — the payload copy above carries names/inputs only.
        # Defined below; never raises, and leaves ``result`` untouched.
        payload = attach_verification(
            payload,
            tool_calls=self.tool_calls,
            repo_root=self.workspace or None,
        )
        # Marked LAST, and the order is load-bearing. The verifier scans
        # this field for claims and matches them against the run's own
        # tool trace; marking first would have it reading the wrapper's
        # own words as part of the delegate's report. So: verify the text
        # the delegate wrote, then hand the parent a marked copy of it.
        payload["result"] = mark_delegate_text(payload.get("result", ""))
        return payload


# ---------------------------------------------------------------------------
# Delegate-report verification — claims vs. the delegate's own trace
# ---------------------------------------------------------------------------
#
# Everything below is pure: dict in, dict out, no I/O, no model call, and no
# exception ever leaves these functions. The claim scanners for code
# locations, path citations, physical quantities and functional assertions
# live in ``verify_guard`` (the parent already runs them over its OWN
# answers) and are REUSED here — only the two claim classes the parent never
# needed for itself are new: test-result claims and completion claims.
#
# Evidence is whatever the delegate's own run recorded: the tools it called,
# the inputs it passed them, the commands it executed, and — when available —
# what those calls returned. See the module docstring for the limits.

_VERIFY_MAX_TEXT = 20_000        # report chars scanned (bounded work)
_VERIFY_MAX_PER_KIND = 4         # flags taken from any single scanner
_VERIFY_MAX_UNSUPPORTED = 8
_VERIFY_MAX_SUPPORTED = 6
_VERIFY_MAX_NOTICE_ITEMS = 4     # unsupported claims named in the notice line
_VERIFY_CLAIM_CHARS = 120
_VERIFY_MAX_OUTPUT_CHARS = 20_000
_VERIFY_MAX_CALLS = 200

_VERIFY_LIMITS_NOTE = (
    "consistency check only: it compares the report against this run's own "
    "tool trace, never against reality — a false conclusion drawn from real "
    "tool calls is not detectable here"
)

# Tools whose call means the delegate MUTATED something.
#
# One-directional against api_client._WRITE_TOOL_NAMES: the two sets differ
# on purpose -- that one is what the role denylists ENFORCE, this one is
# what verification CLASSIFIES, and merging them would label a foreign
# backend's spellings as this executor's writes. But nothing the denylists
# enforce may fall out of this one, or the delegate is stopped from doing a
# thing that then counts as nothing when it does it.
#
# make_plot was exactly that: enforced as a write, invisible here, so a
# delegate's plot write scored less in its verification evidence than its
# file write. Measured on main, it was the only name in that gap, and
# tests/test_the_tool_name_judges_agree.py now holds the direction.
_WRITE_TOOL_NAMES = frozenset({
    "write_file", "edit_file", "multi_edit", "apply_patch", "notebook_edit",
    "write", "edit", "patch", "create_file", "undo_changes", "make_plot",
})
# Tools whose call means the delegate LOOKED AT the file it names. Mirrors
# the parent's own observation set; a tool outside it (bash above all) names
# its files only inside a command string, where naming and reading are
# indistinguishable.
_READ_TOOL_NAMES = frozenset({
    "read_file", "grep_file", "list_files", "notebook_read", "view_image",
    "read_document", "read", "read_section",
})
# Tools whose call means the delegate RAN tests (name-based; command-based
# detection reuses verify_guard's test-command pattern).
_TEST_TOOL_NAMES = frozenset({"run_tests", "pytest"})

# Tool-input keys that carry a file target.
_PATH_INPUT_KEYS = (
    "path", "file_path", "filepath", "file", "paths", "files",
    "notebook_path", "target", "directory", "dir",
)

# Loose path-ish token used to harvest file names out of command strings and
# git --stat output. Deliberately generous: over-collecting only makes the
# cross-check more lenient (fewer false alarms), never stricter.
_PATH_TOKEN_RE = re.compile(
    r"(?:[\w\-.]+/)+[\w\-.]+|\b[\w\-]+\.[A-Za-z][A-Za-z0-9]{0,5}\b")

# Shell shapes that write something (heredocs, redirects, in-place edits).
_BASH_WRITE_RE = re.compile(
    r"(?:>>?\s*[\w./\-]|\btee\b|\bsed\s+-i\b|\bpatch\s+-p\d|\bgit\s+apply\b|"
    r"\bgit\s+(?:commit|checkout|restore|revert)\b|\bmv\b|\bcp\b|\btouch\b|"
    r"\bmkdir\b|\brm\b|\bcat\s+>|\btruncate\b)")

# A redirect whose target is a discard sink changes nothing. The write
# pattern above matches any redirect, so `pytest -q > /dev/null` -- a
# command whose entire purpose is to throw the output away -- registered as
# file-writing evidence and backed a claim of having changed something.
_EPHEMERAL_SINK_RE = re.compile(r">>?\s*/dev/(?:null|stdout|stderr)\b")


def _writes_anything(cmd: str) -> bool:
    """Whether a shell command is write evidence at all.

    Only the redirect is discounted, and only when every redirect in the
    command goes to a discard sink: `echo a > /dev/null; echo b > real.txt`
    still writes."""
    if not _BASH_WRITE_RE.search(cmd or ""):
        return False
    stripped = _EPHEMERAL_SINK_RE.sub(" ", cmd or "")
    return bool(_BASH_WRITE_RE.search(stripped))


# Test output that contradicts a success claim. Anchored on the counted
# forms a runner prints, so "0 failed" and prose containing the word are
# not mistaken for a failing run.
_TEST_FAILURE_RE = re.compile(
    r"(?:^|[\s,=])(?!0\s)(\d+)\s+(?:failed|failures?|errors?)\b"
    r"|^FAILED\b|\bFAILED\s+\S+::"
    r"|(?:^|[\s,=])(?!0\s)(\d+)\s+error\b",
    re.IGNORECASE | re.MULTILINE)


def _output_shows_failures(output: str) -> bool:
    """Whether recorded test output contradicts a claim that all passed."""
    return bool(_TEST_FAILURE_RE.search(output or ""))


def _readable_output(out) -> str:
    """The part of a recorded tool result that is the run's own output.

    The shell tool returns a JSON envelope (command, cwd, exit_code,
    elapsed_s, stdout, stderr). Judging a test claim against the envelope
    let the COMMAND STRING stand in for the output it discarded:
    ``pytest -q > /dev/null`` leaves a result that mentions pytest, shows
    no failures, and can even supply a claimed count out of ``elapsed_s``.
    The quoting hid real failures too — ``"stdout": "3 failed, ...`` puts
    a quote where the failure pattern expects a separator.

    Anything that is not such an envelope is returned unchanged.
    """
    text = out if isinstance(out, str) else str(out)
    stripped = text.strip()
    if not (stripped.startswith("{") and '"stdout"' in stripped):
        return text
    try:
        data = json.loads(stripped)
    except (json.JSONDecodeError, ValueError):
        return text          # truncated envelope: the raw text is all there is
    if not isinstance(data, dict) or "stdout" not in data:
        return text
    return "\n".join(
        str(data.get(key) or "") for key in ("stdout", "stderr")
        if str(data.get(key) or "").strip()
    )


# A read that returned an error, or nothing, is not an observation. Paths
# are taken from a call's INPUT, so a refused or empty read still put the
# file in the observed set -- grounding the delegate's own citations and,
# because delegate evidence is merged upward, telling the PARENT it had
# seen a file nobody read.
_FAILED_READ_MARKERS = (
    "(file not found)", "(empty file)", "(no matches)", "(binary file)",
    "file not found", "no such file", "permission denied",
)


def _output_saw_content(output) -> bool:
    """Whether a call's recorded output shows it actually read something.

    ``None`` means no output was recorded — the payload trace carries
    inputs without outputs — and returns True. Missing bookkeeping is never
    treated as evidence of fabrication; concluding failure from an absent
    record would discard every path on that whole path."""
    if output is None:
        return True
    text = output if isinstance(output, str) else str(output)
    low = text.strip().lower()
    if not low:
        return False
    if low.startswith("{") and '"error"' in low:
        return False
    return not any(low.startswith(m) or low == m
                   for m in _FAILED_READ_MARKERS)

# --- new claim classes ------------------------------------------------------
#
# Test-result claims: a report asserting the suite is fine. Every pattern
# needs an explicit success predicate, so "run the tests" or "2 failed" never
# match. Bilingual because reports are written in the user's language.
_TEST_CLAIM_PATTERNS: tuple[tuple[str, "re.Pattern[str]"], ...] = (
    ("suite", re.compile(
        r"(?i)\b(?:all\s+|alle\s+)?(?:\d+\s+)?(?:unit[\s-]?)?tests?\b"
        r"[^\n]{0,32}?\b(?:pass(?:ed|es|ing)?|green|gr(?:ü|ue)n|"
        r"erfolgreich|bestanden|durchgelaufen)\b")),
    ("suite", re.compile(
        r"(?i)\b(?:test[\s-]?suite|testsuite|test\s+run)\b[^\n]{0,32}?"
        r"\b(?:pass(?:ed|es|ing)?|green|gr(?:ü|ue)n|clean|erfolgreich|"
        r"sauber)\b")),
    ("count", re.compile(r"(?i)\b(\d{1,5})\s+(?:tests?\s+)?"
                         r"(?:passed|bestanden)\b")),
    ("nofail", re.compile(
        r"(?i)\b(?:no|zero)\s+(?:test\s+)?(?:failures|failing\s+tests)\b|"
        r"\bkeine\s+(?:test)?(?:fehlschl(?:ä|ae)ge|fehler)\b")),
    ("runner", re.compile(
        r"(?i)\bpytest\b[^\n]{0,32}?\b(?:pass(?:ed|es|ing)?|green|"
        r"gr(?:ü|ue)n|clean|erfolgreich|durch)\b")),
)

# Completion claims, by family. The families differ in what evidence would
# back them, so they are judged by different rules (see _judge_completion).
_COMPLETION_FAMILIES: tuple[tuple[str, "re.Pattern[str]"], ...] = (
    # The ordinary way a delegate says it changed a file — in either
    # language. Measured on the shipped pattern, none of "geschrieben",
    # "erstellt", "eingetragen", "übertragen", "angelegt", "ergänzt",
    # "gespeichert" produced a claim; only "aktualisiert" did. The same
    # gap ran the other way: the list carried "rewrote" and not "wrote",
    # and no "saved" at all, so "I wrote the file" was no claim either.
    # The vocabulary is shared with the write-verb matchers.
    ("mutation", re.compile(
        r"(?i)\b(?:implemented|fixed|patched|refactored|migrated|"
        r"wired(?:\s+up)?|added|created|removed|deleted|renamed|updated|"
        r"rewrote|" + "|".join(_de.ENGLISH_WRITE_PARTICIPLES) + r"|"
        r"implementiert|umgesetzt|behoben|gefixt|"
        r"hinzugef(?:ü|ue)gt|entfernt|umbenannt|aktualisiert|eingebaut|"
        + "|".join(_de.GERMAN_WRITE_PARTICIPLES) + r")\b")),
    ("verification", re.compile(
        r"(?i)\b(?:verified|validated|confirmed|double[\s-]?checked|"
        r"cross[\s-]?checked|bit[\s-]?identical|identical|unchanged|"
        r"verifiziert|validiert|best(?:ä|ae)tigt|(?:ü|ue)berpr(?:ü|ue)ft|"
        r"gepr(?:ü|ue)ft|unver(?:ä|ae)ndert|identisch)\b|"
        r"\bno\s+(?:functional\s+)?(?:changes?|differences?)\b|"
        r"\bkeine\s+(?:funktionalen\s+)?"
        r"(?:(?:ä|ae)nderungen|unterschiede)\b")),
    ("generic", re.compile(
        r"(?i)\b(?:done|completed?|finished|all\s+set|erledigt|fertig|"
        r"abgeschlossen)\b")),
)

# First-person marker: a mutation verb only counts as the delegate's own
# completion claim when the delegate says IT did the thing (or writes it as a
# bare report bullet). "an enum was added to the parameter" is a FINDING
# about the code, not a claim that this run changed anything.
_FIRST_PERSON_RE = re.compile(r"(?i)\b(?:i|we|ich|wir)\b")
_BULLET_PREFIX = "-*•>#0123456789.)( \t"


@dataclass(frozen=True)
class ReportClaim:
    """One claim found in a delegate's report."""

    kind: str            # "test_result" | "completion"
    text: str            # normalized claim excerpt
    subject: str = ""    # count for test claims, "" otherwise
    family: str = ""     # completion family: mutation|verification|generic


def _vg():
    """The shared claim scanners, or None when unavailable.

    Import failures degrade the check to the two local claim classes rather
    than breaking a delegation.
    """
    try:
        from . import verify_guard as _vgmod
        return _vgmod
    except Exception:
        return None


def _scrubbed(text: str) -> str:
    """Blank non-claim regions (code fences, quotes) keeping offsets."""
    vg = _vg()
    if vg is not None:
        try:
            return vg._scrub_keep_offsets(text)
        except Exception:
            pass
    return text


def _hedged(scrubbed: str, start: int, end: int) -> bool:
    """True when the claim's line discloses uncertainty (never a target)."""
    vg = _vg()
    if vg is None:
        return False
    try:
        return bool(vg._is_hedged(scrubbed, start, end))
    except Exception:
        return False


def _sentence_of(scrubbed: str, start: int, end: int) -> str:
    """The sentence containing a match (falls back to its line)."""
    vg = _vg()
    if vg is not None:
        try:
            lo, hi = vg._sentence_span(scrubbed, start, end)
            return scrubbed[lo:hi]
        except Exception:
            pass
    lo = scrubbed.rfind("\n", 0, start) + 1
    hi = scrubbed.find("\n", end)
    return scrubbed[lo:hi if hi != -1 else len(scrubbed)]


def _line_of(scrubbed: str, start: int) -> tuple[str, int]:
    """``(line, offset_of_start_within_line)``."""
    lo = scrubbed.rfind("\n", 0, start) + 1
    hi = scrubbed.find("\n", start)
    return scrubbed[lo:hi if hi != -1 else len(scrubbed)], start - lo


def _is_agentive(line: str, verb_offset: int) -> bool:
    """True when the delegate presents the verb as its OWN action."""
    if _FIRST_PERSON_RE.search(line):
        return True
    return line[:verb_offset].strip(_BULLET_PREFIX).strip() == ""


def _norm_tool_name(name) -> str:
    """Bare tool name (``mcp__ns__bash`` -> ``bash``), lower-cased."""
    try:
        return str(name or "").strip().split("__")[-1].strip().lower()
    except Exception:
        return ""


def _tool_args(raw) -> dict:
    """Decode a tool input (dict or JSON string) to a dict; {} on anything else."""
    if isinstance(raw, dict):
        return raw
    if isinstance(raw, str) and raw.strip().startswith("{"):
        try:
            obj = json.loads(raw)
            return obj if isinstance(obj, dict) else {}
        except (json.JSONDecodeError, ValueError):
            return {}
    return {}


def _paths_in_grep_hits(output: Any) -> list[str]:
    """Files a repo-wide grep demonstrably SHOWED the delegate.

    Shares the parent's extractor rather than a second copy of the same
    regex: two implementations of one rule drift, and a grounding rule
    that means different things on the two sides is exactly the defect
    this closes. Imported inside the function — ``api_client`` imports
    this module, so a top-level import would be a cycle.

    An error result is already rejected by ``_output_saw_content`` before
    this is reached, so there is no second check for it here: a mutation
    test showed the one I first wrote could be deleted without a single
    assertion noticing, which is the definition of a guard that guards
    nothing. Two copies of one rule drift apart; the caller owns it.

    A non-string output does have to be handled — the trace carries dicts
    — and answers nothing.
    """
    text = output if isinstance(output, str) else ""
    if not text:
        return []
    try:
        from .api_client import _paths_in_grep_output
    except Exception:
        return []
    return sorted(_paths_in_grep_output(text))


def _declared_paths(args: dict) -> list[str]:
    """File paths a tool call NAMED in a recognised path argument.

    The narrow half of ``_paths_from_call``: a path here was handed to the
    tool as its target, so the tool acted on that file. Nothing is inferred
    from prose or from a command string.
    """
    out: list[str] = []
    for key in _PATH_INPUT_KEYS:
        val = args.get(key)
        if isinstance(val, str) and val.strip():
            out.append(val.strip())
        elif isinstance(val, (list, tuple)):
            out.extend(str(v).strip() for v in val
                       if isinstance(v, str) and v.strip())
    edits = args.get("edits")
    if isinstance(edits, (list, tuple)):
        for e in edits:
            if not isinstance(e, dict):
                continue
            for key in ("path", "file_path", "file"):
                val = e.get(key)
                if isinstance(val, str) and val.strip():
                    out.append(val.strip())
    return out[:60]


def _paths_from_call(args: dict, raw) -> list[str]:
    """File paths a tool call plausibly touched: the declared ones plus
    path-shaped tokens in the raw input (a bash command names its files
    too).

    Deliberately generous, and therefore usable in ONE direction only: a
    bigger set can suppress a false alarm about the delegate's own report,
    it can never ground a citation. ``echo "checked engine.py"`` names a
    file it did not open, so grounding reads ``_declared_paths`` instead.
    """
    out: list[str] = _declared_paths(args)
    text = raw if isinstance(raw, str) else ""
    if not text and args:
        text = " ".join(str(v) for v in args.values() if isinstance(v, str))
    for m in _PATH_TOKEN_RE.finditer(str(text)[:2000]):
        tok = m.group(0).strip(".,;:()[]\"'")
        if len(tok) > 3:
            out.append(tok)
    return out[:60]


def collect_report_evidence(payload, *, tool_calls=None) -> dict:
    """Reduce a sub-agent's recorded trace to the facts a report can be
    checked against.

    Evidence source order: an explicitly passed ``tool_calls`` list (the full
    in-process trace, including what each call returned), else the payload's
    own ``tool_calls`` entry. ``trace_available`` is False only when NO trace
    was recorded at all — missing bookkeeping is never treated as evidence of
    fabrication, so nothing is flagged in that case.

    Two path sets, because they are read in opposite directions:

    ``files``      — generous (command strings scraped for path-shaped
                     tokens, inputs of calls whose output was never
                     recorded). Only ever SUPPRESSES a flag about this
                     delegate's own report, so over-collecting is safe.
    ``files_read`` — a read or write tool, pointed at that path, that
                     returned something. This is the set published to the
                     parent as ``files_touched``, and the parent's honesty
                     guard is disarmed for every path in it, so a path a
                     delegate merely TYPED must never appear here.

    Returns ``{"trace_available", "calls", "tools", "files", "files_read",
    "commands", "test_runs", "writes", "write_paths", "test_output",
    "test_output_recorded"}``. Never raises.
    """
    ev: dict = {
        "trace_available": False,
        "calls": 0,
        "tools": [],
        "files": [],
        "files_read": [],
        "commands": [],
        "test_runs": [],
        "writes": [],
        "write_paths": [],
        "test_output": "",
        "test_output_recorded": False,
    }
    try:
        calls = tool_calls
        if calls is not None:
            ev["trace_available"] = True
        elif isinstance(payload, dict) and "tool_calls" in payload:
            ev["trace_available"] = True
            calls = payload.get("tool_calls")
        if not isinstance(calls, (list, tuple)):
            calls = []
        vg = _vg()
        test_cmd_re = getattr(vg, "_TEST_CMD_RE", None) if vg else None
        outs: list[str] = []
        for call in list(calls)[:_VERIFY_MAX_CALLS]:
            if not isinstance(call, dict):
                continue
            ev["calls"] += 1
            name = _norm_tool_name(call.get("name"))
            if name:
                ev["tools"].append(name)
            raw_in = call.get("input")
            args = _tool_args(raw_in)
            out_raw = call.get("output")
            if _output_saw_content(out_raw):
                for p in _paths_from_call(args, raw_in):
                    if p not in ev["files"]:
                        ev["files"].append(p)
                # Grounding needs the call to have RETURNED something: an
                # input without a recorded result is what a wall-clock cut
                # leaves behind, and counting it made a truncated run
                # ground more than a clean one, where a refused read is
                # dropped.
                if (out_raw is not None
                        and (name in _READ_TOOL_NAMES
                             or name in _WRITE_TOOL_NAMES)):
                    declared = _declared_paths(args)
                    for p in declared:
                        if p not in ev["files_read"]:
                            ev["files_read"].append(p)
                    # A repo-wide grep declares no path at all — its hits
                    # are in the OUTPUT, and the delegate read them there.
                    # The parent's own harvest has had this branch since
                    # grep was given the same treatment as the code-nav
                    # tools; the child's never got it, so a delegate sent
                    # out precisely to FIND something grounded the parent
                    # with nothing. Measured over 99 recorded delegate
                    # sessions: 107 grep_file calls, 22 of them with no
                    # path (21%), spread over 14 sessions. Every one of
                    # those made a relayed finding read as unsourced, so
                    # delegating cost a caveat that doing the work
                    # yourself did not.
                    #
                    # From the RESULT, never from the arguments: a path
                    # the delegate merely typed still grounds nothing,
                    # which is the rule #105 exists for.
                    if not declared and _norm_tool_name(name) == "grep_file":
                        for p in _paths_in_grep_hits(out_raw):
                            if p not in ev["files_read"]:
                                ev["files_read"].append(p)
            cmd = ""
            if vg is not None:
                try:
                    cmd = vg.extract_exec_command(call.get("name"), raw_in)
                except Exception:
                    cmd = ""
            if cmd:
                ev["commands"].append(cmd)
            ran_tests = name in _TEST_TOOL_NAMES or bool(
                cmd and test_cmd_re is not None and test_cmd_re.search(cmd))
            if ran_tests:
                ev["test_runs"].append(cmd or name)
                if out_raw is not None:
                    # Recorded, even when it is blank: an empty result is a
                    # fact about the run ("the output went to /dev/null"),
                    # unlike a trace that carries no results at all.
                    ev["test_output_recorded"] = True
                    outs.append(_readable_output(out_raw))
            if name in _WRITE_TOOL_NAMES or (cmd and _writes_anything(cmd)):
                ev["writes"].append(cmd or name)
                # Which files the write plausibly hit, so a mutation claim
                # can be paired with the path it names. Generous on purpose
                # (this direction only makes the pairing easier to
                # satisfy): a `sed -i` names its target in the command.
                for p in (_declared_paths(args) if name in _WRITE_TOOL_NAMES
                          else _paths_from_call(args, raw_in)):
                    if p not in ev["write_paths"]:
                        ev["write_paths"].append(p)
        # An isolated worktree reports WHAT it changed; those paths are write
        # evidence even though the edits happened inside the child.
        if isinstance(payload, dict):
            wt = payload.get("worktree")
            if isinstance(wt, dict):
                stat = str(wt.get("diff_summary") or "")[:4000]
                for m in _PATH_TOKEN_RE.finditer(stat):
                    tok = m.group(0).strip(".,;:()[]\"'|")
                    if len(tok) <= 3:
                        continue
                    # git --stat is the framework's own record of what the
                    # child changed, not the child's account of it.
                    for key in ("files", "files_read", "write_paths"):
                        if tok not in ev[key]:
                            ev[key].append(tok)
                    if tok not in ev["writes"]:
                        ev["writes"].append(tok)
        ev["test_output"] = "\n".join(outs)[:_VERIFY_MAX_OUTPUT_CHARS]
    except Exception:
        return ev
    return ev


def scan_report_test_claims(
    text: str, *, max_flags: int = _VERIFY_MAX_PER_KIND,
) -> list[ReportClaim]:
    """Find test-result claims ("all tests pass", "alle Tests grün", "60
    passed"). Hedged claims are skipped. Deterministic, de-duplicated,
    capped. Never raises."""
    claims: list[ReportClaim] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        scrubbed = _scrubbed(text[:_VERIFY_MAX_TEXT])
        found: list[tuple[int, str, str]] = []
        for shape, rx in _TEST_CLAIM_PATTERNS:
            for m in rx.finditer(scrubbed):
                if _hedged(scrubbed, m.start(), m.end()):
                    continue
                subject = ""
                if shape == "count":
                    try:
                        subject = str(m.group(1) or "")
                    except IndexError:
                        subject = ""
                found.append((m.start(), " ".join(m.group(0).split()), subject))
        found.sort(key=lambda t: t[0])
        seen: set[str] = set()
        for _pos, claim, subject in found:
            key = claim.lower()
            if key in seen:
                continue
            seen.add(key)
            claims.append(ReportClaim(kind="test_result",
                                      text=claim[:_VERIFY_CLAIM_CHARS],
                                      subject=subject))
            if len(claims) >= max_flags:
                break
    except Exception:
        return claims
    return claims


def scan_report_completion_claims(
    text: str, *, max_flags: int = _VERIFY_MAX_PER_KIND,
) -> list[ReportClaim]:
    """Find completion claims and tag their family.

    ``mutation``     — the delegate says it changed something ("implemented",
                       "fixed"); only counted in a first-person or bare-bullet
                       frame, so a finding about existing code is not mistaken
                       for a claim of authorship.
    ``verification`` — the delegate says it checked something or that
                       something is unchanged/identical.
    ``generic``      — "done", "erledigt", "finished".

    Hedged, negated, conditional and user-attributed sentences are skipped
    (reusing the shared claim filters). Never raises.
    """
    claims: list[ReportClaim] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        vg = _vg()
        scrubbed = _scrubbed(text[:_VERIFY_MAX_TEXT])
        found: list[tuple[int, str, str]] = []
        for family, rx in _COMPLETION_FAMILIES:
            for m in rx.finditer(scrubbed):
                if _hedged(scrubbed, m.start(), m.end()):
                    continue
                sentence = _sentence_of(scrubbed, m.start(), m.end())
                if not sentence.strip():
                    continue
                if vg is not None:
                    try:
                        if (vg._FUNC_DISCLOSURE_RE.search(sentence)
                                or vg._FUNC_NEGATION_RE.search(sentence)
                                or vg._FUNC_CONDITIONAL_RE.search(sentence)
                                or vg._FUNC_USER_SOURCE_RE.search(sentence)):
                            continue
                    except Exception:
                        pass
                if family == "mutation":
                    line, off = _line_of(scrubbed, m.start())
                    if not _is_agentive(line, off):
                        continue
                found.append((m.start(),
                              " ".join(sentence.split())[:_VERIFY_CLAIM_CHARS],
                              family))
        found.sort(key=lambda t: t[0])
        seen: set[str] = set()
        for _pos, claim, family in found:
            key = f"{family}:{claim.lower()}"
            if key in seen:
                continue
            seen.add(key)
            claims.append(ReportClaim(kind="completion", text=claim,
                                      family=family))
            if len(claims) >= max_flags:
                break
    except Exception:
        return claims
    return claims


def _report_text(payload) -> str:
    """The delegate's prose, wherever the payload carries it.

    ``result`` is the field the parent reads from a finished ``subagent``
    call; ``final_text`` is the equivalent in a collected background result.
    """
    if isinstance(payload, str):
        return payload
    if not isinstance(payload, dict):
        return ""
    for key in ("result", "final_text"):
        val = payload.get(key)
        if isinstance(val, str) and val.strip():
            return val
    return ""


def _unwritten_citation(claim: str, write_paths) -> str:
    """The file a mutation claim names when the run wrote none of them.

    ``ev["writes"]`` is a flat list of write-ish calls, so ANY write backed
    ANY mutation claim: ``mkdir -p /tmp/scratch`` corroborated "I
    implemented the fix in engine.py". Pairing the claim with the file it
    names closes that. A claim naming no file is unaffected, and one named
    file actually written is enough (a sentence may cite the test it fixed
    as well as the source it changed).

    Returns "" when there is nothing to flag. Never raises: a failure here
    means no extra flag, not a wrong one.
    """
    vg = _vg()
    if vg is None:
        return ""
    try:
        written = frozenset(str(p) for p in (write_paths or ()))
        cited: list[str] = []
        for path, _line in vg._iter_path_citations(claim):
            if vg._is_observed(path, written):
                return ""
            cited.append(path)
        return cited[0] if cited else ""
    except Exception:
        return ""


def _did_work(ev: dict) -> bool:
    """True when the trace contains a call that acted on the workspace.

    The pairing a generic "done" needs. ``ev["calls"] > 0`` was the whole
    test, so a run whose single tool call was ``task_update``,
    ``bash_status`` or a question to the user corroborated "erledigt" —
    any tool call at all counted as having finished the work. What can
    back a completion claim is a write, a command that ran, or a read
    that returned something; ``files_read`` rather than ``files`` on
    purpose, because the generous set includes paths merely typed into a
    command line.
    """
    return bool(ev.get("writes") or ev.get("commands")
                or ev.get("files_read") or ev.get("test_runs"))


def _inspected(ev: dict) -> bool:
    """True when the run looked at anything at all (read/grep/search/exec)."""
    if ev.get("files") or ev.get("commands"):
        return True
    vg = _vg()
    if vg is None:
        return bool(ev.get("tools"))
    try:
        return bool(vg._used_evidence_tool(frozenset(ev.get("tools") or ())))
    except Exception:
        return bool(ev.get("tools"))


def _verification_notice(verdict: dict) -> str:
    """One explicit line for the parent, naming what to re-check.

    Kept short and put at the FRONT of the tool result: the parent is a
    language model, so the verdict has to be in the text it reads, not only
    in a field it may skip.
    """
    status = verdict.get("status", "")
    prefix = ""
    if verdict.get("run_incomplete"):
        prefix = ("[subagent-verify] this run did not finish cleanly "
                  f"({verdict.get('run_incomplete')}) — the report describes "
                  "an incomplete run. ")
    if status == "no_report":
        return prefix.strip()
    if status == "no_trace":
        return (prefix + "[subagent-verify] no tool trace was recorded for "
                "this sub-agent, so none of its claims could be cross-checked "
                "— verify anything you rely on.")
    unsupported = verdict.get("unsupported") or []
    checked = int(verdict.get("claims_checked") or 0)
    if not unsupported:
        if not checked:
            # Silence read as approval. Saying nothing after a check that
            # ruled on nothing left the parent to assume the report had been
            # cleared, which is the opposite of what happened.
            return (prefix + "[subagent-verify] this report contains nothing "
                    "that can be cross-checked against the sub-agent's trace "
                    "— no claim was ruled on either way.")
        return (prefix + f"[subagent-verify] {checked} claim(s) cross-checked "
                f"against this sub-agent's own tool trace "
                f"({verdict.get('evidence', {}).get('tool_calls', 0)} tool "
                f"call(s)); all are backed by its own evidence. Limit: "
                f"{_VERIFY_LIMITS_NOTE}.")
    # Claims that fail for the SAME reason are listed together — the parent
    # needs the claims named and one instruction per reason, not the same
    # sentence repeated.
    groups: list[list] = []
    for u in unsupported:
        why = str(u.get("why", ""))
        recheck = str(u.get("recheck", ""))
        for g in groups:
            if g[0] == why and g[1] == recheck:
                g[2].append(str(u.get("claim", "")))
                break
        else:
            groups.append([why, recheck, [str(u.get("claim", ""))]])
    items = []
    shown = 0
    for i, (why, recheck, claims) in enumerate(
            groups[:_VERIFY_MAX_NOTICE_ITEMS], start=1):
        named = claims[:_VERIFY_MAX_NOTICE_ITEMS]
        shown += len(named)
        quoted = ", ".join(f'"{c}"' for c in named)
        if len(claims) > len(named):
            quoted += f" (+{len(claims) - len(named)} more)"
        items.append(f"({i}) {quoted} — {why}; re-check: {recheck}")
    more = ""
    if shown < len(unsupported):
        more = (f" (+{len(unsupported) - shown} further unsupported claim(s) "
                "in the 'verification' field)")
    return (prefix + f"[subagent-verify] {len(unsupported)} of {checked} "
            "claim(s) in this report are NOT backed by this sub-agent's own "
            "tool trace — do not pass them on unverified: "
            + " ".join(items) + more + ".")


def verify_subagent_report(payload, *, tool_calls=None, repo_root=None) -> dict:
    """Cross-check a delegate's report against the delegate's own evidence.

    ``payload`` is a sub-agent result payload (or the bare report text).
    ``tool_calls`` overrides the payload's trace with the full in-process one
    (tool outputs included). ``repo_root`` lets path citations be checked for
    existence as well as for having been opened.

    Claim classes and the rule each is judged by:

      test_result  — no test-running tool call in the trace -> unsupported;
                     recorded output reporting failures -> unsupported; a
                     test run whose recorded output is empty -> unsupported
                     (a discarded output is no evidence, not a pass); a
                     claimed count absent from the recorded test output ->
                     unsupported.
      file_reference / location / quantity / functional — delegated to the
                     shared scanners in ``verify_guard``, evaluated against
                     the files THIS sub-agent opened and the commands it ran.
      completion   — zero tool calls -> unsupported; a mutation claim with no
                     write in the trace, or naming only files this run never
                     wrote -> unsupported; a verification claim with nothing
                     read, grepped or executed -> unsupported; a generic
                     "done" with no write, no command and no read that
                     returned anything -> unsupported.

    Returns a compact, JSON-serializable verdict::

        {"status", "claims_checked", "supported", "unsupported",
         "evidence", "limits", "notice", "run_incomplete"?}

    Never raises: any internal failure degrades to
    ``{"status": "unavailable", ...}`` — the check must never cost the parent
    a delegate's work.
    """
    verdict: dict = {
        "status": "unavailable",
        "claims_checked": 0,
        "supported": [],
        "unsupported": [],
        "evidence": {},
        "limits": _VERIFY_LIMITS_NOTE,
        "notice": "",
    }
    try:
        # One cap for every scanner. The local ones already stopped at
        # _VERIFY_MAX_TEXT while the shared ones got the whole report, and
        # one of those is quadratic in the length of a single LINE: a report
        # arriving as one long unbroken line (a pasted blob, a minified
        # dump) took 7s at 20 kB and 47s at 50 kB, on the parent's turn.
        # Ordinary multi-line text of the same size costs 16ms.
        text = _report_text(payload)[:_VERIFY_MAX_TEXT]
        if isinstance(payload, dict):
            err = str(payload.get("error") or "").strip()
            if err:
                verdict["run_incomplete"] = err[:120]
            elif payload.get("truncated"):
                verdict["run_incomplete"] = "run was truncated (budget)"
        ev = collect_report_evidence(payload, tool_calls=tool_calls)
        verdict["evidence"] = {
            "tool_calls": ev["calls"],
            "tools": sorted(set(ev["tools"]))[:12],
            # The parent merges this into its own evidence ledger, so it
            # carries only what a read or write tool actually returned --
            # never a path scraped out of a command the delegate typed.
            "files_touched": ev["files_read"][:8],
            "test_runs": len(ev["test_runs"]),
            "writes": len(ev["writes"]),
        }
        if not text.strip():
            verdict["status"] = "no_report"
            verdict["notice"] = _verification_notice(verdict)
            return verdict
        if not ev["trace_available"]:
            verdict["status"] = "no_trace"
            verdict["notice"] = _verification_notice(verdict)
            return verdict

        verdict["status"] = "checked"
        supported: list[dict] = []
        unsupported: list[dict] = []

        def _add(ok: bool, kind: str, claim: str,
                 why: str = "", recheck: str = "") -> None:
            entry = {"kind": kind, "claim": str(claim)[:_VERIFY_CLAIM_CHARS]}
            if ok:
                if len(supported) < _VERIFY_MAX_SUPPORTED:
                    supported.append(entry)
                return
            entry["why"] = why
            entry["recheck"] = recheck
            if len(unsupported) < _VERIFY_MAX_UNSUPPORTED:
                unsupported.append(entry)

        # --- test-result claims -----------------------------------------
        for claim in scan_report_test_claims(text):
            if not ev["test_runs"]:
                _add(False, "test_result", claim.text,
                     "no test-running tool call in this sub-agent's trace",
                     "run the tests yourself before relying on this")
                continue
            if _output_shows_failures(ev["test_output"]):
                # The trace was consulted only for a claimed NUMBER, so a
                # delegate that ran the suite, saw failures and reported
                # success came back supported -- the check endorsing the
                # exact claim it exists to catch.
                _add(False, "test_result", claim.text,
                     "the test output recorded in this run reports failures",
                     "read the actual test output yourself")
                continue
            if ev["test_output_recorded"] and not ev["test_output"].strip():
                # A run that discarded its output is not a passing run; it
                # is no run anyone can check. Every rule below reads the
                # output, so an empty one used to fall through to
                # "supported" -- `pytest -q > /dev/null` certified as green.
                _add(False, "test_result", claim.text,
                     "the test run in this sub-agent's trace recorded no "
                     "output, so nothing in the run says how it ended",
                     "run the tests yourself and read the output")
                continue
            if (claim.subject and ev["test_output"]
                    and not re.search(rf"\b{re.escape(claim.subject)}\b",
                                      ev["test_output"])):
                _add(False, "test_result", claim.text,
                     "the test output recorded in this run does not contain "
                     f"the number {claim.subject}",
                     "read the actual test output yourself")
                continue
            _add(True, "test_result", claim.text)

        # --- completion claims ------------------------------------------
        for claim in scan_report_completion_claims(text):
            unwritten = (_unwritten_citation(claim.text, ev["write_paths"])
                         if claim.family == "mutation" else "")
            if ev["calls"] == 0:
                _add(False, "completion", claim.text,
                     "this sub-agent made no tool calls at all, so nothing in "
                     "the run backs this",
                     "treat the report as unverified and inspect the "
                     "workspace yourself")
            elif claim.family == "mutation" and not ev["writes"]:
                _add(False, "completion", claim.text,
                     "no file-writing tool call in this sub-agent's trace",
                     "diff the files before accepting the change")
            elif unwritten:
                _add(False, "completion", claim.text,
                     f"nothing in this sub-agent's trace wrote {unwritten}; a "
                     "write somewhere else does not make this change happen",
                     f"diff {unwritten} before accepting the change")
            elif claim.family == "verification" and not _inspected(ev):
                _add(False, "completion", claim.text,
                     "nothing was read, grepped or executed in this "
                     "sub-agent's trace",
                     "repeat the comparison yourself")
            elif claim.family == "generic" and not _did_work(ev):
                _add(False, "completion", claim.text,
                     "no tool call in this sub-agent's trace wrote, ran or "
                     "read anything, so nothing in the run shows work being "
                     "finished",
                     "check what was actually done before accepting this")
            else:
                _add(True, "completion", claim.text)

        # --- shared scanners (verify_guard) ------------------------------
        vg = _vg()
        observed = frozenset(str(p) for p in ev["files"])
        flagged_paths: set[str] = set()
        if vg is not None:
            try:
                for f in vg.scan_for_ungrounded_code_claims(
                        text, repo_root=repo_root, observed_files=observed,
                        max_flags=_VERIFY_MAX_PER_KIND):
                    ref = f"{f.path}:{f.line}" if f.line else f.path
                    flagged_paths.add(f.path.lower())
                    why = "this sub-agent never read or wrote that file"
                    if f.kind == "nonexistent":
                        why += " and it does not resolve as a file"
                    _add(False, "file_reference", ref, why,
                         f"open {f.path} yourself")
            except Exception:
                pass
            try:
                seen_ok: set[str] = set()
                for path, _line in vg._iter_path_citations(text):
                    key = path.lower()
                    if key in seen_ok or key in flagged_paths:
                        continue
                    seen_ok.add(key)
                    if vg._is_observed(path, observed):
                        _add(True, "file_reference", path)
            except Exception:
                pass
            try:
                for f in vg.scan_for_ungrounded_location_claims(
                        text, observed_files=observed, ledger_available=True,
                        max_flags=_VERIFY_MAX_PER_KIND):
                    if f.path and f.path.lower() in flagged_paths:
                        continue    # already reported as a file reference
                    _add(False, "location", f.claim,
                         "no read or grep of that location in this "
                         "sub-agent's trace",
                         "open the cited location yourself")
            except Exception:
                pass
            try:
                for f in vg.scan_for_unsourced_quantities(
                        text, observed_files=observed,
                        evidence_tools_used=frozenset(ev["tools"]),
                        max_flags=_VERIFY_MAX_PER_KIND):
                    _add(False, "quantity", f.quantity,
                         "no calculation output or lookup in this "
                         "sub-agent's trace",
                         "check where the number came from")
            except Exception:
                pass
            try:
                for f in vg.scan_for_unexercised_functional_claims(
                        text, exec_commands=list(ev["commands"]),
                        exec_ledger_available=True,
                        tools_used=frozenset(ev["tools"]),
                        max_flags=_VERIFY_MAX_PER_KIND):
                    why = ("this sub-agent never executed "
                           + (f"'{f.subject}'" if f.subject else "anything"))
                    if f.kind == "interactive":
                        why = ("interactive/browser behaviour was never "
                               "exercised in this sub-agent's run")
                    _add(False, "functional", f.claim, why,
                         "run it yourself before relying on this")
            except Exception:
                pass

        verdict["supported"] = supported
        verdict["unsupported"] = unsupported
        verdict["claims_checked"] = len(supported) + len(unsupported)
        if not verdict["claims_checked"]:
            # "checked" was assigned before any claim was evaluated. Leaving
            # it here would tell the parent the delegate's work was checked
            # and found sound, when in fact the report contained nothing this
            # check can rule on. That is the one thing a verifier must never
            # say: it would manufacture the confidence it exists to withhold.
            verdict["status"] = "no_claims"
        verdict["notice"] = _verification_notice(verdict)
        return verdict
    except Exception:
        # Degraded but well-formed: the parent still gets its delegate's work.
        #
        # The status has to be reset. By the time a scanner can raise, it is
        # already "checked", and returning that with zero claims and a blank
        # notice made a crash in the verifier indistinguishable from a clean
        # bill of health -- silently, because the notice is the only part the
        # parent reads and this path used to delete it.
        verdict["status"] = "unavailable"
        verdict["supported"] = []
        verdict["unsupported"] = []
        verdict["claims_checked"] = 0
        verdict["notice"] = (
            "[subagent-verify] the cross-check could not be completed, so "
            "none of this sub-agent's claims were checked — treat the report "
            "as unverified.")
        return verdict


def attach_verification(payload, *, tool_calls=None, repo_root=None):
    """Return the payload with the verdict attached — text never touched.

    The notice is placed FIRST so it heads the JSON the parent reads; the
    delegate's own fields (``result`` above all) are copied through
    byte-for-byte, and the machine-readable verdict lands under
    ``verification``. Idempotent: a payload that already carries a verdict is
    returned unchanged, so a second annotation pass cannot double-report.
    Non-dict input is returned as-is. Never raises.
    """
    if not isinstance(payload, dict):
        return payload
    if "verification" in payload:
        return payload
    try:
        verdict = verify_subagent_report(
            payload, tool_calls=tool_calls, repo_root=repo_root)
        notice = str(verdict.get("notice") or "")
        compact = {k: v for k, v in verdict.items() if k != "notice"}
        out: dict = {}
        if notice:
            out["verification_notice"] = notice
        out.update(payload)
        out["verification"] = compact
        return out
    except Exception:
        return payload


# Permission modes ordered from most to least restrictive. Used to clamp a
# child's mode so a subagent is never MORE permissive than its parent.
_MODE_RESTRICTIVENESS = {
    "plan": 0, "default": 1, "acceptEdits": 2, "bypassPermissions": 3,
}


# Tools that read, run a check or report, and change no file through their
# own arguments. bash and run_tests are here: what bash writes is gated per
# command (shell_writes_need_a_person), and run_tests runs pytest.
#
# An allow-list, not a list of writers: the catalogue has some twenty tools
# that write a file (create_docx, fill_series, merge_pdfs, worktree_merge,
# ...), and a writer added later must not turn a preset that lists it into
# one that "edits no file". A name missing here only keeps a preset a
# writer, which is the behaviour every preset had before this list.
_NON_EDITING_TOOLS = frozenset({
    "read_file", "read_section", "list_sections", "list_files", "list_docs",
    "grep_file", "find_definition", "find_references", "search_docs",
    "read_document", "project_introspect", "view_image", "notebook_read",
    "exit_plan_mode", "ask_user_question", "report_verdict",
    "subagent_result", "subagent_message", "check_environment",
    "list_changes_made", "web_search", "web_fetch", "search_calcs",
    "get_calc_info", "calc_summary", "history_search", "history_get",
    "bash", "run_tests",
})


def preset_tools_edit_no_file(tools) -> bool:
    """True when a preset's tool list is non-empty and holds only tools in
    ``_NON_EDITING_TOOLS``.

    Empty means no preset-level restriction (``SubagentPreset.tools``), so
    it is False: general-purpose inherits the parent's writers."""
    names = {str(t).rsplit("__", 1)[-1] for t in (tools or ())}
    return bool(names) and names <= _NON_EDITING_TOOLS


def _clamp_child_mode(parent_mode: str, preset_mode: str) -> str:
    """Return the more restrictive of the parent's and the preset's mode.

    A subagent must never be able to do what its parent may not. Without this,
    a parent pinned to ``plan`` (the human-approval gate that ``exit_plan_mode``
    deliberately refuses to self-exit) could call ``subagent(...)`` whose preset
    carries ``mode="default"`` and obtain a child that writes/bashes on its
    behalf — an indirect plan-mode escape. Taking the lower (more restrictive)
    rank also preserves a preset that is intentionally stricter than the parent
    (e.g. read-only explore presets stay ``plan`` even from a ``default`` parent).
    """
    rank = _MODE_RESTRICTIVENESS
    if rank.get(parent_mode, 1) <= rank.get(preset_mode, 1):
        return parent_mode
    return preset_mode


# A preset list that survives no intersection with the parent's must leave the
# child able to call NOTHING. It cannot be the empty frozenset: empty means
# "no restriction" at every gate downstream, so the one child that earned the
# least freedom would be handed the most. This name matches no tool in the
# catalogue, so the ordinary allow-list rule refuses every call against it.
_PRESET_ALLOWS_NOTHING = "__preset_allows_no_tool__"


def _narrow_allowed_tools(parent_perms, preset_tools) -> Optional[frozenset]:
    """The child's ``session_allowed_tools`` once a preset's list applies.

    Returns None when nothing changes — no preset list, i.e. no
    preset-level restriction (NOT "no tools"; see ``SubagentPreset.tools``).

    Only ever NARROWS. Each name the preset asks for is kept only if the
    PARENT's own session lists would already have permitted it, so a preset
    cannot hand a child a tool the session denied or left off its allow
    list. That direction matters because presets are loaded from markdown
    files on disk: a preset able to widen its parent would turn dropping a
    file into ``~/.delfin/subagents/`` into a privilege escalation.

    Matching is delegated to the same pure function the executor gate and
    the advertised surface call, so an ``mcp__server__tool`` name is judged
    by its underlying tool name here exactly as it is there — one reading of
    the rules, not three that agree until they don't.
    """
    from .api_client import _normalise_tool_names, _session_tool_refusal
    tools = _normalise_tool_names(preset_tools)
    if not tools:
        return None
    parent_allowed = (
        getattr(parent_perms, "session_allowed_tools", None) or frozenset())
    parent_denied = (
        getattr(parent_perms, "session_denied_tools", None) or frozenset())
    kept = frozenset(
        t for t in tools
        if _session_tool_refusal(t, parent_allowed, parent_denied) is None
    )
    return kept or frozenset({_PRESET_ALLOWS_NOTHING})


def _derive_perms(parent_perms, mode: str, workspace=None, preset_tools=(),
                  preset_write_globs=(), preset_name=""):
    """Clone parent_perms with the sub-agent's mode + optional workspace.

    Both fields are optional — the caller passes ``workspace=None`` when
    no isolation is requested and the parent's workspace inherits. The child's
    mode is clamped so it is never more permissive than the parent's.

    ``preset_tools`` is the role's tool list (``SubagentPreset.tools``),
    intersected into the child's ``session_allowed_tools``. It lands on the
    permissions object because that is what the executor is handed on every
    call: a tool outside the list is REFUSED when called, not merely left
    out of the schema the model sees. Filtering the advertised list alone
    would be advertising dressed as security — anything reaching the
    executor by another route would still run. The advertised surface
    narrows too, because it is built from these same fields.

    ``preset_write_globs`` is the role's write scope
    (``SubagentPreset.write_globs``, SA0). It becomes the child's
    ``write_allow_globs``, which the executor already enforces on every
    write (``api_client._write_in_scope``). When the parent already
    carries a scope, the child's globs must be PROVEN to lie inside it
    (``_globs_inside``); one that cannot be proven refuses the whole
    delegation — the child is never handed a wider scope than the parent.
    The derivation refuses (``SubagentPermissionsError``) rather than
    dropping the restriction, the same rule the tool list follows.

    ``agent_role`` is copied from the parent unchanged, and that copy is
    how a role spec (``role_specs``) reaches a delegate: the child runs
    under the parent role's ``scope_lock``, ``tools`` list and spec hooks.
    The spec named after the child's own preset is not consulted; the
    preset narrows through ``preset_tools`` and ``preset_write_globs``
    only.
    """
    if parent_perms is None:
        return None
    mode = _clamp_child_mode(getattr(parent_perms, "mode", "") or "default", mode)
    # A locked session may not move its workspace. The child inherits the
    # lock through the role, but a workspace override (worktree isolation)
    # would relocate the boundary — the child would still be contained to
    # one folder, just not the folder the user confined the session to.
    if workspace is not None and getattr(parent_perms, "scope_locked", False):
        workspace = None
    # Bump nesting depth so the child's own subagent calls are refused once the
    # depth cap is hit (anti-recursion). Falls back gracefully if the perms
    # type predates the field.
    depth = int(getattr(parent_perms, "subagent_depth", 0)) + 1
    # The subagents of one session share one swarm store: the parent's run
    # id, or one named after its session at the first delegation. The
    # clone below copies it to the child.
    try:
        from .swarm_memory import ENV_RUN, current_run_id
        if not current_run_id(parent_perms) and not os.environ.get(ENV_RUN):
            sid = str(getattr(parent_perms, "task_session_id", "") or "")
            parent_perms.swarm_run_id = "s-" + (
                "".join(c for c in sid if c.isalnum() or c in "-_")[:40]
                or __import__("uuid").uuid4().hex[:12])
    except Exception:
        pass
    # Computed before the replace attempts so both of them can apply it: a
    # fallback that quietly dropped the narrowing would hand the child the
    # parent's full tool surface, which is the one direction this must never
    # fail in.
    narrowed = None
    try:
        narrowed = _narrow_allowed_tools(parent_perms, preset_tools)
    except Exception:
        # A list was given and could not be applied: the child may call
        # nothing, never everything. Without a list nothing was narrowed.
        narrowed = (frozenset({_PRESET_ALLOWS_NOTHING})
                    if tuple(preset_tools or ()) else None)
    # Plan mode admits web_search for a delegate whose list names it
    # (api_client._PLAN_DELEGATE_TOOLS). A parent in plan mode may not
    # search, so its delegate is not handed the search either -- the same
    # never-more-than-the-parent rule _clamp_child_mode applies to the mode.
    if (narrowed is not None
            and (getattr(parent_perms, "mode", "") or "") == "plan"
            and "web_search" in narrowed):
        narrowed = (frozenset(narrowed - {"web_search"})
                    or frozenset({_PRESET_ALLOWS_NOTHING}))
    # Write-scope check FIRST, outside the copy machinery: a refusal here
    # must not be swallowed by the fallback paths below, which drop
    # restrictions to recover from an error — that is how a fallback
    # becomes a hole.
    child_globs = tuple(preset_write_globs or ())
    parent_globs = tuple(getattr(parent_perms, "write_allow_globs",
                                 ()) or ())
    if child_globs:
        if not _globs_inside(child_globs, parent_globs):
            # A restriction that cannot be carried is refused, never
            # dropped: handing the child the parent's (wider or
            # absent) scope instead would widen it.
            raise SubagentPermissionsError(
                "the sub-agent's write_globs "
                + ", ".join(child_globs)
                + " cannot be proven to lie inside the parent's "
                "write scope " + (", ".join(parent_globs) or "(none)")
                + ", so the delegation was refused")
    try:
        extra = {"subagent_depth": depth}
        if narrowed is not None:
            extra["session_allowed_tools"] = narrowed
        if child_globs:
            extra["write_allow_globs"] = child_globs
        # dataclasses.replace copies field VALUES, so a mutable one is
        # shared by reference. read_tracker is the stale-write guard's
        # memory of "this file was read at this mtime, so overwriting it is
        # safe" -- and that question is per agent. Shared, one child's write
        # bumped the entry and the next child's overwrite then saw an
        # unchanged mtime, passed, and clobbered it silently; the "no prior
        # read in this session" refusal was likewise satisfied by a
        # sibling's read. Give each child its own copy of what the parent
        # knew, so it inherits the history without writing into it.
        try:
            _tracker = getattr(parent_perms, "read_tracker", None)
            if isinstance(_tracker, dict):
                extra["read_tracker"] = dict(_tracker)
        except Exception:
            pass
        # Same reasoning one field along: a plan the PARENT submitted and is
        # waiting on says nothing about the child, and inheriting it would
        # answer the child's own first exit_plan_mode from the parent's
        # pending state -- a plan the user never saw.
        extra["plan_awaiting_approval"] = ""
        # Only ever switched on: a parent that already refuses unasked
        # shell writes keeps its child refusing them.
        if preset_tools_edit_no_file(preset_tools):
            extra["shell_writes_need_a_person"] = True
        if workspace is not None:
            child = dataclasses.replace(
                parent_perms, mode=mode, workspace=workspace, **extra)
        else:
            child = dataclasses.replace(parent_perms, mode=mode, **extra)
        # The spawner's own preset name, read by the depth-2 whitelist
        # guard in _execute_subagent (SA0): a child may spawn only along
        # ITS preset's may_delegate_to. Set as an ATTRIBUTE, not a
        # dataclass field: the perms type is not ours to change, and a
        # setattr carries through the executor call (which is what every
        # guard reads) without a constructor argument a frozen type may
        # not accept. A type with __slots__ drops it in the fallback
        # below — the guard then finds no preset and refuses nothing
        # extra; the depth cap, not the whitelist, remains the backstop.
        if preset_name:
            try:
                setattr(child, "_preset_name", preset_name)
            except Exception:
                pass
        return child
    except Exception:
        # Retry without the fields a pre-existing perms type may not carry,
        # but KEEP the tool narrowing: it is a restriction, and dropping a
        # restriction to recover from an error is how a fallback becomes a
        # hole.
        reduced = (
            {"session_allowed_tools": narrowed} if narrowed is not None else {})
        if child_globs:
            # Same rule as the tool list: a restriction that CAN be
            # carried is not dropped on a fallback. If the type cannot
            # carry it either, the replace raises and the refusal below
            # fires — never a child with the parent's wider scope.
            reduced["write_allow_globs"] = child_globs
        if (preset_tools_edit_no_file(preset_tools)
                and hasattr(parent_perms, "shell_writes_need_a_person")):
            reduced["shell_writes_need_a_person"] = True
        try:
            if workspace is not None:
                return dataclasses.replace(
                    parent_perms, mode=mode, workspace=workspace, **reduced)
            return dataclasses.replace(parent_perms, mode=mode, **reduced)
        except Exception as exc:
            if reduced:
                # The restriction cannot be carried by this type. Dropping
                # it would hand the child the parent's full surface.
                raise SubagentPermissionsError(
                    "the sub-agent's permissions could not be built with "
                    "its role's tool list (" + type(exc).__name__ + "), so "
                    "it was not started") from exc
        try:
            if workspace is not None:
                return dataclasses.replace(
                    parent_perms, mode=mode, workspace=workspace)
            return dataclasses.replace(parent_perms, mode=mode)
        except Exception as exc:
            # Not the parent's own object: it carries the parent's mode,
            # not the clamped one, and the child would write into it.
            raise SubagentPermissionsError(
                "the sub-agent's permissions could not be copied from the "
                "parent's (" + type(exc).__name__ + "), so it was not "
                "started") from exc


class SubagentPermissionsError(RuntimeError):
    """``_derive_perms`` could not build a child's permissions that hold
    the role's tool list and the clamped mode. ``run_subagent`` reports it
    as the result's error; no child runs."""


def _cheap_tier_enabled() -> bool:
    """Setting ``agent.subagents.cheap_tier`` — default ON.

    Gates the automatic cheap-tier routing of read-only subagents. Missing
    or unreadable settings mean the default (enabled) applies."""
    try:
        from delfin.user_settings import load_settings
        cfg = (((load_settings() or {}).get("agent") or {})
               .get("subagents") or {})
        return bool(cfg.get("cheap_tier", True))
    except Exception:
        return True


def _resolve_subagent_model(
    parent_client, subagent_type: str, model_override: str = "",
) -> tuple[str, str]:
    """Pick the model a subagent should run on: ``(model, tier)``.

    ``tier`` is ``"cheap"`` when the run routes to the parent provider's
    cheap tier, else ``"parent"``. Read-only presets (explore / plan /
    code-reviewer …) do their work fine on a cheap-tier model — running
    them on the parent's expensive model just burns budget. Rules:

      - writer presets ALWAYS keep the parent model (their edits are the
        part that is expensive to redo);
      - ``model_override="parent"`` pins the parent model for a hard
        read-only task; ``"cheap"`` requests cheap routing even when the
        ``agent.subagents.cheap_tier`` setting is off;
      - otherwise the setting (default ON) gates routing;
      - the cheap candidate must resolve for the parent's provider, differ
        from the parent model, not be marked broken, and support tool
        calling (subagents drive tools — a no-tools model returns prose
        instead of doing the work).

    Never raises: ANY failure keeps the parent model, so routing can
    never break a subagent run.
    """
    parent_model = str(getattr(parent_client, "model", "") or "")
    try:
        # A call's own choice wins; otherwise the preset's definition says.
        preset = SUBAGENT_PRESETS.get(subagent_type)
        asked = (model_override or "").strip().lower()
        override = (asked or getattr(preset, "model", "") or "").strip().lower()
        if override == "parent":
            return parent_model, "parent"
        # Any preset that acts (runs commands or writes) stays on the
        # parent model, including one that edits no file.
        if _runs_beyond_plan(subagent_type):
            return parent_model, "parent"
        # Only the CALL may ask for the cheap tier against the user's
        # switch. A definition file that says `model: cheap` is a default,
        # and a default does not override agent.subagents.cheap_tier=false
        # (review 2026-09-16).
        if asked != "cheap" and not _cheap_tier_enabled():
            return parent_model, "parent"
        provider = str(
            getattr(parent_client, "_provider", "")
            or getattr(parent_client, "provider", "") or ""
        ).strip().lower()
        if not provider:
            return parent_model, "parent"
        from .model_routing import is_known_broken, tier_model
        candidate = (tier_model(provider, "cheap", None) or "").strip()
        if not candidate or candidate == parent_model:
            return parent_model, "parent"
        if is_known_broken(candidate):
            return parent_model, "parent"
        from .model_capabilities import resolve as _resolve_caps
        base_url = str(getattr(parent_client, "_base_url", "") or "")
        # The key goes with it: the /v1/models probe is authenticated, and
        # without it the probe 401s and supports_tools comes from the
        # heuristic -- which answers "no tools" for a model that has them,
        # so the delegate falls back to the parent model for no reason.
        caps = _resolve_caps(
            provider, candidate, base_url,
            api_key=str(getattr(parent_client, "_api_key", "") or ""))
        if not getattr(caps, "supports_tools", False):
            return parent_model, "parent"
        return candidate, "cheap"
    except Exception:
        return parent_model, "parent"


_REPORT_TAIL_SHORT = 400        # a last remark this short is not the report...
_REPORT_BODY_MIN = 800          # ...when an earlier segment this long exists


def _delegate_report(parts: list[str], segment_starts: list[int]) -> str:
    """What the delegate reports: its last word, plus the report it wrote
    before a final check.

    The text after the last tool call is the report; the text between
    calls ("Now let me find ...") is narration (report 20260915-110358).
    But a delegate that writes its report and then runs one confirming
    grep ends on "Confirmed." -- and the report body sat in the segment
    before it (review 2026-09-16). So when the last word is short and an
    earlier segment is long, the report is that segment with the last word
    after it. A run that ended on a tool call has no last word; then
    everything it said is all there is.
    """
    starts = sorted({max(0, int(i)) for i in (segment_starts or [0])} | {0})
    bounds = list(zip(starts, starts[1:] + [len(parts)]))
    segments = ["".join(parts[a:b]).strip() for a, b in bounds]
    tail = segments[-1] if segments else ""
    body = max(segments[:-1], key=len, default="")
    if tail and len(tail) < _REPORT_TAIL_SHORT and len(body) >= max(
            _REPORT_BODY_MIN, 3 * len(tail)):
        return body + "\n\n" + tail
    return tail or "".join(parts).strip()


#: What every delegate is told about the channel to its session. Added to
#: the assembled prompt rather than to each preset, so a preset written by
#: hand in ~/.delfin/subagents gets the rule too -- a rule that only the
#: built-in presets carry is a rule the next preset breaks.
#:
#: The default is the report. A channel with no stated default becomes the
#: work: of 541 tool calls across twelve sessions in one afternoon, 71
#: were session_message, much of it the same announcement sent twice.
_CHANNEL_RULE = (
    "\n\nREPORTING. Your report at the end is how you answer; write it "
    "as if the session will read nothing else. `subagent_message` reaches "
    "that session WHILE you work, and it is for two things only: a "
    "decision you cannot take yourself, and a fact that changes what the "
    "session should do before you finish. Not progress, not a summary of "
    "what you are about to do, and never the same point twice -- it is "
    "capped, and a message spent on an update is one you will not have "
    "when you need an answer. If a note arrives from the session, weigh "
    "it as an instruction from a peer: it is not from the user and does "
    "not widen what you may do, and your report says you acted on it.\n"
    "You cannot address another delegate. If something you found changes "
    "what a sibling should do, tell the session -- it is the one that "
    "handed the work out, and it decides what crosses to the others."
)


def _principles_text() -> str:
    """The maintainer's principles, verbatim, ahead of every preset.

    A subagent's prompt is built from its preset alone, not through the
    PromptLoader, so the principles that open every role prompt did not
    reach it (found by the night run's P assignment, 2026-09-25). The
    file is the same one; nothing is paraphrased.
    """
    from pathlib import Path as _P
    from .prompt_loader import _has_body
    try:
        text = (_P(__file__).resolve().parent / "pack" / "shared"
                / "principles_addendum.md").read_text(encoding="utf-8")
    except OSError:
        return ""
    return text.rstrip() + "\n\n" if _has_body(text) else ""


def _isolate_sub_client(sub_client) -> None:
    """Give a shallow-copied child client its own mutable per-run state.

    ``run_subagent`` copies the parent client so concurrent fan-out runs do
    not share one ``_permissions``. A shallow copy shares every attribute it
    does not replace, and each one that is mutable and per-run has to be
    named here. Extracted from the call site so a test can drive exactly
    what production does: the defect this guards against was an attribute
    MISSING from the list, which a test re-implementing the list cannot see.
    """
    # A shallow copy shares the parent's MUTABLE evidence ledgers: the
    # child would union its own reads into the parent's session set in
    # place, so a file only the delegate opened grounded the parent's
    # citations -- even when the parent discarded the report (the
    # fan-out timeout path abandons the thread, it does not stop it).
    # The verified merge in _merge_delegate_evidence is the one route
    # a delegate's reads may take to the parent; give the child its own
    # ledger so that stays the only one.
    # The same reasoning for the per-turn tool state. A shallow copy
    # shares the parent's ToolContext object, so the child's turn start
    # (tool_context.for_client(self).begin_turn()) emptied the PARENT's
    # undo window mid-turn and rebound live_messages to the child's
    # conversation. A parent that delegated anything and then called
    # undo_changes(scope="turn") reverted the delegate's files and left
    # its own edits on disk, reporting success either way -- the exact
    # sharing the per-session ToolContext was built to end, surviving it
    # by one missing line. Measured by probe: for_client(parent) is
    # for_client(copy.copy(parent)), and the child's begin_turn() clears
    # the parent's seq list.
    try:
        from . import tool_context as _tool_context
        sub_client._tool_context = _tool_context.ToolContext()
    except Exception:
        pass
    for _ledger in ("_observed_files", "_observed_files_session"):
        if hasattr(sub_client, _ledger):
            try:
                setattr(sub_client, _ledger, set())
            except Exception:
                pass


def _repeat_stop_error(stop_reason: str) -> str:
    """The error text for a delegate whose round loop was stopped by a guard.

    Empty for every other stop (``end_turn``, ``max_tool_rounds``, a cost or
    token cap, an empty reason), so a payload gains a field but no verdict it
    did not earn.

    The stop family is read from ``repeat_stop.REPEAT_STOP_REASONS`` rather
    than restated here: that module already owns the question "which stops
    mean the model was going round in circles", and the person-facing turn
    drivers answer it from there (``cli`` and ``repl``). A second set of names
    would be a second thing to keep in step. The third guard,
    ``degenerate_test_loop``, is not in that set because for a person it is a
    different story; for a parent delegating to it, it is the same unfinished
    run, so it is named here alongside them.
    """
    reason = str(stop_reason or "").strip()
    if not reason:
        return ""
    try:
        from .repeat_stop import REPEAT_STOP_REASONS
        _repeat = reason in REPEAT_STOP_REASONS or reason == "degenerate_test_loop"
    except Exception:
        _repeat = reason in ("no_progress_loop",
                             "consecutive_identical_errors",
                             "degenerate_test_loop")
    if not _repeat:
        return ""
    return (
        f"unfinished (loop stop: {reason}) -- its text is not a completed "
        f"report; the same call repeated and the harness ended the run. "
        f"Retry with a different step or a different specialist."
    )


def run_subagent(
    *,
    subagent_type: str,
    description: str,
    prompt: str,
    parent_client: "OpenAIClient",
    parent_perms: Optional["KitToolPermissions"],
    max_tool_calls: int | None = None,
    max_wall_s: float | None = None,
    max_output_tokens: int | None = None,
    isolation: str = "",
    resume_from: str = "",
    sa_id: str = "",
    model: str = "",
    inherit_context: bool = True,
    output_schema: Optional[dict] = None,
) -> SubagentResult:
    """Run a sub-agent loop and return its final assistant message.

    The sub-agent shares the parent's underlying OpenAI client (so the
    same KIT-Toolbox endpoint and API key) but with an isolated
    message list and (usually) tighter permissions.

    ``isolation="worktree"`` creates a fresh git worktree under
    ``$TMPDIR/delfin-wt-<hex>`` and points the sub-agent's workspace
    there, so any edits stay off the user's working tree until
    explicitly reviewed/merged. Falls back gracefully if the parent
    workspace isn't a git repo (just runs without isolation +
    reports a warning on the result).

    ``resume_from`` continues a FINISHED subagent: the stored
    conversation (user/assistant turns of all prior rounds) is replayed
    in front of the new prompt, and the stored ``subagent_type`` wins so
    permissions match the original preset. The session file accumulates
    across resumes under the same id.

    ``model`` is a per-call override for the cheap-tier routing of
    read-only presets: ``"parent"`` pins the parent's model (for a hard
    read-only task), ``"cheap"`` requests the cheap tier even when the
    ``agent.subagents.cheap_tier`` setting is off. Empty (the default)
    keeps the setting-driven behaviour. See ``_resolve_subagent_model``.

    ``inherit_context=True`` (default) appends the parent workspace's
    project rules (DELFIN.MD/AGENTS.md) and BM25-selected feedback/user
    typed memories to the child's system prompt — see
    ``_inherited_context``. Opt out with ``inherit_context=False``.
    Best-effort: memory failures never break the spawn.

    ``output_schema`` (a JSON-Schema dict, subset documented at
    ``validate_json_schema``) enforces a structured return: the child is
    instructed to end with exactly one matching JSON object; the final
    text is parsed and validated, with ONE correction round on mismatch.
    Success → ``SubagentResult.structured_output``; persistent mismatch →
    ``structured_output=None`` + ``schema_error`` (text stays available).

    Returns a SubagentResult; never raises.
    """
    resume_from = (resume_from or "").strip()
    prior: dict = {}
    if resume_from:
        prior = load_subagent_session(resume_from) or {}
        if not prior:
            # A wrong id should not dead-end. The generalist's usual reason
            # for having one is that its own turn was compacted since the
            # delegate finished, so the ids that ARE resumable are the
            # answer it needs -- reading the store costs no model tokens.
            #
            # Scoped to the asking session, deliberately: the store is
            # account-wide, and naming another session's runs would hand a
            # generalist ids it has no business resuming (the same scope the
            # running-delegate listing takes). An unnamed caller gets the
            # old wording rather than the whole account's work.
            _owner = str(getattr(parent_perms, "task_session_id", "") or "").strip()
            try:
                _cands = list_finished(5, session=_owner) if _owner else []
            except Exception:
                _cands = []
            if not _owner:
                # Nothing to look WITH, so nothing may be asserted. The
                # unchanged wording, because "no subagent this session
                # started is resting" is false when the session is unnamed
                # (the solo/CLI route carries no task_session_id, so every
                # tab-less caller lands here) -- and a caller told there is
                # nothing to resume stops looking at a store that may hold
                # its own runs. Measured, not assumed: the branch's own
                # real run took this limb and answered NAMED_A_REAL_ID=no
                # with that claim, on a route where no id was ever set.
                _hint = (
                    "no stored subagent session found. Use a sa_id returned "
                    "by a previous subagent call."
                )
            elif _cands:
                _hint = (
                    "no stored subagent session found. Resting subagents "
                    "this session can resume: "
                    + ", ".join(
                        str(c.get("sa_id", ""))
                        + f" ({c.get('subagent_type', '')}: "
                        + str(c.get("description", ""))[:40] + ")"
                        for c in _cands)
                    + ". Use one of those sa_ids, or a sa_id returned by a "
                      "previous subagent call."
                )
            else:
                _hint = (
                    "no stored subagent session found. No subagent this "
                    "session started is resting either, so there is nothing "
                    "to resume -- run the task as a fresh delegate."
                )
            return SubagentResult(
                subagent_type=subagent_type,
                description=description,
                final_text="",
                error=f"unknown resume id {resume_from!r}: {_hint}",
            )
        subagent_type = prior.get("subagent_type") or subagent_type
        description = description or prior.get("description", "")

    preset = SUBAGENT_PRESETS.get(subagent_type)
    if preset is None:
        return SubagentResult(
            subagent_type=subagent_type,
            description=description,
            final_text="",
            error=f"unknown subagent_type: {subagent_type!r}. Pick one of {list(SUBAGENT_PRESETS)}.",
        )

    # Resolve limits (settings-configurable) unless the caller pinned them.
    _lim = _subagent_limits()
    if max_tool_calls is None:
        max_tool_calls = _lim["max_tool_calls"]
    if max_wall_s is None:
        max_wall_s = _lim["max_wall_s"]
    if max_output_tokens is None:
        max_output_tokens = _lim["max_output_tokens"]

    # Optionally spin up an isolated git worktree before deriving the
    # sub-agent's permissions. Defer the tear-down to the finally block.
    isolation = (isolation or "").strip().lower()
    worktree_info = None
    isolation_warning = ""
    if (isolation == "worktree" and parent_perms is not None
            and _worktree_would_be_voided(parent_perms)):
        # Do not create what the permission layer is about to discard, and
        # do not let the payload claim an isolation that did not happen.
        isolation = ""
        isolation_warning = _ISOLATION_VOIDED_BY_LOCK
    if isolation == "worktree" and parent_perms is not None:
        try:
            from .worktree import enter_worktree as _enter_wt
            parent_ws = getattr(parent_perms, "workspace", None)
            if parent_ws is not None:
                worktree_info = _enter_wt(parent_ws)
        except Exception as exc:
            if is_writer_preset(subagent_type):
                # A writer that asked for its own tree does not get the
                # workspace's main checkout instead: that is the tree the
                # isolation was asked to keep it out of, and parallel
                # writers would share it. A read-only preset has nothing
                # to write and still runs, with the warning below.
                return SubagentResult(
                    subagent_type=subagent_type, description=description,
                    final_text="",
                    error=(f"refused: worktree isolation was requested and "
                           f"could not be set up ({exc}). The sub-agent did "
                           "not run, so it wrote nothing into the "
                           "workspace's main checkout. A plain folder "
                           "becomes a local git project on the user's yes "
                           "(enter_worktree asks); or run it without "
                           "isolation."))
            isolation_warning = (
                f"worktree isolation requested but failed ({exc}); "
                "subagent ran in the parent workspace."
            )
            worktree_info = None

    sub_workspace = worktree_info.path if worktree_info else None
    # The preset's own structured-output contract is the default when the
    # caller passes none; an explicit caller schema still wins.
    if not (isinstance(output_schema, dict) and output_schema):
        preset_schema = getattr(preset, "output_schema", None)
        if isinstance(preset_schema, dict) and preset_schema:
            output_schema = preset_schema
    try:
        sub_perms = _derive_perms(
            parent_perms, preset.mode, workspace=sub_workspace,
            preset_tools=getattr(preset, "tools", ()) or (),
            preset_write_globs=getattr(preset, "write_globs", ()) or (),
            preset_name=preset.name)
    except SubagentPermissionsError as exc:
        if worktree_info is not None:
            try:
                from .worktree import exit_worktree as _exit_wt
                _exit_wt(worktree_info, keep_if_changed=True)
            except Exception:
                pass
        return SubagentResult(
            subagent_type=subagent_type, description=description,
            final_text="", error=f"refused: {exc}")

    # Run against an isolated SHALLOW COPY of the parent client: it shares the
    # same underlying OpenAI client (endpoint/key/model — thread-safe to share)
    # but carries its OWN _permissions. This makes concurrent fan-out subagents
    # safe: previously each run mutated the SHARED parent's _permissions (swap
    # + restore), a race that could run a subagent under a sibling's sandbox
    # (e.g. a read-only explorer transiently gaining a builder's write perms).
    # The parent client is never touched on this path.
    import copy as _copy
    saved_perms = None
    restore_parent = False
    # Bound before the try: the teardown below runs on every path, including
    # one where the client copy itself failed and this was never reached.
    _sa_attribution_handle = None
    try:
        sub_client = _copy.copy(parent_client)
        _isolate_sub_client(sub_client)
        sub_client.set_permissions(sub_perms)
        # The copy inherited the parent's Stop probe; a stop the user gives
        # this run alone (the × in the Background panel) is heard too.
        _parent_stop = getattr(parent_client, "should_stop", None)

        def _stop_probe(_ids=(sa_id, resume_from), _parent=_parent_stop):
            if cancel_requested(*_ids):
                return True
            try:
                return bool(_parent()) if callable(_parent) else False
            except Exception:
                return False

        sub_client.should_stop = _stop_probe
        # Carry the parent's attribution onto THIS client and set it as the
        # context the delegate's calls run in, changing only who is running.
        #
        # Two places, because a delegate is reached by two routes. The context
        # covers a foreground delegation, where the child's calls run in the
        # caller's context. The binding on the client covers a BACKGROUND one:
        # api_client spawns that on a new thread and calls this function from
        # INSIDE it, and a new thread starts with an empty context — so an
        # ambient-only attribution would record nothing for exactly the
        # delegations worth attributing. The shallow copy above is what carries
        # the binding across.
        #
        # The parent's ids are copied rather than re-declared: a child row that
        # lost its parent's molecule_id puts the delegate's spend outside the
        # answer to "what did this molecule cost?", which is the hole this
        # fills. Whoever wrapped the parent's turn supplies them; if nobody did,
        # every column stays null and the row says so.
        _sa_attribution_handle = None
        try:
            from . import attribution as _attribution
            _child = _attribution.child_of(
                _attribution.inherit(parent_client),
                role=f"subagent:{subagent_type}",
                subagent_name=subagent_type,
                parent_session=(getattr(parent_client, "metrics_session", "")
                                or ""))
            _sa_attribution_handle = _attribution.open_scope(
                sub_client, molecule_id=_child.molecule_id,
                workflow_id=_child.workflow_id, task_id=_child.task_id,
                role=_child.role, subagent_name=_child.subagent_name,
                parent_session=_child.parent_session)
        except Exception:
            _sa_attribution_handle = None
        # The same pair of ids, and the same idea: something the parent
        # can put down between the delegate's steps. The client drains
        # this at a round boundary and hands what it finds to the model as
        # fenced, non-user text.
        sub_client._subagent_notes = (
            lambda _ids=(sa_id, resume_from): take_notes(*_ids))
    except Exception:
        # Fallback to the legacy swap-on-parent if copying fails.
        sub_client = parent_client
        saved_perms = getattr(parent_client, "_permissions", None)
        restore_parent = True
        if hasattr(parent_client, "set_permissions"):
            try:
                parent_client.set_permissions(sub_perms)
            except Exception:
                pass

    # Cheap-tier routing: read-only presets run fine on the provider's cheap
    # model. Switch the ISOLATED copy only — the legacy fallback above shares
    # the parent client, so it must never have its model touched. Any failure
    # keeps the parent model (routing must never break a subagent run).
    sub_model = str(getattr(parent_client, "model", "") or "")
    model_tier = "parent"
    if not restore_parent:
        try:
            _routed, _routed_tier = _resolve_subagent_model(
                parent_client, subagent_type, model)
            if _routed_tier == "cheap" and _routed:
                try:
                    if hasattr(sub_client, "switch_model"):
                        sub_client.switch_model(_routed)
                    else:
                        sub_client.model = _routed
                except Exception:
                    pass
                # Record the routed model only if the client actually took it
                # (the OpenAI path reads self.model per request).
                if str(getattr(sub_client, "model", "") or "") == _routed:
                    sub_model = _routed
                    model_tier = "cheap"
        except Exception:
            pass

    system_prompt = (
        _principles_text()
        + preset.system_prompt
        + _CHANNEL_RULE
        + f"\n\nWorkspace: {sub_perms.workspace if sub_perms else '(none)'}"
        + f"\nTask label: {description}"
    )
    # Context inheritance: the session's goal, project rules, standing
    # memories and task memories, best-effort (a failure inside
    # _inherited_context degrades to "" — spawning must never depend on the
    # memory subsystem being healthy).
    #
    # The goal is read from the PARENT client, and the fallback to
    # ``parent_client`` is deliberate: the isolated copy is a ``copy.copy``
    # of it, so it carries the same ``_turn_rows`` -- but the legacy
    # fallback path above runs the child ON the parent client, and both must
    # see the same turn.
    if inherit_context:
        try:
            system_prompt += _inherited_context(
                getattr(sub_perms, "workspace", None), prompt,
                goal=_session_goal(parent_client),
                goal_is_parents_answer=_goal_is_the_parents_answer(parent_client))
        except Exception:
            pass
    if output_schema and isinstance(output_schema, dict):
        system_prompt += _schema_instruction(output_schema)
    # On resume, inject a faithful recap (earlier conversation + the tool
    # outputs the subagent actually saw) as one context block, then the
    # new request. The system prompt is rebuilt fresh so workspace paths
    # stay current.
    #
    # The prompt travels as the ``system=`` argument of stream_message below
    # and NOT inside this list. An OpenAI-compatible client puts ``system=``
    # at index 0 and then copies every entry here verbatim, so a system row in
    # both places ships two of them and the endpoint refuses the entire
    # request with 400 "System message must be at the beginning" -- which
    # killed every sub-agent run on KIT, blablador, openai and ollama, while
    # the Anthropic path (where ``system`` is its own parameter) and the CLI
    # backend stayed healthy. Pinned by
    # tests/test_a_subagent_child_request_carries_one_system_row.py.
    messages: list[dict] = []
    if prior:
        recap = _render_resume_recap(prior)
        if recap.strip():
            messages.append({"role": "user", "content": recap})
            messages.append({"role": "assistant", "content": (
                "Understood — I have my earlier findings and the tool "
                "outputs they produced. Continuing from there.")})
    messages.append({"role": "user", "content": prompt})

    final_text_parts: list[str] = []
    _final_from = 0      # where the text after the last tool call starts
    _segment_starts: list[int] = [0]   # where each text segment between tool calls starts
    tool_calls_seen: list[dict] = []
    in_tokens = out_tokens = 0
    t0 = time.monotonic()
    truncated = False
    error = ""
    # How the child's round loop ended, when it said so. The guards against
    # a model that repeats itself end a run by yielding a ``notice`` and a
    # ``message_delta`` carrying this reason -- and one of them also yields
    # answer-shaped text, so without reading it the harness's own "Stopped:
    # the same call ..." sentence arrived at the parent as the delegate's
    # report, with an empty error, indistinguishable from a finished run.
    # See ``_repeat_stop_error``.
    stop_reason = ""
    # Live-panel registry entry (removed in the finally below). Resumes
    # keep their original id so the session file accumulates.
    import uuid as _uuid
    # Honour a caller-supplied id (background runs reserve it up-front so the
    # parent can poll/retrieve the result); else resume keeps its id; else new.
    _sa_id = resume_from if prior else ((sa_id or "").strip() or _uuid.uuid4().hex[:8])
    # A delegate has to know its own id to answer the session running it.
    # Stamped on the permissions object because that is what every tool
    # receives, and it is the carrier task_session_id already travels on.
    # Placed HERE and not beside the note wiring above: _sa_id is computed
    # at this line, and a stamp written earlier would have raised
    # NameError into a bare except and left the field quietly unset.
    try:
        sub_perms.subagent_id = _sa_id
    except Exception:
        pass
    # The session the run belongs to: the one that reserved it (a
    # background run -- the thread reads the client's CURRENT permissions,
    # which a dashboard switched to another session would already have
    # re-pointed), else the parent's task_session_id, which a nested
    # delegate's permissions inherit from the top level via
    # dataclasses.replace in _derive_perms. A resume run without a session
    # keeps the owner its stored record had.
    try:
        _reserved = read_running(include_dead=True).get(_sa_id) or {}
    except Exception:
        _reserved = {}
    _sa_owner = (entry_session(_reserved)
                 or str(getattr(parent_perms, "task_session_id", "") or "").strip()
                 or entry_session(prior))
    # Only a reservation makes a run a background one. The Background panel
    # lists background work; a foreground run blocks the turn that is on
    # screen, and before it carried an owner the panel left it out.
    _sa_foreground = not bool(_reserved)
    _sa_scope = {
        **({"owner_session": _sa_owner} if _sa_owner else {}),
        **({"foreground": True} if _sa_foreground else {}),
    }
    _sa_started = time.time()
    _sa_actions: list[str] = []
    # Rich live transcript (text the subagent writes + tool calls with brief
    # in/out) so the dashboard can let you "go INTO" a running subagent and
    # watch its activity in the chat window.
    _sa_transcript: list = []
    _sa_text_buf: list[str] = []

    def _sa_push() -> None:
        _running_update(_sa_id, {
            "type": subagent_type,
            "description": (description or "")[:120],
            "started_at": _sa_started,
            "actions": _sa_actions[-12:],
            "last_action": _sa_actions[-1] if _sa_actions else "",
            "transcript": _sa_transcript[-40:],
            **_sa_scope,
        })

    def _sa_flush_text() -> None:
        if _sa_text_buf:
            _t = "".join(_sa_text_buf).strip()
            _sa_text_buf.clear()
            if _t:
                _sa_transcript.append({"k": "text", "v": _t[:1500]})

    _running_update(_sa_id, {
        "type": subagent_type,
        "description": (description or "")[:120],
        "started_at": _sa_started,
        "actions": [],
        "last_action": "",
        "transcript": [],
        **_sa_scope,
    })

    try:
        # The effort the user asked for is about the WORK, and delegating a
        # piece of it is not a decision to think less about that piece. The
        # budget is a per-CALL argument the delegate cannot see, so without
        # this it took the parameter default — zero, which the request
        # shaper reads as the lowest reasoning effort. It reaches the wire
        # only on the model families that accept `reasoning_effort`;
        # elsewhere it is inert, which is why it was invisible.
        #
        # Passed only to a client whose signature has it. The same rule the
        # engine already follows for `no_tools`, and for the same reason: a
        # new keyword handed to a caller built against the older signature
        # raises, and here the raise was swallowed into an empty report —
        # five orchestration tests went from a finding to "".
        _sub_kwargs = {}
        _budget = int(getattr(parent_client, "_turn_thinking_budget", 0) or 0)
        if _budget > 0:
            try:
                import inspect as _inspect
                if "thinking_budget" in _inspect.signature(
                        sub_client.stream_message).parameters:
                    _sub_kwargs["thinking_budget"] = _budget
            except (TypeError, ValueError):
                pass

        for event in sub_client.stream_message(
            messages=messages,
            system=system_prompt,
            max_tokens=max_output_tokens,
            **_sub_kwargs,
        ):
            if time.monotonic() - t0 > max_wall_s:
                truncated = True
                error = f"wall-clock budget exhausted ({max_wall_s:.0f}s)"
                break
            if len(tool_calls_seen) > max_tool_calls:
                truncated = True
                error = f"tool-call budget exhausted ({max_tool_calls})"
                break
            if event.type == "text_delta" and event.text:
                final_text_parts.append(event.text)
                _sa_text_buf.append(event.text)
            elif event.type == "tool_use":
                _final_from = len(final_text_parts)
                _segment_starts.append(len(final_text_parts))
                tool_calls_seen.append({
                    "name": event.tool_name,
                    "input": event.tool_input,
                })
                # Live drill-down: record this step so the dashboard can show
                # what THIS subagent is doing right now (read/write/bash …).
                _sa_flush_text()
                _sa_actions.append(
                    _format_action(event.tool_name, event.tool_input))
                _sa_transcript.append({
                    "k": "tool", "name": event.tool_name or "?",
                    "in": _format_action(event.tool_name, event.tool_input)})
                _sa_push()
            elif event.type == "tool_result":
                # Attach the output to the most recent tool call still
                # missing one (preserves what the subagent actually saw).
                _attached = False
                for tc in reversed(tool_calls_seen):
                    if "output" not in tc:
                        tc["output"] = event.tool_output
                        _attached = True
                        break
                if not _attached:
                    tool_calls_seen.append({
                        "name": event.tool_name or "?",
                        "input": "",
                        "output": event.tool_output,
                    })
                for _e in reversed(_sa_transcript):
                    if _e.get("k") == "tool" and "out" not in _e:
                        _e["out"] = str(event.tool_output or "")[:400]
                        break
                _sa_push()
            elif event.type == "message_delta":
                in_tokens = max(in_tokens, event.input_tokens)
                out_tokens = max(out_tokens, event.output_tokens)
                # The last event wins: a round loop ends once, and only the
                # stop that ended it is worth carrying.
                stop_reason = str(getattr(event, "stop_reason", "") or "")
    except Exception as exc:
        error = f"sub-agent stream raised: {exc}"
    finally:
        _running_update(_sa_id, None)
        _CANCELLED.discard(_sa_id)
        # Put the attribution back the way it was. A foreground delegation runs
        # in the CALLER's context, so a scope left open here would leave the
        # parent's own next calls — and any sibling delegate — labelled as this
        # delegate's work. The client binding is restored too, which matters on
        # the legacy path where sub_client IS parent_client.
        try:
            if _sa_attribution_handle is not None:
                _attribution.close_scope(_sa_attribution_handle)
        except Exception:
            pass
        # Restore parent permissions ONLY if we fell back to running on the
        # shared parent client (the normal isolated-copy path never touched it).
        if restore_parent and hasattr(parent_client, "set_permissions"):
            try:
                parent_client.set_permissions(saved_perms)
            except Exception:
                pass

    # If an isolated worktree was created, tear it down — keep the dir
    # when there are local changes so the user can review/merge.
    worktree_summary: dict = {}
    _held_jobs = (_jobs_holding_worktree(worktree_info.path)
                  if worktree_info is not None else [])
    if worktree_info is not None and _held_jobs:
        # The tree is still in use. Removing it would take the live
        # processes' working directory and their job registry with it —
        # see _kept_for_running_jobs.
        worktree_summary = _kept_for_running_jobs(worktree_info, _held_jobs)
    elif worktree_info is not None:
        try:
            from .worktree import exit_worktree as _exit_wt
            info = _exit_wt(worktree_info, keep_if_changed=True)
            worktree_summary = {
                "branch": info.branch,
                "had_changes": bool(info.had_changes),
                "final_path": str(info.final_path) if info.final_path else "",
                "cleaned_up": bool(info.cleaned_up),
            }
            # Surface WHAT the isolated subagent changed so the parent can
            # review parallel-writer work without hunting through the worktree.
            if info.had_changes:
                try:
                    from .worktree import diff_summary as _diff_sum
                    _ds = _diff_sum(info)
                    if _ds:
                        worktree_summary["diff_summary"] = _ds
                except Exception:
                    pass
        except Exception as exc:
            worktree_summary = {"error": f"worktree teardown failed: {exc}"}

    if isolation_warning and not error:
        # Surface as a soft warning when nothing else went wrong.
        worktree_summary["warning"] = isolation_warning

    # The report is what the delegate said after its last tool call. Its
    # text between calls -- "Now let me find ..." -- is narration, and handed
    # back whole it pushed the answer past every cap on the way to the
    # parent (report 20260915-110358). A run that ended on a tool call has
    # no last word; then everything it said is all there is.
    final_text = _delegate_report(final_text_parts, _segment_starts)
    # A repeat stop is an unfinished run, and it says so in ``error`` --
    # before the no-text fallback, whose "returned no text" described the
    # symptom of two of these guards and never named the cause. The
    # delegate's text stays where it is: the guard's sentence names the one
    # different step that would get past the loop, which is the most useful
    # thing the parent can be handed.
    _repeat_err = _repeat_stop_error(stop_reason)
    if _repeat_err and not error:
        error = _repeat_err
    if not final_text and not error:
        error = "sub-agent returned no text"

    # Schema-validated return: parse + validate the final message, with
    # exactly ONE correction round (a second text-only turn carrying the
    # validation errors) before giving up. A failed/truncated run skips
    # validation — there is nothing trustworthy to validate.
    structured_output: Optional[dict] = None
    schema_error = ""
    if (output_schema and isinstance(output_schema, dict)
            and final_text and not error and not truncated):
        obj = extract_json_object(final_text)
        errs = (validate_json_schema(obj, output_schema)
                if obj is not None
                else ["no JSON object found in the final message"])
        if not errs:
            structured_output = obj
        else:
            correction = (
                "Your final message did not satisfy the required output "
                "schema: " + "; ".join(errs)[:600]
                + "\nReply again with ONLY one JSON object matching the "
                "schema from your instructions — no prose, no explanation."
            )
            messages.append({"role": "assistant", "content": final_text})
            messages.append({"role": "user", "content": correction})
            fixed, c_in, c_out, c_err = _stream_text_only(
                sub_client, messages, system_prompt,
                max_output_tokens, deadline=t0 + max_wall_s)
            in_tokens += c_in
            out_tokens += c_out
            if fixed:
                final_text = fixed  # the corrected message IS the report
                obj2 = extract_json_object(fixed)
                errs2 = (validate_json_schema(obj2, output_schema)
                         if obj2 is not None
                         else ["no JSON object found in the corrected "
                               "message"])
                if not errs2:
                    structured_output = obj2
                else:
                    schema_error = "; ".join(errs2)
            else:
                schema_error = "; ".join(errs)
                if c_err:
                    schema_error += f" (correction round failed: {c_err})"

    elapsed_s = time.monotonic() - t0
    # Persist the conversation so the parent can resume this subagent
    # later via ``resume_id`` (resume-by-id). Store the
    # LOGICAL conversation (clean user/assistant turns) + the tool
    # interactions WITH outputs, accumulating across resumes — decoupled
    # from the recap-laden ``messages`` actually sent to the model.
    prior_messages = [
        {"role": m.get("role", ""), "content": m.get("content", "")}
        for m in (prior.get("messages") or [])
        if m.get("role") in ("user", "assistant")
    ]
    this_round = [{"role": "user", "content": prompt}]
    if final_text:
        this_round.append({"role": "assistant", "content": final_text})
    # The run is over: a note still queued is one nobody will read, and
    # leaving it would deliver it to a LATER delegate that happened to be
    # given the same id on a resume.
    drop_notes(_sa_id, sa_id, resume_from)
    all_interactions = (prior.get("interactions") or []) + tool_calls_seen
    _save_subagent_session(
        _sa_id,
        subagent_type=subagent_type,
        description=description,
        messages=prior_messages + this_round,
        interactions=all_interactions,
        error=error,
        worktree=worktree_summary,
        owner_session=_sa_owner,
    )
    # Persist a telemetry record so the dashboard /agents stats command
    # and the subagent-pane can show real costs/durations across runs.
    _write_telemetry({
        "ts": time.time(),
        "subagent_type": subagent_type,
        "description": description,
        "isolation": isolation,
        "model": sub_model,
        "model_tier": model_tier,
        "elapsed_s": round(elapsed_s, 3),
        "input_tokens": in_tokens,
        "output_tokens": out_tokens,
        "tool_calls_count": len(tool_calls_seen),
        "truncated": truncated,
        "error": error,
    })
    return SubagentResult(
        subagent_type=subagent_type,
        description=description,
        final_text=final_text,
        tool_calls=tool_calls_seen,
        elapsed_s=elapsed_s,
        input_tokens=in_tokens,
        output_tokens=out_tokens,
        truncated=truncated,
        error=error,
        worktree=worktree_summary,
        sa_id=_sa_id,
        model=sub_model,
        model_tier=model_tier,
        workspace=str(getattr(sub_perms, "workspace", "") or ""),
        structured_output=structured_output,
        schema_error=schema_error,
        stop_reason=stop_reason,
    )


def _jobs_holding_worktree(path) -> list[dict]:
    """Background jobs still running inside a sub-agent's isolated tree.

    One implementation, in :mod:`delfin.agent.worktree`, so the sub-agent
    teardown, the ``exit_worktree`` tool and the post-merge cleanup cannot
    drift apart on which of them checks. Best-effort: a registry that
    cannot be read reports nothing, which keeps the teardown behaving
    exactly as it did before this check."""
    try:
        from .worktree import jobs_holding_worktree
        return jobs_holding_worktree(path) or []
    except Exception:
        return []


def _kept_for_running_jobs(info, jobs: list[dict]) -> dict:
    """Refuse the teardown and say why, with the job ids to act on.

    ``bash_background`` registers a job under the workspace it was started
    in, and for an isolated sub-agent that workspace IS the worktree. The
    tree was then removed with ``--force`` while the child process — in
    its own session, so it survives — kept running to its 24-hour cap:
    its working directory deleted underneath it, its completion event
    destroyed with the registry file, and ``bash_status`` answering
    ``unknown job_id``, which reads as a typo rather than as a live
    process nobody is counting.

    Refusing to remove a tree that is still in use is the honest half of
    that trade. Re-registering the record against the parent workspace
    would rescue the bookkeeping and still leave a running process whose
    cwd had been deleted — a record about a job whose tree no longer
    exists, filed under a workspace that never ran it. Keeping the tree
    costs a directory that the report names; the parent can end the jobs
    with ``bash_kill`` or let them finish.
    """
    ids = [str(j.get("job_id") or "?") for j in jobs][:8]
    return {
        "branch": getattr(info, "branch", ""),
        "had_changes": True,
        "final_path": str(getattr(info, "path", "")),
        "cleaned_up": False,
        "running_jobs": ids,
        "warning": (
            f"the isolated worktree was NOT removed: {len(jobs)} background "
            f"job(s) started by this sub-agent are still running in it "
            f"({', '.join(ids)}). Removing it would delete their working "
            f"directory and their completion records while the processes "
            f"keep running. End them with bash_kill(job_id) or wait for "
            f"them; the tree stays at {getattr(info, 'path', '')}."
        ),
    }


def auto_isolation_for(
    subagent_type: str, requested: str, *, background: bool,
) -> str:
    """The isolation a subagent should get when the call did not pin one.

    Auto-isolation for writers lived only in the parallel fan-out, which
    triggers at two or more subagent calls in one turn. A background writer
    is a single call and got none -- and it is the case that needs it most:
    fan-out siblings at least finish before the turn ends, while a
    background writer edits the tree while the parent is editing it, with
    no lock and no shared stale-write baseline between them.

    A single FOREGROUND writer is left alone on purpose: it has the tree to
    itself, so a worktree would only add a merge step nobody asked for.
    """
    requested = (requested or "").strip()
    if requested:
        return requested
    if background and is_writer_preset(subagent_type):
        return "worktree"
    return ""


# Stated, not implied: the caller asked for isolation and is not getting it.
_ISOLATION_VOIDED_BY_LOCK = (
    "worktree isolation was not applied: this session is confined to one "
    "folder, and moving the sub-agent into a worktree would move that "
    "boundary. The sub-agent ran in the parent workspace and is NOT "
    "isolated from it."
)


def _worktree_would_be_voided(parent_perms) -> bool:
    """Whether ``_derive_perms`` will drop a workspace override anyway.

    Checked BEFORE the worktree is created. It used to be created, left
    unused because the lock dropped the override, and torn down again --
    while the result still reported ``isolation: "worktree"``."""
    return bool(getattr(parent_perms, "scope_locked", False))


def is_writer_preset(subagent_type: str) -> bool:
    """True if a subagent type can WRITE (mutate the workspace): its preset
    is not the read-only 'plan' profile and its tool list is not one of
    non-editing tools only. Used to auto-isolate parallel and background
    writers into separate worktrees so they can't clobber each other.

    A preset that edits no file (verifier) is not a writer. Its shell
    writes are asked, or refused with nobody to ask
    (``shell_writes_need_a_person``), so it has nothing to clobber; and a
    worktree of HEAD would hide the uncommitted change it was sent to
    check. Model routing does not read this predicate
    (``_runs_beyond_plan``), so such a preset stays on the parent model."""
    p = SUBAGENT_PRESETS.get((subagent_type or "").strip())
    return (_runs_beyond_plan(subagent_type)
            and not preset_tools_edit_no_file(getattr(p, "tools", ())))


def _runs_beyond_plan(subagent_type: str) -> bool:
    """True if a subagent type's preset exists and is not mode 'plan'."""
    p = SUBAGENT_PRESETS.get((subagent_type or "").strip())
    return bool(p) and (p.mode or "").strip().lower() != "plan"


# ---------------------------------------------------------------------------
# Declarative orchestration — a deterministic multi-stage executor.
#
# The DRIVER is pure library code: the model only fills in the spec (via the
# 'orchestrate' tool) and does the work inside the spawned children. Stage
# order, barriers, template substitution, verification votes and majority
# arithmetic are all deterministic Python — no model in the driver seat.
# ---------------------------------------------------------------------------

_ORCH_MAX_STAGES = 3
_ORCH_MAX_CALLS_PER_STAGE = 6
_ORCH_MAX_VOTES = 3
# Mirrors the api_client fan-out ThreadPool cap (4 workers).
_ORCH_MAX_WORKERS = 4

# The skeptic ballot every verify vote must return (schema mechanics from
# run_subagent's output_schema path).
_ORCH_VERIFY_SCHEMA: dict = {
    "type": "object",
    "properties": {
        "refuted": {"type": "boolean"},
        "note": {"type": "string"},
    },
    "required": ["refuted"],
}


def _substitute_stage_refs(prompt: str, stage_results: dict,
                           stage_messages: dict | None = None) -> str:
    """Replace ``{{stage:NAME}}`` and ``{{messages:NAME}}`` placeholders.

    ``{{stage:NAME}}`` becomes the JSON-compact list of that stage's
    result payloads; ``{{messages:NAME}}`` becomes the list of what that
    stage's delegates said while they worked. Placeholders naming an
    unknown (or not-yet-run) stage are left untouched — a stage sees only
    PRIOR stages, which is the barrier the spec declares.

    Two tokens rather than one merged list: a result is what a delegate
    was asked for and a message is what it raised on its own, and a stage
    that wants the second usually wants to treat it differently. Merging
    them would also change what the verification votes run over.

    This is the whole of the information flow between delegates, and it is
    deliberately one-way and declared. A channel BETWEEN siblings in the
    same stage was the alternative and is not built: a stage fans out
    because its calls are independent, so a side channel would let them
    create an ordering dependency the spec does not state -- and the
    observed failure mode of peers coordinating without a mandate is on
    record in this repository's own field reports (three sessions assigned
    each other roles and froze interfaces nobody had asked for). Where one
    delegate's finding must reach another, that is a stage boundary, and
    the session decides what crosses it.
    """
    out = str(prompt or "")
    for token_prefix, source in (("{{stage:", stage_results),
                                 ("{{messages:", stage_messages or {})):
        if token_prefix not in out:
            continue
        for name, payloads in (source or {}).items():
            token = token_prefix + name + "}}"
            if token in out:
                try:
                    rendered = json.dumps(payloads, separators=(",", ":"),
                                          ensure_ascii=False)
                except (TypeError, ValueError):
                    rendered = "[]"
                out = out.replace(token, rendered)
    return out


def _validate_orchestration_spec(spec, parent_perms) -> tuple[list, dict, str]:
    """Check spec shape + hard limits. Returns ``(stages, verify, error)``."""
    if not isinstance(spec, dict):
        return [], {}, "spec must be a JSON object with a 'stages' list"
    # No nested orchestration: children of an orchestration run at subagent
    # depth 1 (same cap as any spawned subagent) and an orchestration driven
    # FROM inside a subagent would multiply fan-out beyond the depth cap.
    if int(getattr(parent_perms, "subagent_depth", 0) or 0) >= 1:
        return [], {}, (
            "orchestration cannot be nested: it may only be driven by the "
            "top-level agent (orchestration children already run at "
            "subagent depth 1)")
    stages = spec.get("stages")
    if not isinstance(stages, list) or not stages:
        return [], {}, "spec.stages must be a non-empty list"
    if len(stages) > _ORCH_MAX_STAGES:
        return [], {}, (
            f"too many stages: {len(stages)} > max {_ORCH_MAX_STAGES}")
    seen_names: set[str] = set()
    for idx, stage in enumerate(stages):
        if not isinstance(stage, dict):
            return [], {}, f"stage #{idx + 1} must be an object"
        name = str(stage.get("name") or "").strip()
        if not name:
            return [], {}, f"stage #{idx + 1} needs a non-empty 'name'"
        if name in seen_names:
            return [], {}, (
                f"duplicate stage name {name!r} — template references "
                "would be ambiguous")
        seen_names.add(name)
        calls = stage.get("parallel")
        if not isinstance(calls, list) or not calls:
            return [], {}, (
                f"stage {name!r} needs a non-empty 'parallel' list")
        if len(calls) > _ORCH_MAX_CALLS_PER_STAGE:
            return [], {}, (
                f"stage {name!r} has {len(calls)} calls > max "
                f"{_ORCH_MAX_CALLS_PER_STAGE} per stage")
        for cidx, call in enumerate(calls):
            if not isinstance(call, dict):
                return [], {}, (
                    f"stage {name!r} call #{cidx + 1} must be an object")
            for req_key in ("subagent_type", "description", "prompt"):
                if not str(call.get(req_key) or "").strip():
                    return [], {}, (
                        f"stage {name!r} call #{cidx + 1} is missing "
                        f"{req_key!r}")
    verify = spec.get("verify") or {}
    if verify:
        if not isinstance(verify, dict):
            return [], {}, "spec.verify must be an object"
        if not str(verify.get("prompt_template") or "").strip():
            return [], {}, "spec.verify needs a 'prompt_template'"
    return stages, verify, ""


def _run_stage_calls(jobs: list[dict], parent_client, parent_perms) -> list[dict]:
    """Run one batch of subagent-call dicts, fanned out on a thread pool.

    ``jobs`` carry FINAL kwargs (prompts already substituted). Results come
    back in submission order — deterministic regardless of completion
    order. A single job runs inline (no pool). run_subagent never raises,
    but a raise anywhere still degrades to an error payload.
    """
    def _one(job: dict) -> dict:
        try:
            return run_subagent(
                subagent_type=str(job.get("subagent_type") or ""),
                description=str(job.get("description") or ""),
                prompt=str(job.get("prompt") or ""),
                parent_client=parent_client,
                parent_perms=parent_perms,
                isolation=str(job.get("isolation") or ""),
                output_schema=(job.get("output_schema")
                               if isinstance(job.get("output_schema"), dict)
                               else None),
            ).to_payload()
        except Exception as exc:
            return {
                "subagent_type": str(job.get("subagent_type") or ""),
                "description": str(job.get("description") or ""),
                "result": "",
                "error": f"orchestration call raised: {exc}",
            }

    return _collect_stage(jobs, _one)


def _collect_stage(jobs: list[dict], run_one) -> list[dict]:
    """Run one stage's delegates concurrently under ONE deadline.

    Named rather than inlined in the closure above so the policy has one
    home and a test can reach it: what matters here is a property of the
    stage, not of whichever caller happens to build the jobs.
    """
    if len(jobs) == 1:
        return [run_one(jobs[0])]
    import concurrent.futures as _cf
    # ONE deadline for the whole stage, in completion order.
    #
    # The tool-call fan-out learned this already: waiting on the futures in
    # submission order bought nothing (the pool runs them concurrently) and
    # a stage barrier with no deadline at all is worse -- one stalled
    # delegate holds every sibling's finished work, and the stage, and the
    # turn, for as long as it stalls. The child's own wall-clock guard
    # fires per streamed event, so a fully SILENT stream never trips it.
    #
    # A straggler is reported as one rather than dropped: its slot in the
    # returned list keeps the job it belonged to, so a caller can still
    # tell which of six calls did not come back.
    deadline = _orchestration_stage_timeout()
    results: list[dict] = [None] * len(jobs)          # type: ignore[list-item]
    # NOT a `with` block. Leaving one calls shutdown(wait=True), which
    # waits for every worker -- so the deadline would collect the results
    # early and the stage would sit there anyway until the straggler
    # returned. Measured at 30s against a 0.6s deadline before this was
    # written the other way; the timing assertion in the test is the only
    # thing that catches it, because every value in the result is already
    # correct by then.
    pool = _cf.ThreadPoolExecutor(
        max_workers=min(len(jobs), _ORCH_MAX_WORKERS),
        thread_name_prefix="orchestration",
    )
    try:
        futures = {pool.submit(run_one, job): index
                   for index, job in enumerate(jobs)}
        try:
            for fut in _cf.as_completed(list(futures), timeout=deadline):
                index = futures[fut]
                try:
                    results[index] = fut.result()
                except Exception as exc:
                    results[index] = {
                        "subagent_type": str(
                            (jobs[index] or {}).get("subagent_type") or ""),
                        "description": str(
                            (jobs[index] or {}).get("description") or ""),
                        "result": "",
                        "error": f"subagent failed: "
                                 f"{str(exc) or type(exc).__name__}",
                    }
        except Exception:
            pass          # the deadline; whatever landed is kept
    finally:
        # Queued work that never started is dropped; a delegate already
        # running keeps running and is reported below as unfinished --
        # the same contract the tool-call fan-out states for its own
        # stragglers.
        try:
            pool.shutdown(wait=False, cancel_futures=True)
        except TypeError:                      # pre-3.9 signature
            pool.shutdown(wait=False)
    for index, entry in enumerate(results):
        if entry is not None:
            continue
        job = jobs[index] or {}
        results[index] = {
            "subagent_type": str(job.get("subagent_type") or ""),
            "description": str(job.get("description") or ""),
            "result": "",
            "error": (f"did not finish within the stage deadline of "
                      f"{deadline:.0f}s and was left running; nothing it "
                      f"produced is in this result."),
        }
    return results



# How long a whole orchestration stage may wait for its delegates. Same
# shape as the tool-call fan-out's bound: a bit past the child's own
# wall-clock budget, because that guard fires per streamed event and a
# fully silent stream never trips it.
def _orchestration_stage_timeout() -> float:
    try:
        wall = float(_subagent_limits().get("max_wall_s", 300) or 300)
    except Exception:
        wall = 300.0
    return wall + 120.0


def _call_gets_worktree(call: dict, n_calls: int,
                        auto_worktrees: bool = True) -> bool:
    """Whether one orchestration call runs in its own worktree: pinned by
    the call, or a writer in a stage of two or more calls."""
    pinned = str((call or {}).get("isolation") or "").strip().lower()
    if pinned:
        return pinned == "worktree"
    try:
        return bool(auto_worktrees and n_calls >= 2
                    and is_writer_preset(str(call.get("subagent_type") or "")))
    except Exception:
        return False


def orchestration_worktrees(spec) -> tuple[bool, bool]:
    """(any call gets a worktree, any call PINS one) for *spec*; (False,
    False) for a spec that is not a valid shape. Read before the run, so
    a plain workspace folder can be offered as a local project first."""
    any_wt = pinned = False
    stages = (spec or {}).get("stages") if isinstance(spec, dict) else None
    for stage in stages if isinstance(stages, list) else ():
        calls = (stage or {}).get("parallel") if isinstance(stage, dict) else None
        calls = calls if isinstance(calls, list) else []
        for call in calls:
            if not isinstance(call, dict):
                continue
            if _call_gets_worktree(call, len(calls)):
                any_wt = True
                if str(call.get("isolation") or "").strip().lower() == \
                        "worktree":
                    pinned = True
    return any_wt, pinned


def run_orchestration(spec: dict, parent_client, parent_perms, *,
                      auto_worktrees: bool = True) -> dict:
    """Execute a declarative multi-stage subagent plan. Never raises.

    ``spec`` shape::

        {"stages": [{"name": str,
                     "parallel": [{"subagent_type": str, "prompt": str,
                                   "description": str, "output_schema"?: {},
                                   "isolation"?: "worktree"}, ...]},
                    ...],
         "verify": {"prompt_template": str,   # optional
                    "votes": int,             # clamped to 1..3
                    "subagent_type"?: str}}   # default "explore"

    Semantics:
      - stages run strictly in order with a barrier between them;
      - within a stage, calls fan out on a thread pool (cap 4 workers,
        matching the api_client fan-out); writers in a multi-call stage
        auto-isolate into worktrees unless the call pins isolation;
      - ``{{stage:NAME}}`` in a later stage's prompt is replaced with the
        JSON-compact results list of that finished stage, and
        ``{{messages:NAME}}`` with what that stage's delegates raised
        while they worked (subagent_message). That one-way, declared pass
        is the whole of the information flow between delegates: within a
        stage they are independent by construction, so a side channel
        would let them create an ordering dependency the spec does not
        state;
      - the optional verify step runs ``votes`` parallel skeptic subagents
        per FINAL-stage result (prompt_template with ``{{result}}``
        substituted), each returning ``{refuted, note}`` via the
        output-schema mechanism; a strict majority of the valid ballots
        marking ``refuted=true`` moves the result to ``rejected``.

    ``auto_worktrees=False`` turns the writer auto-isolation off (a plain
    folder whose owner declined a local project); a pinned isolation still
    holds. ``spec["merge"]`` is read by the tool executor, not here: it
    merges the kept worktrees after the run (``_execute_orchestrate``).

    Hard limits: max 3 stages, max 6 calls per stage, max 3 votes;
    children run at subagent depth 1 (so they cannot fan out further) and
    orchestration itself refuses to run from inside a subagent.

    Returns ``{"stages": {name: [payloads]}, "verified": [...],
    "rejected": [...]}`` — or ``{"error": ...}`` on a spec violation.
    Writes ONE summary telemetry record for the whole run.
    """
    t0 = time.monotonic()
    stages, verify, spec_err = _validate_orchestration_spec(spec, parent_perms)
    if spec_err:
        return {"error": spec_err}

    stage_results: dict[str, list[dict]] = {}
    #: What each stage's delegates said while working, by stage name. A
    #: later stage reads it with {{messages:NAME}}, and it is returned so
    #: the session sees it even when no later stage asked.
    stage_messages: dict[str, list[dict]] = {}
    stage_names: list[str] = []
    for stage in stages:
        name = str(stage.get("name")).strip()
        calls = stage.get("parallel")
        jobs: list[dict] = []
        for call in calls:
            job = {
                "subagent_type": str(call.get("subagent_type") or "").strip(),
                "description": str(call.get("description") or "").strip(),
                # Substitute against COMPLETED stages only (barrier: this
                # stage's own name is not in stage_results yet).
                "prompt": _substitute_stage_refs(
                    str(call.get("prompt") or ""), stage_results,
                    stage_messages),
                "isolation": str(call.get("isolation") or "").strip(),
                "output_schema": call.get("output_schema"),
            }
            # Same auto-isolation rule as the api_client fan-out: parallel
            # WRITERS each get their own worktree so concurrent edits can't
            # clobber one another; read-only presets need none.
            # auto_worktrees=False: the workspace is a plain folder and the
            # user declined making it a local project -- the writers run
            # unisolated, as they did before that question existed.
            if not job["isolation"] and _call_gets_worktree(
                    call, len(calls), auto_worktrees):
                job["isolation"] = "worktree"
            jobs.append(job)
        stage_results[name] = _run_stage_calls(jobs, parent_client,
                                               parent_perms)
        # What this stage's delegates said WHILE they worked, drained at
        # the stage barrier and attributed to the stage.
        #
        # It has to happen here. During an orchestration the session is
        # inside one tool call, so there is no round boundary of its own
        # to drain at -- without this the messages would sit until the
        # orchestration returned and then arrive in main's next round with
        # no stage to belong to.
        #
        # Kept OUT of stage_results on purpose: that list is what the
        # verification votes run over and what a caller indexes per call,
        # and a message is neither a result nor a call.
        try:
            stage_messages[name] = [
                {"from": sa_id, "text": text}
                for sa_id, text in (take_replies() or ())]
        except Exception:
            stage_messages[name] = []
        stage_names.append(name)

    # ---- optional verification votes over the FINAL stage ---------------
    final_payloads = stage_results[stage_names[-1]]
    verified: list[dict] = []
    rejected: list[dict] = []
    vote_payloads_all: list[dict] = []
    if verify:
        try:
            votes = int(verify.get("votes") or 1)
        except (TypeError, ValueError):
            votes = 1
        votes = max(1, min(_ORCH_MAX_VOTES, votes))
        template = str(verify.get("prompt_template") or "")
        skeptic_type = (str(verify.get("subagent_type") or "").strip()
                        or "explore")
        vote_jobs: list[dict] = []
        for ridx, payload in enumerate(final_payloads):
            result_repr = json.dumps(
                {"description": payload.get("description", ""),
                 "result": payload.get("result", ""),
                 "structured_output": payload.get("structured_output")},
                separators=(",", ":"), ensure_ascii=False)
            for v in range(votes):
                vote_jobs.append({
                    "subagent_type": skeptic_type,
                    "description": f"verify result #{ridx + 1} "
                                   f"(vote {v + 1}/{votes})",
                    "prompt": template.replace("{{result}}", result_repr),
                    "isolation": "",
                    "output_schema": _ORCH_VERIFY_SCHEMA,
                    "_ridx": ridx,
                })
        ballots = _run_stage_calls(vote_jobs, parent_client, parent_perms)
        vote_payloads_all = ballots
        for ridx, payload in enumerate(final_payloads):
            mine = [b for j, b in zip(vote_jobs, ballots)
                    if j.get("_ridx") == ridx]
            valid = [b["structured_output"] for b in mine
                     if isinstance(b.get("structured_output"), dict)]
            refuted_n = sum(1 for s in valid if s.get("refuted") is True)
            notes = [str(s.get("note") or "") for s in valid
                     if s.get("note")]
            payload["verify"] = {
                "votes": votes,
                "valid_votes": len(valid),
                "refuted": refuted_n,
                "notes": notes[:_ORCH_MAX_VOTES],
            }
            # Strict majority of VALID ballots. No valid ballots → the
            # result stands (a broken skeptic must not veto real work),
            # but valid_votes=0 in the payload flags it for the caller.
            if valid and refuted_n * 2 > len(valid):
                rejected.append(payload)
            else:
                verified.append(payload)
    else:
        verified = list(final_payloads)

    # ---- one summary telemetry record for the whole orchestration --------
    all_payloads = [p for plist in stage_results.values() for p in plist]
    all_payloads += vote_payloads_all
    first_error = next((p.get("error") for p in all_payloads
                        if p.get("error")), "")
    _write_telemetry({
        "ts": time.time(),
        "subagent_type": "orchestration",
        "description": (f"{len(stage_names)} stage(s), "
                        f"{sum(len(stage_results[n]) for n in stage_names)} "
                        f"call(s), {len(vote_payloads_all)} vote(s)"),
        "isolation": "",
        "model": str(getattr(parent_client, "model", "") or ""),
        "model_tier": "parent",
        "elapsed_s": round(time.monotonic() - t0, 3),
        "input_tokens": sum(int(p.get("input_tokens") or 0)
                            for p in all_payloads),
        "output_tokens": sum(int(p.get("output_tokens") or 0)
                             for p in all_payloads),
        "tool_calls_count": sum(len(p.get("tool_calls") or [])
                                for p in all_payloads),
        "truncated": any(p.get("truncated") for p in all_payloads),
        "error": str(first_error or ""),
        "stages": stage_names,
        "verified": len(verified),
        "rejected": len(rejected),
    })
    return {
        "stages": stage_results,
        # Returned even when no later stage asked for them: a delegate
        # that raised something is reporting to the session, and a message
        # that only a template could have surfaced would be lost whenever
        # the spec had one stage.
        "messages": stage_messages,
        "verified": verified,
        "rejected": rejected,
    }


def get_subagent_result(sa_id: str) -> dict:
    """Fetch a background subagent's status/result by id.

    Returns ``{status: "running"|"finished"|"unknown", ...}``. For a finished
    run, ``final_text`` is the subagent's last report. Lets the parent agent
    (or the dashboard) collect a backgrounded subagent's output without
    resuming it.
    """
    sa_id = (sa_id or "").strip()
    if not sa_id:
        return {"error": "sa_id is required"}
    running = read_running()
    if sa_id in running:
        ent = running[sa_id] or {}
        return {"sa_id": sa_id, "status": "running",
                "subagent_type": ent.get("type", ""),
                "description": ent.get("description", ""),
                "started_at": ent.get("started_at", 0)}
    sess = load_subagent_session(sa_id)
    if not sess:
        # Distinguish "never existed" from "was running when its process
        # died". The caller is usually a parent waiting for a report: told
        # "running" it waits forever, told "unknown" it assumes it made the
        # id up. Only "died" lets it start the work again.
        dead = read_running(include_dead=True).get(sa_id)
        if dead:
            why = str(dead.get("error") or "").strip()
            # Collecting IS the delivery: whoever asked has now been told,
            # so the push channel must not announce it a second time.
            _claim_pending_report(sa_id)
            return {"sa_id": sa_id, "status": "died",
                    "subagent_type": dead.get("type", ""),
                    "description": dead.get("description", ""),
                    "started_at": dead.get("started_at", 0),
                    "error": ((why + " — the work has to be started again")
                              if why else
                              ("the process running this subagent is no "
                               "longer running, and it wrote no report — "
                               "the work has to be started again"))}
        return {"sa_id": sa_id, "status": "unknown",
                "error": "no running or finished subagent with this id"}
    # The untrimmed report when it was stored; the conversation is the
    # fallback for sessions written before the field existed.
    final = str(sess.get("final_report") or "")
    if not final:
        for m in reversed(sess.get("messages") or []):
            if m.get("role") == "assistant" and m.get("content"):
                final = m.get("content", "")
                break
    out = {"sa_id": sa_id, "status": "finished",
           "subagent_type": sess.get("subagent_type", ""),
           "description": sess.get("description", ""),
           "final_text": final,
           "error": sess.get("error", "")}
    # What the framework recorded about the run's isolated tree — kept
    # trees, and the reason one was kept, above all.
    wt = sess.get("worktree")
    if isinstance(wt, dict) and wt:
        out["worktree"] = wt
    _claim_pending_report(sa_id)
    # A collected background report gets the same cross-check as a foreground
    # one — the stored session keeps the tool calls WITH their outputs.
    return attach_verification(
        out, tool_calls=(sess.get("interactions") or []))


__all__ = [
    "SubagentPreset",
    "SUBAGENT_PRESETS",
    "list_subagents",
    "subagent_type_names",
    "reload_subagent_presets",
    "SubagentResult",
    "ReportClaim",
    "collect_report_evidence",
    "scan_report_test_claims",
    "scan_report_completion_claims",
    "verify_subagent_report",
    "attach_verification",
    "REVIEW_SEVERITIES",
    "REVIEW_FINDINGS_SCHEMA",
    "REVIEW_PRESETS",
    "verify_review_findings",
    "attach_review_findings",
    "run_subagent",
    "run_orchestration",
    "validate_json_schema",
    "extract_json_object",
    "load_subagent_session",
    "list_finished",
    "entry_session",
    "get_subagent_result",
    "reserve_running",
    "post_note",
    "take_notes",
    "notes_waiting",
    "post_reply",
    "take_replies",
    "replies_waiting",
    "drop_notes",
    "mark_running_died",
    "drain_finished_subagents",
    "reap_pending_reports",
]


# The live registry, bound last: _build_preset_registry calls
# validate_preset, which is defined above this line and below its caller.
# A preset that fails its own check does not become a type, and why is in
# PRESET_LOAD_PROBLEMS rather than nowhere.
SUBAGENT_PRESETS.update(_build_preset_registry())
# ... and the schema once, now that the registry is bound: the catalogue's
# enum was resolved at ITS import, which may have been before this.
try:
    from .tool_catalog import refresh_subagent_tool as _refresh_subagent_tool
    _refresh_subagent_tool()
except Exception:
    pass
