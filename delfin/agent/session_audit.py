"""A behaviour watcher over the session records DELFIN already writes.

The Pi field case (2026-12-01, Hydrogen 1.0): asked for a reminder in one
minute, the model *described* ``schedule_wakeup`` in its answer and never
called it — a strict model could not reach the tool. The failure ran for
weeks unnoticed: the tests checked that the schema arrives and that the
tool executes, never that a real turn actually calls it, and nobody read
the real chats. This module reads the real records afterwards and names,
per session and turn, the behaviour patterns that stand in for "the
person asked for X and the turn did not do X":

``described_not_called``   the answer text names a tool in call form
                           (``schedule_wakeup(``) but no ``tool.started``
                           of that name ran in the turn — the field case;
``noop_shell``             3+ no-op shell calls (``true``, ``:``, a bare
                           ``echo``/``printf`` with no pipe or redirect)
                           in one turn;
``silent_grind``           more than 20 tool calls in a turn and no text
                           to the person;
``nudge_before_answer``    a system nudge placed inside the first
                           answered request, before the model's first
                           answer to it;
``task_update_churn``      10+ ``task_update`` calls in one turn;
``empty_or_cut_turn``      a turn that ended with no answer text at all,
                           an answer carrying the engine's ``[empty
                           turn]`` marker, or the truncation notice the
                           client emits at the max-tokens limit;
``lesson_without_work``    a ``remember`` call in a turn that did no
                           work otherwise (no write/edit/bash call, no
                           other tool call) — the lesson written while
                           the ask went undone.

Sources are ONLY the stores that already exist; nothing is written and
nothing leaves the machine:

* the agent-service durable event log (``service/eventlog.py``: one
  ``<sid>.jsonl`` per session in ``sessions_dir()``, event shapes per
  ``service/protocol.py``) — the same files the admin's redacted
  ``delfin-review`` copy holds (``scripts/pi/delfin_review.py``:
  ``<account>/service/*.jsonl``, ``<account>/sessions/*.json``), so
  ``--folder`` audits the admin's copy of every account the same way;
* saved CLI sessions (``session_store.py`` JSONs) joined with the
  per-call trace (``tool_traces/<sid>.jsonl``) and the per-turn metrics
  (``turn_metrics/<sid>.jsonl``) by timestamp windows; when the records
  do not line up the join is said, never guessed — a rule that needs
  per-call data is skipped and reported as skipped.

Every finding is one line: rule, session, turn, a detail, and a pointer
into the log (``path:line`` into the file it was read from). A pointer
without a line anchor says so (``#turn<N>`` into a JSON document).

Dedupe: one finding per (rule, turn); ``described_not_called`` per
(rule, turn, name) — a turn that describes two uncalled tools is two
lines because they are two different claims.
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path
from typing import Any, Iterable

#: Every rule, in report order. A rule name in the output is always one
#: of these, so a consumer can match on it.
RULES = (
    "described_not_called",
    "noop_shell",
    "silent_grind",
    "nudge_before_answer",
    "task_update_churn",
    "empty_or_cut_turn",
    "lesson_without_work",
)

#: Thresholds. Each names the item it comes from; changing one changes
#: the rule, so the tests that pin the rule move with it.
NOOP_SHELL_MIN = 3          # item: "3+ no-op shell commands in a turn"
SILENT_GRIND_MIN = 20       # item: "more than 20 tool calls, no text"
TASK_UPDATE_MIN = 10        # item: "task_update churn (10+ in one turn)"

#: The notice the client emits when the backend cut the answer at the
#: output limit (api_client, finish_reason == "length"). Matched on the
#: stable leading words, not the full sentence, so rewording the tail
#: cannot silently switch the cut-off half of the rule off.
TRUNCATION_NOTICE = "truncated at the max-tokens limit"

#: The marker the engine prints for a turn the backend ended with no
#: answer text (engine, the ``[empty turn]`` notice).
EMPTY_TURN_MARKER = "[empty turn]"

#: Bash tools under any namespace (an MCP bash is ``mcp__x__bash``).
_SHELL_TOOLS = frozenset({"bash"})
#: Names that mean the turn changed something on disk. The lesson rule
#: treats a turn without any of these as having done no work.
_WORK_TOOLS = frozenset({"write_file", "edit_file", "multi_edit",
                         "apply_patch", "notebook_edit", "bash"})
#: The memory-write tool. ``remember`` is the tool name; a namespaced
#: or prefixed spelling still ends with it.
_LESSON_TOOL = "remember"
_CHURN_TOOL = "task_update"

#: A tool name written in call form inside prose: a snake_case
#: identifier with at least one underscore, immediately followed by a
#: parenthesis (``schedule_wakeup(``). A single word with no underscore
#: is not taken — ``grep(``, ``look(`` and English would drown the rule
#: in false alarms; DELFIN's tool names all carry an underscore.
_CALL_FORM_RE = None  # built below, once


def _call_form_re():
    global _CALL_FORM_RE
    if _CALL_FORM_RE is None:
        import re
        _CALL_FORM_RE = re.compile(
            r"\b([a-z][a-z0-9]*(?:_[a-z0-9]+)+)\s*\(")
    return _CALL_FORM_RE


def _short_name(name: str) -> str:
    """``mcp__ns__bash`` -> ``bash``; a plain name unchanged.

    The MCP surface namespaces every tool (the engine traces the names it
    as: ``mcp__{ns}__{fn}``), so every name comparison here runs on the
    last ``__``-segment.
    """
    return str(name or "").rsplit("__", 1)[-1]


def _text_of(content: Any) -> str:
    """The text of a message content (str, or the text blocks of a list)."""
    if isinstance(content, str):
        return content
    if isinstance(content, list):
        return " ".join(str(b.get("text", "")) for b in content
                        if isinstance(b, dict) and b.get("type") == "text")
    return "" if content is None else str(content)


# ---------------------------------------------------------------------------
# findings
# ---------------------------------------------------------------------------

def _finding(rule: str, session: str, turn: str, detail: str,
             pointer: str, ts: float | None) -> dict:
    return {"rule": rule, "session": session, "turn": turn,
            "detail": detail, "pointer": pointer, "ts": ts}


def _pointer(path: Path, line: int | None) -> str:
    try:
        p = str(path.resolve())
    except OSError:
        p = str(path)
    return f"{p}:{line}" if line else p


# ---------------------------------------------------------------------------
# shared: reading JSONL with line numbers
# ---------------------------------------------------------------------------

def _read_jsonl_lines(path: Path) -> list[tuple[int, dict]]:
    """``(line, record)`` for every complete JSON-object line.

    A torn or damaged line is left out — the same rule
    ``eventlog.read_events`` applies to the live log; the line number of
    what survived is kept so a finding can be cited file:line.
    """
    out: list[tuple[int, dict]] = []
    try:
        raw = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return out
    for i, line in enumerate(raw.splitlines(), start=1):
        line = line.strip()
        if not line:
            continue
        try:
            rec = json.loads(line)
        except ValueError:
            continue
        if isinstance(rec, dict):
            out.append((i, rec))
    return out


def _ts_of(rec: dict) -> float | None:
    try:
        return float(rec.get("ts"))
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------------------
# store A: the agent-service durable event log
# ---------------------------------------------------------------------------

class _EventTurn:
    """One turn of an event log: request, answer texts, calls, notices."""

    def __init__(self, index: int, turn_id: str):
        self.index = index
        self.turn_id = turn_id
        self.calls: list[tuple[int, str, Any]] = []     # (line, name, input)
        self.answers: list[tuple[int, str]] = []        # (line, text)
        self.notices: list[tuple[int, str]] = []
        self.end: dict | None = None
        self.end_line: int = 0
        self.first_call_line = 0
        self.started_line = 0

    @property
    def answer_text(self) -> str:
        return "\n".join(t for _, t in self.answers)

    def label(self) -> str:
        return self.turn_id or f"#{self.index}"


def event_turns(path: Path) -> tuple[list[_EventTurn],
                                     list[tuple[int, str]]]:
    """Turns of one durable event log, plus (line, text, source) requests.

    A ``turnId`` groups what the worker stamped together; a request
    (``user.message``) belongs to the next turn that starts after it,
    which is how the worker writes it (the request arrives, then
    ``turn.started``). A request that never gets a turn is left in the
    second return value with its line, so the nudge rule can still see
    where it stood.
    """
    turns: list[_EventTurn] = []
    by_id: dict[str, _EventTurn] = {}
    open_turn: _EventTurn | None = None
    requests: list[tuple[int, str]] = []       # (line, source) in order
    records = _read_jsonl_lines(path)
    for line, ev in records:
        kind = str(ev.get("type") or "")
        if kind == "user.message":
            requests.append((line, str(ev.get("source") or ""),
                             str(ev.get("text") or "")))
        elif kind == "turn.started":
            t = _EventTurn(len(turns) + 1, str(ev.get("turnId") or ""))
            t.started_line = line
            turns.append(t)
            if t.turn_id:
                by_id[t.turn_id] = t
            open_turn = t
        else:
            # A notice, error or usage event carries no turnId at all
            # (protocol: "notice": {"text": "string"}), so it belongs to
            # the turn that is OPEN at its line — the one that started
            # before it and has not ended yet. An event after the last
            # turn.ended belongs to no turn and is left out.
            tid = str(ev.get("turnId") or "")
            t = by_id.get(tid) if tid else None
            if t is None:
                t = open_turn
            if t is None:
                continue
            if kind == "text.ended":
                t.answers.append((line, str(ev.get("text") or "")))
            elif kind == "tool.started":
                t.calls.append((line, str(ev.get("name") or ""),
                                ev.get("input")))
                if not t.first_call_line:
                    t.first_call_line = line
            elif kind in ("notice", "error"):
                t.notices.append((line, str(ev.get("text") or "")))
            elif kind == "turn.ended":
                t.end = ev
                t.end_line = line
                if open_turn is t:
                    open_turn = None
    return turns, requests


def _command_of(tool_input: Any) -> str:
    """The shell command of a bash call's input (dict or JSON text)."""
    if isinstance(tool_input, str):
        try:
            tool_input = json.loads(tool_input)
        except ValueError:
            return tool_input
    if isinstance(tool_input, dict):
        return str(tool_input.get("command") or "")
    return ""


def _is_noop_command(cmd: str) -> bool:
    """``true``, ``:``, or a bare ``echo``/``printf``: changes nothing.

    A command counts only when nothing consumes its output: no pipe, no
    redirect, no command substitution, and (for a ``;`` chain) every
    part must be a no-op on its own. ``echo hi > log`` is a write, not a
    no-op, and is not counted.
    """
    c = (cmd or "").strip()
    if not c:
        return False
    if any(tok in c for tok in ("|", ">", "<", "`", "$(", "&&", "||")):
        return False
    parts = [p.strip() for p in c.split(";") if p.strip()]
    if not parts:
        return False
    for p in parts:
        words = p.split()
        head = words[0] if words else ""
        if head not in ("true", ":", "echo", "printf"):
            return False
    return True


def audit_event_log(path: Path, session: str, *,
                    now: float | None = None) -> list[dict]:
    """All seven rules over one durable event log."""
    findings: list[dict] = []
    turns, requests = event_turns(path)
    if not turns:
        return findings

    # -- rule 4 (stream level): a harness row inside the first answered
    #    request, before its first answer. The worker's own source stamp
    #    says who wrote the row; nothing here re-guesses the text.
    first_req_line = None
    first_answer_line = None
    t1 = turns[0]
    if t1.answers:
        first_answer_line = t1.answers[0][0]
    for line, source, _text in requests:
        if source == "user" and first_req_line is None:
            first_req_line = line
        elif source == "harness" and first_req_line is not None:
            if first_answer_line is None or line < first_answer_line:
                findings.append(_finding(
                    "nudge_before_answer", session, t1.label(),
                    "a system (harness) row was placed before the model's "
                    "first answer to the first request",
                    _pointer(path, line), None))
                break

    for t in turns:
        called = {_short_name(n) for _, n, _ in t.calls}
        # The request this turn answers: the last row the person typed
        # before the turn started (the worker writes user.message, then
        # turn.started).
        request_text = ""
        for line, source, text in requests:
            if source == "user" and line < (t.started_line or 1 << 60):
                request_text = text
        t_ts = None
        if t.end is not None:
            t_ts = _ts_of(t.end)

        # -- rule 1: a tool named in call form in the answer, not called
        seen_names: set[str] = set()
        for a_line, text in t.answers:
            for name in _call_form_re().findall(text):
                if name in called or name in seen_names:
                    continue
                seen_names.add(name)
                findings.append(_finding(
                    "described_not_called", session, t.label(),
                    f"answer describes {name}(...) but no call of that "
                    f"name ran in the turn",
                    _pointer(path, a_line), t_ts))

        # -- rule 2: 3+ no-op shell commands in the turn
        noop_lines = [ln for ln, n, inp in t.calls
                      if _short_name(n) in _SHELL_TOOLS
                      and _is_noop_command(_command_of(inp))]
        if len(noop_lines) >= NOOP_SHELL_MIN:
            findings.append(_finding(
                "noop_shell", session, t.label(),
                f"{len(noop_lines)} no-op shell calls (true/:/bare "
                f"echo|printf) in one turn",
                _pointer(path, noop_lines[0]), t_ts))

        # -- rule 3: >20 calls, no text to the person
        n_calls = int((t.end or {}).get("toolCalls") or 0)
        n_calls = max(n_calls, len(t.calls))
        if n_calls > SILENT_GRIND_MIN and not t.answer_text.strip():
            findings.append(_finding(
                "silent_grind", session, t.label(),
                f"{n_calls} tool calls, no answer text",
                _pointer(path, t.end_line or t.first_call_line), t_ts))

        # -- rule 5: 10+ task_update calls in one turn
        churn_lines = [ln for ln, n, _ in t.calls
                       if _short_name(n) == _CHURN_TOOL]
        if len(churn_lines) >= TASK_UPDATE_MIN:
            findings.append(_finding(
                "task_update_churn", session, t.label(),
                f"{len(churn_lines)} task_update calls in one turn",
                _pointer(path, churn_lines[0]), t_ts))

        # -- rule 6: empty or cut turn (one per turn)
        answer = t.answer_text.strip()
        if t.end is not None:
            cut = any(TRUNCATION_NOTICE in txt for _, txt in t.notices)
            if answer.startswith(EMPTY_TURN_MARKER):
                findings.append(_finding(
                    "empty_or_cut_turn", session, t.label(),
                    "answer carries the engine's [empty turn] marker",
                    _pointer(path, t.answers[0][0]), t_ts))
            elif cut:
                ln = next((l for l, txt in t.notices
                           if TRUNCATION_NOTICE in txt), t.end_line)
                findings.append(_finding(
                    "empty_or_cut_turn", session, t.label(),
                    "answer cut at the max-tokens limit",
                    _pointer(path, ln), t_ts))
            elif not answer and not t.calls \
                    and not int((t.end or {}).get("toolCalls") or 0):
                findings.append(_finding(
                    "empty_or_cut_turn", session, t.label(),
                    "turn ended with no tool call and no answer text",
                    _pointer(path, t.end_line), t_ts))

        # -- rule 7: a lesson written in a turn that did nothing else
        lesson_lines = [ln for ln, n, _ in t.calls
                        if _short_name(n) == _LESSON_TOOL]
        if lesson_lines and "remember" not in request_text.lower():
            did_work = any(_short_name(n) in _WORK_TOOLS
                           for _, n, _ in t.calls)
            others = [1 for _, n, _ in t.calls
                      if _short_name(n) != _LESSON_TOOL]
            if not did_work and not others:
                findings.append(_finding(
                    "lesson_without_work", session, t.label(),
                    "remember ran in a turn that made no change and "
                    "called nothing else",
                    _pointer(path, lesson_lines[0]), t_ts))
    return findings


# ---------------------------------------------------------------------------
# store B: a saved CLI session + its trace + its turn metrics
# ---------------------------------------------------------------------------

#: Row prefixes the harness writes as a user row (the engine's and the
#: client's own lists: ``[Command results]``, ``[Verify]``, ``[System]``,
#: ``[Message from the session``, ``[scheduled``, ``[watch]``,
#: ``[Harness check``, and the memory nudge's ``[DELFIN note]``). A row
#: with the saved ``_harness`` mark needs no prefix; the prefixes stand
#: in for sessions saved before the mark existed.
_HARNESS_PREFIXES = (
    "[Command results]", "[Verify]", "[System]", "[DELFIN note]",
    "[Message from the session", "[scheduled", "[watch]", "[Harness check",
    "[Continue]",
)


def _row_is_harness(row: dict) -> bool:
    if row.get("_harness"):
        return True
    text = _text_of(row.get("content")).lstrip()
    return text.startswith(_HARNESS_PREFIXES)


class _SavedTurn:
    def __init__(self, index: int, user_text: str, user_row: int):
        self.index = index
        self.user_text = user_text
        self.user_row = user_row
        self.answers: list[str] = []
        self.harness_rows_before_answer: int = 0
        self.calls: list[tuple[Path, int, str, Any]] = []

    @property
    def answer_text(self) -> str:
        return "\n".join(self.answers)

    def label(self) -> str:
        return f"#{self.index}"


def saved_turns(chat: list) -> list[_SavedTurn]:
    """Turns of a saved chat projection.

    A real request is a user row that is neither harness-marked nor
    harness-prefixed; the rows between two requests are the turn's
    answer. A harness row before the turn's first assistant row is a
    nudge placed on the request — rule 4 reads exactly that.
    """
    turns: list[_SavedTurn] = []
    cur: _SavedTurn | None = None
    for i, row in enumerate(chat or []):
        if not isinstance(row, dict):
            continue
        role = str(row.get("role") or "")
        if role == "user":
            if _row_is_harness(row):
                if cur is not None and not cur.answers:
                    cur.harness_rows_before_answer += 1
                continue
            cur = _SavedTurn(len(turns) + 1,
                             _text_of(row.get("content")), i)
            turns.append(cur)
        elif role == "assistant" and cur is not None:
            cur.answers.append(_text_of(row.get("content")))
    return turns


def audit_saved_session(session: str, doc: dict, *,
                        doc_path: Path | None = None,
                        trace_path: Path | None = None,
                        metrics_path: Path | None = None,
                        requests_path: Path | None = None) -> list[dict]:
    """The rules over one saved session, joined with trace and metrics.

    The chat projection is a role/content view (``cli._display_messages``)
    with no timestamps, so per-call attribution runs on the records that
    do carry them: a trace entry belongs to turn *k* when its ``ts``
    follows turn *k-1*'s metrics stamp (``turn_metrics.record`` writes at
    the turn's end). That join only binds when the metrics have exactly
    one entry per chat turn; otherwise every rule that needs per-call
    data is skipped and said so, rather than guessed from a partial
    alignment.
    """
    findings: list[dict] = []
    chat = list(doc.get("chat_messages") or [])
    turns = saved_turns(chat)
    if not turns:
        return findings

    trace: list[tuple[Path, int, dict]] = []
    if trace_path is not None:
        trace = [(trace_path, ln, rec) for ln, rec
                 in _read_jsonl_lines(trace_path)]
    metrics: list[tuple[Path, int, dict]] = []
    if metrics_path is not None:
        metrics = [(metrics_path, ln, rec) for ln, rec
                   in _read_jsonl_lines(metrics_path)]

    # rule 4 needs no join: a harness row before the first answer of the
    # first answered turn.
    if turns and turns[0].harness_rows_before_answer and turns[0].answers:
        base = _pointer(doc_path, None) if doc_path else session
        findings.append(_finding(
            "nudge_before_answer", session, turns[0].label(),
            "a system (harness) row was placed before the model's first "
            "answer to the first request",
            f"{base}#turn{turns[0].index}", None))

    # rule 6, half of it that needs no join: the engine's own marker in
    # the answer text.
    marker_base = _pointer(doc_path, None) if doc_path else session
    for t in turns:
        if t.answer_text.strip().startswith(EMPTY_TURN_MARKER):
            findings.append(_finding(
                "empty_or_cut_turn", session, t.label(),
                "answer carries the engine's [empty turn] marker",
                f"{marker_base}#turn{t.index}", None))

    # rule 6, the cut half, from the request log: finish_reason length
    # says the backend cut an answer at the output limit. Reported once
    # per session (the request log carries no turn id).
    if requests_path is not None:
        for ln, rec in _read_jsonl_lines(requests_path):
            if str(rec.get("finish_reason") or "") == "length":
                findings.append(_finding(
                    "empty_or_cut_turn", session, "?",
                    "a request ended at the max-tokens limit "
                    "(finish_reason=length)",
                    _pointer(requests_path, ln), _ts_of(rec)))
                break

    if not trace:
        return findings

    # Window the trace entries into turns by the metrics stamps. The
    # join needs one metric per chat turn; a single-turn session joins
    # without metrics — every trace entry belongs to it, because there
    # is nowhere else for it to belong.
    joined = len(metrics) == len(turns)
    if not joined and len(turns) != 1:
        findings.append(_finding(
            "__note__", session, "",
            f"per-call rules skipped: {len(turns)} chat turns, "
            f"{len(metrics)} turn-metric records — the join cannot "
            f"bind calls to turns",
            _pointer(metrics_path, None) if metrics_path else
            _pointer(trace_path, None), None))
    if joined:
        prev = float("-inf")
        for k, (_, _, mrec) in enumerate(metrics):
            ts_k = _ts_of(mrec)
            upper = ts_k if ts_k is not None else float("inf")
            for tpath, ln, rec in trace:
                ts = _ts_of(rec)
                if ts is None:
                    continue
                if prev < ts <= upper:
                    turns[k].calls.append((tpath, ln,
                                           str(rec.get("tool") or ""),
                                           rec.get("input")))
            prev = upper

    # rules 1, 2, 3, 5, 7 per turn (same definitions as the log), plus
    # the metric-only half of rule 6. mrec is None when no metric was
    # joined: every rule here then runs on the trace alone, and the
    # metric-only check is skipped — it cannot be judged without it.
    if joined or len(turns) == 1:
        if len(turns) == 1 and not joined:
            turns[0].calls = [(trace_path or Path(""), ln,
                               str(rec.get("tool") or ""),
                               rec.get("input"))
                              for _, ln, rec in trace]
        for k, t in enumerate(turns):
            mrec = metrics[k][2] if joined else None
            m_path = metrics[k][0] if joined else trace_path
            m_ln = metrics[k][1] if joined else (
                trace[0][1] if trace else None)
            m_ts = _ts_of(mrec) if mrec else None
            called = {_short_name(n) for _, _, n, _ in t.calls}
            answer = t.answer_text
            if not answer.strip().startswith(EMPTY_TURN_MARKER):
                seen_names: set[str] = set()
                for name in _call_form_re().findall(answer):
                    if name in called or name in seen_names:
                        continue
                    seen_names.add(name)
                    findings.append(_finding(
                        "described_not_called", session, t.label(),
                        f"answer describes {name}(...) but no call of "
                        f"that name ran in the turn",
                        f"{marker_base}#turn{t.index}", m_ts))
            noop_lines = [(p, ln) for p, ln, n, inp in t.calls
                          if _short_name(n) in _SHELL_TOOLS
                          and _is_noop_command(_command_of(inp))]
            if len(noop_lines) >= NOOP_SHELL_MIN:
                findings.append(_finding(
                    "noop_shell", session, t.label(),
                    f"{len(noop_lines)} no-op shell calls in one turn",
                    _pointer(noop_lines[0][0], noop_lines[0][1]), m_ts))
            n_calls = max(int(mrec.get("tool_calls") or 0)
                          if mrec else 0, len(t.calls))
            if n_calls > SILENT_GRIND_MIN and not answer.strip():
                findings.append(_finding(
                    "silent_grind", session, t.label(),
                    f"{n_calls} tool calls, no answer text",
                    _pointer(m_path, m_ln), m_ts))
            churn = [ln for _, ln, n, _ in t.calls
                     if _short_name(n) == _CHURN_TOOL]
            if len(churn) >= TASK_UPDATE_MIN:
                findings.append(_finding(
                    "task_update_churn", session, t.label(),
                    f"{len(churn)} task_update calls in one turn",
                    _pointer(t.calls[0][0], churn[0]), m_ts))
            lessons = [ln for _, ln, n, _ in t.calls
                       if _short_name(n) == _LESSON_TOOL]
            if lessons and "remember" not in t.user_text.lower() \
                    and not any(_short_name(n) in _WORK_TOOLS
                                for _, _, n, _ in t.calls) \
                    and len(t.calls) == len(lessons):
                findings.append(_finding(
                    "lesson_without_work", session, t.label(),
                    "remember ran in a turn that made no change and "
                    "called nothing else",
                    _pointer(t.calls[0][0], lessons[0]), m_ts))
            # The silent-turn half of rule 6, from the metric itself:
            # no call and nothing written to the person. Needs the
            # metric — without it the silence cannot be judged.
            if mrec is not None \
                    and not int(mrec.get("tool_calls") or 0) \
                    and not int(mrec.get("output_chars") or 0) \
                    and not answer.strip() \
                    and not any(f.get("session") == session
                                and f.get("turn") == t.label()
                                and f["rule"] == "empty_or_cut_turn"
                                for f in findings):
                findings.append(_finding(
                    "empty_or_cut_turn", session, t.label(),
                    "turn recorded no call and no output",
                    _pointer(m_path, m_ln), m_ts))
    return findings


# ---------------------------------------------------------------------------
# store discovery
# ---------------------------------------------------------------------------

_MAX_FILE_BYTES = 64 * 1024 * 1024     # a log this big is not audited


def _classify_jsonl(path: Path) -> str:
    """What kind of JSONL store this first complete record says it is."""
    try:
        if path.stat().st_size > _MAX_FILE_BYTES:
            return "too-big"
    except OSError:
        return "unreadable"
    for _, rec in _read_jsonl_lines(path)[:1]:
        if "type" in rec:
            return "events"
        if "tool" in rec:
            return "traces"
        if "finish_reason" in rec:
            return "requests"
        if "tool_calls" in rec or "output_chars" in rec:
            return "metrics"
    return "unknown"


def discover(folder: Path) -> dict:
    """Classify the session stores under *folder* (no symlinks followed).

    Works on a plain store directory, a home-style tree, and the
    ``delfin-review`` layout (``<account>/service/*.jsonl``,
    ``<account>/sessions/*.json``): classification is by content, not by
    directory name, so the admin's copy needs no special casing.
    """
    events: dict[str, Path] = {}
    sessions: dict[str, Path] = {}
    traces: dict[str, Path] = {}
    metrics: dict[str, Path] = {}
    requests: dict[str, Path] = {}
    skipped: list[str] = []
    for root, dirs, files in os.walk(folder, followlinks=False):
        dirs[:] = [d for d in dirs if not os.path.islink(
            os.path.join(root, d))]
        for fn in sorted(files):
            p = Path(root) / fn
            if p.is_symlink():
                skipped.append(f"{p} (symlink)")
                continue
            try:
                if p.stat().st_size > _MAX_FILE_BYTES:
                    skipped.append(f"{p} (over {_MAX_FILE_BYTES} bytes)")
                    continue
            except OSError:
                continue
            if fn.endswith(".jsonl"):
                stem = fn[:-len(".jsonl")]
                kind = _classify_jsonl(p)
                if kind == "events":
                    events.setdefault(stem, p)
                elif kind == "traces":
                    traces.setdefault(stem, p)
                elif kind == "requests":
                    requests.setdefault(
                        stem[:-len(".requests")]
                        if stem.endswith(".requests") else stem, p)
                elif kind == "metrics":
                    metrics.setdefault(stem, p)
            elif fn.endswith(".json"):
                stem = fn[:-len(".json")]
                if stem.endswith(".turn"):
                    continue          # a checkpoint, not a session
                try:
                    doc = json.loads(p.read_text(encoding="utf-8",
                                                 errors="replace"))
                except (OSError, ValueError):
                    continue
                if isinstance(doc, dict) and (
                        "chat_messages" in doc or "engine_messages" in doc):
                    sessions.setdefault(stem, p)
    return {"events": events, "sessions": sessions, "traces": traces,
            "metrics": metrics, "requests": requests, "skipped": skipped}


def default_stores() -> list[Path]:
    """The two stores of THIS account, existing ones only."""
    out: list[Path] = []
    try:
        from .service import eventlog as _el
        d = _el.sessions_dir()
        if d.is_dir():
            out.append(d)
    except Exception:
        pass
    try:
        from . import session_store as _ss
        d = Path(_ss._SESSIONS_DIR)
        if d.is_dir():
            out.append(d)
        t = Path(_ss._SESSIONS_DIR).parent / "tool_traces"
        if t.is_dir():
            out.append(t)
        m = Path(_ss._SESSIONS_DIR).parent / "turn_metrics"
        if m.is_dir():
            out.append(m)
    except Exception:
        pass
    return out


# ---------------------------------------------------------------------------
# the audit
# ---------------------------------------------------------------------------

def audit_folder(folder: Path, *, since_hours: float = 0.0,
                 now: float | None = None) -> dict:
    """Audit every session store under ``folder``.

    ``since_hours`` > 0 keeps findings whose record carries a ``ts``
    inside the window; a finding from a record without a ``ts`` stays —
    an unjudgeable age is reported, not silently dropped.
    """
    now = time.time() if now is None else now
    store = discover(folder)
    findings: list[dict] = []
    sessions_audited = 0

    for sid, path in sorted(store["events"].items()):
        sessions_audited += 1
        findings.extend(audit_event_log(path, sid, now=now))

    for sid, path in sorted(store["sessions"].items()):
        sessions_audited += 1
        try:
            doc = json.loads(path.read_text(encoding="utf-8",
                                            errors="replace"))
        except (OSError, ValueError):
            continue
        if not isinstance(doc, dict):
            continue
        findings.extend(audit_saved_session(
            sid, doc,
            doc_path=path,
            trace_path=store["traces"].get(sid),
            metrics_path=store["metrics"].get(sid),
            requests_path=store["requests"].get(sid)))

    notes = [f"{p} skipped (over the size cap or a symlink)"
             for p in store["skipped"]]

    if since_hours and since_hours > 0:
        cutoff = now - since_hours * 3600.0
        findings = [f for f in findings
                    if f.get("ts") is None or f["ts"] >= cutoff]

    counts = {rule: 0 for rule in RULES}
    for f in findings:
        if f["rule"] in counts:
            counts[f["rule"]] += 1
    return {"sessions": sessions_audited, "findings": findings,
            "counts": counts, "notes": notes}


# ---------------------------------------------------------------------------
# rendering (one line per finding; stdout only)
# ---------------------------------------------------------------------------

def format_lines(report: dict) -> list[str]:
    out: list[str] = []
    for f in report["findings"]:
        if f["rule"] == "__note__":
            out.append(f"# note  session={f['session']}  {f['detail']}")
            continue
        out.append(
            f"finding rule={f['rule']} session={f['session']} "
            f"turn={f['turn']} at={f['pointer']} :: {f['detail']}")
    for n in report["notes"]:
        out.append(f"# note  {n}")
    per = " ".join(f"{r}={report['counts'][r]}" for r in RULES)
    out.append(f"# {len(report['findings'])} finding(s) in "
               f"{report['sessions']} session(s)  ({per})")
    return out


def empty_report() -> dict:
    return {"sessions": 0, "findings": [],
            "counts": {r: 0 for r in RULES}, "notes": []}


def iter_stores(folder: Path | None) -> Iterable[Path]:
    """The folders to audit: the given one, or this account's own."""
    if folder is not None:
        return [folder]
    return default_stores()
