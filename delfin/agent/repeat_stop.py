"""What a turn leaves the person when the identical-call guard ends it.

The guard itself lives in the client's round loop: three identical rounds
earn a steer, five end the turn (``api_client.stream_message``,
``_identical_round_count``). Its stop carries a notice and, since one
field case, one fixed sentence -- but nothing asks the MODEL to close the
turn, and the sentence it does emit is written before anyone knows what
the turn actually ran. Measured (2026-11-30, a spreadsheet task): the same
4.7 KB heredoc ran four times in a row, the guard fired, and the turn
ended with "[empty turn] ... 432 characters of reasoning, 5 tool call(s)"
-- no answer, no partial result, no question.

Two things were missing, and this module is the second one:

* the closing ROUND -- one request with the tools withheld, asking the
  model to say what is done, what is still open and what it must ask. It
  is issued by the turn drivers (``cli._run_once``, ``repl.run_turn``),
  which are the only places that hold both the client and the person's
  surface.
* this module's closing ANSWER, for the case that round also comes back
  empty (or cannot be sent at all): a harness-written summary built from
  the turn's own record, so the person sees the commands that ran, their
  exit codes and the files that were written, instead of nothing.

Why not the ledger in the client: the round rows the turn appended ARE the
record (``client._turn_rows[_turn_rows_base:]``, written by the loop
itself), and both turn drivers already read them for the history
(``engine._take_turn_rows``). A second ledger would be a second thing to
keep in step -- the defect this package's own review keeps finding.

Nothing here weakens the guard: the thresholds are untouched, the closing
request advertises FEWER capabilities than the round that aborted, and the
stop reason the caller reports is the one it already reported.
"""

from __future__ import annotations

import json
from typing import Any

#: Stops this module answers for. Both are the identical-call family: the
#: successful-repeat guard and the identical-ERROR abort. A turn that ends
#: on either one produced tool results and no answer, which is exactly the
#: case a person experiences as "nothing came back".
REPEAT_STOP_REASONS: frozenset[str] = frozenset({
    "no_progress_loop",
    "consecutive_identical_errors",
})

#: How many distinct lines the written recap carries before it summarises
#: the rest. A turn that ran 40 distinct commands cannot be recited in an
#: answer; the count of what was left out is said instead, so the summary
#: is never silently short.
RECAP_MAX_LINES = 12

#: The prompt for the closing round. Sent with the tools withheld, so the
#: model can only talk -- it cannot re-issue the call the guard stopped.
CLOSING_PROMPT = (
    "[system] The harness ended the tool loop: the same tool call(s) were "
    "issued with identical arguments for several rounds in a row and "
    "returned the same data each time, so repeating them cannot get "
    "further. Tools are NOT available to you now, and nothing you ask for "
    "will run. Answer from what you already have, in the person's own "
    "terms:\n"
    "1. what is DONE (the facts you verified this turn, with the file or "
    "command they came from),\n"
    "2. what is still OPEN,\n"
    "3. the one question the person has to answer, or the one different "
    "step that would get past this -- and why the repeated call cannot.\n"
    "Be short. Do not apologise at length and do not describe the harness."
)


#: How many output tokens the closing round may spend. One short answer,
#: and the same order as the classifier's verdict budget: this is a
#: sentence about work already done, not a new turn.
CLOSING_MAX_TOKENS = 900


def _payload(result: Any) -> dict:
    """A tool result parsed as the JSON object most tools return.

    The row on the wire is not always the bare object: file, shell and
    search output is wrapped in an ``untrusted`` fence naming the tool
    (``_fence_output_tool_result``), so a shell result reaches the model as
    fence lines around the JSON. Parsing from position 0 therefore misses
    every command's exit code -- which is exactly the fact the recap
    exists to report -- so the object is found inside the text instead.
    """
    text = str(result or "")
    if not text.strip():
        return {}
    start = text.find("{")
    end = text.rfind("}")
    if start < 0 or end <= start:
        return {}
    try:
        parsed = json.loads(text[start:end + 1])
    except (TypeError, ValueError):
        return {}
    return parsed if isinstance(parsed, dict) else {}


def _short(text: str, limit: int = 160) -> str:
    one_line = " ".join(str(text or "").split())
    return one_line if len(one_line) <= limit else one_line[:limit - 3] + "..."


def _line_for(name: str, args: dict, result: Any) -> str:
    """One line for a call that did something worth reporting.

    ``""`` for a call with nothing to say -- a read, a search, a task
    update. What is reported is what the person cannot see: a command and
    its exit code, a file that was written, a job that was started.
    """
    bare = str(name or "").rsplit("__", 1)[-1]
    data = _payload(result)
    error = str(data.get("error") or "")
    if bare in ("bash", "bash_background"):
        command = _short(args.get("command"))
        if not command:
            return ""
        if error:
            return f"`{command}` — refused: {_short(error, 120)}"
        job = data.get("job_id")
        code = data.get("exit_code")
        if code is not None:
            tail = f"exit {code}"
        elif job:
            tail = f"started job {job}"
        else:
            tail = "ran"
        note = ""
        if code not in (None, 0):
            stderr = _short(data.get("stderr"), 120)
            if stderr:
                note = f" ({stderr})"
        return f"`{command}` — {tail}{note}"
    if bare in ("write_file", "edit_file", "multi_edit", "notebook_edit",
                "apply_patch"):
        path = str(args.get("path") or args.get("notebook_path") or "")
        if bare == "apply_patch":
            path = path or "a patch"
        if not path:
            return ""
        if error:
            return f"{path} — not written: {_short(error, 120)}"
        created = data.get("created")
        verb = "created" if created else "wrote"
        return f"{path} — {verb}"
    if bare == "report_verdict":
        verdict = str(args.get("status") or data.get("status") or "")
        return f"reported verdict: {verdict}" if verdict else ""
    return ""


def turn_lines(rows: list) -> list[str]:
    """The turn's calls as reportable lines, deduplicated, in order.

    Input: the rows the turn appended (``client._turn_rows`` from its
    ``_turn_rows_base``), each assistant ``tool_calls`` entry paired with
    the ``tool`` row answering its id. Output: one line per call that did
    something a person can act on, with an identical repeated call shown
    once -- the same command five times is one fact.
    """
    out: list[str] = []
    pending: dict[str, int] = {}
    for row in rows or ():
        if not isinstance(row, dict):
            continue
        role = row.get("role")
        if role == "assistant":
            for call in row.get("tool_calls") or ():
                fn = (call or {}).get("function") or {}
                raw = fn.get("arguments")
                args = raw
                if isinstance(raw, str):
                    try:
                        args = json.loads(raw or "{}")
                    except (TypeError, ValueError):
                        args = {}
                entry = {"name": str(fn.get("name") or ""),
                         "args": args if isinstance(args, dict) else {}, "line": ""}
                out.append(entry)                     # type: ignore[arg-type]
                if call.get("id"):
                    pending[str(call["id"])] = len(out) - 1
        elif role == "tool":
            idx = pending.get(str(row.get("tool_call_id") or ""))
            if idx is None:
                continue
            entry = out[idx]                          # type: ignore[assignment]
            if entry.get("line"):
                continue
            entry["line"] = _line_for(entry["name"], entry["args"],
                                      row.get("content"))
    lines: list[str] = []
    for entry in out:
        line = str(entry.get("line") or "")
        if line and line not in lines:
            lines.append(line)
    return lines


def closing_answer(rows: list, *, stop_reason: str = "",
                   repeated: str = "") -> str:
    """The answer a repeated-call stop leaves when no model wrote one.

    Input: the turn's rows (as :func:`turn_lines` takes them), the stop
    reason the client reported, and the call that was repeating (its tool
    name and, when it can be read, its arguments). Output: the answer
    text. Never empty: a turn that ran nothing still says what was
    attempted and what the person can do next.
    """
    lines = turn_lines(rows)
    shown = lines[:RECAP_MAX_LINES]
    body: list[str] = [
        "Stopped: the same tool call was issued again and again with identical "
        "arguments and answered with the same data each time, so repeating it "
        "cannot get further.",
    ]
    if stop_reason == "consecutive_identical_errors":
        body[0] = ("Stopped: the same tool call failed the same way several "
                   "rounds in a row, so it is not the call that will get past "
                   "this.")
    if shown:
        body.append("")
        body.append("What this turn did (from its own tool results):")
        body.extend(f"- {line}" for line in shown)
        if len(lines) > len(shown):
            body.append(f"- … and {len(lines) - len(shown)} more distinct "
                        "calls")
    else:
        body.append("")
        body.append("No command or write of this turn left a result to report.")
    if repeated:
        body.append("")
        body.append("Not done: " + _short(repeated, 300))
    body.append("")
    body.append(
        "To go on, pick one: (a) different arguments for the repeated call, "
        "(b) one script that does the whole job in a single run -- for a "
        "table, openpyxl under bash, (c) 'continue' to resume the turn. "
        "Which of the results above should I take as the answer, or what "
        "should I do differently?"
    )
    return "\n".join(body)


def _turn_rows(engine) -> list:
    """The rows this turn appended, or ``[]`` for a client that keeps none.

    One reader for the record both the closing round and the written
    answer use. ``_turn_rows_base`` is the length of the request list when
    the turn started, so what lies past it is exactly this turn's work --
    including rows of a resumed conversation is what would make the recap
    describe yesterday's commands as this turn's.
    """
    client = getattr(engine, "client", None)
    rows = getattr(client, "_turn_rows", None)
    if not isinstance(rows, list):
        return []
    try:
        base = int(getattr(client, "_turn_rows_base", 0) or 0)
    except (TypeError, ValueError):
        base = 0
    return rows[base:]


def _closing_round(engine) -> str:
    """ONE request with the tools withheld: answer from what you have.

    Input: the turn's engine, whose client holds the conversation the
    aborted turn was holding. Output: the model's closing text, or ``""``
    when the client cannot be asked or answers nothing.

    ONE request, not another turn. The aborted turn's request list is the
    context -- the system prompt, the person's task, every tool result of
    the round -- so it is re-sent as it stands, with the tools left off.
    Re-entering the client's round loop instead (``stream_message`` with
    ``no_tools``) was the first attempt and is wrong twice over: that loop
    runs its own tool rounds, so a model that keeps emitting the repeated
    call would trip the guard again inside the closing round, and its
    canned stop text would then be adopted as the "model's answer". A
    closing round exists to get past the loop, so it cannot be another
    one.

    Never raises: this improves a turn that has already ended, and it must
    not be able to fail the turn.
    """
    client = getattr(engine, "client", None)
    create = getattr(getattr(client, "client", None),
                     "chat", None)
    create = getattr(getattr(create, "completions", None), "create", None)
    if create is None or not callable(create):
        return ""
    messages = list(getattr(client, "_turn_rows", []) or [])
    if not messages:
        return ""
    try:
        resp = create(
            model=str(getattr(client, "model", "") or ""),
            messages=messages + [{"role": "user", "content": CLOSING_PROMPT}],
            max_tokens=CLOSING_MAX_TOKENS,
            stream=False,
        )
    except Exception:
        return ""
    try:
        choices = getattr(resp, "choices", None) or []
        message = getattr(choices[0], "message", None) if choices else None
        return str(getattr(message, "content", "") or "").strip()
    except Exception:
        return ""


def closing_round(engine, *, stop_reason: str) -> str:
    """The answer a repeated-call stop ends with: the model's, or the recap.

    Input: the turn's engine and the stop reason the client reported.
    Output: the answer text, never empty, and ``""`` for a stop that is
    not the identical-call family (so a caller can ask unconditionally).

    Order, and why: the MODEL first, because it is the only party that can
    name the open question in the person's terms. The harness recap second,
    because that round can legitimately produce nothing (the field case's
    model had already spent its round on the same call) and a stop with no
    answer is the defect this fixes.
    """
    if str(stop_reason or "") not in REPEAT_STOP_REASONS:
        return ""
    rows = _turn_rows(engine)
    said = _closing_round(engine)
    if said:
        return said
    return closing_answer(rows, stop_reason=str(stop_reason or ""),
                          repeated=repeated_call(rows))


def repeated_call(rows: list) -> str:
    """A description of the call that kept repeating, for the answer.

    The LAST call of the turn is the one the guard counted: the loop
    appends the round that tripped it and aborts before dispatching
    another. Its name and, for a shell command, the command itself, so
    the person can recognise it rather than read a tool name.
    """
    last: dict = {}
    for row in rows or ():
        if isinstance(row, dict) and row.get("role") == "assistant":
            calls = row.get("tool_calls") or ()
            if calls:
                last = (calls[-1] or {}).get("function") or {}
    name = str(last.get("name") or "").rsplit("__", 1)[-1]
    if not name:
        return ""
    raw = last.get("arguments")
    args: Any = raw
    if isinstance(raw, str):
        try:
            args = json.loads(raw or "{}")
        except (TypeError, ValueError):
            args = {}
    if isinstance(args, dict):
        for key in ("command", "path", "url", "query", "smiles"):
            value = args.get(key)
            if value:
                return f"{name} `{_short(value, 200)}` was repeated"
    return f"{name} was repeated"
