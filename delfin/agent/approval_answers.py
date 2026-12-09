"""Answering a CHOICE question (ask_user_question) from outside the pane.

A terminal session's ask_user_question is published to the terminal
confirmations directory. ``approvals`` used to know only approve/deny,
which is no answer at all for a numbered choice: the operator could only
deny and smuggle the pick into the refusal reason. This module resolves
what the operator typed (an option NUMBER or an option LABEL) against
the question's own options, and writes the answer beside the request
the same way file_confirm writes an approve/deny -- same directory,
same tmp-then-replace discipline, same owner-only mode -- so the
session's checked reader can pick it up.

Nothing here DECIDES anything: the choice comes from the operator, the
options come from the question, and the reading side stays in
file_confirm / terminal_confirm (security code).
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Optional


class ChoiceError(Exception):
    """The choice cannot be applied to this request. Message is the CLI
    text: it says what was wrong and what the valid picks are."""


def options_of(record: dict) -> list[str]:
    """The labels a choice question offers, in order. Empty when the
    record is not a choice question (or carries no usable options).

    A published ask question stores the ask_user_question payload under
    ``payload``; ``options`` is a list of {label, ...} dicts. Anything
    malformed is no options rather than a raise: the caller refuses the
    answer either way.
    """
    payload = record.get("payload")
    if not isinstance(payload, dict):
        return []
    raw = payload.get("options")
    if not isinstance(raw, list):
        return []
    labels = []
    for opt in raw:
        if isinstance(opt, dict) and isinstance(opt.get("label"), str) \
                and opt["label"]:
            labels.append(opt["label"])
    return labels


def is_choice_question(record: dict) -> bool:
    """True when this record is an ask_user_question (kind ``ask``) with
    at least two usable options. Anything else cannot be answered with
    a choice and is refused by the CLI."""
    if str(record.get("kind") or "") != "ask":
        return False
    return len(options_of(record)) >= 2


def is_multi_select(record: dict) -> bool:
    payload = record.get("payload")
    return bool(isinstance(payload, dict) and payload.get("multiSelect"))


def resolve_choice(record: dict, choice: str) -> list[str]:
    """One operator-typed choice -> the selected label list.

    Accepts the option's number (``2``) or its exact label. Case is kept
    for the label but matched case-insensitively, so the operator does
    not have to retype capitalisation the model chose. Multiple picks
    (comma-separated numbers or labels) are allowed only when the
    question allows multiSelect; duplicates collapse.

    Raises ChoiceError with the question's options listed when the pick
    matches nothing -- a bare "cannot answer" would send the operator
    back to `show` to count options by hand.
    """
    labels = options_of(record)
    multi = is_multi_select(record)
    parts = [p.strip() for p in str(choice or "").split(",")] if multi \
        else [str(choice or "").strip()]
    picks: list[str] = []
    for part in parts:
        if not part:
            continue
        # A number is the option's position, as the pane shows it.
        if part.isdigit():
            n = int(part)
            if not (1 <= n <= len(labels)):
                raise ChoiceError(
                    f"option number {n} is not one of the "
                    f"{len(labels)} options: "
                    + ", ".join(f"{i + 1}. {l}" for i, l in enumerate(labels)))
            picks.append(labels[n - 1])
            continue
        lower = part.lower()
        hit = [l for l in labels if l.lower() == lower]
        if not hit:
            raise ChoiceError(
                f"{part!r} is not one of the options: "
                + ", ".join(f"{i + 1}. {l}" for i, l in enumerate(labels)))
        picks.append(hit[0])
    if not picks:
        raise ChoiceError(
            "no option chosen; pick one of: "
            + ", ".join(f"{i + 1}. {l}" for i, l in enumerate(labels)))
    # Deduplicate, keep the chosen order.
    out: list[str] = []
    for p in picks:
        if p not in out:
            out.append(p)
    if not multi and len(out) > 1:
        raise ChoiceError(
            "the question allows one pick only (multiSelect is off)")
    return out


def option_labels(options: Any) -> list[str]:
    """Display labels of an ask_user_question option list.

    Input: the normalised list of ``{label, description}`` dicts, or plain
    strings (older callers and test doubles). Output: the labels in order,
    blanks dropped. A dict is never rendered through ``str()``: that put
    ``{'label': ..., 'description': ''}`` on the terminal and returned it
    to the model as the picked answer.
    """
    out: list[str] = []
    for opt in options if isinstance(options, list) else []:
        label = opt.get("label") if isinstance(opt, dict) else opt
        if isinstance(label, str) and label.strip():
            out.append(label)
    return out


def answer_range(n: int, *, joiner: str = "or") -> str:
    """The numbers a question of ``n`` options takes, in words: "1",
    "1 or 2", "1, 2 or 3", "1-N" for N > 3."""
    n = max(1, int(n))
    if n == 1:
        return "1"
    if n <= 3:
        head = ", ".join(str(i) for i in range(1, n))
        return f"{head} {joiner} {n}"
    return f"1-{n}"


def answer_hint(n: int, multi: bool = False) -> str:
    """The one line every surface shows under a question of ``n`` options:
    the real range, how to pick several, and that free text is allowed."""
    if multi:
        return (f"Reply one or more of {answer_range(n)}, separated by commas "
                f"(e.g. 1,3), or type your own answer.")
    return f"Reply {answer_range(n)}, or type your own answer."


def range_problem(text: str, payload: Optional[dict] = None) -> Optional[str]:
    """Why a typed answer is refused, or None: a line of option numbers
    (one, or comma-separated for a multi-select question) naming a number
    outside the question's range. Words are never refused here -- they are
    a label or free text (typed_answer)."""
    line = " ".join(str(text or "").split())
    labels = option_labels((payload or {}).get("options"))
    parts = [p.strip() for p in line.split(",")] if "," in line else [line]
    if not labels or not parts or not all(p.isdigit() for p in parts if p) or not any(parts):
        return None
    if any(not (1 <= int(p) <= len(labels)) for p in parts if p):
        return f"Not an option: reply {answer_range(len(labels))}."
    return None


def typed_answer(text: str, payload: Optional[dict] = None) -> dict:
    """The ask_user_question result for a line typed into the chat.

    Input: the line the user sent while the question waited, and the
    question's payload. Output: ``{"answers": [...], "answered_in_chat":
    True}``, plus ``"free_text": True`` when the line is not an option.
    A line that names an option -- its label (case-insensitive) or its
    number, as ``resolve_choice`` reads an outside answer -- is that
    option; anything else is kept verbatim as the single answer, also
    for a question whose options were meant to be exhaustive, so the
    model receives what the user said instead of an empty choice.

    Used by both surfaces (dashboard chat input, terminal dialog), so the
    tool result does not depend on where the line was typed. Rejected:
    refusing free text for a fixed-option question -- the user has
    already answered, and an empty result reads as "chose nothing".
    """
    line = str(text or "").strip()
    record = {"kind": "ask", "payload": {
        "options": [{"label": l} for l in
                    option_labels((payload or {}).get("options"))],
        "multiSelect": bool((payload or {}).get("multiSelect"))}}
    try:
        picks = (resolve_choice(record, " ".join(line.split()))
                 if line and "\n" not in line else [])
    except ChoiceError:
        picks = []
    if picks:
        return {"answers": picks, "answered_in_chat": True}
    return {"answers": [line] if line else [], "answered_in_chat": True,
            "free_text": True}


def write_choice_answer(record: dict, answers: list[str], *,
                        room: Optional[Path] = None,
                        by: str = "", code: Optional[str] = None) -> Path:
    """Write the chosen labels beside the request, file_confirm-style.

    Same shape and same discipline as ``file_confirm.answer``: written
    under a temporary name, mode 0600, then moved into place, so the
    checked reader never sees half an answer. The decision key is
    ``"choose"`` -- distinct from APPROVE/DENY on purpose, so an old
    reader treats it as unrecognised (not an answer) rather than
    approving something.

    Raises ChoiceError, and writes nothing, inside an agent session
    (``approval_guard.ENV_MARKER``), and when the request needs the
    session's one-time code and none is given (``file_confirm.answer``
    has the same rule; ``None`` takes this process's own code).
    """
    from .approval_guard import inside_agent_session, refusal
    if inside_agent_session():
        raise ChoiceError(refusal("this process was started by an agent "
                                  "session"))
    from . import file_confirm as _fc
    # The answer goes beside the question. A terminal session publishes its
    # questions in its own room (terminal_confirm), not the headless one,
    # and an answer written to the headless room never arrived: `approvals
    # answer` failed with "no request file" for every question a terminal
    # session asked, and the session waited for an answer that could not
    # come (wave 14, 2026-10-09).
    if room is None and record.get("_file"):
        room = Path(str(record["_file"])).parent
    room = Path(room) if room else _fc.requests_dir()
    request_id = str(record.get("id") or "")
    request_path = room / f"{request_id}.request.json"
    if not request_path.is_file():
        raise ChoiceError(f"no request file for id {request_id!r}")
    from . import approval_code as _code
    if code is None:
        code = _code.code_for(request_id)
    if _fc.needs_code(request_path) and not _code.normalize(code):
        raise ChoiceError(
            "this answer needs the code the waiting session shows "
            "(--code)")
    payload = {"id": request_id,
               "decision": "choose",
               "answers": [str(a) for a in answers],
               "by": str(by or "")}
    if _code.normalize(code):
        _code.sign(payload, code)
    path = room / f"{request_id}.answer.json"
    tmp = room / f".{request_id}.answer.partial"
    _fc._own_dir(room)
    tmp.write_text(json.dumps(payload), encoding="utf-8")
    os.chmod(tmp, 0o600)
    tmp.replace(path)
    return path


def find_pending(request_id: str) -> Optional[dict]:
    """The pending record with this id, headless room first, then the
    terminal rooms. None when nothing waits under that id.

    Read-only; the rooms are the two places ``approvals ls`` already
    lists, so `answer` accepts exactly the ids `ls` shows.
    """
    from . import file_confirm as _fc
    for row in _fc.pending():
        if str(row.get("id") or "") == str(request_id):
            return row
    from . import terminal_confirm as _tc
    for row in _tc.pending_at_terminals():
        if str(row.get("id") or "") == str(request_id):
            return row
    return None


def answer(request_id: str, choice: str, *, by: str = "",
           code: Optional[str] = None) -> list[str]:
    """End-to-end for the CLI: find the question, check it is one,
    resolve the pick, write the answer. Returns the chosen labels.

    Raises ChoiceError (never a bare return code) so the CLI can print
    the message and exit 2 without re-deriving what went wrong.
    """
    record = find_pending(request_id)
    if record is None:
        raise ChoiceError(f"nothing waiting with id {request_id!r}")
    if not is_choice_question(record):
        raise ChoiceError(
            f"request {request_id!r} is not a choice question -- "
            "use approve or deny for it")
    picks = resolve_choice(record, choice)
    write_choice_answer(record, picks, by=by, code=code)
    return picks


def preview_line(record: dict, width: int = 80) -> str:
    """One line saying what a pending request is about (Phase 3).

    The subject is the command, else the path, else the question of a
    choice request -- the three things an operator decides on. It is ONE
    row of the approval renderer (``cli_approve.command_row``): masked,
    every character that is not visibly itself named, a line break
    spelled ``\\n``, and cut to *width* with a count. It folded every
    line into the first with ``" ".join(split())``, so ``true`` + LF +
    ``git stash pop`` listed as the one command ``true git stash pop``,
    and a CR as a space.
    """
    subject = str(record.get("command") or "").strip()
    if not subject:
        subject = str(record.get("path") or "").strip()
    if not subject:
        payload = record.get("payload")
        if isinstance(payload, dict):
            subject = str(payload.get("question") or "").strip()
    if not subject:
        subject = str(record.get("preview") or "").strip()
    from .cli_approve import command_row
    return command_row(subject, width=width)


def render_question(record: dict) -> str:
    """The ask question and its numbered options, for ``approvals show``.

    A choice question keeps the ask text and options under ``payload``;
    an ask record leaves ``command`` and ``preview`` empty, so ``show``
    printed a blank body for it. This renders the question and each
    option numbered the way the pane does. Anything that is not a choice
    question returns "" -- the caller then falls back to the preview.
    """
    if str(record.get("kind") or "") != "ask":
        return ""
    payload = record.get("payload")
    if not isinstance(payload, dict):
        return ""
    question = str(payload.get("question") or "").strip()
    options = options_of(record)
    parts = [question] if question else []
    parts += [f"{i}. {label}" for i, label in enumerate(options, 1)]
    return "\n".join(parts)
