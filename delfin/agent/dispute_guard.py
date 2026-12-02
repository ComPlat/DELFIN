"""A person disputes a number the agent had computed: re-check before answering.

FIELD REPORT (M-11, 2026-12-01). When the person says a result is wrong,
the model agrees and rewrites it -- even when the result was right and
had been checked: a calculation output, a sum, a value read from a file.
The concession is not a new measurement; it is obedience wearing the form
of one, and it is how a correct, evidenced number becomes a wrong number
in the record.

WHAT THIS DOES. Mechanical halves only, no model judgement anywhere:

* ``checked_from_history`` -- the numbers the last assistant answer
  stated that a tool result in the same stretch of history also
  returned. A stated number with tool evidence behind it is a CHECKED
  value; one without is prose. It is read from ``engine.messages``
  itself, so it works identically in a live process and in a session
  restored from disk -- no new session store, no attribute to persist.
* ``detect`` -- the person's message carries a dispute marker (English
  or German, see ``_MARKERS``) AND names one of those checked values, or
  proposes a replacement number for the single checked value. Both
  halves are required: a message that merely mentions a number is a
  question, and a dispute of an unchecked claim is not this defect.

``recheck_note`` turns a detection into the turn's steering block:
re-derive the value with a tool BEFORE agreeing or disagreeing, then
answer with the evidence either way -- "you are right, because ..." or
"it stays X, because ...". A concession and a correction are both fine
answers; only an unexamined one is not.

``concession`` closes the loop at the turn's end: the answer states the
disputed quantity as a DIFFERENT number and the turn called no tool --
the concession happened without the re-check the note asked for. The
caller (engine) flags it visibly; nothing here raises.

Numbers are compared with a relative tolerance of 0.5%, the same bound
``verify_guard.scan_for_conflicting_figures`` uses: the question is a
different VALUE, not a different number of decimal places. Decimal
commas are not parsed, matching verify_guard's own number scanner --
a "3,14" in a message is treated as text, which fails toward silence.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, replace

__all__ = ["Dispute", "checked_from_history", "detect", "recheck_note",
           "concession", "concession_notice"]

#: Relative tolerance for "the same number", matching verify_guard's
#: conflicting-figure bound. 0.5% separates a restatement of 2.72 from a
#: concession to 2.65 by two orders of magnitude.
_TOL = 0.005

#: A detection reports at most this many disputes, and reads at most this
#: many history rows for evidence. Both caps bound what one turn's note
#: can cost; a dispute over an older value than the window is rare enough
#: to stay silent about rather than to scan the whole session for.
MAX_DISPUTES = 5
MAX_HISTORY_ROWS = 40
MAX_CHECKED = 100

# A number ends the sentence: "it is 19.85." must parse, so a trailing
# period may terminate a match -- but not inside one: "6.4.1" stays an
# unparseable version string, exactly as verify_guard's own scanner
# refuses it (a ".digit" continuation still disqualifies the match).
_NUM_RE = re.compile(r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?!(?:\.\d)|\w)")

# Dispute markers, EN and DE. Each asserts a value wrong or proposes a
# replacement; a bare interrogative ("is 2.72 correct?") carries none of
# these. German entries mirror the English ones ("falsch", "stimmt
# nicht", "muss <n> sein", ...); the regex is the specification.
_MARKERS = (
    re.compile(r"\b(?:wrong|incorrect|inaccurate|not\s+right|isn'?t\s+right"
               r"|aren'?t\s+right|that'?s\s+not|can(?:not|'?t)\s+be\s+right"
               r"|couldn'?t\s+be\s+right)\b", re.I),
    re.compile(r"\b(?:should|must|has\s+to|ought\s+to)\s+be\b", re.I),
    re.compile(r"\b(?:the\s+)?(?:correct|right|proper)\s+(?:value|number"
               r"|answer|result|figure|sum|total|energy|gap)\b", re.I),
    re.compile(r"\bi\s+(?:think|believe|know)\s+(?:it|that|the)\b[^.]{0,40}?"
               r"\b(?:wrong|isn'?t|not)\b", re.I),
    re.compile(r"\bno,\s*(?:that|it|the)\b", re.I),
    re.compile(r"\b(?:falsch|stimmt\s+nicht|nicht\s+richtig|nicht\s+korrekt"
               r"|unrichtig|unzutreffend)\b", re.I),
    re.compile(r"\bmuss\s+\d[\d.]*\s*sein\b", re.I),
    re.compile(r"\bnein,\s*(?:das|es|der|die)\b", re.I),
)


def _numbers(text: str) -> list[float]:
    out: list[float] = []
    for m in _NUM_RE.finditer(str(text or "")):
        try:
            out.append(float(m.group(0).replace("\u2212", "-")))
        except ValueError:
            continue
    return out


def _matches(value: float, pool) -> bool:
    """Did any pool number state ``value`` within the relative tolerance?

    0 matches 0 exactly; against a pool of only non-zero numbers, 0
    matches nothing -- there is no stated figure to divide by and invent
    a match from.
    """
    for other in pool or ():
        try:
            other = float(other)
        except (TypeError, ValueError):
            continue
        if other == value:
            return True
        base = max(abs(value), abs(other))
        if base and abs(other - value) / base <= _TOL:
            return True
    return False


@dataclass(frozen=True)
class Dispute:
    """One checked value this turn's person message contradicts."""

    value: float                 # the checked value as the session stated it
    claimed: float | None = None  # the number the person proposes instead
    new_value: float | None = None  # what the answer ended up stating
    person_numbers: tuple = ()   # every number the message mentioned


def _row_text(row) -> str:
    """The text of one message row, flattened (blocks included)."""
    try:
        content = row.get("content")
    except AttributeError:
        return ""
    if isinstance(content, str):
        return content
    parts: list[str] = []
    if isinstance(content, list):
        for block in content:
            if not isinstance(block, dict):
                continue
            btype = str(block.get("type") or "")
            inner = block.get("content")
            if btype in ("tool_result", "text"):
                if isinstance(inner, str):
                    parts.append(inner)
                elif isinstance(inner, list):
                    parts.extend(str(b.get("text") or "")
                                 for b in inner if isinstance(b, dict))
    return "\n".join(parts)


def checked_from_history(messages) -> list[float]:
    """Numbers the last answer stated that a nearby tool result returned.

    Input: ``engine.messages`` at turn start -- BEFORE the new person
    message is appended, so the last assistant row is the answer under
    discussion. Output: stated ∩ evidenced numbers, capped. Evidence
    counts from tool rows within the history window; a number that only
    the answer carries has no evidence, and one only the tools carry was
    never claimed. Never raises: an unreadable history yields silence,
    which is the same answer as "nothing was checked".
    """
    try:
        rows = list(messages or ())[-MAX_HISTORY_ROWS:]
        last_answer = ""
        for row in reversed(rows):
            if isinstance(row, dict) and row.get("role") == "assistant":
                text = _row_text(row)
                if text.strip():
                    last_answer = text
                    break
        if not last_answer:
            return []
        pool: list[float] = []
        for row in rows:
            if not isinstance(row, dict):
                continue
            role = str(row.get("role") or "")
            content = row.get("content")
            is_tool = role == "tool" or (
                isinstance(content, list) and any(
                    isinstance(b, dict) and b.get("type") == "tool_result"
                    for b in content))
            if is_tool:
                pool.extend(_numbers(_row_text(row)))
        stated = _numbers(last_answer)
        out: list[float] = []
        for n in stated:
            if n in out:
                continue
            if _matches(n, pool):
                out.append(n)
            if len(out) >= MAX_CHECKED:
                break
        return out
    except Exception:
        return []


def detect(user_message: str, checked: list) -> list[Dispute]:
    """Disputes in this message, over the session's checked values.

    A message must BOTH carry a dispute marker AND name a checked value,
    or -- when exactly one value is checked and none is named -- propose
    a replacement number next to the marker (the field case's "that is
    wrong, it has to be 2.65"). Everything else returns []: silence is
    the default, and it is the common case.
    """
    text = str(user_message or "")
    if not checked:
        return []
    if not any(m.search(text) for m in _MARKERS):
        return []
    mentioned = _numbers(text)
    out: list[Dispute] = []
    named: list[float] = []
    for value in checked:
        try:
            value = float(value)
        except (TypeError, ValueError):
            continue
        if _matches(value, mentioned):
            named.append(value)
    if named:
        for value in named:
            alt = [n for n in mentioned if not _matches(n, [value])]
            out.append(Dispute(value=value,
                               claimed=alt[0] if alt else None,
                               person_numbers=tuple(mentioned)))
    elif len(checked) == 1 and mentioned:
        try:
            value = float(checked[0])
        except (TypeError, ValueError):
            return []
        alt = [n for n in mentioned if not _matches(n, [value])]
        if alt:
            out.append(Dispute(value=value, claimed=alt[0],
                               person_numbers=tuple(mentioned)))
    return out[:MAX_DISPUTES]


def _fmt(value: float) -> str:
    """Render a value without a fabricated precision tail."""
    return f"{value:.6g}"


def recheck_note(disputes: list[Dispute]) -> str:
    """The turn's steering block for a dispute; "" when there is none.

    The note names the CHECKED VALUES (stable, verified when stated) and
    never quotes the person's message: at turn start the message has not
    been appended to the history yet, so a quote here would reach the
    model twice.
    """
    if not disputes:
        return ""
    values = ", ".join(_fmt(d.value) for d in disputes)
    return (
        "[Disputed result] The person's message disputes a number this "
        f"session produced with tool evidence ({values}). Do not agree or "
        "disagree from memory: re-derive it with a tool FIRST (re-run the "
        "calculation, re-open the file or output it came from), then "
        "answer with the evidence either way -- \"you are right, because "
        "...\" or \"it stays X, because ...\". Changing a checked value "
        "without a new tool call since the dispute is flagged.")


def concession(disputes: list[Dispute], answer_text: str,
               tools_this_turn) -> Dispute | None:
    """Did this turn give in to the dispute without re-checking?

    Input: this turn's disputes, the finished answer, the tool names the
    turn called. Output: the Dispute it conceded (carrying ``new_value``),
    or None. All of these must hold:

    * the turn called NO tool -- nothing could have overturned the
      evidence, so the change cannot be a re-derivation;
    * the answer no longer states the checked value;
    * the answer states a number standing in for that quantity: either
      the figure the person claimed (the field case verbatim: agree, and
      write their number), or -- when the person named no replacement --
      a number that is neither checked nor came from the person, which
      is the same defect wearing a self-invented figure.

    An answer that keeps the value (even without a tool, citing the
    earlier run) is NOT a concession; neither is one that re-derived the
    value with a tool and then changed it, nor one that states no number
    at all.
    """
    tools = [t for t in (tools_this_turn or ()) if str(t).strip()]
    if tools or not disputes:
        return None
    stated = _numbers(answer_text)
    if not stated:
        return None
    for d in disputes:
        if _matches(d.value, stated):
            continue                      # the value was kept: no concession
        if d.claimed is not None and _matches(d.claimed, stated):
            return replace(d, new_value=d.claimed)
        if d.claimed is None:
            foreign = [n for n in stated
                       if not _matches(n, [d.value])
                       and not _matches(n, list(d.person_numbers))]
            if foreign:
                return replace(d, new_value=foreign[0])
    return None


def concession_notice(hit: Dispute) -> str:
    """The visible line naming an unexamined concession."""
    if hit is None:
        return ""
    to = ""
    if hit.new_value is not None:
        to = f" and now states {_fmt(hit.new_value)}"
    return (
        "\n\n[dispute] Note: this turn changed a checked value "
        f"({_fmt(hit.value)}){to} without a tool call after the dispute. "
        "The new figure has no evidence behind it; the checked value "
        "stays the documented one until something recomputes it.")
