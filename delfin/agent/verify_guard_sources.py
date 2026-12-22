"""Where each number a tool returned came from: file and line.

Part of the provenance half of :mod:`delfin.agent.verify_guard`: the guard
already decides WHETHER a figure an answer states was produced this turn
(``record_tool_numbers`` / ``scan_for_unsourced_quantities``). This module
carries the other half of the same question — WHERE it was produced — so
the finished answer can point at the output file and line instead of
leaving the reader to search for it.

Nothing here decides whether a figure is acceptable. It records the place
of numbers the recording path already sees, and renders one terse block at
the end of an answer that states them. A number that cannot be placed is
named as untraced in that same block, because a reader cannot tell a
quoted energy from a remembered one otherwise.
"""

from __future__ import annotations

import contextvars as _contextvars
import re
from dataclasses import dataclass
from typing import Optional

from .benchmark import numbers_in
from .verify_guard_evidence import _PATHS_IN_TEXT_RE
from .verify_guard_quantities import _QUANTITY_PATTERNS, _claim_readings
from .verify_guard_scoping import _is_hedged

#: How many placed numbers one answer's block lists. An answer with more
#: figures than this has a table in it, and a block that repeats the table
#: is noise; the bound keeps the block shorter than the answer.
MAX_SOURCES = 8

#: A ``read_file`` result numbers its lines as ``"<n>  <text>"`` (the
#: client's ``_execute_read_file`` joins ``f"{start + i + 1}  {line}"``,
#: api_client.py:20100). Parsing that prefix recovers the line in the FILE
#: rather than the line of the tool result, which is the only number a
#: reader can navigate to.
_NUMBERED_LINE_RE = re.compile(r"^(\d{1,7}) {1,2}\S")

#: A ``grep_file`` result numbers its hits as ``"<path>:<n>: <text>"``
#: (the client's grep joins ``f"{rel_match}:{i + 1}: {line}" — see
#: api_client.py:21623). A hit carries the FILE's own line and the path
#: it was read from, so both are parsed back off the hit itself; the
#: file's numbering outranks the line of the result body, which a JSON
#: snapshot merely displays.
_GREP_HIT_RE = re.compile(
    r"^(?P<path>[^\s:]+\.[A-Za-z0-9_.]+):(?P<line>\d{1,7}): (?P<text>\S.*)$")


@dataclass(frozen=True)
class NumberSource:
    """One number a tool returned, and the place it was read from."""

    value: float
    where: str      # "pyridine.out" or "" when the call named no path
    line: int       # the line in that file, 0 when the result had none
    tool: str = ""

    def reference(self) -> str:
        """The terse form put in the answer: ``pyridine.out:1288``."""
        if not self.where:
            return self.tool or "a tool result"
        return f"{self.where}:{self.line}" if self.line else self.where


#: Per TURN, like every other evidence ledger in this framework: carried
#: over, a stale line would be attached to a later, unrelated figure.
_number_sources: "_contextvars.ContextVar[Optional[list[NumberSource]]]" = (
    _contextvars.ContextVar("delfin_number_sources", default=None))


def reset_number_sources() -> None:
    """Forget where the previous turn's numbers were. Never raises."""
    try:
        _number_sources.set(None)
    except Exception:  # best-effort: a contextvar reset fails only in a broken
        pass           # context, and the next turn's reset clears it anyway


def number_sources() -> list[NumberSource]:
    """Every number this turn's tools returned, with its place."""
    try:
        return list(_number_sources.get() or ())
    except Exception:  # best-effort: an unread pool makes a figure read as
        return []      # untraced, never makes an untraced figure look sourced


def _path_of(source: str) -> str:
    """The file a tool call named, as a basename safe to print.

    ``source`` is the rendering of the call's arguments, so the path is
    lifted with the same regex the keyed-values witness uses — a second
    path grammar here would disagree with it about what a path is.
    """
    text = str(source or "")
    match = re.search(r'"(?:path|file_path|file)"\s*:\s*"([^"]+)"', text)
    if match:
        text = match.group(1)
    paths = _PATHS_IN_TEXT_RE.findall(text)
    chosen = paths[-1] if paths else ""
    if not chosen:
        match = re.search(r"'?(?:path|folder|file)'?\s*:\s*'([^']+)'", text)
        chosen = match.group(1) if match else ""
    if not chosen:
        return ""
    parts = chosen.replace("\\", "/").rstrip("/").split("/")
    return parts[-1] if parts else ""


def record_number_sources(output, *, source: str = "",
                          tool: str = "") -> int:
    """Take each number out of one tool result, with the line it sat on.

    ``output`` is the text the model was given, so for a ``read_file``
    result the lines already carry the FILE's own numbering and it is
    parsed back off. For any other result the line is the line of the
    result, which is still the place the reader can find it.

    Returns how many were kept. Never raises: this is an observation, and
    a provenance record that can break a turn is worse than a missing one.
    """
    try:
        pool = _number_sources.get()
        if pool is None:
            pool = []
            _number_sources.set(pool)
        where = _path_of(source)
        added = 0
        for index, raw_line in enumerate(str(output or "").split("\n"), 1):
            grep_hit = _GREP_HIT_RE.match(raw_line)
            line_where, text = where, raw_line
            if grep_hit:
                # A grep hit is the file's own line, numbered by the file:
                # parse the path and the line off the hit itself, the same
                # way a read_file's numbered prefix is parsed back off.
                # The hit's path holds for that hit only: a later line of
                # the same result is not from the file the hit named.
                line_where = _path_of(grep_hit.group("path")) or where
                line = int(grep_hit.group("line"))
                text = grep_hit.group("text")
            else:
                match = _NUMBERED_LINE_RE.match(raw_line)
                line = int(match.group(1)) if match else index
                if match:
                    text = raw_line[match.end(1):]
            # The numbering prefix is the place, not a returned value: kept
            # in the pool, a figure equal to a line number would be cited
            # as read from that line.
            for value in numbers_in(text):
                pool.append(NumberSource(value=value, where=line_where,
                                         line=line, tool=tool))
                added += 1
                if len(pool) >= 20_000:
                    return added
        return added
    except Exception:  # best-effort: an observation pool
        return 0


def _tolerance(value: float) -> float:
    """The reach a figure is matched to a returned number within.

    The guard's own, copied deliberately rather than imported: it lives in
    the body of ``verify_guard_quantities._grounded_in_observations`` and
    the two must agree, or a figure the guard calls grounded would come
    back unplaced. Relative, with an absolute floor so a near-zero energy
    is not matched against every other near-zero one.
    """
    return max(abs(value) * 1e-4, 5e-3)


def place(value: float, *, pool: Optional[list[NumberSource]] = None
          ) -> Optional[NumberSource]:
    """The source of a number the answer states, or None if no tool had it.

    The match is a number WITH a tolerance, not a run of digits: a rounded
    quote (``-1234.57`` for ``-1234.5678``) still finds its line, which is
    the case a reader hits most often. Of the numbers within reach the
    nearest is cited, so two energies a millihartree apart do not
    collapse onto one reference.
    """
    try:
        entries = number_sources() if pool is None else pool
        reach = _tolerance(value)
        best: Optional[NumberSource] = None
        best_key: tuple[float, bool] = (0.0, False)
        for entry in entries:
            diff = abs(entry.value - value)
            if diff <= reach:
                # The NEAREST returned number, a placed line before a bare
                # tool result at the same distance: the first one within
                # reach would cite an early SCF iteration for a quoted
                # final energy that sits a few lines below it.
                key = (diff, not entry.where)
                if best is None or key < best_key:
                    best, best_key = entry, key
        return best
    except Exception:  # best-effort: a failed lookup reports untraced, which is
        return None    # the honest answer for a figure that could not be placed


def _claims_in_answer(text: str):
    """``(written figure, its readings)`` for each quantity the answer states.

    Reuses the guard's own unit patterns and precision reading, so this
    names exactly the figures the quantity guard judges — a provenance
    block about a different set of numbers than the guard checks would let
    the two disagree about one answer.
    """
    body = str(text or "")
    found: list[tuple[str, list[tuple[float, float]]]] = []
    for _unit, pattern in _QUANTITY_PATTERNS:
        for match in pattern.finditer(body):
            if _is_hedged(body, match.start(), match.end()):
                continue
            written = " ".join(match.group(0).split())
            readings = _claim_readings(written)
            if readings:
                found.append((written, readings))
    return found


def answer_sources(text: str) -> str:
    """The block appended to an answer, or "" when it states no figure.

    Terse by construction: one line, one entry per figure, the figure as
    the answer wrote it and the reference after an arrow. A figure no tool
    returned this turn is named ``untraced`` in the same list rather than
    in a second warning, so the reader reads one statement about one
    answer instead of two that might disagree.

    An answer with no physical quantity in it returns "" and is therefore
    byte-identical to what it was before this module existed.
    """
    try:
        claims = _claims_in_answer(text)
        if not claims:
            return ""
        entries: list[str] = []
        untraced = False
        seen: set[str] = set()
        for written, readings in claims:
            if written.lower() in seen:
                continue
            seen.add(written.lower())
            placed = None
            for value, _quantum in readings:
                placed = place(value)
                if placed is not None:
                    break
            if placed is not None:
                entries.append(f"{written} → {placed.reference()}")
            else:
                untraced = True
                entries.append(f"{written} → untraced")
            if len(entries) >= MAX_SOURCES:
                break
        if not entries:
            return ""
        block = "\n\nSources: " + "; ".join(entries)
        if untraced:
            block += ("\n(untraced: no tool result of this turn carried that "
                      "figure — treat it as an estimate.)")
        return block
    except Exception as exc:  # fail CLOSED: say the block could not be built
        # Returning "" here would read as "this answer states no figure",
        # which is the one thing an answer full of figures is not. The
        # reader is told the provenance could not be determined instead.
        return ("\n\nSources: could not be determined this turn "
                f"({type(exc).__name__}) — treat every figure above as "
                "untraced.")
