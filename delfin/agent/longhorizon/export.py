"""Export one live session's stored records as a replay transcript.

A live long-horizon run writes its own session records through three real
writers — :func:`tool_trace.record`, :func:`turn_metrics.record` and
:func:`compaction_log.record_compaction` — into the attempt's own home. The
F2 metrics are produced from a *transcript* (see :mod:`replay`), which is
what CI replays. That left the two halves disconnected: a live run produced
records, CI produced metrics, and nothing turned one into the other. This
module is that bridge, and it exists so a live run can be graded by exactly
the same path CI uses.

    records in ``<home>``            ->  transcript (this module)
    transcript                       ->  replay.replay -> metrics.measure
    metrics                          ->  lh_metrics_accept.py (the verdict)

The event shape is the one :mod:`replay` documents and its writers accept::

    {"kind": "turn",  ...turn_metrics.record kwargs}
    {"kind": "tool",  tool=..., input=..., ...}
    {"kind": "compaction", compaction_kind=..., messages_compacted=..., ...}

Three rules this module keeps, all of them the reducer's own:

**A field the writer would reject is not passed.** ``replay._writer_kwargs``
is imported rather than copied, so "what a writer accepts" has one
definition. A stored record carries more than its writer takes — ``ts``,
attribution columns on a turn, ``state_block_sections``/``lost`` on a
compaction. Passing those would make :func:`replay.replay` skip the whole
event, so they are dropped from the event AND named in ``dropped_fields``,
once per kind. Nothing vanishes silently; nothing is invented.

**Missing is reported, never guessed.** A store that is not there, a line
that will not parse, a record with no ``ts`` (so it cannot be placed in
order) — each is one entry in ``skipped_events`` with its reason. An empty
transcript is the result of having read no records, and it says so.

**Absolute timestamps cannot survive the round trip.** The writers stamp
wall-clock ``ts`` and accept no ``ts`` argument, so re-emitting an event
gives it the time of the grading, not of the session. Order is preserved
(that is what the reducers use ``ts`` for when they rank records, and what
places a compaction boundary between the right calls); ``wall_time_s``
therefore measures the replay, not the original session. This is stated
here because it is the one number a reader could otherwise mistake for a
measurement of the live run.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import replay as _replay

#: Store sub-directory (under the state root) -> transcript event kind.
#: The order here is the read order, and it is the tie-break when two
#: records carry the same ``ts``: a turn starts a round, the tool calls
#: come out of it, and a compaction is recorded when it happens. The
#: reducers sort by ``ts``; this only decides exact ties.
_STORES: tuple[tuple[str, str], ...] = (
    ("turn_metrics", "turn"),
    ("tool_traces", "tool"),
    ("compaction_log", "compaction"),
)

#: Transcript key -> writer parameter, per kind, for the one place where
#: the event shape and the writer's argument differ. ``replay._emit``
#: applies the same mapping; see its ``tool`` branch.
_KEY_MAP: Dict[str, Dict[str, str]] = {
    "tool": {"input": "tool_input"},
}


def state_root_for(home: "Path | str") -> Path:
    """The ``.delfin`` state root holding the stores for ``home``.

    ``home`` is the directory the run was given as its home, so the root is
    ``home/.delfin`` — the layout the writers use (``tool_trace._DIR`` is
    ``Path.home()/".delfin"/"tool_traces"``). A caller that already holds
    the state root itself (a copy of ``.delfin``, a redirected store) is
    recognised by its own sub-directories rather than by its name, so this
    answers for both without asking the caller to know which one it has.
    """
    root = Path(home).expanduser()
    nested = root / ".delfin"
    if nested.is_dir():
        return nested
    if any((root / name).is_dir() for name, _ in _STORES):
        return root
    # Neither looked right: report the nested path, which is the layout the
    # writers produce, so the caller's error message names the place the
    # records would have been.
    return nested


def _jsonl_rows_with_reasons(path: Path) -> tuple[List[Dict[str, Any]], List[str]]:
    """Parsed rows plus one reason per unreadable line.

    Deliberately not ``context_tracker._read_jsonl``: that one is
    module-private to the context tracker, caps at its own ``_MAX_ENTRIES``
    (a live long-horizon session has more records than that, and dropping
    the head would silently shorten the session it is grading), and
    ``continue``s past a bad line. A reason per line is the whole point
    here — a lost record has to be reportable, not quiet.
    """
    rows: List[Dict[str, Any]] = []
    bad: List[str] = []
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        return [], [f"unreadable: {exc}"]
    for lineno, line in enumerate(text.splitlines(), start=1):
        line = line.strip()
        if not line:
            continue
        try:
            row = json.loads(line)
        except ValueError as exc:
            bad.append(f"{path.name}:{lineno}: not JSON ({exc})")
            continue
        if not isinstance(row, dict):
            bad.append(f"{path.name}:{lineno}: not an object")
            continue
        rows.append(row)
    return rows, bad


def _to_event(kind: str, record: Dict[str, Any]) -> tuple[Optional[Dict[str, Any]],
                                                          List[str],
                                                          Optional[str]]:
    """One stored record -> ``(event, dropped field names, skip reason)``.

    The accepted-parameter split comes from ``replay._writer_kwargs``, so an
    event built here cannot name a field the replay would reject. ``ts`` is
    dropped like any other field the writer has no parameter for: it is what
    orders the merge below, and it is not reproducible through a writer.
    """
    from delfin.agent import compaction_log, tool_trace, turn_metrics

    body = {k: v for k, v in record.items() if k != "session"}
    compaction_kind: Optional[str] = None
    if kind == "compaction":
        # ``kind`` is the compaction's own name AND the transcript's dispatch
        # key. In the transcript the writer's value travels as
        # ``compaction_kind``: replay._emit pops that name and puts it back
        # as the writer's required ``kind`` (replay.py: "the compaction KIND
        # is a distinct transcript key so it does not collide with the
        # event-dispatch kind"). A record written before the field existed
        # gets the writer's own fallback, "auto".
        compaction_kind = str(body.pop("kind", None) or "auto")
    writer = {"turn": turn_metrics.record,
              "tool": tool_trace.record,
              "compaction": compaction_log.record_compaction}[kind]
    kw, unknown = _replay._writer_kwargs(writer, body, _KEY_MAP.get(kind, {}))
    if compaction_kind is not None:
        # ``record_compaction`` requires ``kind``; the transcript supplies it
        # through ``compaction_kind`` at replay time, so it is not "missing"
        # here — but it must not be dropped silently either.
        kw["kind"] = compaction_kind
        unknown = [u for u in unknown if u != "kind"]
    # A required keyword-only argument with neither a stored value nor a
    # documented replay-side mapping would make the writer raise; that is a
    # skip with a reason, not a crashed export.
    missing = [name for name in _signature_required(writer) if name not in kw]
    if missing:
        return None, sorted(unknown), (
            f"required field(s) missing: {', '.join(sorted(missing))}")
    event = {"kind": kind, **kw}
    if compaction_kind is not None:
        # The writer's ``kind`` travels as the transcript's ``compaction_kind``
        # so it does not collide with the dispatch key.
        event.pop("kind", None)
        event = {"kind": "compaction", "compaction_kind": compaction_kind,
                 **{k: v for k, v in kw.items() if k != "kind"}}
    return event, sorted(unknown), None


def _signature_required(writer: Any) -> Dict[str, Any]:
    """Keyword parameters the writer requires, beyond the session id."""
    import inspect

    try:
        params = inspect.signature(writer).parameters
    except (TypeError, ValueError):
        return {}
    return {name: p for name, p in params.items()
            if p.kind is inspect.Parameter.KEYWORD_ONLY
            and p.default is inspect.Parameter.empty}


def read_records(home: "Path | str", session_id: str) -> Dict[str, Any]:
    """Export ``session_id``'s records from ``home`` as a transcript.

    Returns::

        {
          "session_id": str,
          "state_root": str,          # which root the stores were read from
          "events": [event, ...],     # in session order, ts ascending
          "skipped_events": [{"source": str, "reason": str, "record": ...}],
          "dropped_fields": {kind: [field, ...]},
          "counts": {kind: int, ...},
          "requests_ignored": int,    # per-request rows, not turn records
        }

    ``events`` is the transcript :func:`replay.replay` accepts.
    ``skipped_events`` names every record that could not be exported and
    why; a store that is absent contributes one entry saying so, so "no
    records" is never indistinguishable from "looked in the wrong place".
    """
    session = str(session_id or "")
    root = state_root_for(home)
    out: Dict[str, Any] = {
        "session_id": session,
        "state_root": str(root),
        "events": [],
        "skipped_events": [],
        "dropped_fields": {},
        "counts": {kind: 0 for _, kind in _STORES},
        "requests_ignored": 0,
    }
    if not session:
        out["skipped_events"].append(
            {"source": "session", "reason": "no session id given", "record": None})
        return out

    # (ts, store order, position in store) -> a stable total order. A record
    # without a usable ts cannot be placed in the session, so it is skipped
    # rather than appended somewhere arbitrary: the reducers read position as
    # time, and a guessed position would move a compaction boundary.
    ordered: List[tuple[float, int, int, Dict[str, Any]]] = []
    for order, (store, kind) in enumerate(_STORES):
        directory = root / store
        # `<sid>.jsonl` holds the session's records. turn_metrics also writes
        # `<sid>.requests.jsonl` (one row per HTTP request); counting those as
        # turns would double every token, so they are counted apart and said.
        if not directory.is_dir():
            out["skipped_events"].append(
                {"source": store,
                 "reason": f"store directory not found: {directory}",
                 "record": None})
        path = directory / f"{_store_safe(store, session)}.jsonl"
        if not path.is_file():
            if directory.is_dir():
                out["skipped_events"].append(
                    {"source": store,
                     "reason": f"no records for session {session!r}: {path.name}",
                     "record": None})
            out["dropped_fields"].setdefault(kind, [])
            continue
        rows, bad = _jsonl_rows_with_reasons(path)
        for reason in bad:
            out["skipped_events"].append(
                {"source": store, "reason": reason, "record": None})
        if store == "turn_metrics":
            req = directory / f"{_safe(session)}.requests.jsonl"
            if req.is_file():
                req_rows, _ = _jsonl_rows_with_reasons(req)
                out["requests_ignored"] = len(req_rows)
        dropped: set = set()
        for pos, record in enumerate(rows):
            ts = record.get("ts")
            try:
                ts_f = float(ts)          # type: ignore[arg-type]
            except (TypeError, ValueError):
                out["skipped_events"].append(
                    {"source": store,
                     "reason": f"record has no usable ts ({ts!r}), cannot be "
                               f"placed in session order",
                     "record": record})
                continue
            event, unknown, reason = _to_event(kind, record)
            if reason:
                out["skipped_events"].append(
                    {"source": store, "reason": reason, "record": record})
                continue
            dropped.update(unknown)
            ordered.append((ts_f, order, pos, event))  # type: ignore[arg-type]
        out["dropped_fields"][kind] = sorted(dropped)

    ordered.sort(key=lambda item: (item[0], item[1], item[2]))
    out["events"] = [event for _, _, _, event in ordered]
    for _, kind in _STORES:
        out["counts"][kind] = sum(
            1 for _, _, _, event in ordered if event["kind"] == kind)
    return out


def _safe(session: str) -> str:
    """``tool_trace._safe`` / ``turn_metrics._safe`` verbatim.

    Kept in step with those two writers on purpose: a reader that sanitised
    differently would look for a file nothing writes. The THIRD writer,
    ``compaction_log._log_path``, sanitises differently (no ``.`` allowed, no
    80-character cap, ``"session"`` fallback) -- measured, not assumed: for a
    session id containing a dot the two rules give different names, so the
    compaction store is named through ``_store_safe`` below.
    """
    s = "".join(c if (c.isalnum() or c in "-_.") else "_"
                for c in (session or "default"))
    return s[:80] or "default"


def _store_safe(store: str, session: str) -> str:
    """The filename stem ``store`` uses for ``session``, by that store's own
    rule.

    ``turn_metrics`` and ``tool_traces`` share one rule (``_safe``);
    ``compaction_log`` has its own (``_log_path``: every character outside
    ``[A-Za-z0-9-_]`` becomes ``_``, dots included; no length cap; empty
    falls back to ``"session"``). A dotted session id -- ``bench lh``
    accepts whatever id the run carried, and model names as session suffixes
    are common -- therefore names its compaction file differently from its
    turn file, and one shared sanitiser would read turns and tool calls but
    silently find no compactions.

    The writers' own helpers are not called here: ``compaction_log._log_path``
    calls ``ensure_dir`` on its store as a side effect, and an exporter has no
    business creating a directory it is about to read. The rules are mirrored
    and the round-trip tests pin them against the real writers.
    """
    if store != "compaction_log":
        return _safe(session)
    s = "".join(c if c.isalnum() or c in "-_" else "_"
                for c in session)
    return s or "session"
