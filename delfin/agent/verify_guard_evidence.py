"""What the tools actually returned this turn.

Part of :mod:`delfin.agent.verify_guard`, which re-exports every
name here; this module is one claim kind's half of the guard.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any
from typing import Optional
import contextvars as _contextvars
import re


# ---------------------------------------------------------------------------
# What the tools actually returned this turn
# ---------------------------------------------------------------------------
#
# The turn-level gate below used to read: any lookup tool ran, or any
# calculation-output-like file was observed, therefore nothing is flagged.
# Measured on the shipped scanner:
#
#     3 flags | Die Messung ergab 2.31 eV für S1, 3.90 eV für S2 …
#     0 flags | ... with evidence_tools_used={"read_document"}
#
# One read of one unrelated spreadsheet exempted every energy in the
# answer. That is the same defect the office ledger was built to close on
# the other side of the house, and it has the same repair: a claim is
# grounded when the FIGURE appears in what a tool returned, not when some
# tool ran at all.
#
# The office ledger takes its figures from result dicts on purpose --
# never from rendered prose, so two readings of the same facts cannot
# disagree. Here there is no dict: the evidence for "2.31 eV" is the text
# of an ORCA output the agent read, and that text IS the primary source
# rather than a rendering of one.
#
# Bounded twice over. Only the head of a tool result is scanned, and only
# so many numbers are kept, because an .out file is megabytes and this
# module has already had one incident where a single long line made the
# grounding scan take minutes.
_TOOL_OUTPUT_SCAN_CHARS = 200_000


MAX_OBSERVED_NUMBERS = 5000


_OBSERVED_NUMBER_RE = re.compile(r"(?<![\w.])[-+−]?\d+(?:\.\d+)?(?![\w.])")


_observed_numbers: "_contextvars.ContextVar[Optional[list[float]]]" = (
    _contextvars.ContextVar("delfin_observed_numbers", default=None))


# Whether this pool can answer "the tools did NOT return that number".
# A tool result reaches the recorder as a HEAD slice, so a truncated one
# leaves the pool with a hole in it of unknown size -- and absence from a
# pool with a hole is not evidence of anything. This is the same rule the
# rest of the framework already runs on: unobserved is not zero.
_observed_complete: "_contextvars.ContextVar[bool]" = (
    _contextvars.ContextVar("delfin_observed_complete", default=True))


_SIBLING_CACHE: dict[str, tuple[float, list[Path]]] = {}


_SIBLING_TTL_S = 60.0


_SIBLING_MAX = 12


# ---------------------------------------------------------------------------
# The same numbers again, but keyed — so two of them can be compared
# ---------------------------------------------------------------------------
#
# The pool above answers "did any tool return this number". It cannot
# answer the question the field case turned on: DELFIN had already
# computed beta_HRS and stored it, the agent computed its own, the two
# disagreed by up to 47%, and BOTH were in the pool — so both were
# correctly "grounded" and the contradiction was invisible. Grounded and
# wrong is the case none of the other scanners can express.
#
# What makes it decidable is that the two numbers carry the same NAME for
# the same RECORD. `beta_HRS_au` for folder `…BAF1_C_119` was 171232.01
# when read out of DELFIN_Data.json and 180721.43 when read back out of
# the CSV the agent produced. No model judgement is needed to see that;
# it is two floats and a tolerance.
#
# Bounded like its sibling, and for the same reason: a run over 404
# folders would otherwise carry 404 × every field.
MAX_KEYED_VALUES = 4000


# `"field": 12.3` in a JSON-ish result. Deliberately regex and not a JSON
# parse: the result arrives as a HEAD slice and is usually not valid JSON
# by the time it gets here.
_JSON_FIELD_RE = re.compile(
    r'"([A-Za-z_][A-Za-z0-9_]{2,40})"\s*:\s*'
    r'(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)')


# A record id: the longest path segment that looks like a calculation
# folder, or a CSV's first column.
_PATH_SEGMENT_RE = re.compile(r"[A-Za-z0-9][\w.+-]{3,}")


#: A path inside free text or a rendered argument dict: segments that
#: stop at whitespace, quotes, brackets and commas.
_PATHS_IN_TEXT_RE = re.compile(r"(?:/[^\s'\"{}\[\],]+)+")


_keyed_values: "_contextvars.ContextVar[Optional[dict]]" = (
    _contextvars.ContextVar("delfin_keyed_values", default=None))


def _witness_of(source: str) -> str:
    """Which artifact a value came out of.

    A contradiction is between two WITNESSES, never between two readings
    of the same one. Without this the guard fired on the most ordinary
    thing an agent does: read a config, change a setting, read it back —
    ``timeout`` 30 then 60, same file, reported as a conflict. Two
    readings of one file at two times are a history, not a disagreement.
    """
    text = str(source or "")
    match = re.search(r'"(?:path|file_path|file)"\s*:\s*"([^"]+)"', text)
    if match:
        return match.group(1)
    # A shell call: the artifact is whichever path the command names.
    paths = re.findall(r"[\w./+-]*/[\w./+-]+|\b[\w-]+\.(?:csv|json|out|txt)\b",
                       text)
    return paths[-1] if paths else text[:80]


def reset_keyed_values() -> None:
    """Per turn, like every other evidence ledger in this module."""
    _keyed_values.set(None)
    # The provenance pool is per turn for the same reason: a line carried
    # over would be attached to a later, unrelated figure. Reset here
    # because the engine's turn boundary already calls THIS function, so
    # the pool is cleared without the turn path learning a second call.
    try:
        from . import verify_guard_sources as _sources
        _sources.reset_number_sources()
    except Exception:  # best-effort: a stale pool would add a wrong line, but
        pass           # only until the next reset; it decides no verdict


def _record_id(source: str) -> str:
    """Which record a result is about, from the path it came from.

    The deepest path segment that is not a generic container. Two files
    under one calculation folder describe the same record, which is what
    lets a value read from `<folder>/DELFIN_Data.json` be compared with
    one read back from a table row keyed on `<folder>`.
    """
    text = str(source or "").replace("\\", "/")
    # The source is usually the rendering of the call's arguments --
    # "{'folder': '/tmp/x/spectra/dye_a'}" -- not a bare path. Split on
    # "/" alone, the deepest segment arrives as "dye_a'}" and fails the
    # segment pattern, so the PARENT was taken as the record: three runs
    # under spectra/ were keyed as one, and the verifier reported their
    # honest differences as one record contradicting itself (2026-09-11).
    # The paths are lifted out of the text first, and the last one -- the
    # call's primary argument in practice -- is the record's.
    paths = _PATHS_IN_TEXT_RE.findall(text)
    parts = [p for p in (paths[-1] if paths else text).split("/") if p]
    for part in reversed(parts):
        if "." in part and part.rsplit(".", 1)[-1].isalpha():
            continue                       # a file name, not the record
        if part.lower() in {"esd", "output", "results", "data", "tmp",
                            "calc", "archive", "home", "opt", "freq"}:
            continue
        if _PATH_SEGMENT_RE.fullmatch(part):
            return part
    return ""


def record_keyed_values(output: Any, *, source: str = "") -> int:
    """Record `field -> value` pairs, scoped to the record they describe.

    Two shapes, because the two sides of the field case arrived in two
    shapes: JSON fields out of a stored result file, and CSV rows out of
    a table the agent had just written. Never raises; anything it cannot
    parse it simply does not record, which fails toward silence.
    """
    try:
        pool = _keyed_values.get()
        if pool is None:
            pool = {}
            _keyed_values.set(pool)
        body = str(output or "")[:_TOOL_OUTPUT_SCAN_CHARS]
        # WHERE the numbers sat, not only that they were returned. Rides
        # on this call because it is the one place the engine hands over
        # both the text the model saw and the call that produced it, so
        # the answer can name a file and line without the recording path
        # being taught a second time. Before the keyed-values cap: a full
        # keyed pool must not turn every later figure untraced. Lazy
        # import: this module is the base the provenance half reads from,
        # and a module-level import would close the cycle.
        try:
            from . import verify_guard_sources as _sources
            _sources.record_number_sources(body, source=source)
        except Exception:  # best-effort: a lost place makes an answer say
            pass           # untraced, never a wrong file:line
        if len(pool) >= MAX_KEYED_VALUES:
            return 0
        added = 0

        witness = _witness_of(source)

        def _add(record: str, field: str, raw: str) -> None:
            nonlocal added
            if not record or len(pool) >= MAX_KEYED_VALUES:
                return
            if field in _ENVELOPE_FIELDS:
                return
            try:
                value = float(raw)
            except ValueError:
                return
            entries = pool.setdefault((record, field), [])
            # One witness saying the same thing twice is one statement.
            # The loose pass below re-reads bodies the JSON pass already
            # read, and a duplicate there is noise, not a second opinion.
            if (value, witness) in entries:
                return
            entries.append((value, witness))
            added += 1

        # Fields already keyed to exactly one record, captured BEFORE this
        # call adds any. See _record_recomputed_values.
        known = _single_record_fields(pool)

        json_record = _record_id(source)
        for m in _JSON_FIELD_RE.finditer(body):
            _add(json_record, m.group(1), m.group(2))

        added += _record_csv_rows(body, _add)
        if not _reads_an_artifact(witness):
            # ONLY for output that came out of a COMPUTATION. Output read
            # from a file is about whatever record that file belongs to,
            # and borrowing the record from elsewhere attributes one
            # calculation's figure to another: measured, `energy` tailed
            # out of an unrelated log was reported as disagreeing with a
            # stored `energy`. Both halves of that are needed — a shell
            # read of another folder's file yields no record id either.
            added += _record_recomputed_values(body, known, _add)
        return added
    except Exception:  # best-effort: a per-turn observation pool; losing entries makes a later scanner quieter, never a verdict cleaner
        return 0


_ARTIFACT_WITNESS_RE = re.compile(r"/|\.[A-Za-z]{1,5}\b")


def _reads_an_artifact(witness: str) -> bool:
    """Did this output come out of a FILE rather than out of a computation?

    The loose pass borrows a record from what the turn already knows, and
    that is only sound when the value has no record of its own. A shell
    command that reads someone else's file has one — it is just not in a
    form ``_record_id`` recognises — so the witness is asked instead.
    Errs toward calling something an artifact, which errs toward silence.
    """
    return bool(_ARTIFACT_WITNESS_RE.search(str(witness or "")))


# The harness's own bookkeeping, wrapped around every tool result. These
# are not figures about a record and comparing them is never a finding:
# a shell call that took 0.055 s and another that took 0.943 s is not a
# contradiction, and reporting it as one — in a session the user was
# recording — is a false accusation about a number nobody claimed.
_ENVELOPE_FIELDS = frozenset({
    "elapsed_s", "exit_code", "returncode", "duration_s", "runtime_s",
    "elapsed", "duration", "ttft_ms", "latency_ms", "status_code",
    "input_tokens", "output_tokens", "total_tokens", "cost_usd",
})


def _single_record_fields(pool: dict) -> dict:
    """``field -> record`` for every field this turn has seen for ONE record.

    A field seen for two records is dropped: `beta_hrs` for both `tadf1`
    and `tadf2` cannot tell us which one a bare `beta_hrs = 1204.77`
    belongs to, and guessing would manufacture the disagreement rather
    than find it.
    """
    seen: dict = {}
    for (record, field), _entries in (pool or {}).items():
        if field in seen and seen[field] != record:
            seen[field] = None
        else:
            seen.setdefault(field, record)
    return {f: r for f, r in seen.items() if r}


def _record_recomputed_values(body: str, known: dict, add) -> int:
    """A figure recomputed in a shell call, keyed to the record it is about.

    The gap this closes, measured rather than reasoned: the ledger keys a
    value by the PATH it came out of, so a number produced by
    ``python3 -c`` has no record and was silently dropped. The one shape
    the field case is most likely to take — read the stored quantity,
    recompute it from a half-remembered formula, report the recomputation
    — therefore had nothing to disagree with. Reproduced at 35% apart,
    with the guard saying nothing.

    Deliberately narrow. Only names this turn has ALREADY seen in a real
    record file are looked for, so there is no list of quantities to
    drift, no new vocabulary, and the pass cannot fire unless there is
    something to compare against. Anything the plain-text form catches
    that the JSON pass already recorded is deduped by witness in ``_add``.
    """
    if not known:
        return 0
    seen = 0
    for field, record in known.items():
        pattern = re.compile(
            r"(?<![\w.])" + re.escape(field) + r"\s*[=:]\s*"
            r"(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)")
        for m in pattern.finditer(body):
            add(record, field, m.group(1))
            seen += 1
            if seen >= 200:                # a bounded pass, like the others
                return seen
    return seen


def _record_csv_rows(body: str, add) -> int:
    """A header line of names, then rows whose first cell is the record.

    This is how a summary table the agent produced comes back — the
    field case reached the harness as the first ten lines of
    `beta_hrs_summary.csv`, header included.
    """
    header: list[str] | None = None
    seen = 0
    for line in body.splitlines()[:400]:
        cells = [c.strip().strip('"') for c in line.split(",")]
        if len(cells) < 2:
            header = None
            continue
        numeric = sum(1 for c in cells[1:] if _is_number(c))
        if header is None:
            if numeric == 0 and all(c and " " not in c for c in cells):
                header = cells
            continue
        if numeric == 0:
            header = None
            continue
        for name, cell in zip(header[1:], cells[1:]):
            if _is_number(cell):
                add(cells[0], name, cell)
                seen += 1
    return seen


def _is_number(text: str) -> bool:
    try:
        float(text)
        return True
    except (TypeError, ValueError):
        return False


def reset_observed_numbers() -> None:
    """Forget what the previous turn's tools returned.

    Per TURN, like the other evidence ledgers here: the question is
    whether THIS answer states a figure THIS turn produced. Carried over,
    a stale energy would ground a later, unrelated one -- which is the
    failure this exists to catch, one turn late.

    Cleared to None and NOT to an empty list. The two say different
    things and the scanner turns on the difference: None is "no result
    reached this pool, so there is nothing to judge against", an empty
    list is "results came back and carried no number at all". Setting []
    here made every turn look like the second, and a turn whose evidence
    this pool cannot see -- one where the results never arrive through
    the recording path -- would have had its every quantity flagged.
    """
    _observed_numbers.set(None)
    _observed_complete.set(True)


def evidence_state() -> tuple:
    """This context's evidence: (number pool, completeness, keyed values).

    The pool and the keyed values are returned by reference, so a later
    record in the same turn is part of the value already handed out.
    Used to carry a request's evidence into a turn the harness starts
    (a job wake-up), which runs on its own thread and therefore in a
    context whose variables start empty. Never raises.

    The fourth element is the provenance pool of
    :mod:`delfin.agent.verify_guard_sources`: a carried turn whose
    numbers are grounded but whose places are not would mark every
    grounded figure untraced.
    """
    try:
        from . import verify_guard_sources as _sources
        places = _sources._number_sources.get()
    except Exception:  # best-effort: without the places a carried figure
        places = None  # reads untraced; the grounding below is unaffected
    try:
        return (_observed_numbers.get(), bool(_observed_complete.get()),
                _keyed_values.get(), places)
    except Exception:
        return (None, True, None, None)


def restore_evidence(state: tuple) -> None:
    """Install an ``evidence_state()`` value in this context. Never raises."""
    try:
        pool, complete, keyed = state[:3]
        _observed_numbers.set(pool)
        _observed_complete.set(bool(complete))
        _keyed_values.set(keyed)
        from . import verify_guard_sources as _sources
        _sources._number_sources.set(state[3] if len(state) > 3 else None)
    except Exception:
        reset_observed_numbers()
        reset_keyed_values()


def record_tool_numbers(output: Any, *, truncated: bool = False) -> int:
    """Take the numbers out of one tool result. Never raises.

    Returns how many were added, so a caller can tell "nothing numeric
    came back" from "this was never called" -- the distinction the gate
    below turns on.

    ``truncated`` says the result reached here as a HEAD slice, so the
    numbers past the cut were never seen. One such result puts a hole of
    unknown size in the pool, and a pool with a hole cannot answer "the
    tools did not return that number" -- so from then on the turn reports
    itself as unable to say. Getting this wrong would flag a chemist's
    correctly-quoted energy from deep inside an .out file.
    """
    try:
        if truncated:
            _observed_complete.set(False)
        pool = _observed_numbers.get()
        if pool is None:
            pool = []
            _observed_numbers.set(pool)
        if len(pool) >= MAX_OBSERVED_NUMBERS:
            return 0
        body = str(output or "")[:_TOOL_OUTPUT_SCAN_CHARS]
        added = 0
        for match in _OBSERVED_NUMBER_RE.finditer(body):
            try:
                pool.append(float(match.group(0).replace("−", "-")))
            except ValueError:
                continue
            added += 1
            if len(pool) >= MAX_OBSERVED_NUMBERS:
                break
        return added
    except Exception:  # best-effort: the same observational pool
        return 0


def numbers_the_tools_returned() -> frozenset:
    """Every number a tool result carried this turn, cut short or not.

    ``observed_numbers`` goes blank the moment one result is truncated,
    because it answers "did the tools return this number" and a pool with
    a hole cannot say no. This answers the other question -- "did the
    model SEE this number" -- and a hole does not change a yes: the
    numbers before the cut were read. The count guard over truncated
    output needs exactly that. Never raises.
    """
    try:
        return frozenset(_observed_numbers.get() or ())
    except Exception:  # best-effort: the observed-numbers pool; a hole makes a later caveat quieter, never a verdict cleaner
        return frozenset()


def observed_numbers() -> Optional[list[float]]:
    """Every number this turn's tools returned, or None if it cannot say.

    None and [] are different answers and the scanner treats them so:
    None means there is nothing to judge against -- no result reached
    this pool, or one arrived cut short and the pool has a hole in it.
    An empty list means results came back and carried no number at all,
    which is a fact about the turn and gets checked like any other.
    """
    if not _observed_complete.get():
        return None
    return _observed_numbers.get()
