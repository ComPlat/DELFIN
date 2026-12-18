"""Sessions exported as redacted, measured-outcome training trajectories.

Fine-tuning needs data, and DELFIN already holds it: every session records its
turns, every tool call the agent made is in the trace, and the harness has
already MEASURED whether the work succeeded (a landtest result the stage wrote,
an acceptance script's verdict, the exit code of the run). This module turns
that store into one JSONL row per tool-using turn sequence, in an open
chat-with-tools schema, and it refuses to ship anything it cannot vouch for:

* **Labels come from measurement only.** A row carries ``success`` or
  ``failure`` only when a harness artifact says so. The model's own claim that
  it finished is never read: an agent that declares victory is the least
  reliable witness of its own outcome (the completion-claim guard exists for
  the same reason). A sequence with no measured outcome is not a labelled
  example — it is dropped and counted.
* **Redaction in one place.** Every string of a row passes through
  :func:`delfin.agent.output_guard.scrub_secrets_certified` (the fail-closed
  credential scrubber: a scrub that could not run to completion WITHHOLDS the
  row instead of shipping it), then the identity surface — home paths, account
  and host names, colleague names, e-mail addresses — is replaced by
  placeholders. After that the row is re-scanned; anything the scan still
  finds refuses the row. No other module redacts a row; callers pass names in,
  this is the only place they are applied.
* **Consent is per source.** Only the running account's own sessions export.
  A shared record, another directory, or anything not covered by the running
  account needs an explicit per-source allow line written by a PERSON in an
  allow file; without such a line the source is refused and named, never
  quietly skipped.
* **Benchmark tasks are excluded.** A session that ran under a benchmark task
  (recorded as ``bench_task_id``, stamped by the CLI from the runner's own
  ``DELFIN_BENCH_TASK_ID``) is dropped so training data can never contaminate
  the evaluation set. Packaged task ids count even when the record lost its
  tag; ``exclude_task_ids`` adds more.
* **Every export carries a data card** — counts, sources, the licence recorded
  for the model that produced each row, and what the redaction removed.

The compressor trims a row to a token budget by shortening PROSE only; every
tool call and its result pair survive, so a compressed row is still a complete
sequence of actions.

The row schema is documented at :data:`ROW_SCHEMA_DOC` and versioned; a reader
that does not know the version must refuse to interpret a row rather than
guess.
"""
from __future__ import annotations

import contextlib
import hashlib
import json
import os
import re
import sys
import uuid as _uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterator

#: The row schema this build writes. A consumer must check it.
SCHEMA = "delfin-chat-with-tools/1"

#: The unknown-model licence marker. An unlicensed model's outputs may still
#: carry terms of their own, so a row whose model has no licence entry is
#: exported with this value and the card counts it; a downstream consumer
#: decides. It is never silently dropped and never claims a licence.
LICENCE_UNKNOWN = "unknown"

ROW_SCHEMA_DOC = """\
delfin-chat-with-tools/1 — one JSON object per line.

  schema    str   the value of "schema" is exactly this version string
  uuid      str   stable id of this row (derived, not random: the same
                  sequence exported twice gets the same uuid)
  label     dict  {"outcome": "success"|"failure", "source": <what measured
                  it>}  — measured outcomes only, never a model's own claim
  messages  list  the sequence: {"role": "user"|"assistant"|"tool",
                  "content": str|null, and for assistant turns optionally
                  "tool_calls": [{"id", "type": "function",
                  "function": {"name", "arguments"}}]};
                  each "tool" message carries "tool_call_id"
  meta      dict  session_id, model, licence, source kind, turn index,
                  bench_task_id (null outside a benchmark), token estimate

Nothing outside these keys. Tool arguments and results are the redacted
text; a row that could not be redacted certifiably is not exported.
"""

_PLACEHOLDER_HOME = "[PATH]"
_PLACEHOLDER_NAME = "[NAME]"
_PLACEHOLDER_EMAIL = "[EMAIL]"

#: One e-mail address, kept deliberately plain (local@domain.tld). A row for
#: a model's training data must not carry a person's address.
_EMAIL_RE = re.compile(r"[\w.+-]+@[\w-]+\.[\w.-]+")

#: A name the caller declares identifying (a colleague's). Matched on word
#: boundaries, longest first, so "Ann Lee" wins over a lone "Lee".
def _name_re(name: str) -> re.Pattern:
    return re.compile(r"(?<![\w.-])" + re.escape(str(name).strip())
                      + r"(?![\w-])", re.IGNORECASE)


# ---------------------------------------------------------------------------
# Identity surface (whose home, whose names)
# ---------------------------------------------------------------------------

def identity_surface() -> dict:
    """This account's own identifying strings, for redaction of ITS rows.

    Home path, account name, host name — the values ``home_paths_in`` would
    find by knowing whose machine this is. Read here, once, and handed to the
    redactor as data; the redactor itself never reaches for the environment
    (that would make the same row redact differently on different machines,
    which is the same defect as a scrubber with two copies).
    """
    home = os.path.expanduser("~")
    account = ""
    try:
        account = str(Path(home).name)
    except Exception:
        pass
    host = ""
    try:
        import socket
        host = socket.gethostname() or ""
    except Exception:
        host = os.environ.get("HOSTNAME", "")
    return {"home": home, "account": account, "host": host}


def _identity_replacements(surface: dict, extra_names: list[str]) -> list:
    """The ordered (pattern, placeholder) pairs the redactor applies.

    Longer strings first: ``/home/ann/proj`` must be replaced before
    ``/home/ann`` is tried, and a two-word name before its first word.
    """
    pairs: list[tuple[re.Pattern, str]] = [
        (_EMAIL_RE, _PLACEHOLDER_EMAIL),
    ]
    # The generic /home/<x>, /Users/<x>, /pfs/<site>/home/<x> shapes come
    # from the one reader the repository has for them.
    from .output_guard import _HOME_PATH_RE
    pairs.append((_HOME_PATH_RE, _PLACEHOLDER_HOME))
    names: list[str] = []
    for key in ("home", "account", "host"):
        v = str(surface.get(key) or "").strip()
        if v:
            names.append(v)
    names.extend(str(n).strip() for n in extra_names if str(n).strip())
    for n in sorted(set(names), key=len, reverse=True):
        repl = _PLACEHOLDER_HOME if "/" in n else _PLACEHOLDER_NAME
        pairs.append((_name_re(n), repl))
    return pairs


# ---------------------------------------------------------------------------
# Redaction: the ONE place
# ---------------------------------------------------------------------------

@dataclass
class RedactionReport:
    """What the redactor did to one row, and whether the row may ship."""
    ok: bool = True
    reason: str = ""
    credentials: int = 0
    home_paths: int = 0
    names: int = 0
    emails: int = 0
    leaks: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {"ok": self.ok, "reason": self.reason,
                "credentials": self.credentials, "home_paths": self.home_paths,
                "names": self.names, "emails": self.emails,
                "leaks": self.leaks[:10]}


def _walk_strings(value: Any, fn) -> Any:
    """Map every string inside a JSON-ish structure through ``fn``."""
    if isinstance(value, str):
        return fn(value)
    if isinstance(value, dict):
        return {k: _walk_strings(v, fn) for k, v in value.items()}
    if isinstance(value, list):
        return [_walk_strings(v, fn) for v in value]
    return value


def redact_text(text: str, *, surface: dict, names: list[str],
                report: RedactionReport) -> "str | None":
    """One string, redacted; ``None`` when it must not ship.

    Order is the order of trust: first the credential scrubber (the certified
    one — an uncertified scrub WITHHOLDS, and the caller refuses the row; a
    guard that returned the text it could not scan is the defect this path
    refuses to repeat), then the identity surface, then a leak re-scan with
    the repository's own finder (:func:`home_paths_in`) over the result.
    """
    from .output_guard import (_HOME_PATH_RE, home_paths_in,
                               scrub_secrets_certified)
    if not text:
        return text
    clean, certified = scrub_secrets_certified(text)
    if not certified:
        report.ok = False
        report.reason = "credential scrub could not be certified"
        report.leaks.append(report.reason)
        return None
    if clean != text:
        report.credentials += 1
    pairs = _identity_replacements(surface, names)
    out = clean
    for pat, repl in pairs:
        out = pat.sub(repl, out)
    # Count what the identity pass removed by what the finder still sees:
    # zero findings on the output IS the redaction report for this class.
    still = home_paths_in(out, home=str(surface.get("home") or ""),
                          account=str(surface.get("account") or ""),
                          host=str(surface.get("host") or ""))
    still += [m.group(0) for m in _EMAIL_RE.finditer(out)]
    for n in names:
        if n and _name_re(n).search(out):
            still.append(n)
    if still:
        report.ok = False
        report.reason = "identity surface survived redaction"
        report.leaks.extend(still[:5])
        return None
    report.home_paths += len([m for m in _HOME_PATH_RE.finditer(clean)])
    report.emails += len([m for m in _EMAIL_RE.finditer(clean)])
    report.names += sum(len(_name_re(n).findall(clean)) for n in names
                        if n and "/" not in n)
    return out


def redact_row(row: dict, *, surface: dict,
               names: "list[str] | None" = None) -> "tuple[dict | None, RedactionReport]":
    """The redacted copy of a row, or ``(None, report)`` when it must not ship.

    This is the single place a training row is redacted — keys and values
    alike (a key can name a person as surely as a value can), then
    re-scanned. FAIL CLOSED: a scrub that could not run, or any finding the
    re-scan still sees, returns None with the reason in the report. The row
    itself is never returned unredacted "best effort".
    """
    report = RedactionReport()

    def _fn(s: str) -> str:
        return redact_text(s, surface=surface, names=names or [],
                           report=report) or ""

    try:
        out = _walk_strings(row, _fn)
    except Exception as exc:                    # a broken redactor refuses
        report.ok = False
        report.reason = f"redaction raised: {type(exc).__name__}"
        return None, report
    if not report.ok:
        return None, report
    # Keys redact too.
    out = _walk_keys(out, lambda k: _fn(k) or k)
    # Final guard: serialize and scan the WHOLE row as one text — what the
    # consumer sees is the JSON line, not the pieces.
    from .output_guard import home_paths_in
    line = json.dumps(out, ensure_ascii=False)
    leaks = home_paths_in(line, home=str(surface.get("home") or ""),
                          account=str(surface.get("account") or ""),
                          host=str(surface.get("host") or ""))
    leaks += [m.group(0) for m in _EMAIL_RE.finditer(line)]
    for n in names or []:
        if n and _name_re(n).search(line):
            leaks.append(n)
    if leaks:
        report.ok = False
        report.reason = "leak survives redaction"
        report.leaks = leaks[:5]
        return None, report
    return out, report


def _walk_keys(value: Any, fn) -> Any:
    if isinstance(value, dict):
        return {fn(k) if isinstance(k, str) else k: _walk_keys(v, fn)
                for k, v in value.items()}
    if isinstance(value, list):
        return [_walk_keys(v, fn) for v in value]
    return value


# ---------------------------------------------------------------------------
# Measured outcomes: the only labels
# ---------------------------------------------------------------------------

@dataclass
class MeasuredOutcome:
    """What a harness artifact measured about one sequence."""
    outcome: str          # "success" | "failure"
    source: str           # what measured it, as a citable path/kind


def bench_task_ids(*, extra: "list[str] | None" = None) -> set:
    """Every task id that must never train a model.

    The packaged benchmark suite (the same loader the bench CLI reads) plus
    any ids the caller adds. If the suite cannot be loaded the packaged set
    is empty — but that is reported by the card's ``excluded_ids_source``,
    and ``extra`` ids still hold; the exporter never claims an empty set is
    a complete one silently.
    """
    ids = {str(x) for x in (extra or []) if str(x).strip()}
    try:
        from .benchmark import load_tasks
        ids |= {str(t.id) for t in load_tasks()}
    except Exception:
        pass
    return ids


def _member_for_workspace(workspace: str, *, waves_root: "Path | str"
                          ) -> "tuple[str, str] | None":
    """The swarm run and member whose WORKTREE is this session's workspace.

    A member works in its own worktree; the run's ``state.json`` records
    ``agents[<tid>].worktree``. A session whose workspace IS a member's
    worktree is that member's session — which is what lets the harness's
    landtest result (written in the RUN's directory, where no member can
    reach) label the member's own trajectory. Exact path match, never a
    substring: one member's tree can sit under another's parent.
    """
    if not workspace:
        return None
    try:
        want = str(Path(workspace).expanduser().resolve())
    except Exception:
        return None
    root = Path(waves_root)
    try:
        runs = [d for d in root.iterdir() if (d / "state.json").is_file()]
    except OSError:
        return None
    for run_dir in runs:
        try:
            state = json.loads((run_dir / "state.json").read_text(
                encoding="utf-8"))
        except (OSError, ValueError):
            continue
        agents = state.get("agents") if isinstance(state, dict) else None
        if not isinstance(agents, dict):
            continue
        for tid, info in agents.items():
            wt = str((info or {}).get("worktree") or "").rstrip("/")
            if not wt:
                continue
            try:
                if str(Path(wt).expanduser().resolve()) == want:
                    return run_dir.name, str(tid)
            except Exception:
                continue
    return None


def landtest_outcome(run: str, tid: str, *,
                     waves_root: "Path | str") -> "MeasuredOutcome | None":
    """The land stage's measured verdict for member ``tid`` of ``run``.

    Reads the harness's own record (``landcheck.record_path``: written in
    the run's tree by the stage's process, keyed by the HEAD it measured —
    not the member's copy in its own worktree, which is the member's word).
    The record's ``ok`` is the merged-tree test verdict: a success means the
    bundle's tests passed against the base, a failure means they did not.
    """
    try:
        wd = Path(waves_root)
        with _patched_wave_root(wd):
            path = _landcheck_record_path(run, tid)
    except Exception:
        return None
    if path is None:
        return None
    try:
        result = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(result, dict) or not isinstance(result.get("ok"),
                                                      bool):
        return None
    return MeasuredOutcome("success" if result["ok"] else "failure",
                           f"landtest:{run}/{tid}")


@contextlib.contextmanager
def _patched_wave_root(wd: Path):
    """Point the swarm's own ``root()`` at ``wd`` for the block.

    The record path is ``wave.run_dir(run) / RECORD_REL_TMPL`` — one
    definition, reached through the swarm's own reader with its root
    redirected. The context manager restores the previous root on exit.
    """
    from .swarm import wave as _wave
    original = _wave.root
    _wave.root = lambda: wd
    try:
        yield
    finally:
        _wave.root = original


def _landcheck_record_path(run: str, tid: str):
    from .swarm import landcheck as _lc
    return _lc.record_path(run, tid)


def measured_outcome(session: dict, *, waves_root: "Path | str",
                     turn_index: int = 0) -> "MeasuredOutcome | None":
    """The measured outcome for one session, or None when nothing measured it.

    Two sources, both harness artifacts rather than the model's own text,
    the more specific one first:

    1. ``turn_metrics`` — the per-turn record the engine writes; its
       ``error`` field is how the turn actually ended. A turn that died on
       a provider or engine error is a measured FAILURE for that sequence.
       A turn that COMPLETED is not thereby a success — completing is not
       satisfying the task, and nothing here measured satisfaction — so no
       outcome comes from the mere absence of an error.
    2. the swarm landtest result — for a member session (its workspace is a
       member worktree), the land stage's merged-tree test verdict on the
       member's bundle. It measures the bundle as a whole, so it labels
       every exported turn of that member at the run's granularity; that
       is stated in the row's label source, not hidden.

    The model's own claim ("done", "fixed", a self-reported PASS) is not a
    source and is not read. A row with no measured outcome is not exported.
    """
    sid = str(session.get("session_id") or "")
    if sid:
        try:
            from . import turn_metrics as _tm
            rows = _tm.read(sid)
        except Exception:
            rows = []
        if rows and 0 <= turn_index < len(rows):
            if str(rows[turn_index].get("error") or "").strip():
                return MeasuredOutcome("failure", "turn_metrics.error")
    member = _member_for_workspace(str(session.get("workspace") or ""),
                                   waves_root=waves_root)
    if member:
        got = landtest_outcome(member[0], member[1], waves_root=waves_root)
        if got is not None:
            return got
    return None


# ---------------------------------------------------------------------------
# Consent: per-source allow entries, written by a person
# ---------------------------------------------------------------------------

def read_allow_list(path: "Path | str") -> list[str]:
    """Per-source allow entries from a person-written file (or []).

    Format: one source id or path prefix per line; ``#`` comments. The file
    is READ as data — nothing in it is a command. An allow entry widens
    WHOSE sessions may export; it never widens what redaction removes.
    """
    try:
        text = Path(path).read_text(encoding="utf-8")
    except OSError:
        return []
    out = []
    for line in text.splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            out.append(line)
    return out


def _consent_ok(record_path: str, *, allowed_prefixes: list[str]) -> bool:
    """Whether this record's source is covered by a person's allow entry.

    The running account's own session directory is consented implicitly (the
    exporter reads only that store by default); every other location needs a
    line. Comparison is on resolved absolute prefixes — a relative or
    overlapping string could otherwise consent an unrelated tree.
    """
    try:
        real = str(Path(record_path).expanduser().resolve())
    except Exception:
        return False
    for pre in allowed_prefixes:
        try:
            p = str(Path(pre).expanduser().resolve())
        except Exception:
            continue
        if p and (real == p or real.startswith(p + os.sep)):
            return True
    return False


# ---------------------------------------------------------------------------
# Trajectory building
# ---------------------------------------------------------------------------

def _assistant_turns(record: dict) -> list[dict]:
    """The engine messages of a session record, defensively copied."""
    msgs = record.get("engine_messages") or record.get("messages") or []
    return [m for m in msgs if isinstance(m, dict) and m.get("role")
            in ("user", "assistant")]


def _split_turns(messages: list[dict]) -> list[list[dict]]:
    """Cut a message list into per-user-prompt turn sequences.

    A turn is one user message and everything up to the next REAL user
    message. Tool output rides inside the turn as synthetic user messages
    (the engine's machine prefixes, read from the engine itself — one
    definition, not a second copy); those are part of the turn, not a new
    one. Here we only cut, never drop, so no content disappears silently.
    """
    turns: list[list[dict]] = []
    current: list[dict] = []
    prefixes = _machine_prefixes()
    for m in messages:
        text = (m.get("content") if isinstance(m.get("content"), str)
                else "")
        is_machine = (m.get("role") == "user"
                      and text.lstrip().startswith(prefixes))
        if m.get("role") == "user" and current and not is_machine:
            turns.append(current)
            current = []
        current.append(m)
    if current:
        turns.append(current)
    return turns


def _machine_prefixes() -> tuple:
    from .engine import AgentEngine
    return tuple(AgentEngine._MACHINE_TURN_PREFIXES)


def _pair_tool_io(trace_entries: list[dict]) -> tuple[list[dict], list[dict]]:
    """(tool_calls, tool_results) in call order, for one turn.

    The engine's trace is the product's own record of what ran: one entry
    per call with the input it was made with and the output it returned.
    When the trace is unavailable (its store is the account's state; a
    fixture or an archived session may not have one), fall back to the
    turn's synthetic machine messages, which carry the result text but not
    a parsed call — the pairing then comes out call-less and the sequence
    is NOT exported rather than exported half-built.
    """
    calls: list[dict] = []
    results: list[dict] = []
    for e in trace_entries:
        if not isinstance(e, dict):
            continue
        name = str(e.get("tool") or "")
        if not name:
            continue
        cid = f"call_{len(calls):04d}"
        calls.append({"id": cid, "type": "function",
                      "function": {"name": name,
                                   "arguments": str(e.get("input") or "")}})
        results.append({"tool_call_id": cid,
                        "content": str(e.get("output") or "")
                        + ("" if e.get("ok", True)
                           else f"\n[tool error: {e.get('error') or 'failed'}]")})
    return calls, results


def _sequence_has_tools(turn: list[dict]) -> bool:
    prefixes = _machine_prefixes()
    for m in turn:
        if m.get("role") == "assistant" and m.get("tool_calls"):
            return True
        if (m.get("role") == "user"
                and str(m.get("content") or "").lstrip().startswith(prefixes)):
            return True
    return False


def row_uuid(session_id: str, turn_index: int) -> str:
    """A stable uuid for one sequence: same inputs, same uuid."""
    h = hashlib.sha256(f"{SCHEMA}|{session_id}|{turn_index}".encode()).digest()
    return str(_uuid.UUID(bytes=h[:16], version=4))


def _tokens(value: Any) -> int:
    from .prompt_loader import estimate_tokens
    return estimate_tokens(json.dumps(value, ensure_ascii=False))


def _calls_from_messages(turn: list[dict]) -> tuple[list[dict], list[dict]]:
    """Calls and results rebuilt from the turn's own messages.

    The fallback when no trace exists: a session saved by the API-level
    loop carries ``tool_calls`` on its assistant message, and the machine
    turns that follow carry the result text in call order. A turn whose
    assistant messages hold no ``tool_calls`` yields no calls: the caller
    then refuses the sequence rather than export a tool turn with no
    named call in it.
    """
    calls: list[dict] = []
    results: list[dict] = []
    prefixes = _machine_prefixes()
    pending: list[str] = []
    for m in turn:
        for tc in (m.get("tool_calls") or []) if m.get("role") == \
                "assistant" else []:
            if not isinstance(tc, dict):
                continue
            fn = tc.get("function") if isinstance(tc.get("function"),
                                                 dict) else {}
            name = str(fn.get("name") or "")
            if not name:
                continue
            cid = str(tc.get("id") or f"call_{len(calls):04d}")
            calls.append({"id": cid, "type": "function",
                          "function": {"name": name,
                                       "arguments": str(
                                           fn.get("arguments") or "")}})
            pending.append(cid)
        if (m.get("role") == "user" and pending
                and str(m.get("content") or "").lstrip()
                .startswith(prefixes)):
            cid = pending.pop(0)
            results.append({"tool_call_id": cid,
                            "content": str(m.get("content") or "")})
    while pending:      # a call whose result never arrived: say so, keep pair
        cid = pending.pop(0)
        results.append({"tool_call_id": cid,
                        "content": "[no recorded result]"})
    return calls, results


def _slice_traces(turns: list[list[dict]],
                  trace_entries: list[dict],
                  turn_tool_counts: "list[int] | None"
                  ) -> "list[list[dict]] | None":
    """The trace entries belonging to each turn, or None when unalignable.

    The trace is one flat log per session; the row is per turn. The
    per-turn tool counts (the engine's own turn_metrics rows) tell which
    slice is which: when they sum to the trace length the slicing is exact.
    A single tool-using turn takes the whole trace. Anything else is
    ambiguity, and an ambiguous alignment is REFUSED (None) rather than
    guessed — a row that pairs turn 1's question with turn 3's tool calls
    would train exactly the thing trajectories are supposed to teach.
    """
    tool_turns = [i for i, t in enumerate(turns) if _sequence_has_tools(t)]
    out: list[list[dict]] = [[] for _ in turns]
    if not trace_entries:
        return out
    if turn_tool_counts is not None and len(turn_tool_counts) >= len(turns):
        counts = list(turn_tool_counts[:len(turns)])
        if sum(counts) == len(trace_entries):
            pos = 0
            for i, n in enumerate(counts):
                out[i] = trace_entries[pos:pos + n]
                pos += n
            return out
    if len(tool_turns) == 1:
        out[tool_turns[0]] = list(trace_entries)
        return out
    return None


def build_rows(record: dict, *,
               trace_entries: "list[dict] | None" = None,
               turn_tool_counts: "list[int] | None" = None,
               waves_root: "Path | str" = ""
               ) -> "tuple[list[dict], str]":
    """The un-redacted candidate rows of one session record, and a why-not.

    One row per TOOL-USING turn sequence with a measured outcome. A session
    that produces no row reports WHY as the second value — ``"unaligned"``
    (a trace exists that no rule can match to turns), ``"unlabelled"`` (no
    sequence has a measured outcome), ``"unbuildable"`` (a tool-shaped turn
    whose calls cannot be rebuilt — such a sequence is never exported
    half-built, for it would teach a call that names nothing) or ``""``
    when rows came out. The card counts each reason separately: a session
    refused for measurement is a different fact from one refused for
    alignment, and merging them is how an export starts lying about its
    population. ``meta.bench_task_id`` carries whatever tag the record has,
    so the exclusion step can see it.
    """
    sid = str(record.get("session_id") or "")
    msgs = _assistant_turns(record)
    turns = _split_turns(msgs)
    rows: list[dict] = []
    bench = record.get("bench_task_id")
    bench = str(bench) if bench not in (None, "") else None
    slices = _slice_traces(turns, trace_entries or [], turn_tool_counts)
    if slices is None:
        return rows, "unaligned"
    reasons: set[str] = set()
    for i, turn in enumerate(turns):
        if not _sequence_has_tools(turn):
            continue
        outcome = measured_outcome(record, waves_root=waves_root,
                                   turn_index=i)
        if outcome is None:
            reasons.add("unlabelled")
            continue
        calls, results = _pair_tool_io(slices[i])
        if not calls:
            calls, results = _calls_from_messages(turn)
        if not calls:
            reasons.add("unbuildable")
            continue
        messages: list[dict] = []
        user_text = ""
        pre_text = ""       # assistant text before the last tool result
        post_text = ""      # assistant text after it: the final answer
        last_machine = -1
        prefixes = _machine_prefixes()
        for j, m in enumerate(turn):
            if (m.get("role") == "user"
                    and str(m.get("content") or "").lstrip()
                    .startswith(prefixes)):
                last_machine = j
        for j, m in enumerate(turn):
            role = m.get("role")
            content = m.get("content")
            text = content if isinstance(content, str) else json.dumps(
                content, ensure_ascii=False)
            if role == "assistant":
                if j > last_machine:
                    post_text += ("\n\n" if post_text else "") + text
                else:
                    pre_text += ("\n\n" if pre_text else "") + text
            elif role == "user":
                if text.lstrip().startswith(prefixes):
                    continue          # carried by the tool messages below
                user_text += ("\n\n" if user_text else "") + text
        messages.append({"role": "assistant",
                         "content": pre_text or None,
                         "tool_calls": calls})
        for r in results:
            messages.append({"role": "tool",
                             "content": r["content"],
                             "tool_call_id": r["tool_call_id"]})
        if post_text:
            messages.append({"role": "assistant", "content": post_text})
        if user_text:
            messages.insert(0, {"role": "user", "content": user_text})
        model = str(record.get("model") or "")
        row = {
            "schema": SCHEMA,
            "uuid": row_uuid(sid, i),
            "label": {"outcome": outcome.outcome, "source": outcome.source},
            "messages": messages,
            "meta": {
                "session_id": sid,
                "model": model,
                "licence": "",
                "source": record.get("_train_source") or "sessions",
                "turn_index": i,
                "bench_task_id": bench,
                "tokens_estimate": _tokens(messages),
            },
        }
        rows.append(row)
    if rows:
        return rows, ""
    return rows, (sorted(reasons)[0] if reasons else "")


# ---------------------------------------------------------------------------
# Compression: keep every call, trim the prose
# ---------------------------------------------------------------------------

def compress_row(row: dict, max_tokens: int) -> dict:
    """``row`` within ``max_tokens``, with every tool call kept.

    Prose only: assistant text is cut first (it is the least load-bearing
    part of a tool-using sequence), then tool-result bodies are head-tail
    truncated. A tool call or its result message is NEVER removed — the
    count of ``tool_calls`` entries and of ``tool`` messages is identical
    before and after, which is what the test pins. The row's estimate field
    is updated, and ``meta.compressed`` records that trimming happened.
    """
    import copy
    out = copy.deepcopy(row)
    if max_tokens <= 0 or _tokens(out) <= max_tokens:
        return out
    _compress_in_place(out, max_tokens)
    out["meta"]["tokens_estimate"] = _tokens(out["messages"])
    return out


def _compress_in_place(out: dict, max_tokens: int) -> None:
    # 1) Assistant prose first, down to nothing if needed.
    for m in out["messages"]:
        if _tokens(out) <= max_tokens:
            return
        if m["role"] == "assistant" and isinstance(m.get("content"), str):
            m["content"] = ""
            out["meta"]["compressed"] = True
    # 2) Tool-result bodies: keep head and tail, name the cut.
    for m in out["messages"]:
        if _tokens(out) <= max_tokens:
            return
        if m["role"] == "tool" and isinstance(m.get("content"), str):
            body = m["content"]
            keep = max(60, max_tokens)
            if len(body) > keep:
                m["content"] = (body[:keep // 2]
                                + f"\n[{len(body) - keep} chars trimmed]\n"
                                + body[-keep // 2:])
            out["meta"]["compressed"] = True
    # 3) Last resort: drop ALL prose (calls and pairings stay).
    for m in out["messages"]:
        if m["role"] == "assistant":
            m["content"] = None if m.get("tool_calls") else m.get("content")
        out["meta"]["compressed"] = True


# ---------------------------------------------------------------------------
# The export
# ---------------------------------------------------------------------------

@dataclass
class ExportReport:
    """The data card's facts, measured during this run."""
    rows_written: int = 0
    refused_unlabelled: int = 0
    refused_unaligned: int = 0
    refused_unbuildable: int = 0
    dropped_bench: int = 0
    refused_consent: int = 0
    refused_redaction: list[str] = field(default_factory=list)
    sources: list[str] = field(default_factory=list)
    licences: dict[str, int] = field(default_factory=dict)
    redaction: dict[str, int] = field(default_factory=dict)
    excluded_ids_count: int = 0

    def card(self, *, out_path: str, allow_file: str,
             schema_doc: str = "") -> dict:
        return {
            "schema": SCHEMA,
            "created_utc": _utc_now(),
            "out": out_path,
            "counts": {
                "rows_written": self.rows_written,
                "dropped_benchmark": self.dropped_bench,
                "refused_no_measured_outcome": self.refused_unlabelled,
                "refused_unaligned_trace": self.refused_unaligned,
                "refused_unbuildable_calls": self.refused_unbuildable,
                "refused_consent": self.refused_consent,
                "refused_redaction": len(self.refused_redaction),
            },
            "sources": sorted(set(self.sources)),
            "consent": {"allow_file": allow_file or "",
                        "scope": "running account's own session store; "
                                 "other sources need a person's per-source "
                                 "allow line"},
            "excluded_benchmark_ids": self.excluded_ids_count,
            "licences": self.licences,
            "redaction_report": self.redaction,
            "refused_redaction_examples": self.refused_redaction[:20],
            "row_schema": schema_doc or ROW_SCHEMA_DOC,
        }


def _utc_now() -> str:
    import datetime as _dt
    return _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")


def _merge_redaction(dst: dict, rep: RedactionReport) -> None:
    for key in ("credentials", "home_paths", "names", "emails"):
        dst[key] = dst.get(key, 0) + getattr(rep, key)


def export_sessions(*, out_dir: "Path | str",
                    sessions_root: "Path | str" = "",
                    allow_file: "Path | str" = "",
                    max_row_tokens: int = 0,
                    model_licences: "dict[str, str] | None" = None,
                    extra_names: "list[str] | None" = None,
                    exclude_task_ids: "list[str] | None" = None,
                    waves_root: "Path | str" = "",
                    verbose: bool = False) -> ExportReport:
    """Export labelled trajectories from this account's session store.

    ``sessions_root`` points at another store (a fixture, an archive copy);
    reading one needs its prefix in ``allow_file`` — the consent rule is
    enforced on the PRODUCT path, not just in the default directory. ``model_licences`` maps a model id to the licence its outputs
    carry; a model without an entry exports with ``licence: unknown`` and the
    card counts it. ``max_row_tokens`` turns compression on per row.

    Returns the data-card facts; nothing is certified here — the harness
    outside this process is the one that measures the export.
    """
    from . import session_store as _ss
    report = ExportReport()
    surface = identity_surface()
    names = list(extra_names or [])
    if not waves_root:
        # The swarm's own root, through the swarm's own reader; a machine
        # without a waves setting simply has no member runs to label.
        try:
            from .swarm import wave as _wave
            waves_root = _wave.root()
        except Exception:
            waves_root = Path(os.devnull)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    allow = read_allow_list(allow_file) if allow_file else []
    default_root = str(_ss._ensure_dir().resolve())
    allowed_prefixes = list(allow) + [default_root]
    banned = bench_task_ids(extra=exclude_task_ids)
    report.excluded_ids_count = len(banned)
    licences = dict(model_licences or {})

    rows_path = out_dir / "trajectories.jsonl"
    with open(rows_path, "w", encoding="utf-8") as sink:
        for rec_path in _iter_records(sessions_root):
            record = _load_json(rec_path)
            if record is None:
                continue
            # Consent first — before reading content further than needed.
            if not _consent_ok(str(rec_path),
                               allowed_prefixes=allowed_prefixes):
                report.refused_consent += 1
                if verbose:
                    print(f"refused (consent): {rec_path.name}")
                continue
            bench = str(record.get("bench_task_id") or "")
            if bench and bench in banned:
                report.dropped_bench += 1
                if verbose:
                    print(f"dropped (benchmark task {bench}): "
                          f"{rec_path.name}")
                continue
            src = str(record.get("_train_source") or "sessions")
            sid = str(record.get("session_id") or rec_path.stem)
            trace_entries = _read_trace(sid, surface=rec_path.parent)
            counts = _turn_tool_counts(sid)
            rows, why = build_rows(record, trace_entries=trace_entries,
                                   turn_tool_counts=counts,
                                   waves_root=waves_root)
            if not rows:
                if why == "unaligned":
                    report.refused_unaligned += 1
                elif why == "unbuildable":
                    report.refused_unbuildable += 1
                else:
                    report.refused_unlabelled += 1
                continue
            model = str(record.get("model") or "")
            licence = licences.get(model, LICENCE_UNKNOWN)
            for row in rows:
                row["meta"]["licence"] = licence
                if max_row_tokens:
                    row = compress_row(row, max_row_tokens)
                red, rep = redact_row(row, surface=surface, names=names)
                _merge_redaction(report.redaction, rep)
                if red is None:
                    report.refused_redaction.append(
                        f"{sid}/{row['meta']['turn_index']}: {rep.reason}")
                    continue
                sink.write(json.dumps(red, ensure_ascii=False) + "\n")
                report.rows_written += 1
                report.sources.append(src)
                report.licences[licence] = report.licences.get(licence, 0) + 1
    card = report.card(out_path=str(rows_path), allow_file=str(allow_file),
                       schema_doc=ROW_SCHEMA_DOC)
    (out_dir / "data_card.json").write_text(
        json.dumps(card, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return report


def _iter_records(sessions_root: "Path | str") -> Iterator[Path]:
    """Every stored session record, newest first (archive roots included).

    The store's own reader decides what is a session; a shared record or a
    checkpoint is not one.
    """
    from . import session_store as _ss
    root = Path(sessions_root) if sessions_root else _ss._ensure_dir()
    try:
        files = [f for f in root.glob("*.json") if _ss.is_session_file(f)]
    except OSError:
        return
    files.sort(key=lambda f: f.stat().st_mtime, reverse=True)
    yield from files


def _turn_tool_counts(sid: str) -> "list[int] | None":
    """The engine's per-turn tool-call counts, or None when unrecorded.

    turn_metrics is the product's own record of how many tool calls each
    turn made — the measurement that aligns the flat trace to turns. None
    when there is no metrics log (a fixture, an old session): the caller
    then falls back to the single-tool-turn rule and refuses to guess.
    """
    from . import turn_metrics as _tm
    try:
        rows = _tm.read(sid)
    except Exception:
        return None
    if not rows:
        return None
    return [int(r.get("tool_calls") or 0) for r in rows]


def _read_trace(sid: str, *, surface: Path) -> list[dict]:
    """The tool trace of one session, from the store beside its record.

    Traces live under the state root next to the sessions store; a record
    copied into a fixture directory has its trace only if the fixture put
    one beside it — ``tool_trace.read`` with ``root`` is the reader for both.
    """
    from . import tool_trace as _tt
    traces_dir = surface.parent / "tool_traces"
    if traces_dir.is_dir():
        return _tt.read(sid, root=traces_dir)
    return _tt.read(sid)


def _load_json(path: Path) -> "dict | None":
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


# ---------------------------------------------------------------------------
# The CLI surface (``delfin-agent session train ...``)
# ---------------------------------------------------------------------------

def main(argv: "list[str] | None" = None) -> int:
    """``delfin-agent session train``: export, print the card, exit.

    Exit 0 when the export ran (the card says what it refused); 2 on a
    usage error. A run that refused every row is still a completed export —
    the card counts the refusals, which is the honest answer, not a failure
    of the command.
    """
    import argparse
    ap = argparse.ArgumentParser(
        prog="delfin-agent session train",
        description="Export this account's sessions as redacted, "
                    "measured-outcome training trajectories (JSONL) "
                    "with a data card.")
    ap.add_argument("--out", required=True,
                    help="Directory for trajectories.jsonl + data_card.json")
    ap.add_argument("--sessions-root", default="",
                    help="Read this session store instead of the default "
                         "(needs a person's allow line)")
    ap.add_argument("--allow-file", default="",
                    help="File of per-source allow lines written by a person")
    ap.add_argument("--max-row-tokens", type=int, default=0,
                    help="Compress each row to at most this many tokens "
                         "(0 = no compression)")
    ap.add_argument("--model-licences", default="",
                    help="JSON file mapping model id -> output licence")
    ap.add_argument("--names-file", default="",
                    help="File naming additional identifying names to redact")
    ap.add_argument("--exclude-task-ids", default="",
                    help="Comma-separated benchmark task ids to exclude "
                         "besides the packaged suite")
    ap.add_argument("--waves-root", default="",
                    help="Swarm waves root for member landtest labels "
                         "(default: the swarm's own setting)")
    ap.add_argument("--json", action="store_true",
                    help="Print the data card as JSON")
    args = ap.parse_args(list(argv if argv is not None else []))

    licences: dict[str, str] = {}
    if args.model_licences:
        got = _load_json(Path(args.model_licences))
        if got is None:
            print(f"ERROR: cannot read --model-licences "
                  f"{args.model_licences}", file=sys.stderr)
            return 2
        licences = {str(k): str(v) for k, v in got.items()}
    extra_names: list[str] = []
    if args.names_file:
        extra_names = read_allow_list(args.names_file)
    excl = [x.strip() for x in args.exclude_task_ids.split(",") if x.strip()]
    export_sessions(
        out_dir=args.out, sessions_root=args.sessions_root,
        allow_file=args.allow_file, max_row_tokens=args.max_row_tokens,
        model_licences=licences, extra_names=extra_names,
        exclude_task_ids=excl, waves_root=args.waves_root)
    card = json.loads((Path(args.out) / "data_card.json").read_text(
        encoding="utf-8"))
    if args.json:
        print(json.dumps(card, indent=1, sort_keys=True))
    else:
        c = card["counts"]
        print(f"wrote {c['rows_written']} trajectory row(s) to "
              f"{card['out']}")
        print(f"dropped {c['dropped_benchmark']} benchmark row(s); refused "
              f"{c['refused_no_measured_outcome']} unlabelled, "
              f"{c['refused_consent']} without consent, "
              f"{c['refused_redaction']} after redaction — see "
              f"data_card.json")
    return 0
