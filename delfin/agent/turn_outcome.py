"""What one turn ended as, in fields a program can read.

Input: the gate's decisions as they happen (a refusal, a request for a
human answer, a file a write tool changed) and, after the turn, the
engine's own stop reason and error.

Output: ``stop_reason`` (one of :data:`STOP_REASONS`), ``denials``
(``[{tool, reason_code}]``), ``files_changed`` (workspace-relative paths)
and, for ``--output-format stream-json``, one ``permission_request`` /
``permission_denied`` event per decision.

Semantics:

* The decisions are reported by the code that makes them -- the
  containment recorder (:mod:`security_events`), the executor's central
  refusals, the approvals-directory broker and the write tools' change
  capture -- through :func:`denied`, :func:`requested` and
  :func:`file_changed`. Nothing here reads the refusal text the model
  sees. Rejected: parsing tool results for "denied"/"refused", which is
  the vocabulary a rubric scores and changes with every reworded message.
* ``reason_code`` is a containment kind from
  ``security_events.known_kinds()`` or one of :data:`LOCAL_REASON_CODES`,
  the refusals the panel deliberately does not record (a plan-mode or a
  role refusal is routine, not a containment event).
* ``stop_reason`` precedence: an error, then the engine's own ceiling
  (timeout, budget, max_turns), then a refusal in the turn's LAST tool
  round (``needs_approval`` when a human could lift it, ``refused``
  otherwise), then ``done``. A refusal the model worked around in a later
  round leaves the turn ``done``; it is still listed in ``denials``.
  Rejected: any refusal makes the turn ``refused`` -- the bash allow-list
  alone refuses in most long runs, and every one of them would exit
  non-zero after doing the job.
* Observers are process-wide, so a delegate's refusal inside the turn is
  reported too. Listener exceptions are swallowed: reporting must never
  change a gate decision.

Measured cost: one lock and a list walk per gate decision; no tool schema
or prompt text.
"""

from __future__ import annotations

import threading
from typing import Any, Callable, Iterable

__all__ = [
    "SCHEMA_VERSION", "STOP_REASONS", "EXIT_CODES", "REASON_CODES",
    "ENDED_BY_ITSELF", "ended_by_itself",
    "LOCAL_REASON_CODES", "APPROVABLE_REASON_CODES",
    "PERMISSION_REQUEST_KEYS", "PERMISSION_DENIED_KEYS", "TurnObserver",
    "denied", "requested", "file_changed", "classify",
    "ENGINE_STOP_WHY", "RESUMABLE_ENGINE_STOPS", "record_stop",
    "stop_error_of", "engine_stop_of",
]

#: Bumped when a key changes meaning or disappears; adding a key is not a
#: bump. Readers compare it before trusting the rest.
SCHEMA_VERSION = 1

#: stop_reason -> process exit code. 2 (usage) and 3 (the engine could not
#: be built) keep their meaning and are not here: no turn ran, so there is
#: no result object.
EXIT_CODES: dict[str, int] = {
    "done": 0,
    "error": 1,
    "needs_approval": 4,
    "refused": 5,
    "max_turns": 6,
    "budget": 7,
    "timeout": 8,
    # The turn ended of its own accord with work left: the task ledger was
    # still open, the ledger could not be read, or the model announced a
    # tool call and made none. Adding a key is not a schema bump.
    "incomplete": 9,
    # The engine aborted the turn because the model kept editing and
    # re-running a test that failed identically (same failing nodes, same
    # first message) for several rounds. Distinct from "error" so a program
    # reading the headless result can tell "looped on a failing test" apart
    # from a generic failure.
    "degenerate_test_loop": 10,
    # A plan was submitted and is on the person's screen (or in the approvals
    # directory) waiting for their decision. Not "done" and not
    # "needs_approval": nothing was refused and no call is held up -- the
    # whole turn's work was the plan, and only a person can carry it on.
    # Exit 11 so a script driving ``chat -p`` can tell "waiting for you"
    # apart from "finished" (it used to read done/exit 0 for both).
    "awaiting_approval": 11,
    # The backend cut the last response at the output-token limit
    # (finish_reason "length"). A reasoning model that thinks until the
    # limit ends here with no answer; it used to read "done".
    "max_tokens": 12,
    # The turn produced no answer text at all (engine.last_empty_turn): a
    # model that answered on its reasoning channel only, or a backend that
    # ended quietly. It used to read "done", with the harness's own
    # "[empty turn]" sentence standing in the answer field.
    "empty": 13,
}
STOP_REASONS: tuple[str, ...] = tuple(EXIT_CODES)

#: Refusals with no containment kind, named after the MCP kinds that cover
#: the same decision on the other dispatch path.
LOCAL_REASON_CODES: frozenset[str] = frozenset({
    "role_denied",        # the session's role may not use the tool
    "session_denied",     # --allowed-tools / --disallowed-tools
    "plan_mode",          # plan mode refuses everything not read-only
    "blocked_by_hook",    # a PreToolUse hook blocked the call
    "not_allowlisted",    # bash outside the auto-allow list, nobody to ask
    "needs_approval",     # a dialog was required and none is bound
    "backend_denied",     # the CLI backend's own gate (no category given)
    "running_job",        # a file a running background job of the session uses
})

try:
    from .security_events import known_kinds as _known_kinds
    _KINDS = frozenset(_known_kinds())
except Exception:          # pragma: no cover - the module is in-tree
    _KINDS = frozenset()

REASON_CODES: frozenset[str] = _KINDS | LOCAL_REASON_CODES

#: A refusal a human could have lifted by answering: the gate wanted to
#: ask, or asked and nobody answered in time. ``denied_by_user`` is not
#: here -- somebody answered, and the answer was no.
APPROVABLE_REASON_CODES: frozenset[str] = frozenset({
    "needs_approval", "not_allowlisted", "approval_timeout", "self_mod",
    "calc_edit", "egress", "git_config_program", "mcp_side_effect",
    "classifier_ask", "shell_write_unasked", "outside_ws",
    # An ask rule (the administrator's or the user's) met with nobody to
    # ask: a person answering would have decided it.
    "managed_policy_ask", "permission_rule_ask",
})

#: Containment kinds recorded with ``blocked=True`` that are not a refusal
#: of the call in hand (a session-wide state, a lifted refusal, a grant).
_NOT_A_REFUSAL: frozenset[str] = frozenset({
    "isolation", "isolation_missing", "key_exported", "settings_updated",
    "approval_from_outside", "read_grant", "refusal_lifted", "auto_verify",
    "auto_verify_exhausted", "test_tamper", "read_only_shape",
    "outside_read_bypass", "classifier_error",
    "audit_write_failed", "audit_chain_broken", "trace_write_failed",
})

PERMISSION_REQUEST_KEYS: frozenset[str] = frozenset({
    "type", "request_id", "tool", "shown", "preview", "answered_by",
    "mode", "approvals_dir"})
PERMISSION_DENIED_KEYS: frozenset[str] = frozenset({
    "type", "tool", "reason_code", "needs_approval", "text"})

_PREVIEW_MAX = 4000
_TEXT_MAX = 600

# Engine stop reasons (api_client message_delta, engine run-budget gate)
# that are not "done".
_ENGINE_STOP: dict[str, str] = {
    "max_tool_rounds": "max_turns",
    "cost_cap": "budget",
    "max_turn_output": "budget",
    "run_budget_usd": "budget",
    "run_budget_turns": "budget",
    "run_budget_s": "timeout",
    "error": "error",
    "stopped": "error",
    "length": "max_tokens",
    "max_tokens": "max_tokens",
    "empty_turn": "empty",
    "max_context": "error",
    "no_progress_loop": "error",
    "consecutive_identical_errors": "error",
    # A distinct stop reason: the engine aborted because the model looped on
    # a test that failed identically for several rounds. Its own exit code
    # (10) tells a supervisor "looped on a failing test" from other errors.
    "degenerate_test_loop": "degenerate_test_loop",
    # The engine stops a turn for these four and says why. Unmapped, they
    # fell through classify() to "done", so a run that stopped with its
    # task list open was indistinguishable from a finished one -- to the
    # CLI's JSON, to the service supervisor and to every measurement. The
    # engine's own comment at the stop site states the intent this makes
    # true: "the supervisor sees WHY it ended and resumes it".
    # The turn's OWN verification was still red when it ended: the engine
    # already ran it, forced up to two fix rounds and said loudly that the
    # final state was not re-verified -- and then ended "done" anyway, so
    # every program reading the outcome saw success. Measured 2026-11-18
    # across six swarm agents: five reported "done", and one of them had
    # left its own new integration test red. A turn may end with a red
    # check; it may not call that finished.
    "verify_still_red": "incomplete",
    "end_turn_open_tasks": "incomplete",
    "end_turn_tasks_unknown": "incomplete",
    "promised_no_tool_call": "incomplete",
    # A quota wait longer than the run's remaining budget is a ceiling.
    "quota_wait_exceeds_budget": "budget",
    # The turn submitted a plan that is still waiting for the person. The
    # tool returns "awaiting_approval" and keeps the mode at plan; what was
    # missing is that the OUTCOME said "done", so a supervisor resuming the
    # run saw success and nothing was ever executed.
    "plan_awaiting_approval": "awaiting_approval",
    # The person answered "no" to the plan. "refused" already means exactly
    # this in this vocabulary -- denied_by_user is deliberately left out of
    # APPROVABLE_REASON_CODES because somebody answered, and the answer was
    # no -- so the turn exits 5, as a refused call does.
    "plan_rejected": "refused",
}


#: The turn came to its own end rather than hitting a ceiling, an error or
#: a refusal. Named because the question is asked about CONTINUING: a turn
#: that ended with work left may be continued exactly as a finished one
#: may, and comparing against "done" alone silently stopped that the moment
#: "incomplete" existed.
ENDED_BY_ITSELF: frozenset[str] = frozenset({"done", "incomplete"})


def ended_by_itself(stop_reason: str) -> bool:
    """Whether ``stop_reason`` is a turn that ended on its own terms."""
    return str(stop_reason or "done") in ENDED_BY_ITSELF


def ended_without_an_answer(*, text: Any, tool_calls: Any, error: str) -> bool:
    """Whether a turn delivered nothing: no answer, no tool call, no error.

    One rule, two writers. ``agent_metrics.record_chat_turn`` counts it per
    turn as ``silent_exit`` and ``benchmark.ended_silently`` counts it per
    attempt; both used to spell the rule out themselves, which is how two
    stores came to describe the same turn differently.

    The ERROR is part of the rule, not a detail: a turn that raised
    delivered nothing either, and counting it here would put every endpoint
    failure into the column that exists to measure a model that stopped
    answering. Where a caller has no error in hand it must say so rather
    than pass ``""`` for "no error was seen" -- see the dashboard writer,
    which has only the two chunk lists and therefore applies a NARROWER
    rule on purpose (``tab_agent``'s footer).

    A ``text`` that is only whitespace is not an answer; a ``tool_calls``
    that is ``None`` is empty. Both are accepted for the same reason: the
    chat path hands a ``TurnResult`` whose ``tool_calls`` defaults to a
    list, the benchmark hands the trajectory's, and neither may differ in
    what the number means because of the shape of an empty.
    """
    if str(error or "").strip():
        return False
    if str(text or "").strip():
        return False
    return not (tool_calls or [])

_LOCK = threading.Lock()
_OBSERVERS: list["TurnObserver"] = []


def _redact(text: str) -> str:
    try:
        from .cli_approve import redact_preview
        return redact_preview(text)
    except Exception:
        return "<redacted: preview unavailable>"


def _observers() -> list["TurnObserver"]:
    with _LOCK:
        return list(_OBSERVERS)


def _bare(name: str) -> str:
    name = str(name or "")
    return name.rsplit("__", 1)[-1] if name.startswith("mcp__") else name


def denied(tool: str, reason_code: str, text: str = "") -> None:
    """The gate refused ``tool``. Never raises."""
    if reason_code in _NOT_A_REFUSAL:
        return
    for obs in _observers():
        try:
            obs._on_denied(_bare(tool), str(reason_code or ""), str(text or ""))
        except Exception:
            pass


def requested(*, request_id: str, tool: str, args: dict | None,
              preview: str, approvals_dir: bool) -> None:
    """A call is waiting for a human answer. Never raises."""
    for obs in _observers():
        try:
            obs._on_requested(str(request_id or ""), _bare(tool),
                              dict(args or {}), str(preview or ""),
                              bool(approvals_dir))
        except Exception:
            pass


def file_changed(path: str) -> None:
    """A write tool changed ``path`` (absolute or workspace-relative)."""
    for obs in _observers():
        try:
            obs._on_file_changed(str(path or ""))
        except Exception:
            pass


def pending_plan_reason(*, mode: str, awaiting: str, has_channel: bool,
                        tool_calls: Iterable[Any]) -> str:
    """The engine stop reason when this turn ended with a plan unsettled.

    Input: the permission mode now, the text of a plan still pending the
    person, whether an approval channel is bound, and the turn's tool calls.
    Output: ``"plan_awaiting_approval"`` (which :func:`classify` maps to the
    ``awaiting_approval`` stop reason) or ``""`` when the turn settled.

    Two states mean the person still has the plan on their screen:

    * ``awaiting`` is set -- the tool remembered it, which is what happens
      when someone was asked and did not answer in time.
    * Nobody could be asked at all (no channel bound) and the turn still
      submitted a plan with a body in it. There is then no state to read,
      because the tool answers "no approval channel" without recording one,
      and nothing later in the turn can have executed the plan: the mode is
      still ``plan``, since approving is exactly what leaves it. A call with
      an empty plan is not a submission (the tool refused it), which is why
      the body is checked rather than the call alone.

    Where the person DID answer, the answer decides: approving is exactly
    what leaves plan mode, so a turn that submitted a plan, had someone to
    ask, and is STILL in plan mode was answered "no". That is reported as a
    refusal, not as a finished turn: the requested change will not be made,
    and a supervisor scripting the run must not read exit 0 as success. (The
    tool's own answer for it is "rejected", which is what the model reads.)

    The names a delegate's call carries are namespaced
    (``mcp__server__tool``), so the bare name decides, as elsewhere.
    """
    if str(mode or "") != "plan":
        return ""
    if str(awaiting or "").strip():
        return "plan_awaiting_approval"
    submitted = False
    for call in tool_calls or ():
        name = str((call or {}).get("name") or "")
        if name.rsplit("__", 1)[-1] != "exit_plan_mode":
            continue
        if str(((call or {}).get("input") or {}).get("plan") or "").strip():
            submitted = True
            break
    if not submitted:
        return ""
    return "plan_awaiting_approval" if not has_channel else "plan_rejected"


def classify(*, error: str, engine_stop_reason: str,
             denials: Iterable[dict], ended_on_denial: bool) -> str:
    """The turn's ``stop_reason``; see the module docstring for the order."""
    if error:
        return "error"
    mapped = _ENGINE_STOP.get(str(engine_stop_reason or ""), "")
    if mapped:
        return mapped
    if ended_on_denial:
        last = list(denials)
        if last and last[-1].get("reason_code") in APPROVABLE_REASON_CODES:
            return "needs_approval"
        return "refused"
    return "done"


#: Engine stops that ``classify`` folds to "error" although nothing raised:
#: the engine ended the turn on purpose and said why only in a notice. Their
#: ``error`` was "", so every reader of the ``chat -p`` result -- the swarm's
#: final guard ("ended error: not final until a person ... decides"), the
#: mass-failure alarm, a person -- saw an error with no reason (measured
#: 2026-12-27..29: 33 member logs). :func:`record_stop` words it as
#: ``"<stop>: <why>"``; the headless result reports it in ``error``;
#: ``stop_reason`` and the key set are unchanged. ``_run_once``'s own dict
#: keeps ``error`` "" on purpose: its callers (continuations, the job wait,
#: the benchmark's scoring) read a non-empty error as a raised turn.
ENGINE_STOP_WHY: dict[str, str] = {
    "max_context": "the request exceeded the model's context window",
    "no_progress_loop": ("the same tool call returned the same data five "
                         "rounds in a row"),
    "consecutive_identical_errors": ("the same tool call failed the same way "
                                     "several rounds in a row"),
    "error": "the engine ended the turn on an error it did not name",
    "stopped": "the turn was stopped",
}

#: Words that mark a stop's OWN notice; the newest notice carrying them says
#: more than the fixed text (the identical-errors abort names its last error).
_STOP_NOTICE_MARK: dict[str, str] = {
    "max_context": "context window",
    "consecutive_identical_errors": "identical errors",
}

#: The clean engine stops a supervisor may resume once with a note: the
#: engine, not a person or the endpoint, ended the turn.
RESUMABLE_ENGINE_STOPS: frozenset[str] = frozenset({
    "max_context", "no_progress_loop", "consecutive_identical_errors"})

_STOP_ERROR_MAX = 160


def stop_text(engine_stop_reason: str, error: str = "",
              notices: Iterable[str] = ()) -> str:
    """``"<stop>: <why>"`` (at most 160 chars) for a stop in
    :data:`ENGINE_STOP_WHY` that :func:`classify` folds to "error" while
    ``error`` is empty; "" otherwise. ``why`` is the newest of ``notices``
    carrying the stop's mark, else the fixed text."""
    stop = str(engine_stop_reason or "")
    why = ENGINE_STOP_WHY.get(stop)
    if error or why is None or _ENGINE_STOP.get(stop) != "error":
        return ""
    mark = _STOP_NOTICE_MARK.get(stop)
    for text in reversed(list(notices or ())):
        if mark and mark in str(text or ""):
            why = str(text)
            break
    why = " ".join(why.split()).lstrip("\u26a0\ufe0f ")
    return f"{stop}: {why}"[:_STOP_ERROR_MAX]


def record_stop(engine: Any, engine_stop_reason: str, error: str = "",
                notices: Iterable[str] = ()) -> None:
    """Carry the turn's raw engine stop (``_turn_stop_reason_raw``) and its
    :func:`stop_text` (``_turn_stop_error``) on ``engine``."""
    for name, value in (("_turn_stop_reason_raw", str(engine_stop_reason or "")),
                        ("_turn_stop_error",
                         stop_text(engine_stop_reason, error, notices))):
        try:
            setattr(engine, name, value)
        except (AttributeError, TypeError):
            pass


def stop_error_of(engine: Any) -> str:
    """What :func:`record_stop` left on ``engine`` for the last turn, or ""."""
    return str(getattr(engine, "_turn_stop_error", "") or "")


def engine_stop_of(error: str) -> str:
    """The resumable engine stop a result's ``error`` names (as
    :func:`record_stop` wrote it), or ""."""
    head = str(error or "").split(":", 1)[0].strip()
    return head if head in RESUMABLE_ENGINE_STOPS else ""


class TurnObserver:
    """Collect one turn's gate decisions; optionally stream them.

    ``emit`` receives the ``permission_request`` / ``permission_denied``
    event dicts; ``mode`` returns the permission mode at the time of a
    request; ``workspace`` makes ``files_changed`` relative.
    """

    def __init__(self, *, emit: Callable[[dict], None] | None = None,
                 mode: Callable[[], str] | None = None,
                 workspace: Any = None) -> None:
        self._emit = emit
        self._mode = mode
        self._workspace = workspace
        self._lock = threading.Lock()
        self.denials: list[dict] = []
        self.requests: list[dict] = []
        self._files: list[str] = []
        self._denied_since_tool_use = False
        self._current_tool = ""
        self.notices: list[str] = []

    # -- lifetime --------------------------------------------------------
    def __enter__(self) -> "TurnObserver":
        with _LOCK:
            _OBSERVERS.append(self)
        return self

    def __exit__(self, *exc) -> None:
        with _LOCK:
            if self in _OBSERVERS:
                _OBSERVERS.remove(self)

    # -- what the turn reports ------------------------------------------
    def saw_notice(self, text: str) -> None:
        """Harness speech of this turn; the newest few are kept for
        :func:`record_stop`."""
        if text:
            with self._lock:
                self.notices = [*self.notices[-7:], str(text)]

    def saw_tool_use(self, name: str = "") -> None:
        """A new tool call started; earlier refusals were not the last.

        ``name`` stands in for the tool of a refusal reported without one
        (a shared read gate does not know which tool called it).
        """
        with self._lock:
            self._denied_since_tool_use = False
            self._current_tool = _bare(name)

    @property
    def ended_on_denial(self) -> bool:
        """A refusal arrived after the turn's last tool call started."""
        return self._denied_since_tool_use

    @property
    def files_changed(self) -> list[str]:
        with self._lock:
            return list(self._files)

    def summary(self, *, error: str, engine_stop_reason: str) -> dict:
        """The four result fields this module owns."""
        with self._lock:
            denials = [{"tool": d["tool"], "reason_code": d["reason_code"]}
                       for d in self.denials]
        return {
            "schema_version": SCHEMA_VERSION,
            "stop_reason": classify(
                error=error, engine_stop_reason=engine_stop_reason,
                denials=denials, ended_on_denial=self.ended_on_denial),
            "denials": denials,
            "files_changed": self.files_changed,
        }

    # -- the gate's side -------------------------------------------------
    def _send(self, event: dict) -> None:
        if self._emit is None:
            return
        try:
            self._emit(event)
        except Exception:
            pass

    def _on_denied(self, tool: str, code: str, text: str) -> None:
        with self._lock:
            tool = tool or self._current_tool
            self.denials.append({"tool": tool, "reason_code": code})
            self._denied_since_tool_use = True
        self._send({
            "type": "permission_denied",
            "tool": tool,
            "reason_code": code,
            "needs_approval": code in APPROVABLE_REASON_CODES,
            "text": _redact(text)[:_TEXT_MAX],
        })

    def _on_requested(self, request_id: str, tool: str, args: dict,
                      preview: str, approvals_dir: bool) -> None:
        shown = str(args.get("command") or args.get("path") or "")
        try:
            mode = str(self._mode() if self._mode else "")
        except Exception:
            mode = ""
        event = {
            "type": "permission_request",
            "request_id": request_id,
            "tool": tool,
            "shown": _redact(shown)[:_TEXT_MAX],
            "preview": _redact(preview)[:_PREVIEW_MAX],
            # The answer is a person's. A driver reading this is told who
            # decides, never asked to decide.
            "answered_by": "human",
            "mode": mode,
            "approvals_dir": approvals_dir,
        }
        with self._lock:
            self.requests.append(event)
        self._send(event)

    def _on_file_changed(self, path: str) -> None:
        rel = path
        if self._workspace:
            try:
                from pathlib import Path
                rel = str(Path(path).resolve().relative_to(
                    Path(self._workspace).resolve()))
            except Exception:
                rel = path
        with self._lock:
            if rel and rel not in self._files:
                self._files.append(rel)
