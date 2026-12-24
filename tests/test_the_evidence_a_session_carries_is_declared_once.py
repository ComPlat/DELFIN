"""Evidence was exported by a hand-written list, and the list was short.

``_export_evidence`` named six fields. The engine kept eight. The two it
forgot were both guards:

``_observed_ledger_available`` (read as ``ledger_available``) came back
False after every resume while ``_last_observed_files`` came back fully
populated -- so the location claim guard was switched off for the first
answer of every resumed session, holding a ledger it had been told did
not exist.

``role_test_evidence`` is the ledger behind "a PASS with NO recorded test
execution is downgraded to UNTESTED". It came back empty while
``role_verdicts`` came back restored, so a restored test_agent PASS faced
no veto.

Neither omission is interesting on its own. The shape is: a list of
fields maintained by hand, next to a set of fields maintained by need,
and nothing that notices when they drift apart.

The declaration was introduced to end that. It did not, because it was
one of THREE hand-written lists:

1. the declaration itself;
2. ``reset_cycle``, which hand-cleared three of the eight fields -- so a
   brand-new conversation started holding the previous one's tool-name
   set and a delegation flag already satisfied, which suppressed the
   delegation reminder for work that had never delegated anything;
3. this test, whose coverage case compared the declaration to a literal
   set written beside it in this file. It asserted ``kept <= declared``
   where ``kept`` was a copy of ``declared``. A ninth ledger passed
   green, while the docstring above it claimed the test walked the
   engine's attributes.

So: one declaration that export, restore AND reset iterate, and a test
that enumerates the engine for real. The enumeration found the ninth and
tenth ledger on its first run -- ``_tasklist_satisfied`` and
``_session_errors``, both session-scoped, neither carried across a
resume nor cleared on a new cycle.

``saved_at`` is stamped as part of the same change. Nothing acts on it
yet, deliberately: a resumed session that asserts "the tests pass now"
is currently believed on a ledger recorded against a tree that may have
moved since, and the fix for that is to say where the evidence came
from, not to throw it away -- discarding it is what produced the false
"unverified" caveats that made exporting necessary in the first place.
"""

from __future__ import annotations

import ast
import inspect
import pathlib

import pytest

from delfin.agent.engine import AgentEngine


def _engine() -> AgentEngine:
    eng = AgentEngine.__new__(AgentEngine)
    for spec in AgentEngine._SESSION_FIELDS:
        setattr(eng, spec.attr, spec.reset())
    return eng


def _populated() -> AgentEngine:
    eng = _engine()
    eng.role_verdicts = {"test_agent": {"status": "pass"}}
    eng.role_test_evidence = {"test_agent": ["pytest -q: 12 passed"]}
    eng._trimmed_chars_since_floor = 4096
    eng._last_observed_files = {"delfin/agent/engine.py"}
    eng._observed_ledger_available = True
    eng._exec_commands_session = ["pytest -q"]
    eng._session_tool_names = {"read_file", "bash"}
    eng._delegation_satisfied = True
    eng._tasklist_satisfied = True
    eng._session_errors = [{"key": "k", "tool": "bash", "error": "boom",
                            "count": "2"}]
    return eng


def _round_trip(eng: AgentEngine) -> AgentEngine:
    data = {"evidence": eng._export_evidence()}
    out = _engine()
    out._restore_evidence(data)
    return out


# ---------------------------------------------------------------------------
# The two that were dropped
# ---------------------------------------------------------------------------

def test_the_observed_ledger_flag_survives():
    """False here means the location guard runs disabled while holding a
    populated ledger."""
    assert _round_trip(_populated())._observed_ledger_available is True


def test_the_test_evidence_survives():
    """Empty here means a restored PASS has nothing that can veto it."""
    assert _round_trip(_populated()).role_test_evidence == {
        "test_agent": ["pytest -q: 12 passed"]}


def test_a_flag_that_was_false_stays_false():
    """Restoring must not invent a ledger either."""
    assert _round_trip(_engine())._observed_ledger_available is False


# ---------------------------------------------------------------------------
# ...and everything that already worked still does
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("attr,expected", [
    ("_last_observed_files", {"delfin/agent/engine.py"}),
    ("_exec_commands_session", ["pytest -q"]),
    ("_session_tool_names", {"read_file", "bash"}),
    ("_delegation_satisfied", True),
    ("role_verdicts", {"test_agent": {"status": "pass"}}),
    ("_trimmed_chars_since_floor", 4096),
])
def test_the_existing_fields_round_trip(attr, expected):
    assert getattr(_round_trip(_populated()), attr) == expected


def test_a_session_saved_before_this_existed_still_loads():
    eng = _engine()
    eng._restore_evidence({})
    assert eng._last_observed_files == set()
    assert eng.role_test_evidence == {}


def test_malformed_evidence_does_not_raise():
    eng = _engine()
    eng._restore_evidence({"evidence": {"observed_files": 7,
                                        "role_test_evidence": "nonsense"}})
    assert isinstance(eng.role_test_evidence, dict)


# ---------------------------------------------------------------------------
# The ninth and tenth ledger, which the old coverage test could not see
# ---------------------------------------------------------------------------

def test_the_task_list_flag_survives():
    """Not carried, the reminder re-fired after a resume for a task list
    that already existed."""
    assert _round_trip(_populated())._tasklist_satisfied is True


def test_the_session_error_memory_survives():
    """"do NOT repeat these" is worth nothing when the list comes back
    empty on the turn most likely to repeat them."""
    assert _round_trip(_populated())._session_errors == [
        {"key": "k", "tool": "bash", "error": "boom", "count": "2"}]


# ---------------------------------------------------------------------------
# The drift is made impossible, not fixed three times
# ---------------------------------------------------------------------------

def _engine_source_tree() -> ast.ClassDef:
    """The AgentEngine class body together with the bodies of every class it
    inherits from (the engine_parts mixins): an attribute a mixin method
    assigns is the engine's attribute all the same."""
    classes = []
    for klass in AgentEngine.__mro__:
        if klass is object:
            continue
        source = pathlib.Path(inspect.getfile(klass)).read_text(
            encoding="utf-8")
        tree = ast.parse(source)
        classes.append(next(n for n in tree.body
                            if isinstance(n, ast.ClassDef)
                            and n.name == klass.__name__))
    merged = classes[0]
    for extra in classes[1:]:
        merged.body.extend(extra.body)
    return merged


def _assigned_attributes(node: ast.AST) -> set[str]:
    """Every ``self.<name>`` the given tree assigns to."""
    out: set[str] = set()
    for sub in ast.walk(node):
        targets: list[ast.expr] = []
        if isinstance(sub, ast.Assign):
            targets = list(sub.targets)
        elif isinstance(sub, (ast.AnnAssign, ast.AugAssign)):
            targets = [sub.target]
        for t in targets:
            if (isinstance(t, ast.Attribute)
                    and isinstance(t.value, ast.Name)
                    and t.value.id == "self"):
                out.add(t.attr)
    return out


# Every attribute AgentEngine keeps that is deliberately NOT carried
# across a resume, with the reason it is not. This list is the enumeration
# working: adding an attribute to the engine now forces the question
# "does a resumed session need this?" to be answered here, in one line,
# instead of being answered by silence three releases later.
_NOT_CARRIED = {
    # When this PROCESS last moved the stored session's heartbeat forward
    # (the per-tool-call tick in _keep_stored_heartbeat_fresh). A
    # monotonic clock reading means nothing in another process, and a
    # resumed session should refresh "last seen" at once rather than wait
    # out a limiter it inherited -- which is what 0.0 does.
    "_last_session_heartbeat",
    # The BudgetLedger the budget methods delegate to: it holds no state of
    # its own (it reads the engine's fields through its engine reference)
    # and is rebuilt on first use, so a resumed session gets a fresh one.
    "_budget_ledger_obj",
    # Per request: the observed-number pool of the request a harness turn
    # (job wake-up) continues. A resumed session starts its next request
    # with a message, and that message starts a fresh pool anyway.
    "_request_evidence",
    # The git-errors steering block of the current turn: rebuilt from each
    # user message, nothing a resumed session needs.
    "_repo_errors_hint",
    # Per turn: what the turn verified (turn_verification), read by the
    # test-claim caveat of the same turn; the next turn starts its own.
    "_last_turn_verification",
    # Per turn: the VR1 number+unit claim records of the answer just
    # returned (claim -> file, line, verdict), shown next to that answer;
    # the next turn verifies its own answer from scratch.
    "last_claim_verification",
    # The experiment-discipline steering block of the current turn, the
    # same kind of per-message pointer.
    "_experiment_hint",
    # The message that opened the current turn, read by the turn-end
    # edit_signals caveat; a resumed session has no turn behind it.
    "_turn_request",
    # Per turn: whether the exists-first note was said, and the definition
    # index it was judged against; rebuilt by the next turn that needs it.
    "_exists_first_turn",
    # Counts of multi-step shell commands for the third-repetition note; a
    # resumed session counts from zero, which says less, not more.
    "_repeated_sequences",
    # U5: per-turn DSML re-request latches, re-armed by every real user turn.
    "_dsml_leak_spent", "_dsml_guard_active",
    # LK1: the per-turn DSML re-request budget, rebuilt by every real user
    # turn; a resumed session starts with no turn and no budget behind it.
    "_dsml_policy",
    # Per turn: the history a fresh start cut in THIS turn, given back only
    # if the same turn ends unanswered; reset at every turn start.
    "_fresh_cut_this_turn",
    # -- per-turn latch: the follow-up note of the turn that just ended;
    #    a resumed session starts with no turn behind it --
    "pending_turn_continuation", "_continuation_fired",
    # -- per turn (L2): what was just typed, which skills the turn before
    #    loaded, and whether the one corrects the other. A resumed session
    #    has no turn behind it, so its first message corrects no skill --
    #    the direction that proposes less --
    "_typed_now", "_skills_used_turn", "_skill_correction",
    # The stall guard counts identical turn endings of THIS run; a resumed
    # session starts with a clean count and no stop.
    "_stall_guard", "_stall_guard_stopped",
    # -- one-shot per turn: the terminal sets it for THIS turn's fresh
    #    start; a resumed session has no turn behind it --
    "start_fresh",
    # -- the time of the last user message, the task ticker's stale
    #    reference; a resumed session marks nothing stale until the next
    #    message, which is the safe direction --
    "last_user_message_at",
    # -- construction: rebuilt from the launch arguments, never restored --
    "repo_dir", "backend", "provider", "effort", "client", "loader",
    "_lock", "_agent_workspace_dir", "_is_delfin_workspace", "_distiller",
    "_context_tracker", "_progressive_disclosure", "_live_state",
    "_turn_gate", "_trace_id",
    # -- restored explicitly, outside the declaration, with side effects --
    "mode",             # _load_mode() reloads the role definitions
    "mode_description",  # a product of _load_mode
    "route",             # a product of _load_mode
    "messages",          # the conversation itself
    "session_id",        # also re-binds the task list
    # -- per-TURN scratch: meaningless the moment the turn ends -----------
    "_last_structured_verdict", "_last_test_evidence", "_last_turn_tools",
    "_saw_message_start", "_floor_captured_this_turn",
    "_claim_guard_active", "_claim_guard_corrected", "_exec_pending",
    "_trace_pending", "_turn_in_flight", "_turn_start_cost",
    #    The executed commands of THIS turn (the citation guard's
    #    acted-on evidence): a path the turn ran is its own proof, and a
    #    later turn's commands must not ground an earlier answer.
    "_exec_commands_turn",
    #    What the LAST turn's cost meant (measured / non-billing /
    #    unpriced). Written into that turn's metrics row as it ends, so
    #    the row carries it; a resumed session asks the pricing table
    #    about its own next turn and needs nothing from the old one.
    "_last_turn_price_state",
    #    ...and whether that turn's SIZE could be measured. Same
    #    reasoning: the row carries it, and the next turn's provider
    #    answers for itself. The two COUNTS behind it
    #    (_measured_token_turns / _untokened_turns) are declared session
    #    state, like the price counters.
    "_last_turn_token_state",
    "_cost_cap_hit", "_cost_cap_value", "_ambiguous_columns_turn",
    #    The input-token breaker's per-turn pair, and the token totals
    #    this turn started from. All four are re-read at the top of every
    #    turn, so a resumed session that carried them would compare the
    #    new turn against the old turn's baseline.
    "_token_cap_hit", "_token_cap_value",
    "_turn_start_input_tokens", "_turn_start_output_tokens",
    "_truncated_tools_turn", "_turn_steers", "_stop_requested",
    "_steering_delivered",
    "_steering_refreshes",
    #    Output tokens of the round still streaming, for the status line;
    #    cleared when the round's billed count arrives.
    "_round_output_live",
    #    Whether this SESSION has already been told that the first turn on
    #    a slow-starting model takes minutes. Not carried: a resumed
    #    session faces the endpoint's prefix cache cold again, so it earns
    #    the notice again.
    "_cold_start_noted",
    #    Whether THIS turn has already been told it is answering in the
    #    wrong language. Per turn on purpose: a resumed session that
    #    inherited a spent latch would stay silent through its first
    #    wrong answer, which is the defect the latch belongs to.
    "_language_note_sent",
    #    Whether THIS turn has already been told its work is drifting into
    #    a second folder. Per turn for the same reason as the language
    #    latch above it.
    "_stray_write_noted",
    #    The request-head check's per-turn diagnostics, from the
    #    prompt_head mount: findings of the last composed turn, the rows
    #    of that turn (for the cross-turn prefix), the cross-turn prefix
    #    report, and the set of findings already warned about. Not carried: a
    #    resumed session composes a fresh first turn anyway, so the
    #    report would be recomputed from that turn's rows; carrying the
    #    last turn's rows across a resume would hold prompt-sized bytes
    #    in a resumed session's memory for nothing.
    "_prompt_head_findings",
    "_prompt_head_last_sections",
    "_prompt_head_prefix",
    "_prompt_head_noted",
    #    Whether THIS turn's message was a greeting and nothing else.
    #    Read by the cross-session task notice, which must not hand a
    #    backlog to a model that was only greeted.
    "_turn_is_bare_greeting",
    # -- a fact about this PROCESS, not about the conversation ------------
    #    Set when a saved conversation is loaded. Exporting it would write
    #    "this came off disk" into the file that IS the disk copy, and a
    #    restore sets it again anyway.
    "_history_restored",
    # -- the message being answered right now -----------------------------
    #    The figure guard reads it so a number the USER typed grounds
    #    itself. It is the current turn's input; carrying it across a
    #    resume would let a figure from a previous conversation excuse
    #    one stated in this one.
    "_last_user_message",
    # -- the name of THIS turn's office figure ledger ----------------------
    #    The ledger it names lives in memory in this process, so the token
    #    means nothing to another one. Carrying it would name a ledger that
    #    does not exist — and the empty-ledger reading is the strict one,
    #    so a resumed turn would caveat figures its own tools produced.
    "_figure_ledger_token",
    # -- the correction budget, spent at most once per turn ---------------
    #    Kept apart from the VERDICT (_claim_guard_corrected) so the green
    #    "answer corrected" line comes from a re-scan rather than from
    #    having tried. Neither is worth carrying: a resumed session has
    #    not spent anything yet.
    "_claim_guard_spent",
    # -- the stop's owner, and the counter it is stamped from -------------
    #    A stop belongs to the turn that asked for it — that is what keeps
    #    the next message from erasing it. Nothing about that survives the
    #    process: on resume there is no turn in flight to own a stop, and
    #    a serial carried across would let a stale id match a fresh turn.
    "_turn_serial", "_turn_id", "_stop_owner_turn",
    # -- the last turn's diagnosis, shown once and cleared next turn ------
    "last_empty_turn",
    #    The last turn's answer before the harness's notes: read once by the
    #    headless run that reports it; a resumed session has no such turn.
    "last_model_answer",
    #    How the last turn ended ("length" = cut at the token ceiling).
    #    Read once, right after that turn, to decide whether to continue
    #    it; a resumed session has no turn that just ended.
    "last_turn_stop_reason",
    #    When this process last told the operator it stalled: a throttle
    #    for the notes of THIS process, not a fact about the session.
    "_operator_note_last",
    # -- the live system prompt: its TEXT carries the injected memory and
    #    is deliberately never written to disk. Its SIZE is carried, as
    #    _system_prompt_chars, which is declared.
    "last_system_prompt",
    # -- resolved per process from the active model / settings ------------
    #    _window_tokens / _window_caps are the stores behind the
    #    context_window_tokens and _active_capabilities properties;
    #    _window_generation and _window_assigned order the background
    #    window probe against direct writes in THIS process only.
    "_window_tokens", "auto_compact_pct", "_window_caps",
    "_window_generation", "_window_assigned",
    # -- reports about the last operation, not state to continue from -----
    "last_compaction_info",   # persisted by the callers, not the exporter
    "last_restore_report",
    # -- re-armed once per process on purpose ------------------------------
    "_foreign_tasks_shown",   # a resumed session may re-show the notice
    # The "no USD ceiling is in force" notice. The COUNTS behind it are
    # declared session state, because a resumed run's spend figure means
    # nothing without them; this flag is only "has the agent been told",
    # and the agent of a resumed session has not been.
    "_unmeasured_budget_notice_shown",
    # The same flag for the token dimension's own "this cannot be fully
    # measured" notice, re-armed for the same reason.
    "_unmeasured_token_notice_shown",
    # Which budget levels have already been raised in the attention inbox.
    # Same reasoning one line up, from the other side: the notice exists
    # for a user who is not watching, and a resumed run is a new chance
    # for them to be away. Re-raising once per level in the new process
    # is the behaviour worth having; carrying the flags would mean a
    # resumed run that stops on its ceiling says nothing at all.
    "_budget_attention_levels",
    "_prompt_session_serial",
    # The system prompt held since the session's first turn, with the
    # section texts already given and the messages that carried updates.
    # A resumed process starts with a cold cache anyway, so it rebuilds
    # the prompt whole on its first turn; carrying it would hold message
    # references that do not survive serialisation.
    "_held_prompt",
    # The user row an empty turn took back, held so the exact 'continue'
    # the notice recommends re-attaches it. Held IN MEMORY: the surfaces
    # that show the empty-turn notice (the live dashboard session, the CLI
    # REPL) deliver that 'continue' to the same engine object, which is
    # what the incident's tests pin. An engine REBUILT from the stored
    # session loses the hold -- but the store lost the row to the
    # take-back already on origin/main (the engine_messages in the field
    # report started with 'continue'), so a rebuild is no worse through
    # this attribute than without it. Carrying it through the store (one
    # _SessionField; a message row is JSON-safe {role, content}) is the
    # strictly-better follow-up; it was drafted, and the safety layer
    # refused an agent writing its own file, so it awaits a person.
    "_held_unanswered_row",
}


def test_every_attribute_the_engine_keeps_is_classified():
    """The test that matters, and the one that used to be a lie.

    It walks the engine's own attribute assignments -- not a copy of the
    declaration written beside it -- and fails when one is neither
    declared as session state nor listed above as deliberately dropped.
    """
    declared = {spec.attr for spec in AgentEngine._SESSION_FIELDS}
    found = _assigned_attributes(_engine_source_tree())
    unclassified = found - declared - _NOT_CARRIED
    assert not unclassified, (
        f"AgentEngine keeps {sorted(unclassified)}, and nothing says "
        f"whether a resumed session needs it. Add it to _SESSION_FIELDS "
        f"(carried across a resume, exported, restored and reset from one "
        f"declaration) or to _NOT_CARRIED in this file, with the reason."
    )


def test_the_classification_list_does_not_rot():
    """A name listed as deliberately dropped that the engine no longer
    keeps is a stale entry hiding the next real one."""
    found = _assigned_attributes(_engine_source_tree())
    stale = _NOT_CARRIED - found
    assert not stale, f"no longer engine attributes: {sorted(stale)}"


def test_a_declared_field_is_never_also_listed_as_dropped():
    declared = {spec.attr for spec in AgentEngine._SESSION_FIELDS}
    assert not (declared & _NOT_CARRIED)


def test_the_export_is_built_from_the_declaration():
    state = _populated().export_state()
    evidence = state.get("evidence") or {}
    for spec in AgentEngine._SESSION_FIELDS:
        where = evidence if spec.section == "evidence" else state
        assert spec.key in where, (
            f"{spec.attr} is declared but not exported into "
            f"{spec.section}")


def test_the_evidence_is_stamped_with_when_it_was_taken():
    """Nothing reads it yet; a guard that wants to say 'this came from an
    earlier session' needs it to exist first."""
    assert _populated()._export_evidence().get("saved_at")


# ---------------------------------------------------------------------------
# The third list: the reset
# ---------------------------------------------------------------------------

def test_the_reset_returns_every_declared_field_to_a_fresh_value():
    """reset_cycle hand-cleared three of eight. The five it forgot were
    carried into the next conversation."""
    eng = _populated()
    eng._reset_session_fields()
    for spec in AgentEngine._SESSION_FIELDS:
        got = getattr(eng, spec.attr)
        if spec.attr == "_run_started_at":
            continue          # a clock: fresh means "now", not a constant
        assert got == spec.reset(), (
            f"{spec.attr} survived a reset as {got!r}")


def test_a_new_conversation_does_not_inherit_the_previous_tool_names():
    """The concrete consequence: the delegation reminder was suppressed
    for a cycle that had never delegated anything."""
    eng = _populated()
    eng._reset_session_fields()
    assert eng._session_tool_names == set()
    assert eng._delegation_satisfied is False


def test_a_mode_switch_keeps_the_evidence_for_the_history_it_keeps():
    """The narrow reset: role-keyed values go, the ledgers for the
    conversation that is being kept stay."""
    eng = _populated()
    eng._reset_session_fields(role_scoped_only=True)
    assert eng.role_verdicts == {}
    assert eng.current_role_index == 0
    assert eng._exec_commands_session == ["pytest -q"]
    assert eng._last_observed_files == {"delfin/agent/engine.py"}


def test_the_reset_path_hand_clears_nothing_beside_the_declaration():
    """The third hand-written list, caught mechanically."""
    cls = _engine_source_tree()
    reset = next(n for n in cls.body
                 if isinstance(n, ast.FunctionDef) and n.name == "reset_cycle")
    touched = _assigned_attributes(reset)
    # Names reset_cycle is allowed to set itself: they are not session
    # LEDGERS, they are the identity of the new cycle.
    allowed = {"messages", "session_id", "_foreign_tasks_shown",
               "_prompt_session_serial", "_stop_requested"}
    declared = {spec.attr for spec in AgentEngine._SESSION_FIELDS}
    assert not (touched & declared), (
        f"reset_cycle hand-clears {sorted(touched & declared)} beside the "
        f"declaration that already resets it")
    assert touched <= allowed, f"unexpected: {sorted(touched - allowed)}"
