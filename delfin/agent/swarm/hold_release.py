"""A person's release of a model hold, and the mark the tick is deaf to.

A mass-failure hold (``guard``: two or more members on the same endpoint
error within ``MASS_FAILURE_WINDOW_S``) could only expire on its own. When
the operator FIXED the cause — rotated the key, corrected the model name —
members still waited out the rest of the hour, and hand-editing
``.guard.json`` under the running tick was silently overwritten by its next
``_save`` (measured 2026-12-17, the key outage). The door is
``guard.release_hold``, and this module is where it lives: extracted 2026-12-19
(package q-model-hold-release-r1219) because ``guard.py`` stood two lines
under its size budget, and the release grew the who/why record and the
agent-session refusal that made it an operator's act, not a tool call.

Two rules make the release safe, and both live in :func:`release_hold`:

* it takes the TICK's own lock for its whole load-change-save, so a tick pass
  can neither lose the release (it saves over it) nor resurrect the hold
  (its scan sees the release recorded);
* the stamp it leaves (``hold_releases``) is what ``holdscan`` deafens the
  failure scan to: failures BEFORE the release are the fixed outage, a
  failure NEWER than it re-earns the hold from the member's own ending —
  so a release whose cause was NOT fixed is overwritten by reality within
  the next members, never a silent loop.

Refusing inside an agent session (``approval_guard.inside_agent_session``)
is the library's own check, the same layer ``audit_restart.restart`` and
``schedule_commands`` refuse at: a swarm member may lift no hold, and the
``approval_guard.operator_command`` command-shape check in front of it is a
convenience over this control, not the control itself.

The functions read and write the tick's store only through ``guard``'s own
seams (``_load``/``_save``/``_now``, looked up on the module at call time),
so the damage quarantine, the atomic write and the tests' clock seam stay
where they are — and the import of ``guard`` stays lazy, because ``guard``
imports this module at its top.
"""
from __future__ import annotations


#: Releases a person made, per model: ``{model: epoch}``. They live IN the
#: tick's own store so ``_holds`` cannot resurrect a lifted hold from the old
#: failures (:func:`release_hold`); a restarted tick inherits them like the holds.
HOLD_RELEASES = "hold_releases"


def _who() -> str:
    """The OS account that ran the release (who the audit log names).

    The ``merge.record_verdict`` rule: the claimed actor and the account that
    actually typed the command are both recorded. ``getpass.getuser`` walks
    several environment variables and can itself fail; an unknown actor is
    recorded as empty and said, never guessed."""
    import getpass

    try:
        return getpass.getuser()
    except Exception:                       # OSError, KeyError, unknown host
        return ""


def release_lost_holds() -> None:
    """Lift the lost-holds mark (``guard._lost_holds``) on a person's decision.

    The mark refuses every start until the holds it stood for would have
    expired; the notice names ``clear-stop`` as the way to end it sooner, once
    a person has looked at the kept bytes. It goes through the tick's own
    reader and writer (``_load`` quarantines a store that does not parse, and
    ``_save`` is atomic) and leaves ``model_holds`` alone: the holds the store
    does know still stand. A release that cannot be written says nothing.
    """
    from . import guard

    try:
        st = guard._load()
    except guard._CannotRecord:
        return
    if not st.get(guard._HOLDS_UNKNOWN):
        return
    st.pop(guard._HOLDS_UNKNOWN, None)
    st.pop(guard._HOLDS_UNKNOWN_SINCE, None)
    try:
        guard._save(st)
    except guard._CannotRecord:
        return
    guard._attention("session_state", "Swarm hold store: lost holds released by a person",
                     "the mark that refused every start after the hold store was "
                     "damaged was lifted by clear-stop; a model that still fails "
                     "re-earns its hold from its members' own endings")


def release_hold(model: str, reason: str) -> dict:
    """Lift a model's hold on a person's decision, once its cause is fixed.

    A mass-failure hold stands ``MASS_FAILURE_WINDOW_S`` after the LAST
    failure, so when an operator has fixed the cause (a new key, verified)
    the only ways out were waiting an hour or hand-editing ``.guard.json``
    under the running tick -- an edit the tick's next ``_save`` silently
    overwrote (measured 2026-12-17, the key outage). This is the door: it
    takes the TICK's own lock for its whole load-change-save, so a tick pass
    can neither lose the release (it saves over it) nor resurrect the hold
    (its scan sees the release recorded), and it refuses a model that is not
    held -- a release of nothing must not suppress a future real hold. The
    failures the release covers are then deaf to ``_holds``: only a failure
    NEWER than the release re-earns the hold, so a model that still fails is
    held again from its members' own new endings.

    Refused inside an agent session (``refused`` with why): lifting a hold
    declares the cause fixed, which is the operator's judgement, not a
    member's -- the same door ``audit_restart`` closes. The record names
    WHO (the OS account), WHEN (the release stamp) and WHY (the reason) in
    the run's events and the attention notice.
    """
    from ..approval_guard import inside_agent_session
    from . import guard

    if inside_agent_session():
        return {"released": False,
                "error": "refused: this process was started by an agent "
                         "session. Lifting a model hold declares its cause "
                         "fixed -- a person at a terminal runs it."}
    if not model:
        return {"released": False, "error": "no model named"}
    if not (reason or "").strip():
        return {"released": False, "error": "a release names its reason"}
    who = _who()
    try:
        with guard.wave._flock(guard.wave.root() / ".tick.lock"):
            st = guard._load()
            holds = st.get("model_holds") or {}
            row = holds.get(model)
            if not isinstance(row, dict):
                return {"released": False,
                        "error": f"{model} is not held (nothing to release)"}
            holds.pop(model)
            st.setdefault(HOLD_RELEASES, {})[model] = round(guard._now(), 1)
            guard._save(st)
    except guard._CannotRecord as exc:
        return {"released": False,
                "error": f"the release could not be recorded: {exc}"}
    members = [str(m) for m in (row.get("members") or [])]
    if members:                                  # the run that saw the outage
        guard.wave.record(members[0].split("/")[0], "hold_released", model,
                          model=model, hold_kind=row.get("kind"),
                          reason=str(reason)[:200], members=members, by=who)
    guard._attention("session_state", f"Swarm hold on {model} released by a person",
                     f"released ({row.get('kind')}, {len(members)} members) by a "
                     f"person's decision ({who or 'account unknown'}): "
                     f"{str(reason)[:160]}. The failures before the release no "
                     "longer hold the model; a NEW failure re-earns the hold "
                     "from the members' own endings.")
    return {"released": True, "model": model, "kind": row.get("kind"),
            "members": members, "by": who}
