"""What every call meets before its tool's own rules: tool-call markup in a
shell command, an approval the session would answer itself, plan mode and a
tainted turn (moved from ``_run_permission_gate``).
"""
from __future__ import annotations

from .call import NEXT


def before_the_tool_rules(call):
    """Markup, the approval guard, plan mode and the tainted-turn gate."""
    (ac, ex, name, args, perms, mode, wall_limit_s, calc_notes,
     approval_seen, foreground_shell) = (
        call.ac, call.ex, call.name, call.args, call.perms, call.mode,
        call.wall_limit_s, call.calc_notes, call.approval_seen,
        call.foreground_shell)
    leaked = ac._leaked_call_markup(name, args)
    if leaked:
        return leaked

    # A pending approval is answered by the person, in every mode and
    # before anything is asked: a dialog here would ask the person to
    # approve the agent approving itself (approval_guard).
    if name == "bash":
        from .. import approval_guard as _approval_guard
        _answers = _approval_guard.answer_command(
            ac._prose_blanked(str(args.get("command", "") or "")))
        if _answers:
            ac._record_security_event(
                "approval_self_answer", name,
                str(args.get("command", "") or "")[:120], blocked=True)
            return _approval_guard.refusal(_answers)
        _operator = _approval_guard.operator_command(
            ac._prose_blanked(str(args.get("command", "") or "")))
        if _operator:
            ac._record_security_event(
                "operator_action_refused", name,
                str(args.get("command", "") or "")[:120], blocked=True)
            return _approval_guard.operator_refusal(_operator)

    if mode == "plan" and not ac._plan_mode_admits_for_delegate(name, perms):
        # The refusal, or a read-only command decided as default mode
        # with nobody to ask, as the CLI hook decides it.
        return ac._plan_ro.decide_in_plan_mode(
            ex, name, args, perms, wall_limit_s=wall_limit_s,
            calc_notes=calc_notes, approval_seen=approval_seen,
            foreground_shell=foreground_shell)

    # Untrusted text was read in this turn: sending out needs the
    # user's words or a person (tainted_turn). Before every rule that
    # could allow the call, in every mode.
    _tainted = ex._tainted_outward_gate(name, args, perms, mode)
    if _tainted is not None:
        return _tainted
    return NEXT
