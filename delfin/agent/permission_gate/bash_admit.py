"""Bypass, and what runs without a dialog in the other modes: the auto-allow
list, the read-only shapes, information calls, checked calculations and the
cage (moved from ``_run_permission_gate``).
"""
from __future__ import annotations

from pathlib import Path

from .call import NEXT


def bypass(call):
    """bypassPermissions: the trash rule, then the second opinion."""
    (ac, ex, name, args, perms, mode, foreground_shell, cmd,
     _env_root_approved) = (
        call.ac, call.ex, call.name, call.args, call.perms, call.mode,
        call.foreground_shell, call.cmd, call.env_root_approved)
    if mode == "bypassPermissions":
        # Bypass: only the deny-list still applies; everything else
        # runs unattended. Use this only inside trusted workflows.
        # The classifier is the one second look this profile has.
        # A root-prefix environment the user just approved in its
        # own dialog runs on that yes.
        if _env_root_approved:
            return None
        # Nobody reads a bypass command, so what it destroys must
        # be restorable: a file the undo journal cannot hold, git
        # does not hold and this session did not write is moved to
        # the workspace's trash instead (unrestorable). A foreground
        # command whose target lies in a root the overlay holds
        # (overlay_workspace) is restorable whatever it does there.
        from .. import unrestorable as _unrestorable
        _wd = Path(perms.workspace)
        if args.get("cwd"):
            _wd = _wd / str(args.get("cwd"))
        _lost = _unrestorable.refusal(
            cmd, _wd, perms,
            covered=(ac._overlay_covers(perms) if foreground_shell
                     else None))
        if _lost is not None:
            return _lost
        return ex._classifier_second_opinion(perms, name, args, mode)
    return NEXT


def admissions(call):
    """The admissions that answer without a dialog."""
    (ac, ex, name, args, perms, mode, caged_admission, wall_limit_s,
     calc_notes, cmd, egress, _approved_here) = (
        call.ac, call.ex, call.name, call.args, call.perms, call.mode,
        call.caged_admission, call.wall_limit_s, call.calc_notes, call.cmd,
        call.egress, call.approved_here)
    # What cannot be undone goes to the person whenever one can be
    # asked: no standing grant below -- the allow list (a remembered
    # "always" included), a read-only shape, an information or
    # calculation admission, the cage -- answers in their place.
    _person_decides = ac._irreversible_needs_person(
        perms, "bash", {"command": cmd, "cwd": args.get("cwd")}, mode)
    if perms.matches_bash_auto_allow(cmd) and not _person_decides:
        # The list matches the command's spelling, not its purpose.
        return ex._classifier_second_opinion(perms, name, args, mode)
    # A command that is EXACTLY one of a few harmless forms is
    # approved by rule (read_only_shapes): the dialogs they raised
    # were answered "yes" every time and taught nothing. Reached
    # only here -- after the deny list, the secret scan and the
    # refusal ledger -- and the read and write path gates still run
    # on the command afterwards. A switched-off shape, an unreadable
    # setting or any failure falls through to the dialog.
    try:
        from .. import read_only_shapes as _ros
        from delfin.user_settings import load_settings as _ros_load
        _ros_cfg = _ros.read_only_shapes_from_payload(_ros_load() or {})
        # Only for a command that runs in the workspace itself: a
        # path is judged against the workspace, and a `cwd` would
        # make it mean something else (another root, another repo).
        _ros_cwd = str(args.get("cwd") or "").strip()
        if _ros_cwd and Path(_ros_cwd).resolve(strict=False) == \
                Path(perms.workspace).resolve(strict=False):
            _ros_cwd = ""
        _ros_shape = (_ros.matches_with(
            cmd, str(perms.workspace),
            set(_ros_cfg.get("enabled_shapes") or ()))
            if _ros_cfg.get("enabled") and _ros_cwd in ("", ".")
            else "")
    except Exception:
        _ros_shape = ""
    if _ros_shape and not _person_decides:
        ac._record_security_event(
            "read_only_shape", "bash",
            f"{_ros_shape}: {cmd[:80]}", blocked=False)
        return ex._classifier_second_opinion(perms, name, args, mode)
    # A calculation (xtb, crest, orca, sbatch): calc_policy checks
    # its setup and its resources on this host. Passed, it starts
    # without a dialog and is named in the security-event panel;
    # failed, it stays off the caged admission and the dialog (or
    # the refusal when nobody can be asked) states the reason. An
    # ask or deny rule of the user's keeps it in the dialog, and an
    # upload the egress scan flagged is never admitted here.
    _calc = ac._calculation_verdict(perms, cmd, args, wall_limit_s)
    _calc_reason = ""
    # An information call (`xtb --version 2>&1 | head -3`, `command
    # -v crest`) starts nothing: admitted here when every other
    # segment is auto-allowed, within the managed only_allow, with
    # no rule of the user's on it; never named as a calculation.
    if (_calc is not None and getattr(_calc, "information", False)
            and _calc.admit and egress is None
            and not _approved_here and not _person_decides
            and ac._managed_only_allow_admits(perms, cmd)):
        _info_rule = ac._permission_rule_hit(perms, "bash",
                                          {"command": cmd})
        if _info_rule is not None and _info_rule[0] == "deny":
            return ac._refuse_by_rule("bash", _info_rule[1])
        if _info_rule is None:
            ac._record_security_event(
                "information_call", "bash", _calc.summary[:200],
                blocked=False)
            return ex._classifier_second_opinion(
                perms, name, args, mode)
    if _calc is not None and _calc.calculation:
        _calc_rule = ac._permission_rule_hit(perms, "bash",
                                          {"command": cmd})
        if _calc_rule is not None and _calc_rule[0] == "deny":
            return ac._refuse_by_rule("bash", _calc_rule[1])
        if (_calc.admit and _calc_rule is None and egress is None
                and not _approved_here and not _person_decides):
            ac._record_security_event(
                "calculation_admitted", "bash",
                _calc.summary[:200], blocked=False)
            verdict = ex._classifier_second_opinion(
                perms, name, args, mode)
            if verdict is None and calc_notes is not None:
                calc_notes.append(_calc.summary)
                # Every engine launch this gate sees was started
                # by hand -- one through run_application never
                # reaches it -- so the run carries back the one
                # fact the model could not otherwise know: a
                # checked route exists. Wired once that route ran
                # under the same check as this one (spin parity
                # included); ONCE per session, because a run that
                # starts 46 calculations by hand would otherwise
                # carry 46 copies of the same 400 characters.
                from .. import calc_policy as _cp_route
                _route = _cp_route.adapter_route_note(_calc)
                if _route and not getattr(
                        perms, "_adapter_route_told", False):
                    calc_notes.append(_route)
                    perms._adapter_route_told = True
            return verdict
        if not _calc.admit:
            _calc_reason = _calc.reason
    # Off the list, but held by the cage: writes confined to the
    # session's roots with the protected files read-only, no process
    # outside visible, network through the egress policy. Every tier
    # above has already passed; the classifier still has its look,
    # and the read and write path gates run in the executor.
    # A deny rule (managed first) refuses here as at the entry
    # points, should a route reach this point without them; an ask
    # rule keeps the command off the caged admission and in the
    # dialog below (_caged_command_may_run_unasked).
    _caged_rule = (ac._permission_rule_hit(perms, "bash",
                                        {"command": cmd})
                   if caged_admission is not None else None)
    if _caged_rule is not None and _caged_rule[0] == "deny":
        return ac._refuse_by_rule("bash", _caged_rule[1])
    _cage_cwd = str(args.get("cwd") or "").strip()
    if (caged_admission is not None and not _approved_here
            and not _calc_reason and not _person_decides
            and not ac._allow_rule_names_bash(perms, name, args)
            and ac._caged_command_may_run_unasked(cmd, perms, mode,
                                               cwd=_cage_cwd)):
        verdict = ex._classifier_second_opinion(
            perms, name, args, mode)
        if verdict is None:
            ac._record_security_event(
                "caged_unasked", "bash", cmd[:80], blocked=False)
            caged_admission.append(True)
            try:
                from .. import caged_test_runners as _ctr
                from .. import channels as _channels
                _ws_c = str(getattr(perms, "workspace", "") or ".")
                if _ctr.admitted_runners(cmd, _cage_cwd or _ws_c,
                                         _ws_c):
                    _channels.fire("caged_test_runner")
            except Exception:  # best-effort: the channel only tells the dashboard a runner started; the verdict is made
                pass
        return verdict
    call.calc_reason = _calc_reason
    return NEXT
