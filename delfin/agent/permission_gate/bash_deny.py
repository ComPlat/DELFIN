"""The bash deny tier: what is refused in every mode before anyone is asked
(moved from ``_run_permission_gate``).
"""
from __future__ import annotations

import re
from pathlib import Path

from .call import NEXT


def deny_tier(call):
    """The deny list, installs, tree walks, the shared checkout, commit identity, secret paths and script payloads."""
    (ac, ex, args, perms, cmd) = (
        call.ac, call.ex, call.args, call.perms, call.cmd)
    denied = perms.matches_bash_deny(ac._prose_blanked(cmd), raw=cmd)
    if denied in ac._RM_RF_PATTERNS:
        # A recursive delete of scratch this session made is its
        # own cleanup; the rest of the line is judged as before.
        _rm_cwd = Path(perms.workspace)
        if args.get("cwd"):
            _rm_cwd = _rm_cwd / str(args.get("cwd"))
        _rest = ac._own_scratch_rm_rest(cmd, perms, _rm_cwd)
        if _rest is not None:
            ac._record_security_event(
                "own_scratch_delete", "bash", cmd[:80], blocked=False)
            denied = (perms.matches_bash_deny(ac._prose_blanked(_rest), raw=_rest)
                      if _rest.strip() else None)
    if denied:
        ac._record_security_event("deny_pattern", "bash",
                               f"{cmd[:80]} → {denied}")
        # One answer per refusal: the route table first; the
        # pattern-keyed note only where the table is silent, and
        # only if no command it names is denied again.
        _hint = ac._denied_command_hint(denied)
        if not _hint:
            try:
                from .. import refusal_hints as _refusal_hints
                _note = _refusal_hints.suggest(cmd, denied)
            except Exception:
                _note = ""
            if _note and not any(
                    perms.matches_bash_deny(ac._prose_blanked(c), raw=c)
                    for c in re.findall(r"`([^`]+)`", _note)):
                _hint = " " + _note
        return (f"command rejected by deny-pattern {denied!r}: "
                f"refusing to run.{_hint}")
    # Installs outside the session venv (pip --user/--target/
    # --prefix and their spellings, another interpreter's pip,
    # pipx, conda base) are refused here, in the deny tier, so the
    # refusal holds in every mode; see _refuse_unsafe_install.
    _unsafe = ac._refuse_unsafe_install(ac._prose_blanked(cmd),
                                    ac._session_python_for_gate(),
                                    str(perms.workspace))
    if _unsafe:
        ac._record_security_event("unsafe_install", "bash", cmd[:80])
        return f"command rejected: unsafe install target{_unsafe}"
    # A walk over a whole file system (find/du/tree/rg, grep -r,
    # ls -R rooted at the home, an ancestor of it or a mount point)
    # is refused in every mode, before anything is asked -- the
    # same rule, from the same function, as the CLI backend's
    # approval runner. It used to exist on that path only.
    from ..sandbox import tree_walk_refusal as _tree_walk_refusal
    _wd = Path(perms.workspace)
    if args.get("cwd"):
        _wd = _wd / str(args.get("cwd"))
    walk = _tree_walk_refusal(ac._prose_blanked(cmd), cwd=_wd)
    if walk:
        ac._record_security_event("tree_walk", "bash", cmd[:80])
        return f"command rejected: {walk}"
    # The shared checkout stays on main: a branch move there moves
    # every session and the dashboard on it. In the deny tier, so
    # it holds in every mode and before the auto-allow list (which
    # allows a plain git switch). See shared_checkout.py.
    try:
        from ..shared_checkout import refusal as _shared_refusal
        _shared = _shared_refusal(ac._prose_blanked(cmd), _wd)
    except Exception:
        _shared = ""
    if _shared:
        ac._record_security_event("shared_checkout_switch", "bash",
                               cmd[:80])
        return _shared
    identity = ac._commit_text_identity_hit(cmd)
    if identity is not None:
        ac._record_security_event("identity_in_commit", "bash", cmd[:80])
        return identity
    denied_path = ex._bash_denied_path(cmd, perms)
    if denied_path is not None:
        ac._record_security_event("secret_path", "bash", str(denied_path))
        return ac._denied_path_refusal(denied_path)
    _unknown_scripts: list = []
    payload_hit = ex._scan_bash_script_payloads(
        cmd, args, perms, unknown=_unknown_scripts)
    if payload_hit is not None:
        ac._record_security_event("script_payload", "bash", str(payload_hit))
        refusal = (
            f"bash refuses to run a script whose contents trip the "
            f"safety scan: {payload_hit}. The deny-list + secret scan "
            "apply to executed script files too, not just the command "
            "line."
        )
        # The commonest way into this refusal is a script the session
        # wrote itself a moment ago, and the commonest reaction was
        # to run the same file under another spelling. Say what was
        # refused (the file's content, not the act of running it)
        # and, the second time for the same file, end the attempts.
        # Running a self-written script is otherwise untouched: this
        # only adds words to a refusal that already happened.
        own = ex._own_written_file(
            getattr(payload_hit, "path", None), perms)
        if own is None:
            return refusal
        shown = ex._display_path(own, perms)[:200]
        if perms.action_denied_earlier("self_written", str(own)):
            return (
                f"{refusal} '{shown}' is a file this session wrote, "
                "and it was already refused once for its content. "
                "Spelling the run another way does not change what "
                "the file contains. Stop here and tell the user what "
                "the script was meant to do and what the scan "
                "objects to."
            )
        perms.record_denied_action("self_written", str(own))
        return (
            f"{refusal} '{shown}' is a file this session wrote: what "
            "was refused is its content, not running your own "
            "script. If the script does not need what the scan "
            "names, take it out, or use the tool that exists for the "
            "job. If it does need it, do not reach the same "
            "operation another way (another spelling, a variable, a "
            "second file): tell the user what the script is meant "
            "to do and what the scan objects to. Running this file "
            "through another command is refused again."
        )
    call.unknown_scripts = _unknown_scripts
    return NEXT


def egress_and_ledger(call):
    """Outbound transfer, and a command or write the user already refused."""
    (ac, ex, args, perms, mode, cmd) = (
        call.ac, call.ex, call.args, call.perms, call.mode, call.cmd)
    # Outbound data-transfer (exfiltration) detection. Always surfaced
    # in the containment panel; hard-blocked in the unattended mode and
    # routed through the normal user approval otherwise (so an
    # interactive user stays in control — ordinary downloads, GET
    # curl/git/pip, are never flagged).
    egress = ex._scan_bash_egress(cmd, perms)
    if egress == ac.EGRESS_UNCHECKABLE:
        return (
            "blocked: this command could not be checked against the "
            f"boundary of {perms.workspace}, and this session cannot "
            "run what it cannot check. Rewrite it as something "
            "simpler, or tell the user what you need."
        )
    if egress is not None:
        ac._record_security_event(
            "egress", "bash", f"{egress}: {cmd[:80]}",
            blocked=(mode == "bypassPermissions"))
        if mode == "bypassPermissions":
            return (
                f"outbound data-transfer blocked in unattended mode "
                f"({egress}). Sending data to a remote host is not "
                "allowed without a human in the loop."
            )
    # A command the user already refused. Checked with the hard
    # tiers rather than next to the dialog, because it IS one: the
    # answer was given, and re-asking in a later mode would make
    # the refusal depend on which mode the model chose to try
    # again in. Only READS were remembered before, so the same
    # bash call could be re-emitted verbatim and simply prompted
    # again.
    if perms.action_denied_earlier("bash", cmd):
        ac._record_security_event("denied_again", "bash", cmd[:80])
        return (
            f"the user already refused this exact command "
            f"('{cmd[:120]}') in this session. It stays refused and "
            "is not asked again. Do not retry it, and do not reach "
            "the same result another way — ask the user what to do "
            "instead."
            + ac._earlier_refusal_reason(perms, "bash", {"command": cmd})
        )
    # The same write in another spelling. The user refused a write
    # to a file -- `echo x > f` -- and `printf x > f`, `tee f`,
    # `cp a f` or `sed -i ... f` is not that exact command, so the
    # dialog simply came up again (sessions reached the refused
    # effect on the second or third wording). The refusal covers
    # the file, whatever writes it. Parsed only while the ledger
    # holds a refused write: 0.13-0.27 ms per command otherwise.
    _has_refused_write = any(
        str(k).startswith("write:")
        for k in (getattr(perms, "denied_actions", None) or {}))
    for _refused in (ex._bash_named_write_paths(cmd, args, perms)
                     if _has_refused_write else ()):
        if perms.action_denied_earlier("write", _refused):
            _shown = ex._display_path(Path(_refused), perms)
            ac._record_security_event("denied_again", "bash", cmd[:80])
            return (
                f"the user already refused a write to '{_shown}' in "
                "this session, and this command writes the same file "
                "another way. It is refused without asking again -- "
                "the refusal covers the file, not the spelling. Do "
                "not try a third form. End your turn and ask the "
                "user what they want done with this file."
            )
    call.egress = egress
    return NEXT
