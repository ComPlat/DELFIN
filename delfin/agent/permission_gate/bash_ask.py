"""The dialog for a command nothing admitted, and the refusal with the route
that works when nobody can be asked (moved from ``_run_permission_gate``).
"""
from __future__ import annotations

import re


def ask_or_refuse(call):
    """The verdict on a command that reached the dialog (it always decides)."""
    (ac, ex, name, args, perms, mode, approval_seen, cmd, egress,
     _approved_here, _calc_reason) = (
        call.ac, call.ex, call.name, call.args, call.perms, call.mode,
        call.approval_seen, call.cmd, call.egress, call.approved_here,
        call.calc_reason)
    # Not auto-allowed. Whenever a per-action approval dialog is
    # wired (the dashboard KitConfirmBroker), ask the user to
    # approve THIS command — one click — instead of dead-ending
    # into a prose block that makes the agent ask in prose whether
    # it may ask (bug 20260616-183359).
    #
    # acceptEdits belongs in that list, and its absence cost a run
    # (20260803-143354): the profile auto-allows file writes and
    # leaves the shell gated, and "gated" has to mean "ask" while a
    # human is reachable. It meant "refuse", so an analysis script
    # was turned down with no way for anyone to allow it, and the
    # model's only remaining move was a command the gate blocks
    # again. bypassPermissions is deliberately not here: it is the
    # unattended profile and returned earlier.
    #
    # The deny-list + secret scan already ran above, so only
    # non-dangerous, non-auto-allowed commands reach the prompt.
    # Head-less callers (no callback) keep the prose block.
    if _approved_here:
        # Asked above, with the whole command shown, after every
        # hard tier and the publish readiness check.
        if approval_seen is not None:
            approval_seen.append(True)
        return None
    # An allow rule of the user's (permission_rules) answers the
    # dialog below -- and the head-less refusal after it, which is
    # the same question with nobody there -- for one simple command
    # its words cover. Every hard tier above has already run; the
    # second opinion looks, as it does for the auto-allow list.
    # Not for a push nobody asked for: head-less, that one reaches
    # this point to be refused here, and the refusal is the
    # one-request rule, not a question. Not for a command the
    # egress scan flagged either: an upload is sent to this dialog
    # for the person to see, and a rule naming the command is not
    # a decision about the data it sends.
    _ungranted_push = (ac._is_git_push(cmd)
                       and not (perms.push_grants or {}).get("push"))
    if (not _ungranted_push and egress is None
            and ac._rule_answers(perms, "bash", "bash")):
        return ex._classifier_second_opinion(perms, name, args, mode)
    if (mode in ("default", "diff_approval", "acceptEdits")
            and perms.confirm_callback is not None):
        # W1 (dead yes, handled at the read-arg gate below, not
        # here): a path that is ONLY the command's write target
        # and lies outside every writable root is refused once
        # there, never asked as a read.
        from .. import write_dialog as _wd
        preview = _wd.command_preview(cmd, args.get("cwd"))
        if _calc_reason:
            preview += f"\nNot started unasked: {_calc_reason}"
        try:
            ok = bool(ac._ask_confirm(perms, "bash", {"command": cmd},
                                   preview, cwd=args.get("cwd")))
        except Exception as exc:
            return f"confirm_callback raised: {exc}"
        if ok:
            if approval_seen is not None:
                approval_seen.append(True)
            return None
        # Timeout is ABSENCE, not refusal — the two need different
        # guidance (a "user denied, never retry" after every
        # unattended 300s window poisoned whole sessions).
        _timed_out = ex._confirm_timed_out(perms)
        if _timed_out:
            ac._record_security_event("approval_timeout", "bash", cmd[:80])
            return (
                f"approval request for '{cmd[:120]}' TIMED OUT — the "
                "user is away, this is NOT a denial. Do not retry the "
                "command now (each attempt blocks for the approval "
                "window), and do not reach its effect another way. "
                "The request is parked where the user can still "
                "allow it; an approval given later arrives in a "
                "following turn. Continue with work that does not "
                "need it, then end your turn and say that this "
                "approval is still open."
            )
        ac._record_security_event("denied_by_user", "bash", cmd[:80])
        perms.record_denied_action("bash", cmd)
        for _refused in ex._bash_named_write_paths(cmd, args, perms):
            perms.record_denied_action("write", _refused)
            perms.record_denied_action(ac._SHELL_WRITE_KIND, _refused)
        ac._remember_refusal(perms, "bash", cmd, ex._refusal_reason(perms))
        return (
            f"user denied the bash command '{cmd[:120]}'. Do NOT retry "
            "it or work around it — ask the user what to do instead."
            + ex._said_why(perms)
        )
    # A bypass start lowered to default for want of isolation, with
    # nobody to ask: every hard tier above has passed; the command
    # is refused with the reason and what still works, and the
    # refusal is recorded where an unattended run's owner looks.
    if getattr(perms, "unisolated_fallback", False):
        return ex._unisolated_fallback_verdict(perms, name, args)
    if _calc_reason:
        ac._record_gate_refusal("calculation_not_checked", "bash",
                             _calc_reason[:300])
        return (
            f"bash: the calculation '{cmd[:120]}' was not started: "
            f"{_calc_reason}. Fix the setup or the resources and run "
            "it again, or tell the user what you want to run and "
            "why and let them approve it.")
    # default / acceptEdits without a UI callback (head-less / CLI):
    # the command must match an auto-allow regex; otherwise tell the
    # user the exact command and let them add an allow_pattern or switch
    # the mode chip.
    hint = _headless_hint(call)
    ac._record_gate_refusal(
        "not_allowlisted", "bash",
        f"bash: '{cmd[:120]}' is not on the auto-allow list "
        f"(mode={mode})")
    try:
        from .. import verify_commands as _vc_r
        _is_check = _vc_r.command_kind(cmd) is not None
    except Exception:
        _is_check = False
    if _is_check:
        # The verification step of an edit. "STOP and wait" ended
        # 26 of 1,018 benchmark attempts on needs_approval with the
        # change untested and other work undone (diagnosis
        # 2026-10-15); the run is still refused, the turn is not.
        return (
            f"bash: '{cmd[:120]}' is not on the auto-allow list "
            f"(mode={mode}). This is the verification step for your "
            "edit: ask the user once for exactly this command (or "
            "use run_tests), and go on with any other part of the "
            "task meanwhile. Until it has run, the change is "
            "UNTESTED: say so in your answer." + hint
            + ac._reading_alternative_hint(cmd)
        )
    return (
        f"bash: '{cmd[:120]}' is not on the auto-allow list "
        f"(mode={mode}). Do NOT try to work around this block with "
        "alternative commands — that wastes turns and erodes trust. "
        "Instead TELL THE USER the exact command and WHY you need it, "
        "and ask them to either approve it (remember_permission("
        "kind='allow_pattern', value='^\\\\s*<cmd>\\\\b')) or switch "
        "the Perms/KIT mode. Then STOP and wait." + hint
        + ac._reading_alternative_hint(cmd)
    )


def _headless_hint(call):
    """The hint a head-less refusal carries for this command."""
    (ac, args, perms, cmd) = (
        call.ac, call.args, call.perms, call.cmd)
    hint = ""
    if re.search(r"^\s*(python[0-9.]*|py)\s+-c\b", cmd):
        # Inline interpreter code is off the auto-allow list on
        # purpose: it carries its own program text and so reaches
        # past every write gate (that hole was closed once already).
        # But the job the model usually wants here -- check that the
        # file I just wrote parses -- has a sanctioned spelling, and
        # the refusal never named it. Observed: asked for a Tetris,
        # the agent wrote the file, tried `python3 -c "import ast;
        # ast.parse(open('tetris.py').read())"`, was blocked, then
        # edited three more times without ever verifying, and finally
        # tried to grant itself `^\s*python3\s+-c\b` -- which the gate
        # refused, correctly.
        #
        # py_compile and running the file are NOT a way around the
        # block: both act on a file that already went through the
        # write gate, which is exactly what `-c` skips.
        hint = (
            " HINT: to check a file you just wrote, `python3 -m "
            "py_compile <file>` is allowed, and so is running it as "
            "`python3 <file>`. Those are not workarounds — they act "
            "on a file the write gate already saw, which is the part "
            "`-c` skips. Use one of them instead of asking for a "
            "`-c` allow-pattern."
        ) + ac._inline_file_route(cmd, args, perms)
    elif ac._INLINE_PYTHON_RE.match(cmd):
        # A here-document on python's stdin: `-c` with other
        # punctuation (29 of 437 auto-allow refusals in the denial
        # log), and the same file route.
        hint = ac._inline_file_route(cmd, args, perms)
    elif re.search(
            r"\bgit\b[^\n]{0,40}\b(?:worktree\s+add|stash\b|"
            r"checkout\s+[^\s]+\s+--)", cmd):
        # The control run, spelled by hand. Measured live on
        # 2026-09-09: asked whether the last commit broke a red
        # test, the model reached for the control THREE times in
        # 16 seconds -- `git checkout <ref> -- .`, `git stash -u`,
        # then `git worktree add /tmp/ctl <ref>` -- and every one
        # came back "not on the auto-allow list" with no
        # alternative named. It gave up and answered from the
        # diff. The framework had asked for exactly that work in
        # the addendum, and then refused all three spellings of
        # it.
        #
        # The first two stay refused on their merits: `git stash`
        # and `git checkout <ref> -- <paths>` overwrite the user's
        # working tree, and this project's git rules name both as
        # destructive. `git worktree add` is not destructive, but
        # its path argument is a full checkout written wherever
        # the model points it, and _bash_write_targets cannot see
        # that -- so it stays off the list too, and the native
        # tool, which puts the tree under /tmp and registers it,
        # is named instead.
        hint = (
            " HINT: for a control run — the same check against the "
            "state before a change — use `enter_worktree(base_ref="
            "\"<the commit>\")`, run the check with `cwd` set to the "
            "path it returns, then `exit_worktree(path, "
            "keep_if_changed=false)`. That is not a workaround: it "
            "is the sanctioned spelling, and unlike `git stash` or "
            "`git checkout <ref> -- .` it cannot destroy work in "
            "the user's tree."
        )
    elif re.search(r"^\s*git\s+(?:checkout\s+--\s|restore\b)", cmd):
        # Taking a change back. Four times tonight in one suite:
        # `git checkout -- bookmarks.json`, `git checkout --
        # bookmark_store.py bookmarks.json bookmarks_cli.py`. The
        # agent had edited a fixture and wanted the original.
        #
        # This is the most dangerous spelling of that wish in a
        # shared checkout, which is why it is off the list: it
        # reverts by PATH, not by authorship, so it discards
        # whatever anybody else had uncommitted there. `git stash`
        # `git stash` is deliberately NOT matched here: it is
        # answered one branch up by the control-run hint, which
        # names enter_worktree(base_ref=…) and says why it is
        # safer. The stash is shared, and parallel agents have
        # swapped each other's work through it.
        #
        # undo_changes reverts only what THIS session recorded
        # writing, and refuses a file whose content changed since.
        hint = (
            " HINT: to take back a change YOU made in this session, "
            "use `undo_changes(scope=\"session\")` — or "
            "`undo_changes(path=…)` for one file. It reverts only "
            "what this session recorded writing and refuses a file "
            "edited since, whereas `git checkout --` reverts by path "
            "and discards whatever anyone else had uncommitted "
            "there. For the ORIGINAL of a file you did not write, "
            "read it with `read_file` at the commit instead of "
            "restoring over the working tree."
        )
    elif re.match(r"^\s*rm\s+(?!-[a-zA-Z]*[rR])", cmd):
        # Cleaning up after itself. Twice in one recorded run:
        # `rm -f _tagreport_check.py`, `rm _verify_export.py` --
        # both files the agent had written a minute earlier to
        # check its own work, and both refusals left the scratch
        # file sitting in the user's directory. `rm` stays off the
        # auto-allow list because it deletes files and the list
        # cannot tell whose. undo_changes can: it restores or
        # removes only what THIS session recorded writing, and
        # refuses anything whose content has changed since.
        hint = (
            " HINT: to remove a file YOU created in this session, "
            "`undo_changes(scope=\"session\")` deletes it — it acts "
            "only on what this session recorded writing, and leaves "
            "anything edited since untouched. `rm` cannot tell whose "
            "file it is, which is why it is not on the list."
        )
    elif cmd.lstrip().startswith(("cd ", "cd\t")):
        hint = (
            " HINT: this command starts with 'cd' — use the bash "
            "tool's `cwd` parameter (it accepts absolute paths "
            "inside allowed roots) instead of 'cd /path && …'. "
            "Rerun with cwd=<path> and the actual command."
        )
    elif ac._bash_write_targets(cmd):
        # Writing a file through the shell. `echo x > f` happens
        # to run (echo is on the list and the redirect goes
        # through the write gate); `cat > f << 'EOF'` and
        # `tee f` do not, and the refusal named nothing. Both
        # were observed in one recorded run, writing a launcher
        # the agent had just been asked to build.
        #
        # write_file is not merely the allowed spelling, it is
        # the better one: a shell redirect leaves no pre-image in
        # the change journal, so `undo_changes` cannot take it
        # back and list_changes_made reports it as unjournalled.
        # Fired off _bash_write_targets rather than off a command
        # name, so it appears exactly when the command really
        # would create a file.
        hint = (
            " HINT: to create or replace a file, use "
            "`write_file(path, content)` (or edit_file / "
            "multi_edit for a change to an existing one). A shell "
            "redirect leaves no pre-image, so undo_changes cannot "
            "take it back — that is why the tool exists, not a "
            "formality."
        )
    else:
        # The rest: a chain with one refused part, or one program
        # not on the list. The route names what the same check
        # allows, and the spellings of the command it refuses too.
        hint = ac._allow_list_route(cmd, args, perms)
    return hint
