"""The bash checks that ask in a dialog of their own: a git configuration key
that names a program, a script in a directory nobody can know, an
environment under a root prefix, git history that cannot be recovered, a job
this session did not submit, and a command no layer can confine (moved from
``_run_permission_gate``). Each one asks with the whole command shown; a yes
marks the call approved here (``call.approved_here``), so the ordinary dialog
does not ask a second time.
"""
from __future__ import annotations

from .call import NEXT


def _own_dialog(call, event, refusal, preview, away, denied,
                refuse_unasked=None):
    """One own-dialog check, as each of them was written inline.

    Records ``event`` (blocked when the call is refused unasked); with
    nobody to ask -- or ``refuse_unasked`` -- returns ``refusal``; else asks
    with ``preview``. A timeout returns ``away`` and records nothing; a no
    records the refusal and returns ``denied`` with the user's reason. A yes
    returns NEXT."""
    ac, ex, perms, cmd = call.ac, call.ex, call.perms, call.cmd
    if refuse_unasked is None:
        refuse_unasked = perms.confirm_callback is None
    ac._record_security_event(event, "bash", cmd[:80], blocked=refuse_unasked)
    if refuse_unasked:
        return refusal
    try:
        ok = bool(ac._ask_confirm(perms, "bash", {"command": cmd}, preview))
    except Exception as exc:
        return f"confirm_callback raised: {exc}"
    if not ok:
        if ex._confirm_timed_out(perms):
            return away
        perms.record_denied_action("bash", cmd)
        ac._remember_refusal(perms, "bash", cmd, ex._refusal_reason(perms))
        return denied + ex._said_why(perms)
    return NEXT


def own_dialogs(call):
    """The six own-dialog checks, in their order."""
    ac, perms, mode, cmd = call.ac, call.perms, call.mode, call.cmd
    # A git configuration key whose value git runs as a program (a
    # hook directory, fsmonitor, pager, editor, ssh command,
    # credential helper, diff/filter/merge driver, `!` alias, an
    # include path; _GIT_PROGRAM_CONFIG_KEY_RE) runs from the next
    # auto-allowed `git commit`/`git status`/`git log`, in whatever
    # mode that runs -- the same reach as the work-tree files git
    # reads as configuration (_GIT_CONFIG_PROTECTED_GLOBS), so the
    # same rule: asked in every mode, refused with nobody to ask.
    # Set for one command (`git -c`, GIT_CONFIG_*) it turns an
    # auto-allowed read into a program run. It also keeps a hook
    # from changing a remote between the role check and the push
    # (_steps_keep_the_push_url).
    _hook_key = ac._git_program_config_write(cmd)
    # True once the user approved this command in a dialog of its
    # own (a hook-path write, a merge of a PR with no checks), so
    # the ordinary dialog does not ask a second time.
    _approved_here = False
    if _hook_key:
        verdict = _own_dialog(
            call, "git_config_program",
            f"blocked: `{_hook_key}` is a git configuration "
            "change that names a program git runs (a hook, "
            "pager, editor, helper, driver or alias), and "
            "nobody can be asked here. Tell the user the "
            "command and why it is needed.",
            "[GIT CONFIGURATION]\n"
            f"`{_hook_key}` names a program that git runs, "
            "here or from a later git command.\n\n$ " + cmd,
            "approval for this git configuration change "
            "TIMED OUT — the user is away, this is not a "
            "refusal. Do not run it now.",
            f"user denied the git configuration change "
            f"'{cmd[:120]}'. Do NOT retry it or work around it.")
        if verdict is not NEXT:
            return verdict
        _approved_here = True
    # A script run from a directory the gate cannot know (`cd $VAR
    # && python3 y.py`, `cd - && ./y.sh`) was not read by the content
    # scan: asked, refused with nobody to ask. Caged bypass runs a
    # module in a directory the command made itself (bypass_scope).
    # Scanning `y.py` in the session cwd would read another file.
    _unknown_scripts = call.unknown_scripts
    if _unknown_scripts and not (_approved_here or ac._bypass_scope
            .unknown_dir_is_made_here(cmd, perms, _unknown_scripts)):
        _names = ", ".join(_unknown_scripts[:3])
        verdict = _own_dialog(
            call, "script_dir_unknown",
            f"blocked: this command runs {_names} from a "
            "directory that cannot be known before it runs (a "
            "cd into a variable, a substitution or $OLDPWD), so "
            "the script's contents could not be checked, and "
            "nobody can be asked here. Use the directory's path "
            "as written, or the script's absolute path.",
            "[SCRIPT IN AN UNKNOWN DIRECTORY]\n"
            f"{_names} runs from a directory that cannot be "
            "known before the command runs; its contents were "
            "not checked.\n\n$ " + cmd,
            "approval for a script in an unknown directory "
            "TIMED OUT — the user is away, this is not a "
            "refusal. Do not run it now.",
            f"user denied running {_names} from a directory "
            f"that could not be checked ('{cmd[:120]}'). Do NOT "
            "retry it or work around it.")
        if verdict is not NEXT:
            return verdict
        _approved_here = True
    # An environment under a conda / mamba / micromamba root prefix
    # (`create -n NAME`, `install -n NAME`, `env create -f FILE`,
    # `-r ROOT`): the directory is the program's configuration, not
    # the command text, so the write-target gate cannot judge it.
    # Asked in every mode, Bypass included, for each call; refused
    # with nobody to ask. The yes is the decision: neither the
    # classifier nor the cage admission is consulted after it.
    # Measured before: Bypass ran it unasked whenever the watcher
    # was off or allowing.
    from ..sandbox import root_prefix_env_command as _env_root_rule
    _env_root = _env_root_rule(ac._prose_blanked(cmd))
    _env_root_approved = False
    if _env_root:
        verdict = _own_dialog(
            call, "env_root_prefix",
            f"blocked: `{_env_root}` creates or changes an "
            "environment under the program's root prefix, "
            "outside the workspace, and nobody can be asked "
            "here. Tell the user the command and why the "
            "environment is needed, or create it in the "
            "workspace with -p ./<dir>.",
            "[ENVIRONMENT UNDER THE ROOT PREFIX]\n"
            f"`{_env_root}` writes an environment under the "
            "program's root prefix, outside the workspace.\n\n$ "
            + cmd,
            "approval for this environment TIMED OUT — the "
            "user is away, this is not a refusal. Do not run "
            "it now.",
            f"user denied `{_env_root}` ('{cmd[:120]}'). Do NOT "
            "retry it or work around it.")
        if verdict is not NEXT:
            return verdict
        _approved_here = True
        _env_root_approved = True
    # Git history stays recoverable (reversibility.py): a force
    # push in any spelling the deny list lets through, expiring or
    # deleting the reflog, an immediate prune, switching the reflog
    # off, moving a tag. Refused under bypassPermissions and with
    # nobody to ask, the refusal naming the route that works;
    # asked in an attended session of another mode (`git reflog
    # ...` is on the auto-allow list, so the expire ran unasked
    # there). Ref moves the reflog can undo are not touched.
    from .. import reversibility as _reversibility
    _history = _reversibility.git_history_refusal(ac._prose_blanked(cmd))
    if _history:
        verdict = _own_dialog(
            call, "git_history_unrecoverable", f"blocked: {_history}",
            "[GIT HISTORY]\n" + _history + "\n\n$ " + cmd,
            "approval for this git command TIMED OUT — the "
            "user is away, this is not a refusal. Do not "
            "run it now; name it in your report.",
            f"user denied '{cmd[:120]}'. Do NOT retry it or reach "
            "the same effect another way.",
            refuse_unasked=(perms.confirm_callback is None
                            or mode == "bypassPermissions"))
        if verdict is not NEXT:
            return verdict
        _approved_here = True
    # Cancelling a job: one this session submitted
    # (perms.submitted_job_ids) is the session undoing its own work
    # and passes this rule; any other target may be a job somebody
    # is waiting on. Asked in every mode where someone can be asked,
    # bypassPermissions included; refused with nobody to ask.
    _foreign = _reversibility.foreign_job_cancels(
        ac._prose_blanked(cmd), getattr(perms, "submitted_job_ids", ()))
    if _foreign:
        _shown_cancel = "; ".join(_foreign)[:200]
        verdict = _own_dialog(
            call, "job_cancel_foreign",
            f"blocked: `{_shown_cancel}` cancels a job this "
            "session did not submit (or names its jobs by a "
            "filter, a variable or a substitution), and nobody "
            "can be asked here. Only the jobs this session "
            "submitted are cancelled unasked, each named by its "
            "literal id. Read the job's state with "
            "`squeue -j <id>` or `squeue -u $USER`, and name the "
            "job and why it should end in your report for the "
            "user.",
            "[CANCEL A JOB THIS SESSION DID NOT SUBMIT]\n"
            f"`{_shown_cancel}` may end a job somebody else is "
            "waiting on.\n\n$ " + cmd,
            "approval for this job cancel TIMED OUT — the "
            "user is away, this is not a refusal. Do not "
            "cancel it now; name it in your report.",
            f"user denied '{cmd[:120]}'. Do NOT retry it or "
            "cancel the job another way.")
        if verdict is not NEXT:
            return verdict
        _approved_here = True
    # A command this session promises to confine (locked scope,
    # forced isolation) on a host where no layer can confine it.
    # _bash_isolation_argv would refuse it at run time; asked here
    # instead, in every mode, so a person present decides about
    # this one command, and with nobody to ask it is refused with
    # the routes that still work. The approval is for this command
    # text once (_take_unconfined_approval). Placed after every
    # other own-dialog check and not gated on _approved_here, so an
    # approval given there never skips this consequence, and this
    # approval never skips theirs.
    _unconfinable = ac._isolation_refusal_reason(perms)
    if _unconfinable:
        # Asked even after another dialog approved this command:
        # that one did not name this consequence.
        verdict = _own_dialog(
            call, "isolation_missing",
            f"blocked: {_unconfinable}, so this command cannot "
            "run confined, and nobody can be asked to run it "
            "unconfined. What works: read_file, write_file, "
            "edit_file, list_files and grep, whose gates do not "
            "depend on confining a command. A command needs an "
            "attended session (it is then asked) or a host "
            "with bubblewrap or Landlock; tell the user which "
            "command and why.",
            "[NO ISOLATION]\n"
            f"{_unconfinable}. If approved, this one command "
            "runs unconfined and can write outside the "
            "workspace.\n\n$ " + cmd,
            "approval to run this command unconfined TIMED "
            "OUT — the user is away, this is not a refusal. "
            "Do not run it now.",
            f"user denied running '{cmd[:120]}' unconfined. "
            "Do NOT retry it or work around it.")
        if verdict is not NEXT:
            return verdict
        _approved_here = True
        try:
            approved = getattr(perms, "_unconfined_approved", None)
            if approved is None:
                approved = set()
                setattr(perms, "_unconfined_approved", approved)
            approved.add(cmd)
        except Exception:  # best-effort: an unkept approval makes the run refuse, never run unconfined
            pass
    call.approved_here = _approved_here
    call.env_root_approved = _env_root_approved
    return NEXT
