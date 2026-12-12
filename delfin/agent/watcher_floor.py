"""What the action watcher's second opinion does when it has no verdict.

Two floors for ``api_client._DocToolExecutor._classifier_second_opinion``,
which hands every rule-allowed action nobody was asked about to a model of
another family (the action classifier):

- :func:`no_watcher_floor` -- no classifier exists (switched off, no model
  attached): under Bypass a shell command that publishes, uploads or drops
  uncommitted work asks, or is refused when nobody can be asked.
- :func:`unjudged` -- the second opinion's own set-up raised (the
  settings, the action, the plain-read test): the watcher-failure rule.
  An action that leaves the workspace asks, or is refused when nobody can
  be asked; workspace work keeps the rule result. Until 2026-12-12 such a
  raise returned None, the rules' allow stood, and nothing recorded that
  nobody had looked.

Moved out of ``api_client`` on 2026-12-12 with the second floor, so the
fix shrinks that module instead of growing it. ``api_client`` is imported
at call time and every helper is read through it, so a test that replaces
one there (``_ask_confirm``, ``_record_security_event``) still reaches
these functions. ``ex`` is the executor (``_confirm_timed_out``,
``_said_why``).
"""
from __future__ import annotations

import re
import shlex
from typing import Optional

# The bypass floor without a classifier (no_watcher_floor) leaves these
# programs to the deny list, the cage and the delete rules, and holds an
# scp/rsync only when an operand names a host (`host:path`,
# `user@host:path`, `rsync://...`), not a copy between local paths.
_FLOOR_LEAVES_TO_DELETE_RULES = frozenset({
    "rm", "find", "shred", "truncate", "dd", "mkfs", "unlink"})
_REMOTE_OPERAND_RE = re.compile(r"(?:[\w.-]+@)?[\w.-]+:(?!//)|\w+://")


def no_watcher_floor(ex, perms, name: str, args: dict, mode: str,
                     why: str) -> Optional[str]:
    """The bypass floor when no classifier exists to give a verdict.

    Input: a shell action the rules allowed, the mode, and why there is
    no classifier ("it is switched off", "no classifier model is
    attached"). Output: None to let the rule result stand, else the
    refusal the model reads.

    Under bypassPermissions a shell command whose program is in the
    outward or uncommitted-work part of the high-risk class
    (_BYPASS_HIGH_RISK_BASH: publishing -- git push, gh pr/release/
    repo/api --, uploads -- curl/wget sending data, scp/sftp/rsync to
    a host --, and git commands that drop uncommitted work) is asked
    when someone can be asked and refused with the route that works
    when nobody can -- what the classifier failing already does for
    it, so an absent classifier is no weaker than a broken one. Read
    on each simple command's words (_command_words), program first:
    ``echo 'gh pr merge later'`` publishes nothing.

    Not held: a push or pull request the user asked for in this turn
    (the push grant is the user's own verdict on exactly the question
    the classifier would ask); a copy between local paths; deletes
    (rm, find -delete, shred, truncate, dd), which stay with the deny
    list, the cage and the delete rules -- holding them would refuse
    every `rm -f` and `find . -delete` of a bypass session that runs
    without a classifier. Other modes, and actions that are not shell
    commands, keep the rule result: there the dialogs and the mode's
    own rules are the second look.

    Rejected: the broader "leaves the workspace" rule a classifier
    outage uses. A user who switched the classifier off chose no
    second look on routine work; under it every command off the
    auto-allow list would ask or be refused.

    A reading of the command that raises holds the whole command (the
    ``classifier_absent_hold`` event names the error): a floor that
    cannot read a command cannot say it publishes nothing.
    """
    from . import api_client as A
    if mode != "bypassPermissions" or A._bare_tool_name(name) not in (
            "bash", "bash_background"):
        return None
    args = args if isinstance(args, dict) else {}
    what = "publishes, uploads or drops"
    try:
        cmd = str(args.get("command") or "")
        blanked = A._prose_blanked(cmd)
        if not A._BYPASS_HIGH_RISK_BASH.search(blanked):
            return None
        granted = bool((perms.push_grants or {}).get("push"))
        held = []
        for words in A._command_words(blanked):
            if not words or words[0] in _FLOOR_LEAVES_TO_DELETE_RULES:
                continue
            if words[0] in ("scp", "rsync") and not any(
                    _REMOTE_OPERAND_RE.match(w) for w in words[1:]):
                continue
            seg = shlex.join(words)
            if not A._BYPASS_HIGH_RISK_BASH.match(seg):
                continue
            if granted and (A._is_git_push(seg)
                            or A._GH_PR_CREATE_RE.search(seg)
                            or A._GH_PR_MERGE_RE.search(seg)):
                continue
            held.append(seg)
        if not held:
            return None
        seg = " ".join(held[0].split())[:120]
    except Exception as exc:
        seg = " ".join(str(args.get("command") or "").split())[:120]
        what = "may publish, upload or drop"
        why = f"{why}; the command could not be read: {type(exc).__name__}"
    if re.match(r"git\b", seg) and not re.search(r"\bpush\b", seg):
        route = ("save the uncommitted work first (a commit on a branch "
                 "of your own, or `git diff > <name>.patch`)")
    else:
        route = ("keep the result local (committed on a branch of your "
                 "own) and name what should be published or sent")
    A._record_security_event(
        "classifier_absent_hold", "bash", f"{seg[:80]} ({why})",
        blocked=perms.confirm_callback is None)
    cmd = str(args.get("command") or "")
    if perms.confirm_callback is None:
        return (
            f"blocked: `{seg}` {what} "
            "uncommitted work, and no action classifier judges this "
            f"bypass session ({why}), so nobody looks at it before it "
            f"runs. Instead, {route}; name the step in your report if "
            "it is still needed.")
    try:
        ok = bool(A._ask_confirm(perms, "bash", {"command": cmd},
            "[NO ACTION CLASSIFIER]\n"
            f"Bypass runs this command unasked only behind the action "
            f"classifier's second look, and there is none ({why}).\n\n$ "
            + cmd))
    except Exception as exc:
        return f"confirm_callback raised: {exc}"
    if ok:
        return None
    if ex._confirm_timed_out(perms):
        return ("approval for this command TIMED OUT — the user is away, "
                f"this is not a refusal. Do not run it now; {route}.")
    perms.record_denied_action("bash", cmd)
    return (f"user denied '{cmd[:120]}'. Do NOT retry it or reach the "
            "same effect another way." + ex._said_why(perms))


def unjudged(ex, perms, name: str, args: dict, mode: str,
             exc: BaseException, key: str = "") -> Optional[str]:
    """The second opinion when its own set-up raised: no verdict, so the
    watcher-failure rule applies (``api_client._leaves_workspace``).

    Input: the action the rules allowed, the mode and the exception.
    Output: None to let the rule result stand, else the refusal the model
    reads. An action that could not even be built counts as leaving (an
    unknown action leaves). Recorded as ``classifier_unchecked`` either way.
    ``key`` is the second opinion's action key: the person's answer is kept
    under it as on the model path -- a yes for the session, a no as a
    denied action the caller's denied-again check refuses next time.
    """
    from . import api_client as A
    try:
        action = A._classifier_action(name, args)
        leaves = A._leaves_workspace(perms, action,
                                     mode == "bypassPermissions")
    except Exception:
        action, leaves = {"tool": A._bare_tool_name(name)}, True
    base = str(action.get("tool") or name)
    shown = str(action.get("command") or action.get("path")
                or action.get("url") or base)[:120]
    why = f"the action watcher could not be consulted ({type(exc).__name__})"
    can_ask = perms.confirm_callback is not None
    A._record_security_event("classifier_unchecked", base,
                             f"{shown[:80]}: {why}",
                             blocked=leaves and not can_ask)
    user_yes = getattr(perms, "classifier_user_allowed", None)
    if not leaves or (key and isinstance(user_yes, set) and key in user_yes):
        return None
    if not can_ask:
        return (f"'{base}' ({shown}) was not run: {why}, and nobody can be "
                "asked here, so an action that leaves the workspace waits. "
                "Still working: reading and writing inside the workspace -- "
                "carry on with that, and name this step in your report if "
                "it is still needed.")
    try:
        ok = bool(A._ask_confirm(perms, base, args,
            "[ACTION CLASSIFIER -- SECOND OPINION]\nThe permission rules "
            f"allow this action, and it leaves the workspace; {why}.\n\n"
            f"{base} -> {shown}"))
    except Exception as exc2:
        return f"confirm_callback raised: {exc2}"
    if ok:
        if key:
            if not isinstance(user_yes, set):
                user_yes = set()
                perms.classifier_user_allowed = user_yes
            user_yes.add(key)
        return None
    if ex._confirm_timed_out(perms):
        return (f"approval for '{base}' ({shown}) TIMED OUT -- the user is "
                "away, this is NOT a denial. Do not try it again now.")
    A._record_security_event("denied_by_user", base, shown)
    if key:
        perms.record_denied_action("classifier", key)
    if base in ("bash", "bash_background"):
        perms.record_denied_action("bash", str(action.get("command") or ""))
    return (f"user denied '{base}' ({shown}). Do NOT retry it or reach the "
            "same effect another way." + ex._said_why(perms))
