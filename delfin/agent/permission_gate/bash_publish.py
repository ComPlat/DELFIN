"""Publishing from the shell: the GitHub login, gh aliases and raw API
writes, push readiness, the git role and the one-request grant for a push,
a pull request and a merge (moved from ``_run_permission_gate``).
"""
from __future__ import annotations

from .call import NEXT


def github_rules(call):
    """The login, aliases, API writes, readiness and the role rules."""
    (ac, args, perms, cmd, _approved_here) = (
        call.ac, call.args, call.perms, call.cmd, call.approved_here)
    # A push publishes. Report 20260915-085107 pushed the change it
    # was asked to, then chained a second commit and push onto a fix
    # nobody asked for -- in all_free, which asks nothing, so nothing
    # stood in the way. One request grants one push; without a grant
    # a human is asked when one can be, and the unattended profile
    # refuses, the line it already draws for sending data out.
    # A contributor's change reaches the default branch through a
    # pull request. No grant covers that push: it is the maintainer's
    # decision, made on the PR, not the contributor's to request.
    # Merging a pull request is the maintainer's act, on the PR.
    # A contributor never does it from here, whatever was asked;
    # a maintainer does it under the same one-request grant a
    # push needs, because it publishes to the default branch.
    # Before anything asks the user, ask readiness: a host that
    # cannot run the command at all (no git; for pr create/merge
    # no gh or no gh login) has nothing to consent to, so refuse
    # with the remedy and never prompt. No git ls-remote here.
    # The GitHub login stays behind the checks that guard it, in
    # every mode: nothing here needs the credential printed, and a
    # raw API write skips the consent below (_prints_a_credential).
    _credential = ac._prints_a_credential(cmd)
    if _credential:
        ac._record_security_event("gh_credential_print", "bash",
                               cmd[:80], blocked=True)
        return (f"blocked: `{_credential}` prints the account's "
                "GitHub login. Nothing here needs it: `git push` "
                "and the gh subcommands use the login themselves, "
                "and the push path hands it to git without showing "
                "it. Tell the user what you wanted to do with it.")
    _alias = ac._gh_alias_or_extension(
        cmd, getattr(perms, "workspace", None))
    if _alias:
        ac._record_security_event(_alias[0], "bash", cmd[:80],
                               blocked=True)
        return _alias[1]
    _api_write = ac._gh_api_write(cmd)
    if _api_write:
        ac._record_security_event("gh_api_write", "bash", cmd[:80],
                               blocked=True)
        return (f"blocked: `{_api_write}` writes to GitHub through "
                "the raw API, which skips the request a push, a pull "
                "request or a merge needs here. Use the gh "
                "subcommand for it (`gh pr create`, `gh pr comment`, "
                "`gh pr merge`, `gh issue comment`), which goes "
                "through that check. Reads (`gh api <path>` without "
                "-X or a request body) run as before.")
    _publishes = (ac._is_gh_pr_merge(cmd) or ac._is_git_push(cmd)
                  or ac._is_gh_pr_create(cmd))
    if _publishes:
        row = ac._push_capability_block(perms, cmd, args,
                                     local_only=True)
        if row is not None:
            return ac._push_block_text(row)
    # The role is the one of the repository the command acts on
    # (agent.git_roles, else agent.git_role; git_role.py), and a
    # typed request for the pull-request route holds over it.
    _route_text = (
        "The user asked for the pull-request route in this "
        "repository, and that holds for the rest of the session "
        "whatever the git role allows: commit on a branch of your "
        "own (`git switch -c <user>/<topic>`; in DELFIN's own "
        "checkout, which stays on main: "
        "enter_worktree(base_ref=\"origin/main\") and "
        "`git push -u origin HEAD:<user>/<topic>`), push that branch "
        "(`git push -u origin <branch>`), open the pull request "
        "and give the user its link. Only a later message of "
        "theirs asking for the direct push lifts this.")
    if ac._is_gh_pr_merge(cmd):
        _role, _keys = ac._git_role_for(cmd, args, perms)
        if _role == "contributor":
            ac._record_security_event("pr_merge_contributor", "bash",
                                   cmd[:80], blocked=True)
            return ("blocked: `gh pr merge` lands a pull request on "
                    "the default branch, and that is the maintainer's "
                    "decision, made on the pull request. Tell the user "
                    "the PR is ready and give them its link; do not "
                    "merge it from here.")
        if ac._pr_route_holds(perms, _keys):
            ac._record_security_event("pr_route", "bash", cmd[:80],
                                   blocked=True)
            return ("blocked: `gh pr merge` is not run here. "
                    + _route_text)
        if not (perms.push_grants or {}).get("push"):
            ac._record_security_event("pr_merge_unrequested", "bash",
                                   cmd[:80], blocked=True)
            return ("blocked: `gh pr merge` publishes to the default "
                    "branch, and the user has not asked for that since "
                    "their last message. Say which PR you would merge "
                    "and whether its checks are green, and let them "
                    "say so." + ac._handover_line(cmd, "pr_merge_unrequested"))
        _refusal = ac._pr_merge_refusal(
            cmd, ac._push_probe_target(cmd, args, perms.workspace)[0],
            _keys, perms)
        if _refusal:
            ac._record_security_event("pr_merge_unpinned", "bash",
                                   cmd[:80], blocked=True)
            return _refusal
        if _refusal == "":
            _approved_here = True
    if ac._is_git_push(cmd):
        _role, _keys = ac._git_role_for(cmd, args, perms)
        _route = ac._pr_route_holds(perms, _keys)
        if _role == "contributor" or _route:
            _where = ac._push_probe_target(cmd, args, perms.workspace)[0]
            _onto = sorted(ac._push_targets(cmd, _where)
                           & ac._default_branches(_where))
        else:
            _onto = []
        if _onto and _route:
            ac._record_security_event("pr_route", "bash", cmd[:80],
                                   blocked=True)
            return (f"blocked: `{_onto[0]}` is the default branch. "
                    + _route_text)
        if _onto:
            ac._record_security_event("push_default_branch", "bash",
                                   cmd[:80])
            _repo = (f"the git role for {', '.join(_keys)}" if _keys
                     else "the git role for this command's repository")
            return (
                f"blocked: {_repo} is contributor, and `{_onto[0]}` "
                "is the default branch. Changes reach it through a "
                "pull request, not a push: commit on a branch of "
                "your own (`git switch -c <user>/<topic>`; in "
                "DELFIN's own checkout, which stays on main: "
                "enter_worktree(base_ref=\"origin/main\")), push "
                "that branch (`git push -u origin <branch>`), and "
                "give the user the link to open the pull request. "
                "Only the user changes the role (`/git role "
                "maintainer` in that repository).")
    call.approved_here = _approved_here
    call.publishes = _publishes
    return NEXT


def publish_consent(call):
    """The login node, and the grant a pull request or push spends."""
    (ac, ex, args, perms, mode, cmd, _publishes) = (
        call.ac, call.ex, call.args, call.perms, call.mode, call.cmd,
        call.publishes)
    # A cluster login node is shared (issue #640): tests, builds and
    # installs run on a compute node, whatever the mode or grant --
    # the cluster's rule, not the user's to wave through.
    try:
        from .. import calc_policy as _cp_login
        _heavy = _cp_login.login_node_heavy(cmd)
    except Exception:
        _heavy = ""
    if _heavy:
        ac._record_security_event("login_node_heavy", "bash", cmd[:80],
                               blocked=True)
        return _heavy
    _asked = perms.confirm_callback is not None
    # Opening a pull request publishes the branch. It spends the
    # same one-request grant a push does: the user who asked for a
    # push asked for its PR, and nobody else did.
    if ac._is_gh_pr_create(cmd) and not (perms.push_grants or {}).get("push"):
        if mode == "bypassPermissions" or not _asked:
            ac._record_security_event("pr_create_unrequested", "bash",
                                   cmd[:80], blocked=True)
            return ("blocked: `gh pr create` publishes the branch as a "
                    "pull request, and the user has not asked for a push "
                    "or a PR since their last message. Say what the PR "
                    "would contain and against which base, and ask."
                    + ac._handover_line(cmd, "pr_create_unrequested"))
        try:
            ok = bool(ac._ask_confirm(perms, 
                "bash", {"command": cmd},
                f"$ {cmd}\n(opens a pull request; the user has not "
                "asked for one since their last message)",
                cwd=args.get("cwd")))
        except Exception as exc:
            return f"confirm_callback raised: {exc}"
        if not ok:
            return "blocked: the user did not approve opening the pull request."
    if (ac._is_git_push(cmd) and not (perms.push_grants or {}).get("push")
            and (_asked or mode == "bypassPermissions"
                 or perms.matches_bash_auto_allow(cmd))):
        # Head-less and not auto-allowed falls through to the
        # ordinary refusal below, which already names the way in.
        if mode == "bypassPermissions" or not _asked:
            ac._record_security_event("push_unrequested", "bash", cmd[:80])
            # The decision above is unchanged. This only adds the
            # command for the person who IS entitled to run it:
            # two sessions once spent eleven and thirteen attempts
            # looking for a way a refusal could be theirs, and a
            # refusal that names no route is what provokes that.
            from ..handover import for_user as _handover
            return (
                "blocked: `git push` publishes to a shared remote, and "
                "the user has not asked for a push since their last "
                "message (a push they asked for is spent once it went "
                "through). Ask them first: say what would be pushed, "
                "to which branch, and whether its tests are green. Do "
                "not reach the remote another way."
                + _handover(cmd, kind="push_unrequested"))
        preview = (f"$ {cmd}\n(the user has not asked for a push "
                   "since their last message)")
        try:
            ok = bool(ac._ask_confirm(perms,
                "bash", {"command": cmd}, preview,
                cwd=args.get("cwd")))
        except Exception as exc:
            return f"confirm_callback raised: {exc}"
        if not ok:
            if ex._confirm_timed_out(perms):
                return (
                    "approval for this push TIMED OUT — the user is "
                    "away, this is not a refusal. Do not push now; "
                    "say in your answer what is ready to be pushed.")
            ac._record_security_event("push_unrequested", "bash", cmd[:80])
            return ("the user did not approve this push. Do not retry "
                    "it or reach the remote another way.")
        perms.push_grants["push"] = 1
        # A granted push must still confirm the host can actually
        # publish before the command runs. Full check (network
        # included, hard-bounded inside the doctor): non-PASS
        # refuses with the remedy rather than letting git fail.
        row = ac._push_capability_block(perms, cmd, args)
        if row is not None:
            return ac._push_block_text(row)
        return None
    if _publishes:
        # Every remaining route a push/pr can run on (a pre-set
        # grant, a pr create that already confirmed, pr merge
        # with a grant, bypass, auto-allow) must pass the same
        # full check right before it is allowed -- a grant here
        # is a grant to publish, not a waiver of reachability.
        row = ac._push_capability_block(perms, cmd, args)
        if row is not None:
            return ac._push_block_text(row)
    return NEXT
