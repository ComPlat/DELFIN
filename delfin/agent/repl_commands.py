"""What a line starting with a punctuation mark means.

Four prefixes and one table. The table is data, not an if-chain, because
the help text is GENERATED from it — a hand-written help page and a
command list are one edit away from disagreeing, and `help_gen` exists
because that already happened once.

Nothing here talks to a terminal. A command handler takes a context and a
string and returns a CommandResult; the loop decides what to do with it.
That is what makes every routing rule testable without a PTY, and it is
the line that keeps this file from becoming the 4 500-line dispatcher it
replaces.
"""

from __future__ import annotations

import re
import shlex
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

__all__ = [
    "CommandResult", "ReplCommand", "BUILTINS", "dispatch",
    "looks_like_command", "palette_rows", "expand_at_references",
    "complete_path", "SHELL_PREFIX", "MEMORY_PREFIX", "nearest_builtin",
]

SHELL_PREFIX = "!"
MEMORY_PREFIX = "#"


@dataclass
class CommandResult:
    """What the loop should do next."""

    output: str = ""          # printed as chrome
    prompt: str = ""          # send THIS to the model instead of the raw line
    quit: bool = False
    handled: bool = True
    clear: bool = False       # start a fresh conversation
    title: str = ""           # the session's new title (/sync NAME)


@dataclass(frozen=True)
class ReplCommand:
    name: str
    category: str
    summary: str
    handler: Callable[[Any, str], CommandResult]
    takes_args: bool = False


def looks_like_command(text: str) -> bool:
    """A leading slash is a command only when it cannot be a path.

    The dashboard's predicate, kept identical on purpose: `/home/u/x.py`
    is a path someone pasted, `/` alone is nothing, and `/help` is a
    command. Diverging here would mean the same line means two different
    things on the two surfaces.
    """
    text = (text or "").strip()
    if not text.startswith("/") or len(text) < 2:
        return False
    first = text.split()[0]
    if first.count("/") > 1:            # /home/user/... is a path
        return False
    if first.startswith("/."):
        return False
    return True


# ---------------------------------------------------------------------------
# @path and the file completer
# ---------------------------------------------------------------------------

def complete_path(fragment: str, workspace: Path) -> list[str]:
    """Paths under *workspace* matching *fragment*.

    Only under the workspace. Completing outside it would advertise files
    the agent may not read, which is a worse experience than no
    completion: it invites a request that is then refused.
    """
    fragment = (fragment or "").lstrip("@")
    try:
        base = (workspace / fragment).parent if fragment else workspace
        stem = Path(fragment).name if fragment else ""
        base = base.resolve()
        root = workspace.resolve()
        if base != root and root not in base.parents:
            return []
        out = []
        for entry in sorted(base.iterdir()):
            if entry.name.startswith(".") and not stem.startswith("."):
                continue
            if stem and not entry.name.startswith(stem):
                continue
            rel = entry.relative_to(root)
            out.append(f"{rel}/" if entry.is_dir() else str(rel))
        return out[:50]
    except Exception:
        return []


_WS_SPLIT = re.compile(r"(\s+)")


def expand_at_references(text: str, workspace: Path) -> str:
    """Turn `@path` into something the model can act on.

    The path is only ANNOTATED, never read here: reading it would put file
    contents into the conversation without going through the gate that
    decides whether they may be read at all.
    """
    found: list[str] = []
    out: list[str] = []
    # Whitespace is preserved, all of it. This used to split the whole
    # text and re-join on single spaces, which is not what annotating a
    # path requires and cost three things that are: the `"""` fence, which
    # exists to send several lines, delivered one; a pasted stack trace
    # arrived as a paragraph; and pasted code lost the indentation that
    # decides what it means. Splitting on a CAPTURING pattern keeps the
    # separators, so only the `@` tokens are touched.
    for piece in _WS_SPLIT.split(text):
        if piece.startswith("@") and len(piece) > 1:
            rel = piece[1:]
            target = workspace / rel
            found.append(rel + ("" if target.exists() else "  (not found)"))
            out.append(rel)
        else:
            out.append(piece)
    body = "".join(out).rstrip()
    if found:
        body += "\n\nFiles referenced: " + ", ".join(found)
    return body


# ---------------------------------------------------------------------------
# The builtin handlers
# ---------------------------------------------------------------------------

def _sync(ctx, args: str) -> CommandResult:
    from delfin.messenger.activation import configure, parse_sync
    sid = str(ctx.session_id or getattr(ctx.engine, "session_id", "") or "")
    output = configure(sid, args, endpoint="")
    # /sync name NAME: also the session's title, the one display name.
    name = parse_sync(args)[1] if sid else ""
    return CommandResult(output=output + (f" Name: {name}." if name else ""), title=name)


def _pair(ctx, args: str) -> CommandResult:
    """Pair the person's phone (delfin.messenger.pairing): the invitation
    and the gateway's later answers are printed to this terminal only."""
    from delfin.messenger import pairing
    sid = str(ctx.session_id or getattr(ctx.engine, "session_id", "") or "")
    return CommandResult(output=pairing.session_command(
        args, requester="session:" + sid if sid else "", show=lambda text: print("\n" + text, flush=True)))


def _status(ctx, _args: str) -> CommandResult:
    engine = ctx.engine
    try:
        st = engine.get_status() or {}
    except Exception:
        st = {}
    lines = [
        f"model      {getattr(getattr(engine, 'client', None), 'model', '?')}",
        f"provider   {st.get('provider', '?')}",
        f"mode       {st.get('mode', '?')}   role {st.get('role', '?')}",
        f"approval   {_mode(engine) or '(no gate on this backend)'}",
        f"isolation  {_isolation(engine)}",
        f"watcher    {st.get('watcher') or 'off (no permission gate)'}",
        f"workspace  {ctx.workspace}",
        f"session    {st.get('session_id', '') or '(unsaved)'}",
        f"tokens     ↑{st.get('input_tokens', 0)} ↓{st.get('output_tokens', 0)}"
        f"  cached {st.get('cached_tokens', 0)}",
        f"cost       ${float(st.get('cost_usd', 0.0) or 0.0):.4f}",
    ]
    return CommandResult(output="\n".join(lines))


def _cost(ctx, _args: str) -> CommandResult:
    """What the session spent, and how much of it was delegated.

    The first line is the parent model's own spend and means exactly what
    it always did. The delegated half is added as its own quantity rather
    than folded into it: a session that is expensive because it delegates
    and one that is expensive because its own model is are different
    facts calling for different changes, and a single total cannot say
    which. A session that delegated nothing prints the one line it always
    printed -- a "+ $0.0000 delegated" row on every reading is noise.
    """
    try:
        st = ctx.engine.get_status() or {}
    except Exception:
        return CommandResult(output="no cost recorded")
    direct = float(st.get("cost_usd", 0.0) or 0.0)
    lines = [
        f"${direct:.4f}  "
        f"↑{st.get('input_tokens', 0)} ↓{st.get('output_tokens', 0)} "
        f"cached {st.get('cached_tokens', 0)}"
    ]
    delegates = int(st.get("delegate_count", 0) or 0)
    if delegates:
        delegated = float(st.get("delegated_cost_usd", 0.0) or 0.0)
        lines.append(
            f"+ ${delegated:.4f}  delegated to {delegates} sub-agent(s)  "
            f"↑{int(st.get('delegated_input_tokens', 0) or 0)} "
            f"↓{int(st.get('delegated_output_tokens', 0) or 0)}")
        background = float(
            st.get("background_delegated_cost_usd", 0.0) or 0.0)
        if background > 0:
            lines.append(
                f"   of which ${background:.4f} ran in the background and "
                f"finished after the turn that started it — session spend, "
                f"charged to no turn")
        unpriced = int(st.get("delegates_unpriced", 0) or 0)
        if unpriced:
            lines.append(
                f"   {unpriced} delegate(s) ran on a model with no published "
                f"rate and are NOT in the figure above")
        lines.append(f"= ${direct + delegated:.4f}  this session")
    return CommandResult(output="\n".join(lines))


def _context(ctx, _args: str) -> CommandResult:
    try:
        return CommandResult(output=ctx.engine._build_context_status_block())
    except Exception:
        return CommandResult(output="context size is not available here")


def _compact(ctx, args: str) -> CommandResult:
    """The engine's own compactor, never a second cruder one."""
    try:
        ctx.engine._compact_history(force=True)
        return CommandResult(output=ctx.engine._compaction_status_line())
    except Exception as exc:
        return CommandResult(output=f"compaction failed: {exc}")


def _model(ctx, args: str) -> CommandResult:
    name = args.strip()
    if not name:
        current = getattr(getattr(ctx.engine, "client", None), "model", "?")
        return CommandResult(output=f"model is {current} — /model <name> to switch")
    client = getattr(ctx.engine, "client", None)
    switch = getattr(client, "switch_model", None)
    if not callable(switch):
        return CommandResult(output="this backend cannot switch model")
    refusal, note = _model_check(client, name)
    if refusal:
        return CommandResult(output=refusal)
    try:
        switch(name)
    except Exception as exc:
        return CommandResult(output=f"could not switch: {exc}")
    return CommandResult(output=f"model → {name}{note}{_fitness_note(client, name)}")


def _fitness_note(client, name: str) -> str:
    """The agent-fitness warning for the model just switched to, on its
    own line, or "" (model_capabilities.agent_fitness). The dashboard said
    it in its preflight; the terminal switched without a word."""
    try:
        from . import model_capabilities as mc
        provider = str(getattr(client, "provider", "")
                       or getattr(client, "_provider", "") or "")
        caps = mc.resolve(
            provider, name, str(getattr(client, "_base_url", "") or ""),
            api_key=str(getattr(client, "_api_key", "") or ""))
        warn = mc.agent_fitness(provider, name, caps)
    except Exception:
        return ""
    return f"\n⚠ {warn}" if warn else ""


def _model_check(client, name: str) -> tuple[str, str]:
    """(refusal, note) for a switch to ``name``.

    An OpenAI-compatible endpoint (KIT, OpenAI, vLLM) is asked which chat
    models it serves (``/v1/models``, recorded for an hour by
    model_capabilities); a name it does not list is refused with the
    nearest ones. Taking it used to cost the next turn: the request 404s
    after the prompt and the tools were sent. A listing that cannot be
    read refuses nothing -- a new model may simply not be cached yet --
    and the note says the name was not checked. A client without a base
    URL (the CLI backends, the Anthropic API) checks its own names.
    """
    base = str(getattr(client, "_base_url", "") or "")
    if not base:
        return "", ""
    try:
        from . import model_capabilities as mc
        served = mc.kit_models_served(base, str(getattr(client, "_api_key", "") or ""),
                                      fetch=True)
    except Exception:
        served = set()
    if not served:
        return "", " (not checked: the model list could not be read)"
    if name in served:
        return "", ""
    import difflib
    near = difflib.get_close_matches(name, sorted(served), n=3, cutoff=0.6)
    hint = f" Nearest: {', '.join(near)}." if near else ""
    return (f"unknown model '{name}': the endpoint does not serve it, "
            f"so the model stays {getattr(client, 'model', '?')}.{hint} "
            "/model lists the ones it serves."), ""


def _mode_cmd(ctx, args: str) -> CommandResult:
    name = args.strip()
    if not name:
        # The list, not just the current mode. A session at the prompt had no
        # way to ask what it could switch to: the answer named one mode and
        # nothing else, while a specialist defined by a role spec was
        # selectable by id and invisible here.
        return CommandResult(output=(
            f"mode is {getattr(ctx.engine, 'mode', '?')}\n"
            f"{_mode_listing()}"))
    try:
        ctx.engine._load_mode(name)
    except Exception as exc:
        return CommandResult(output=f"could not switch mode: {exc}")
    return CommandResult(output=f"mode → {name}")


def _mode_listing() -> str:
    """The modes there are, one per line, each with its source and its lock.

    The count of what did not fit is part of it: a list that names twelve of
    fifteen specialist modes and says nothing reads as a complete list.
    """
    try:
        from . import role_specs as RS
        rows = RS.all_mode_rows()
    except Exception as exc:                              # noqa: BLE001
        return f"(the mode list could not be read: {exc})"
    kept, hidden = RS.cap_mode_rows([r for r in rows if r.selectable])
    lines = [f"  {row.token}" for row in kept]
    if hidden:
        lines.append(f"  +{hidden} more")
    return "modes:\n" + "\n".join(lines)


def _permission_rules_view(ctx) -> str:
    """The rules in force, read-only; editing is the user's, in the file."""
    try:
        from . import permission_rules
        return permission_rules.describe(
            permission_rules.load(ctx.workspace))
    except Exception as exc:
        return f"permission rules could not be read: {exc}"


def _granted_view(ctx) -> str:
    """What this installation granted, and how to take each kind back.

    The stored entries, because those are the ones a withdrawal can
    record; a directory opened for this session only is listed as such,
    so nobody looks for it in the file. Before this view the granted
    rules were invisible: `/permissions` and `/permissions rules` render
    the permission-rules file, which is a different mechanism, while an
    "always allow" click writes allow_patterns into the KIT settings.
    """
    try:
        from . import kit_settings as _kit_settings
        stored = _kit_settings.load(repo_dir=getattr(ctx, "workspace", None))
    except Exception as exc:
        return f"granted entries could not be read: {exc}"
    lines: list[str] = []
    rows = (
        ("allow rules", stored.allow_patterns,
         "/permissions forget <pattern>"),
        ("deny rules", stored.deny_patterns,
         "/permissions forget deny <pattern>"),
        ("readable directories", stored.read_dirs,
         "/permissions unread <dir>"),
        ("workspace roots", stored.extra_workspace_dirs, None),
    )
    for label, values, how in rows:
        if not values:
            continue
        lines.append(f"{label}:")
        lines.extend(f"  {v}" for v in values)
        if how:
            lines.append(f"  take one back with: {how}")
    perms = getattr(ctx.engine, "kit_permissions", None)
    session_only = [str(d) for d in getattr(perms, "session_read_dirs", ())
                    or () if str(d) not in set(stored.read_dirs)]
    if session_only:
        lines.append("readable for this session only (nothing stored):")
        lines.extend(f"  {d}" for d in session_only)
    if not lines:
        return "nothing was granted beyond what DELFIN ships."
    return "\n".join(lines)


def _permissions(ctx, args: str) -> CommandResult:
    name = args.strip()
    # The withdrawal words are read BEFORE anything else: every other
    # non-empty argument is taken as a mode name and handed to
    # set_kit_permission_mode, so `forget` would otherwise be answered
    # with "could not switch: unknown mode".
    word, _, rest = name.partition(" ")
    rest = rest.strip()
    if word == "granted":
        return CommandResult(output=_granted_view(ctx))
    if word in ("forget", "unread"):
        engine = getattr(ctx, "engine", None)
        if engine is None:
            return CommandResult(output=(
                "no engine on this surface, so nothing can be withdrawn "
                "here."))
        if not rest:
            return CommandResult(output=(
                "name what to withdraw: /permissions forget <pattern>, "
                "/permissions forget deny <pattern>, or "
                "/permissions unread <dir>.\n" + _granted_view(ctx)))
        try:
            if word == "unread":
                ok, msg = engine.remove_kit_read_dir(rest)
            else:
                kind = "allow"
                target = rest
                first, _, tail = rest.partition(" ")
                if first == "deny" and tail.strip():
                    kind, target = "deny", tail.strip()
                ok, msg = engine.forget_kit_pattern(target, kind=kind)
        except Exception as exc:
            return CommandResult(output=f"could not withdraw: {exc}")
        return CommandResult(output=msg if ok else f"not withdrawn: {msg}")
    try:
        from . import managed_policy as _mp
        # The managed rules are listed with the user's by the rules view;
        # here the rest of the policy (modes, isolation, network, audit).
        managed = _mp.summary_lines(include_rules=False)
        refusal = _mp.mode_refusal(name) if name else None
    except Exception:
        managed, refusal = [], None
    if not name:
        return CommandResult(output="\n".join(
            [f"approval is {_mode(ctx.engine) or '(no gate)'} — "
             "/permissions plan|default|acceptEdits, or Shift+Tab"]
            + managed + [_permission_rules_view(ctx), _granted_view(ctx)]))
    if name == "rules":
        return CommandResult(output="\n".join(
            managed + [_permission_rules_view(ctx)]))
    if refusal:
        return CommandResult(output=f"not switched: {refusal}")
    if name == "bypassPermissions":
        return CommandResult(output=(
            "not from here. bypassPermissions is reached with Shift+Tab "
            "(where the policy allows it and isolation holds each command; "
            "the first time it asks for y), or by starting with "
            "--permission-mode bypassPermissions --unattended."))
    try:
        ctx.engine.set_kit_permission_mode(name)
    except Exception as exc:
        return CommandResult(output=f"could not switch: {exc}")
    return CommandResult(output=f"approval → {name}")


def _effort(ctx, args: str) -> CommandResult:
    level = args.strip()
    if not level:
        return CommandResult(output=f"effort is {getattr(ctx.engine, 'effort', '?')}")
    try:
        ctx.engine.effort = level
        client = getattr(ctx.engine, "client", None)
        if client is not None and hasattr(client, "effort"):
            client.effort = level
    except Exception as exc:
        return CommandResult(output=f"could not set effort: {exc}")
    return CommandResult(output=f"effort → {level}")


def _doctor(ctx, _args: str) -> CommandResult:
    try:
        from . import doctor
        return CommandResult(
            output=doctor.format_doctor(doctor.run_doctor(ctx.workspace)))
    except Exception as exc:
        return CommandResult(output=f"doctor failed: {exc}")


def _fix(ctx, args: str) -> CommandResult:
    """List what the doctor proposes, show one, or carry one out.

    Three forms, and the middle one is not a formality:

        /fix              what is wrong, and which of it DELFIN can do
        /fix <id>         the exact action, and how to approve it
        /fix <id> run     carry out that exact action

    `/fix <id>` never acts. A person has to see the action and then type
    the word that runs it, so approval is given to a command rather than
    to an idea of one -- and the action shown is compared against the
    action performed, so a report that changed in between refuses instead
    of running something nobody saw.
    """
    from . import prerequisites as _pre
    parts = args.split()
    try:
        if not parts:
            found = _pre.proposals(ctx.workspace)
            if not found:
                return CommandResult(output="nothing to fix: the doctor is clean")
            doable = [p for p in found if p.kind == _pre.APPLICABLE]
            lines = [_pre.render(p) for p in found]
            lines.append("")
            lines.append(
                f"{len(doable)} of {len(found)} can be applied here; "
                "the rest need you." if doable else
                "None of these is something DELFIN can apply.")
            return CommandResult(output="\n\n".join(lines))
        pid = parts[0]
        prop = _pre.find(pid, ctx.workspace)
        if prop is None:
            return CommandResult(output=(
                f"no proposal {pid!r}; run /fix for the list"))
        if len(parts) == 1 or parts[1] != "run":
            return CommandResult(output=_pre.render(prop))
        if prop.kind != _pre.APPLICABLE:
            return CommandResult(output=(
                f"{prop.pid}: {prop.advice}\n"
                "This is not something DELFIN can apply."))
        # The approval is the action the user was just shown.
        out = _pre.apply_proposal(prop, prop.action, workspace=ctx.workspace)
        if out.get("applied"):
            tail = str(out.get("output", "")).strip()
            return CommandResult(output=(
                f"applied: {out['action']}"
                + (f"\n{tail[-1500:]}" if tail else "")))
        return CommandResult(output=(
            f"not applied: {out.get('refused') or 'unknown reason'}"
            + (f"\n{str(out.get('output',''))[-1500:]}"
               if out.get("output") else "")))
    except Exception as exc:
        return CommandResult(output=f"fix failed: {exc}")


def _init(ctx, _args: str) -> CommandResult:
    try:
        from .project_init import init_project
        result = init_project(ctx.workspace)
        return CommandResult(output=str(result))
    except Exception as exc:
        return CommandResult(output=f"init failed: {exc}")


def _session(ctx, args: str) -> CommandResult:
    from . import session_store as ss
    parts = shlex.split(args) if args.strip() else ["ls"]
    action = parts[0]
    try:
        if action == "ls":
            rows = ss.list_sessions(limit=15, workspace=str(ctx.workspace))
            if not rows:
                return CommandResult(output="no sessions in this directory")
            return CommandResult(output="\n".join(
                f"  {str(r.get('updated_at', ''))[:16]}  "
                f"{str(r.get('session_id', ''))[:8]}  "
                f"{str(r.get('title', '') or '(untitled)')[:60]}"
                for r in rows))
        if action == "search" and len(parts) > 1:
            rows = ss.find_sessions(" ".join(parts[1:]), limit=15)
            if not rows:
                return CommandResult(output="nothing matched")
            return CommandResult(output="\n".join(
                f"  {str(r.get('session_id', ''))[:8]}  "
                f"{str(r.get('title', '') or '(untitled)')[:60]}" for r in rows))
    except Exception as exc:
        return CommandResult(output=f"session lookup failed: {exc}")
    return CommandResult(output="usage: /session ls | /session search <text>")


def _rewind(ctx, _args: str) -> CommandResult:
    """What the agent changed, and how to take it back."""
    try:
        from . import audit_log
        report = audit_log.build_changes_report(workspace=ctx.workspace)
        return CommandResult(output=audit_log.format_changes_report(report))
    except Exception as exc:
        return CommandResult(output=f"no change report available ({exc})")


# Branches on this checkout: the dashboard's rules, the same words the
# messenger answers (delfin/agent/branch_commands.py formats, branch_ops
# does). Nothing here switches the shared checkout; a deletion is only
# /cleanup ok, through branch_cleanup.delete with its rules re-read.

def _branches(ctx, args: str) -> CommandResult:
    """``/branches [view]`` lists; ``/branches test <n|name>``,
    ``/branches pull`` and ``/branches cleanup [ok <n|name>]`` act.

    The actions live under /branches instead of top-level /test, /pull,
    /cleanup: /cle is then unambiguous for /clear again (the tab
    completion test pins that), and one command groups everything the
    dashboard's branch panel does.
    """
    from . import branch_commands
    word, _, rest = args.strip().partition(" ")
    word = word.strip().lower()
    rest = rest.strip()
    if word in ("test", "pull", "cleanup"):
        if word == "test":
            handler, label = _test, "/branches test"
        elif word == "pull":
            handler, label = _pull, "/branches pull"
        else:
            handler, label = _cleanup, "/branches cleanup"
        result = handler(ctx, rest)
        if result.output.startswith(f"/{word} failed:"):
            result.output = f"{label} failed:{result.output.split(':', 1)[1]}"
        return result
    try:
        out = branch_commands.rows_text(ctx.workspace, word or "mine", rest)
    except Exception as exc:
        return CommandResult(output=f"/branches failed: {exc}")
    return CommandResult(output=out)


def _test(ctx, args: str) -> CommandResult:
    from . import branch_commands
    token = args.strip()
    if not token:
        return CommandResult(output=(
            "which branch? /branches test <number|name> -- /branches lists them"))
    try:
        out = branch_commands.test_text(ctx.workspace, token)
    except Exception as exc:
        return CommandResult(output=f"/test failed: {exc}")
    return CommandResult(output=out)


def _pull(ctx, _args: str) -> CommandResult:
    from . import branch_commands
    try:
        out = branch_commands.pull_text(ctx.workspace)
    except Exception as exc:
        return CommandResult(output=f"/pull failed: {exc}")
    return CommandResult(output=out)


def _cleanup(ctx, args: str) -> CommandResult:
    from . import branch_commands
    word, _, rest = args.strip().partition(" ")
    word = word.strip().lower()
    try:
        if word in ("ok", "yes", "confirm", "y"):
            out, _deleted = branch_commands.cleanup_confirm_text(
                ctx.workspace, rest.strip())
            return CommandResult(output=out)
        if word:
            # a number or name without the ok: show what it is, delete
            # nothing (a bare name is not a confirmation)
            ref = branch_commands.resolve(ctx.workspace, word)
            if not ref:
                return CommandResult(output=(
                    f"no branch {word!r}; /branches cleanup lists what may be "
                    "deleted, /branches cleanup ok <number> deletes it"))
            note = branch_commands.unmerged_note(ctx.workspace, ref)
            return CommandResult(output=(
                f"{ref} is in the cleanup listing only when it is merged. "
                + (note or "/branches cleanup ok " + word + " deletes it "
                          "(merged branches only); it is re-checked at "
                          "deletion.")))
        out = branch_commands.cleanup_text(ctx.workspace)
    except Exception as exc:
        return CommandResult(output=f"cleanup failed: {exc}")
    return CommandResult(output=out)


def _tasks(ctx, _args: str) -> CommandResult:
    """This session's open work, on demand.

    The banner counts tasks parked by earlier sessions and points here,
    and Ctrl+T toggles the same list during a turn — both named a command
    that did not exist, so `/tasks` fell through to the model and came
    back as an answer about a task list instead of the task list.

    Scoped to THIS session, like every other listing surface: the store
    is workspace-wide and outlives sessions, and merging them silently is
    the leak the scoping exists to prevent. Work parked elsewhere is
    adopted deliberately, not listed as if it were already ours.
    """
    try:
        from . import task_ticker
        text = task_ticker.render_text(
            ctx.workspace,
            session_id=str(getattr(ctx.engine, "session_id", "") or ""))
    except Exception as exc:
        return CommandResult(output=f"task list unavailable ({exc})")
    return CommandResult(output=text or "(no tasks)")


def _mcp(ctx, _args: str) -> CommandResult:
    """Every server that would load, and the file each one came from.

    `effective_servers` takes a WORKSPACE. It was handed a registry
    object, so every call raised a TypeError that the except below turned
    into "MCP registry unavailable" — a sentence that reads like a
    diagnosis and is one, of a defect one line above it. This command has
    never listed a server.

    The rows are dicts, so they are rendered rather than printed: a raw
    repr per line was the second half of the same never-run path.
    """
    try:
        from . import mcp_client
        servers = mcp_client.effective_servers(ctx.workspace)
        notice = mcp_client.trust_notice(ctx.workspace)
    except Exception as exc:
        return CommandResult(output=f"MCP registry unavailable ({exc})")
    if not servers:
        return CommandResult(output="no MCP servers configured")
    lines = []
    for row in servers:
        where = row.get("url") or " ".join(
            [str(row.get("command", ""))] + [str(a) for a in row.get("args") or []]
        )
        state = "" if row.get("enabled", True) else "  (disabled)"
        lines.append(f"  {row.get('name', '?'):<18} {where[:60]}{state}")
        lines.append(f"  {'':<18} from {row.get('source', '?')}")
        # Per server, because that is where the answer differs. The
        # summary line in the banner counts them; this says which roots
        # the contained ones were given.
        iso = str(row.get("isolation", "") or "")
        lines.append(f"  {'':<18} isolation " + (
            iso if iso else "none — outside the shell's containment"))
    if notice:
        lines.append("  " + notice)
    return CommandResult(output="\n".join(lines))


def _trust(ctx, args: str) -> CommandResult:
    """Read the offers, then grant or withdraw — from here.

    Trusting a digest nobody has read is not consent, so the bare command
    only ever SHOWS. The grant still goes through hooks_editor /
    mcp_editor / skills, the thin wrappers an existing test enumerates as
    the only call sites of `workspace_trust.trust_workspace`; this
    command types the user's decision into them and adds no other. Naming a
    remedy the terminal cannot reach was the older failure: the text said
    "the hooks / MCP editors" and nothing here could open either.
    """
    action, _, kind = args.strip().lower().partition(" ")
    kind = kind.strip()
    if action in ("grant", "revoke"):
        return _trust_change(ctx, action, kind)
    if action:
        return CommandResult(output=(
            "usage: /trust  |  /trust grant hooks|mcp|skills  |  "
            "/trust revoke hooks|mcp|skills"))
    try:
        from . import workspace_trust
        notices = workspace_trust.pending_notices(ctx.workspace)
        if not notices:
            return CommandResult(output="nothing is being withheld here")
        body = "\n".join(f"  {n}" for n in notices)
        return CommandResult(output=(
            f"{body}\n"
            "  /trust grant hooks | mcp | skills — only you can, and "
            "only for what is listed above."))
    except Exception as exc:
        return CommandResult(output=f"trust state unavailable ({exc})")


def _trust_change(ctx, action: str, kind: str) -> CommandResult:
    """Grant or withdraw trust through the editor wrappers.

    Kept separate so the read path above stays a read: a typo in the
    subcommand must fall out as usage text, never as a grant.
    """
    try:
        if kind == "hooks":
            from . import hooks_editor as editor
        elif kind == "mcp":
            from . import mcp_editor as editor
        elif kind == "skills":
            from . import skills as editor
        else:
            return CommandResult(output="/trust grant|revoke hooks|mcp|skills")
    except Exception as exc:
        return CommandResult(output=f"{kind} trust is unavailable here ({exc})")
    try:
        if action == "grant":
            rec = editor.trust_this_workspace(ctx.workspace)
            counted = (rec or {}).get("kinds", {})
            return CommandResult(output=(
                f"{kind} trusted for {ctx.workspace} — "
                f"{sum(int((v or {}).get('definitions', 0)) for v in counted.values())}"
                " definition(s). Trust covers exactly this content; a change "
                "asks again."))
        gone = editor.untrust_this_workspace(ctx.workspace)
        return CommandResult(output=(
            f"{kind} trust withdrawn for {ctx.workspace}" if gone
            else f"{ctx.workspace} was not trusted for {kind}"))
    except Exception as exc:
        return CommandResult(output=f"could not change {kind} trust: {exc}")


# ---------------------------------------------------------------------------
# What the dashboard reaches, reached from here
#
# Each handler calls the module that already implements the thing. Where
# the dashboard's version is inline in a widget closure there is no
# function to call, and the terminal half is written out minimally and
# says so — importing the dashboard module would pull the notebook widget
# stack into a terminal that has none.
# ---------------------------------------------------------------------------

def _live_session(ctx) -> str:
    """The id the per-session stores are keyed by.

    The engine keeps one id and copies it onto the tool executor's
    permissions; reading both means a backend that only sets one still
    finds its own records instead of silently reporting an empty store.
    """
    engine = getattr(ctx, "engine", None)
    if engine is None:
        return ""
    sid = str(getattr(engine, "session_id", "") or "")
    if sid:
        return sid
    perms = getattr(engine, "kit_permissions", None)
    return str(getattr(perms, "task_session_id", "") or "")


def _tools(ctx, args: str) -> CommandResult:
    """The tool surface the model is offered, read from the catalogue.

    api_client owns both the catalogue and the filter that drops what
    this context could not execute, so both are called. The dashboard's
    /tools is a hand-kept table that has to be edited whenever a tool is
    added; a second copy here would drift the same way.
    """
    words = args.split()
    if words and words[0].lower() in ("enable", "groups"):
        return _tool_groups(ctx, words)
    try:
        from . import api_client as ac
        role = ""
        try:
            role = str((ctx.engine.get_status() or {}).get("role", "") or "")
        except Exception:
            role = ""
        # The session's own narrowing travels with the role. Building the
        # context from the role alone listed tools this session has
        # explicitly denied — the executor refuses them, so nothing could
        # run, but a listing that answers "what am I offered" with names
        # that are not offered is the reader-facing half of the same
        # defect the deny list exists to close.
        perms = getattr(ctx.engine, "kit_permissions", None)
        tools = ac.advertisable_tools(
            list(getattr(ac, "_DOC_TOOLS_OPENAI", None) or []),
            ac.ToolSurfaceContext(
                role=role,
                has_lab=ac._lab_configured(),
                session_allowed=frozenset(
                    getattr(perms, "session_allowed_tools", None) or ()),
                session_denied=frozenset(
                    getattr(perms, "session_denied_tools", None) or ()),
            ))
        toolsets = getattr(perms, "toolsets", None)
        if toolsets is not None:
            from .toolsets import drop_hidden
            tools = drop_hidden(tools, toolsets.hidden_groups(role=role))
    except Exception as exc:
        return CommandResult(output=f"tool catalogue unavailable ({exc})")
    query = args.strip().lower()
    rows = []
    for entry in tools:
        fn = entry.get("function", {}) if isinstance(entry, dict) else {}
        name = str(fn.get("name", "") or "")
        desc = " ".join(str(fn.get("description", "") or "").split())
        if query and query not in f"{name} {desc}".lower():
            continue
        rows.append(f"  {name:<24} {desc[:70]}")
    if not rows:
        return CommandResult(output=(
            f"no tool matches {query!r}" if query else "no tools advertised"))
    head = f"{len(rows)} tool(s)" + (f" matching {query!r}" if query else "")
    return CommandResult(output="\n".join([head, *rows]))


def _tool_groups(ctx, words: list[str]) -> CommandResult:
    """``/tools groups`` lists the optional groups; ``/tools enable G``
    offers group G from the next turn on (never withdrawn again)."""
    from .toolsets import GROUPS
    perms = getattr(getattr(ctx, "engine", None), "kit_permissions", None)
    toolsets = getattr(perms, "toolsets", None)
    if toolsets is None:
        return CommandResult(output=(
            "this backend offers every tool group; nothing to enable"))
    if words[0].lower() == "enable":
        group = words[1].lower() if len(words) > 1 else ""
        if group not in GROUPS:
            return CommandResult(output=(
                "usage: /tools enable " + "|".join(GROUPS)))
        changed = toolsets.enable(group)
        return CommandResult(output=(
            f"{group} tools enabled; they are offered from the next turn on"
            if changed else f"{group} tools are already offered"))
    decided = toolsets.decided()
    rows = [f"  {g:<10} " + (f"offered ({decided[g]})" if g in decided
                             else f"not loaded -- /tools enable {g}")
            for g in GROUPS]
    return CommandResult(output="\n".join(["tool groups", *rows]))


def _usage(ctx, _args: str) -> CommandResult:
    """Token and cost detail: /cost plus the rate that produced it.

    The rate comes from `pricing`, the one place model prices are written
    down, so the rate quoted here cannot contradict the total printed
    beside it. A model nobody has priced says so instead of showing a
    zero that reads like "free".
    """
    try:
        st = ctx.engine.get_status() or {}
    except Exception:
        return CommandResult(output="no usage recorded yet")
    inp = int(st.get("input_tokens", 0) or 0)
    out = int(st.get("output_tokens", 0) or 0)
    model = str(getattr(getattr(ctx.engine, "client", None), "model", "") or "")
    provider = str(st.get("provider", "") or "")
    lines = [
        f"model      {model or '?'}   provider {provider or '?'}",
        f"input      {inp:,} tokens",
        f"output     {out:,} tokens",
        f"cached     {int(st.get('cached_tokens', 0) or 0):,} tokens",
        f"messages   {len(getattr(ctx.engine, 'messages', []) or [])} in context",
    ]
    try:
        from . import pricing
        price = pricing.resolve(model, provider)
        if price.state == pricing.PRICED:
            lines.append(f"rate       ${price.input_per_mtok}/MTok in, "
                         f"${price.output_per_mtok}/MTok out")
            lines.append(
                f"cost       ${float(st.get('cost_usd', 0.0) or 0.0):.4f}")
        elif price.state == pricing.NON_BILLING:
            lines.append(f"rate       no per-token USD cost ({price.reason})")
            lines.append(f"spent      {inp + out:,} tokens")
        else:
            lines.append(f"rate       unmeasured — {price.reason}")
            lines.append(f"spent      {inp + out:,} tokens "
                         "(no rate to convert them)")
    except Exception as exc:
        lines.append(f"rate       unavailable ({exc})")
    # The tokens above are the parent model's alone. Delegated runs are
    # billed separately and were reported nowhere a user of this command
    # would look, so a session whose work was done by sub-agents read as
    # a nearly idle one. Absent entirely when nothing was delegated.
    delegates = int(st.get("delegate_count", 0) or 0)
    if delegates:
        lines.append(
            f"delegated  {delegates} sub-agent(s)  "
            f"↑{int(st.get('delegated_input_tokens', 0) or 0):,} "
            f"↓{int(st.get('delegated_output_tokens', 0) or 0):,} tokens")
        delegated_usd = float(st.get("delegated_cost_usd", 0.0) or 0.0)
        if delegated_usd > 0:
            direct = float(st.get("cost_usd", 0.0) or 0.0)
            lines.append(
                f"total      ${direct:.4f} direct + ${delegated_usd:.4f} "
                f"delegated = ${direct + delegated_usd:.4f}")
        unpriced = int(st.get("delegates_unpriced", 0) or 0)
        if unpriced:
            lines.append(
                f"           {unpriced} delegate(s) on a model with no "
                f"published rate — not in the figures above")
    return CommandResult(output="\n".join(lines))


def _export(ctx, _args: str) -> CommandResult:
    """The conversation as Markdown.

    The dashboard's export is inline in a closure over its own chat
    widget, so there is no function to call and this is the minimal
    terminal equivalent: the engine's own messages. It lands under the
    DELFIN state directory rather than in the workspace, so an export
    never turns up as a file the agent changed.
    """
    messages = getattr(getattr(ctx, "engine", None), "messages", None)
    if not isinstance(messages, list) or not messages:
        return CommandResult(output="nothing to export")
    lines = ["# DELFIN agent session", ""]
    for msg in messages:
        if not isinstance(msg, dict):
            continue
        role = str(msg.get("role", "") or "?")
        lines.append(f"### {role}")
        lines.append("")
        lines.append(_message_text(msg.get("content")))
        lines.append("")
    try:
        import time
        from . import state_paths
        target = (state_paths.ensure_dir(Path.home() / ".delfin" / "exports")
                  / f"session_{time.strftime('%Y%m%d_%H%M%S')}.md")
        state_paths.write_text(target, "\n".join(lines))
    except Exception as exc:
        return CommandResult(output=f"export failed: {exc}")
    return CommandResult(output=f"exported {len(messages)} message(s) → {target}")


def _message_text(content) -> str:
    """One message's text, whatever shape the backend stored it in.

    Content blocks arrive as a list on some backends and a plain string
    on others; rendering the list's repr would put JSON in the export
    where the user expects their conversation.
    """
    if isinstance(content, str):
        return content
    if isinstance(content, list):
        parts = []
        for block in content:
            if isinstance(block, dict):
                parts.append(str(block.get("text", "") or ""))
            elif isinstance(block, str):
                parts.append(block)
        return "\n".join(p for p in parts if p.strip())
    return str(content or "")


def _memories(ctx, args: str) -> CommandResult:
    """The memory store, through memory_store's own reader."""
    scope = {"": "project", "global": "user", "all": "all"}.get(
        args.strip().lower())
    if scope is None:
        return CommandResult(output="usage: /memories [global|all]")
    try:
        from .memory_store import list_typed_memories
        mems = list_typed_memories(ctx.workspace, scope=scope)
    except Exception as exc:
        return CommandResult(output=f"memory store unavailable ({exc})")
    if not mems:
        return CommandResult(output=(
            "no memories stored — a line starting with # writes one"))
    lines: list[str] = []
    last_type = None
    for mem in mems:
        if mem.get("type") != last_type:
            last_type = mem.get("type")
            lines.append(f"  [{last_type}]")
        tag = " (global)" if mem.get("scope") == "user" else ""
        desc = str(mem.get("description") or (mem.get("body") or "")[:80] or "")
        lines.append(f"    {mem.get('name', '?')}{tag} — {desc.strip()}")
    lines.append("  /forget <name> deletes one")
    return CommandResult(output="\n".join(lines))


def _forget(ctx, args: str) -> CommandResult:
    """Delete one memory, by name.

    Both stores are searched and the deletion is reported with the path
    it removed: a "done" that names nothing cannot be told apart from a
    no-op, and this one deletes a file.
    """
    name = args.strip()
    if not name:
        return CommandResult(output="usage: /forget <name>  (see /memories)")
    try:
        from .memory_store import delete_typed_memory
        path = delete_typed_memory(ctx.workspace, name, scope="all")
    except Exception as exc:
        return CommandResult(output=f"could not delete: {exc}")
    if path is None:
        return CommandResult(output=(
            f"no memory named {name!r} — /memories lists them"))
    return CommandResult(output=f"deleted {name} → {path}")


def _skillify(ctx, args: str) -> CommandResult:
    """/skillify <entry> [more entries] --as <skill-name>

    Turn one or more marked memory/lesson entries into a PENDING skill
    proposal through skill_proposals' own strict write path. Nothing is
    installed here: the proposal waits in the review panel for the
    person's accept (the same gate every proposal passes).
    """
    from .skill_from_memory import propose_from_entries
    head, sep, tail = args.partition("--as")
    refs = head.split()
    if not sep or not tail.strip():
        return CommandResult(output=(
            "usage: /skillify <entry> [more entries] --as <skill-name>  "
            "(see /memories; a lesson is its number)"))
    try:
        out = propose_from_entries(tail.strip(), refs,
                                   workspace=ctx.workspace, source="person")
    except ValueError as exc:
        return CommandResult(output=str(exc))
    ev = ", ".join(f"{e['kind']}:{e['ref']}" for e in out["evidence"])
    line = (f"proposal '{out['proposed']}' created ({out['status']}) from "
            f"{len(out['evidence'])} entr{'y' if len(out['evidence']) == 1 else 'ies'} "
            f"[{ev}] — nothing installed until you accept it "
            "(delfin-agent skills proposals)")
    if out["findings"]:
        line += (" — the safety check BLOCKED it: "
                 + "; ".join(out["findings"]))
    return CommandResult(output=line)


def _note(ctx, args: str) -> CommandResult:
    """/note <entry> <text> — a note to the agent on one memory entry.

    Filed as a pending task in the workspace task store; the agent's next
    session in this workspace sees it as open work.
    """
    from .skill_from_memory import leave_entry_note
    parts = args.split(maxsplit=1)
    if len(parts) < 2 or not parts[1].strip():
        return CommandResult(output=(
            "usage: /note <entry> <what the agent should do>  "
            "(see /memories; a lesson is its number)"))
    try:
        out = leave_entry_note(ctx.workspace, parts[0], parts[1],
                               session_id=str(getattr(ctx, "session_id",
                                                      "") or ""))
    except ValueError as exc:
        return CommandResult(output=str(exc))
    return CommandResult(output=(
        f"noted: task #{out['task_id']} — {out['subject']}  "
        "The agent picks this up as open work in its next session here."))


def _undo(ctx, _args: str) -> CommandResult:
    """Drop the last turn from the context.

    The dashboard's /undo is inline in a closure that also rewinds its
    chat widget; this is the terminal half — the engine's message list
    only. It restores NO file, and says so, because the two undos are
    different acts: /undo-file is the one that touches the disk.
    """
    messages = getattr(getattr(ctx, "engine", None), "messages", None)
    if not isinstance(messages, list) or not messages:
        return CommandResult(output="nothing to undo")
    start = None
    for i in range(len(messages) - 1, -1, -1):
        msg = messages[i]
        if isinstance(msg, dict) and msg.get("role") == "user":
            start = i
            break
    if start is None:
        # No user turn to cut back to. Popping anyway would empty the
        # context, which is /clear's job and not what was asked for.
        return CommandResult(output="nothing to undo")
    removed = len(messages) - start
    del messages[start:]
    return CommandResult(output=(
        f"dropped {removed} message(s) from the context — no file was "
        "restored; /undo-file does that"))


def _undo_file(ctx, args: str) -> CommandResult:
    """Restore files from the undo journal — change_journal does the work.

    The rendering is minimal on purpose: the dashboard's formatters live
    in the widget module, and importing it here would pull the notebook
    stack into a terminal.
    """
    sid = _live_session(ctx)
    if not sid:
        return CommandResult(output=(
            "no active session — there is no change journal yet"))
    try:
        from . import change_journal as cj
    except Exception as exc:
        return CommandResult(output=f"undo journal unavailable ({exc})")
    scope = args.strip().lower() or "list"
    if scope in ("list", "ls"):
        return _undo_file_listing(cj, sid)
    if scope not in ("last", "turn", "session"):
        return CommandResult(output=(
            f"unknown scope {scope!r} — list | last | turn | session"))
    turn_seqs: list = []
    if scope == "turn":
        try:
            from .api_client import _doc_executor as executor
            turn_seqs = list(executor._turn_seqs_for(sid))
        except Exception:
            turn_seqs = []
        if not turn_seqs:
            return CommandResult(output=(
                "no file changes recorded in the current turn — try "
                "/undo-file last or /undo-file session"))
    try:
        res = cj.revert(sid, scope=scope, turn_seqs=turn_seqs,
                        workspace=Path(ctx.workspace))
    except Exception as exc:
        return CommandResult(output=f"undo failed: {exc}")
    _audit_undo(res, sid, scope)
    return CommandResult(output=_undo_file_result(scope, res))


def _undo_file_listing(cj, sid: str) -> CommandResult:
    """What is in the journal, and what of it can still be undone.

    An entry whose pre-image is gone is marked as such: listing it like
    any other offers an undo that cannot happen.
    """
    try:
        records = cj.list_changes(sid, last_n=20)
    except Exception as exc:
        return CommandResult(output=f"could not read the journal ({exc})")
    if not records:
        return CommandResult(output="no file changes recorded this session")
    lines = []
    for rec in records:
        if rec.get("dropped") or rec.get("truncated") or rec.get("lossy"):
            kind = "no restorable pre-image — cannot undo"
        elif rec.get("undone"):
            kind = "already undone"
        elif rec.get("deleted"):
            kind = "deleted"
        elif rec.get("created"):
            kind = "created"
        else:
            kind = "edited"
        lines.append(f"  [{rec.get('seq', '?')}] {rec.get('path', '?')} ({kind})")
    lines.append("  /undo-file last | turn | session")
    return CommandResult(output="\n".join(lines))


def _undo_file_result(scope: str, res: dict) -> str:
    """What the undo did, and for anything it did not do, why.

    A conflict and a missing pre-image are different refusals — one
    protects the user's own later edit, the other protects the file from
    being rewritten with content the journal never stored.
    """
    out = [f"undo ({scope})"]
    for key, label in (("reverted", "restored"),
                       ("conflicts", "conflict — NOT touched"),
                       ("skipped", "skipped")):
        for item in (res or {}).get(key) or []:
            if isinstance(item, dict):
                why = str(item.get("reason", "") or "").strip()
                out.append(f"  {label}: {item.get('path', '(no path)')}"
                           + (f" — {why}" if why else ""))
            else:
                out.append(f"  {label}: {item}")
    if len(out) == 1:
        out.append("  nothing to undo")
    return "\n".join(out)


def _audit_undo(res: dict, sid: str, scope: str) -> None:
    """An undo overwrites user files, so it belongs in /rewind's report.

    Without this the restore is invisible to the change report that is
    supposed to answer "what happened to my files".
    """
    try:
        from . import audit_log
        for path in (res or {}).get("reverted", []) or []:
            audit_log.append(audit_log.make_record(
                tool="undo_changes", decision="ok", path=str(path),
                session_id=sid, extra={"scope": scope, "source": "terminal"}))
    except Exception:
        pass


def _pending(ctx, _args: str) -> CommandResult:
    """The diff-approval queue, rendered by pending_changes itself."""
    sid = _live_session(ctx)
    if not sid:
        return CommandResult(output="no active session — nothing is pending")
    try:
        from . import pending_changes
        return CommandResult(output=pending_changes.render_pending(sid))
    except Exception as exc:
        return CommandResult(output=f"pending queue unavailable ({exc})")


def _approve(ctx, args: str) -> CommandResult:
    """Apply a staged diff. Named ids only, never "the newest one"."""
    arg = args.strip()
    sid = _live_session(ctx)
    if not sid or not arg:
        return CommandResult(output="usage: /approve <id|all>  (see /pending)")
    try:
        from . import pending_changes
        if arg.lower() == "all":
            res = pending_changes.approve_all(sid, workspace=ctx.workspace)
            lines = [f"applied {len(res.get('applied') or [])} change(s)"]
            for conflict in res.get("conflicts") or []:
                lines.append(f"  conflict #{conflict.get('id')} "
                             f"{conflict.get('path')}: {conflict.get('reason')}")
            for err in res.get("errors") or []:
                lines.append(f"  error: {err}")
            return CommandResult(output="\n".join(lines))
        res = pending_changes.approve(sid, arg, workspace=ctx.workspace)
    except Exception as exc:
        return CommandResult(output=f"approve failed: {exc}")
    if res.get("status") == "applied":
        return CommandResult(output=(
            f"applied #{res.get('id')} → {res.get('path', '')} "
            "(covered by the undo journal)"))
    return _change_verdict(arg, res)


def _reject(ctx, args: str) -> CommandResult:
    """Discard a staged diff without applying it."""
    arg = args.strip()
    sid = _live_session(ctx)
    if not sid or not arg:
        return CommandResult(output="usage: /reject <id|all>  (see /pending)")
    try:
        from . import pending_changes
        if arg.lower() == "all":
            res = pending_changes.reject_all(sid)
            return CommandResult(output=(
                f"rejected {len(res.get('rejected') or [])} change(s)"))
        res = pending_changes.reject(sid, arg)
    except Exception as exc:
        return CommandResult(output=f"reject failed: {exc}")
    return _change_verdict(arg, res)


def _change_verdict(change_id: str, res: dict) -> CommandResult:
    """The store's own word on an id it did or did not act on.

    An id that was not found reads as "not found", never as success:
    a staging queue that reports work it did not do is worse than one
    that refuses.
    """
    status = str((res or {}).get("status", "") or "unknown")
    reason = str((res or {}).get("reason", "") or "")
    return CommandResult(output=(
        f"#{change_id}: {status}" + (f" — {reason}" if reason else "")))


_GIT_READ_ONLY: dict[str, str] = {
    "status": "git status --short",
    "diff": "git diff --stat",
    "log": "git log --oneline -15",
    "branch": "git branch -a --no-color",
}


def _git_role(ctx, arg: str) -> CommandResult:
    """``/git role`` shows, ``/git role maintainer|contributor`` sets, the
    git role of the repository this session works in.

    Input: the session's workspace and the typed word. Output: the role,
    the repository key it is stored under (``git_role.repo_key``: origin's
    normalised URL, or the top-level path of a repository without a
    remote) and where it came from. Writes ``agent.git_roles[key]`` in the
    user's settings file; ``agent.git_role`` and every other repository
    are left as they are. A terminal command and not a tool: the role
    decides what the agent may publish, so the agent cannot set it.
    """
    from . import git_role as GR
    word = arg.strip().lower()
    if word and word not in GR.ROLES:
        return CommandResult(output="usage: /git role [maintainer|contributor]")
    workspace = Path(getattr(ctx, "workspace", None) or Path.cwd())
    if GR.toplevel(workspace) is None:
        return CommandResult(output=(
            f"{workspace} is not inside a git repository; the installation "
            f"role ({GR.global_role()}) applies to every repository "
            "without an entry"))
    key = GR.repo_key(workspace)
    if key is None:
        return CommandResult(output=(
            "this repository has several remotes and none is called "
            "origin, so it has no key; add the entry by its remote URL "
            "under agent.git_roles in ~/.delfin_settings.json"))
    if word:
        try:
            GR.set_role(key, word)
        except Exception as exc:
            return CommandResult(output=f"could not save the role: {exc}")
        return CommandResult(output=(
            f"git role for {key}: {word} (agent.git_roles). Other "
            "repositories are unchanged."
            + (" A push onto the default branch still needs your request, "
               "one per request; a merge is pinned to a green head."
               if word == "maintainer" else "")))
    role, source = GR.role_for_keys([key], fallback=GR.global_role)
    origin = ("set for this repository" if source == "repository"
              else "the installation default, agent.git_role")
    return CommandResult(output=(
        f"git role for {key}: {role} ({origin}). "
        "/git role maintainer|contributor sets it for this repository."))


def _git(ctx, args: str) -> CommandResult:
    """Read-only git, through the same gate `!` uses.

    The four subcommands are a fixed table, not a pass-through: a /git
    that forwarded whatever followed it would be a second shell escape
    wearing a familiar name, and `!git ...` already exists for the rest.

    The gate is asked up front whether it would prompt. It parks its
    question for the MAIN thread, and a command handler runs ON the main
    thread — calling into a prompt from here would be the asker waiting
    for the answerer, i.e. itself. `!` does not have that problem because
    the loop runs it on a worker, so that is where this points.
    """
    sub = (args.strip().split() or [""])[0].lower()
    if sub == "role":
        return _git_role(ctx, args.strip()[len("role"):].strip())
    command = _GIT_READ_ONLY.get(sub)
    if command is None:
        return CommandResult(
            output="usage: /git status | diff | log | branch | role")
    run = getattr(getattr(ctx, "engine", None), "run_gated_bash", None)
    if not callable(run):
        return CommandResult(output=(
            "/git runs through the same gate the agent uses, and this "
            "backend has none"))
    perms = getattr(ctx.engine, "kit_permissions", None)
    try:
        would_ask = (perms is not None
                     and getattr(perms, "confirm_callback", None) is not None
                     and not perms.matches_bash_auto_allow(command))
    except Exception:
        would_ask = False
    if would_ask:
        return CommandResult(output=(
            f"the gate wants to approve this one — run `!{command}`, which "
            "the loop runs where the approval prompt can be answered"))
    try:
        out = run(command)
    except Exception as exc:
        return CommandResult(output=f"git {sub} failed: {exc}")
    from .repl import TerminalAgent
    body = "\n".join(f"  {line}" for line in TerminalAgent._shell_lines(out))
    return CommandResult(output=body or f"(no output from git {sub})")


def _agents(ctx, _args: str) -> CommandResult:
    """The subagent presets, from the registry that defines them."""
    try:
        from . import subagents
        presets = subagents.list_subagents()
    except Exception as exc:
        return CommandResult(output=f"subagent presets unavailable ({exc})")
    if not presets:
        return CommandResult(output="no subagent presets registered")
    lines = [
        f"  {str(p.get('subagent_type') or p.get('name') or '?'):<18} "
        f"{str(p.get('description') or '')[:60]}"
        for p in presets
    ]
    # This session's runs: the store is account-wide, and a terminal
    # listing every session's delegates offered ids this conversation never
    # started. A session without an id yet owns none.
    try:
        finished = subagents.list_finished(last_n=5,
                                           session=_live_session(ctx))
    except Exception:
        finished = []
    if finished:
        lines.append("  recently finished (resume via resume_id):")
        for rec in finished:
            lines.append(
                f"    {str(rec.get('sa_id', '?')):<10} "
                f"{str(rec.get('subagent_type', '?')):<16} "
                f"{str(rec.get('description') or '')[:40]}")
    return CommandResult(output="\n".join(lines))


def _skills(ctx, args: str) -> CommandResult:
    """Discovered skills, and one skill's body on request.

    ``/skills proposals`` (and ``/skills proposals <name>``) is the human
    side of the proposal store: what is waiting, and the full preview —
    text, evidence, safety findings — the accept/reject decision needs.
    """
    try:
        from . import skills
    except Exception as exc:
        return CommandResult(output=f"skills unavailable ({exc})")
    name = args.strip()
    if name == "proposals" or name.startswith("proposals "):
        target = name[len("proposals"):].strip()
        try:
            from . import skill_proposals
        except Exception as exc:
            return CommandResult(output=f"proposals unavailable ({exc})")
        if target:
            return _show_proposal(skill_proposals, target)
        return _list_proposals(skill_proposals)
    if name:
        try:
            skill = skills.get_skill(name, ctx.workspace)
        except Exception as exc:
            return CommandResult(output=f"could not read {name}: {exc}")
        if skill is None:
            return CommandResult(output=(
                f"no skill named {name!r} — /skills lists them"))
        return CommandResult(output=(
            f"{skill.name} — {skill.description}\n"
            f"source {skill.source}\n\n{skill.body}"))
    try:
        found = skills.discover_skills(ctx.workspace)
    except Exception as exc:
        return CommandResult(output=f"could not list skills ({exc})")
    if not found:
        return CommandResult(output=(
            "no skills discovered — drop a SKILL.md under "
            "~/.delfin/skills/<name>/ or <workspace>/.delfin/skills/"))
    lines = [f"  /{s.name:<22} {(s.description or '')[:60]}" for s in found]
    lines.append("  /skills <name> shows the body")
    return CommandResult(output="\n".join(lines))


def _list_proposals(skill_proposals) -> CommandResult:
    try:
        pending = skill_proposals.list_proposals()
    except Exception as exc:
        return CommandResult(output=f"could not list proposals ({exc})")
    if not pending:
        return CommandResult(output=(
            "no skill proposals waiting — a proposal is created at the "
            "end of a qualifying session and accepted by a person"))
    lines = []
    for p in pending:
        marker = {"blocked": "[blocked]", "accepted": "[accepted]",
                  "rejected": "[rejected]"}.get(p.status, "[pending]")
        lines.append(f"  {p.name:<22} {marker} "
                     f"({len(p.evidence)} evidence)")
    lines.append("  /skills proposals <name> shows text, evidence and "
                 "safety findings")
    return CommandResult(output="\n".join(lines))


def _show_proposal(skill_proposals, target: str) -> CommandResult:
    try:
        p = skill_proposals.get_proposal(target)
    except Exception as exc:
        return CommandResult(output=f"could not read proposal ({exc})")
    if p is None:
        return CommandResult(output=(
            f"no proposal named {target!r} — /skills proposals lists them"))
    parts = [f"proposal {p.name} — status: {p.status}",
             f"source: {p.source}   created: {p.created}"]
    if p.base_version:
        parts.append(f"base version: {p.base_version}")
    parts.append("")
    parts.append(p.text)
    parts.append("")
    parts.append(f"evidence ({len(p.evidence)}):")
    for ev in p.evidence:
        line = f"  [{ev.kind}] {ev.ref}"
        if ev.detail:
            line += f" — {ev.detail}"
        parts.append(line)
    if p.findings:
        parts.append("safety findings:")
        parts.extend(f"  ! {f}" for f in p.findings)
    else:
        parts.append("safety findings: none")
    return CommandResult(output="\n".join(parts))


def _roles(_ctx, _args: str) -> CommandResult:
    """The resolved role specs: where each was read, what it guarantees,
    and what could not be read. A role listed with errors is locked and
    its calls are refused (``role_specs.resolved_spec_or_refusal``)."""
    try:
        from . import role_specs
        specs = role_specs.list_specs()
    except Exception as exc:
        return CommandResult(output=f"role specs unavailable ({exc})")
    if not specs:
        return CommandResult(output="no role specs")
    lines: list[str] = []
    # Which of these can be chosen. A spec with a body is a mode a session can
    # run (`PromptLoader.load_mode`); one without is guarantees only, and a
    # list that showed the two alike told a person to type a name that would
    # be refused. Read once, not per row: the rows come from one scan.
    try:
        from . import role_specs as _rs
        modes = {row.id: row for row in _rs.mode_rows() if row.selectable}
    except Exception:                                     # noqa: BLE001
        modes = {}
    for s in specs:
        tools = getattr(s, "tools", None)
        row = modes.get(s.id)
        lines.append(
            f"  {s.id:<20} {'mode' if row else 'not a mode':<10}"
            f"  scope_lock={'yes' if s.scope_lock else 'no'}"
            f"  tools={'all' if tools is None else ','.join(tools) or '-'}"
            f"  groups={','.join(s.tool_groups) or '-'}"
            f"  memory={s.memory_domain or '-'}  hooks={len(s.hooks)}"
            + (f"  from={row.source}" if row and row.source else ""))
        for src in s.sources:
            lines.append(f"        source {src}")
        for err in tuple(s.errors) + tuple(s.hook_errors):
            lines.append(f"    ! {err}")
        for note in getattr(s, "warnings", ()):
            lines.append(f"    - {note}")
    return CommandResult(output="\n".join(lines))


def _hooks(ctx, _args: str) -> CommandResult:
    """Which hooks are registered, and what the load could not do.

    List only: adding, removing and dry-running a hook edit settings the
    user owns, and this surface never does. The warnings are printed
    because a hook withheld for lack of trust looks exactly like a hook
    that had nothing to say — see /trust grant hooks.
    """
    try:
        from . import hooks_editor
        rows = hooks_editor.list_hooks(ctx.workspace)
        warnings = hooks_editor.hook_warnings(ctx.workspace)
    except Exception as exc:
        return CommandResult(output=f"hooks unavailable ({exc})")
    if not rows and not warnings:
        return CommandResult(output="no hooks registered")
    lines: list[str] = []
    event = ""
    for row in rows:
        if row.get("event") != event:
            event = str(row.get("event", "") or "")
            lines.append(f"  {event}:")
        lines.append(f"    [{row.get('index')}] matcher="
                     f"{str(row.get('matcher', '') or ''):<20} "
                     f"{str(row.get('command', ''))[:60]}")
        lines.append(f"        source {row.get('source') or 'unknown'}")
    for note in warnings:
        lines.append(f"  ! {note}")
    return CommandResult(output="\n".join(lines))


def _ports(ctx, args: str) -> CommandResult:
    """The ports background jobs hold open, and closing one.

    `/ports` lists each running job that listens, with its ports and the
    address to open; `/ports close <port|job_id>` ends the job that holds
    it, and with it the port. The ports are what the job's processes
    really listen on (bash_jobs.open_ports, read from /proc), whatever the
    server is. Asked for 2026-10-20: a server left running after a session
    held its port with nothing on screen saying so, and closing it took a
    process hunt.
    """
    try:
        from . import bash_jobs
        rows = bash_jobs.open_ports()
    except Exception as exc:
        return CommandResult(output=f"ports unavailable ({exc})")
    parts = args.strip().split()
    if parts[:1] == ["close"]:
        if len(parts) < 2:
            return CommandResult(output="usage: /ports close <port|job_id>")
        want = parts[1].lstrip(":")
        hit = next((r for r in rows if want.isdigit()
                    and int(want) in r["ports"]), None) or next(
            (r for r in rows if r["job_id"].startswith(want)), None)
        if hit is None:
            return CommandResult(output=(
                f"no background job holds {parts[1]} -- /ports lists the "
                "open ones"))
        try:
            ok, note = bash_jobs.get_registry().kill(hit["job_id"])
        except Exception as exc:
            return CommandResult(output=f"close failed: {exc}")
        ports = " ".join(f":{p}" for p in hit["ports"])
        return CommandResult(output=(
            f"closed {ports} (job {hit['job_id']}: {note})" if ok
            else f"not closed -- {note}"))
    if not rows:
        return CommandResult(output="no background job holds a port open")
    lines = ["open ports of background jobs:"]
    for r in rows:
        ports = " ".join(f":{p}" for p in r["ports"])
        lines.append(f"  {ports:<14} http://127.0.0.1:{r['ports'][0]}/   "
                     f"job {r['job_id']}  {r['command'][:60]}")
    lines.append("  /ports close <port|job_id>   ends the job, and its port")
    return CommandResult(output="\n".join(lines))


def _bash(ctx, args: str) -> CommandResult:
    """Background shell jobs: list them, look inside one, or kill one.

    Looking inside was the agent's privilege alone -- ``bash_output`` is
    a tool, and the person who started the run had no way to ask. A run
    that lasts half an hour is exactly the one somebody wants to watch,
    so ``/bash <job_id>`` shows what a job is, how long it has been
    going and what it has written.

    Kill is the only mutation, and it needs the id: a /bash that killed
    "the last one" would reach a job the user is not looking at.
    """
    try:
        from . import bash_jobs
        registry = bash_jobs.get_registry()
    except Exception as exc:
        return CommandResult(output=f"job registry unavailable ({exc})")
    parts = args.strip().split()
    action = parts[0].lower() if parts else "ls"
    if action == "kill":
        if len(parts) < 2:
            return CommandResult(output="usage: /bash kill <job_id>")
        try:
            ok, note = registry.kill(parts[1])
        except Exception as exc:
            return CommandResult(output=f"kill failed: {exc}")
        return CommandResult(output=f"{parts[1]}: {note}" if ok
                             else f"not killed — {note}")
    if action not in ("ls", "jobs"):
        # Anything else is a job id: /bash <job_id> looks inside it.
        return _bash_detail(registry, parts[0],
                            int(parts[1]) if len(parts) > 1
                            and parts[1].isdigit() else _BASH_PEEK_LINES)
    try:
        jobs = sorted(registry.list_jobs(), key=lambda j: j.started_at,
                      reverse=True)
    except Exception as exc:
        return CommandResult(output=f"could not list jobs ({exc})")
    if not jobs:
        return CommandResult(output="no background bash jobs")
    lines = []
    for job in jobs[:20]:
        try:
            st = job.status_dict()
        except Exception:
            continue
        flag = "run " if st.get("running") else "done"
        lines.append(f"  {flag} {st.get('job_id')}  exit={st.get('exit_code')}  "
                     f"{float(st.get('elapsed_s', 0.0) or 0.0):>7.1f}s  "
                     f"{str(st.get('command', ''))[:50]}")
    lines.append("  /bash <job_id> [lines]   look inside one")
    lines.append("  /bash kill <job_id>")
    return CommandResult(output="\n".join(lines))


#: How much of a job's output ``/bash <id>`` shows unasked. A running
#: suite writes thousands of lines; pasting forty of them into the chat
#: buries the four facts above them. The last few say whether it is
#: moving, and the line under them says how to see more.
_BASH_PEEK_LINES = 5


def _bash_detail(registry, job_id: str, tail_lines: int) -> CommandResult:
    """One job: what it is, how long it has run, and what it wrote.

    Compact on purpose. The count is part of the answer — "5 of 900
    lines" tells you more about a run than the five lines do.
    """
    try:
        job = next((j for j in registry.list_jobs(include_finished=True)
                    if str(j.job_id) == job_id), None)
    except Exception as exc:
        return CommandResult(output=f"could not read the job ({exc})")
    if job is None:
        return CommandResult(
            output=f"no background job {job_id!r} — /bash lists them")
    try:
        st = job.status_dict()
    except Exception as exc:
        return CommandResult(output=f"could not read {job_id} ({exc})")

    secs = float(st.get("elapsed_s", 0.0) or 0.0)
    runtime = (f"{int(secs // 60)}m {secs % 60:4.1f}s" if secs >= 60
               else f"{secs:.1f}s")
    if st.get("running"):
        status = "running"
    elif st.get("killed_by_signal"):
        status = f"killed by {st.get('signal_name')}"
    else:
        status = f"finished (exit {st.get('exit_code')})"

    out = [f"  Status:   {status}",
           f"  Runtime:  {runtime}",
           f"  Command:  {str(st.get('command', ''))[:300]}"]
    if st.get("description"):
        out.append(f"  Task:     {st['description']}")
    if st.get("cwd"):
        out.append(f"  Cwd:      {st['cwd']}")
    if st.get("note"):
        out.append(f"  Note:     {st['note']}")

    try:
        from . import bash_jobs as _bj
        read = _bj.read_output(job, head_lines=0, tail_lines=tail_lines)
    except Exception:
        read = {}
    out.append("")
    wrote = False
    more = False
    for stream in ("stdout", "stderr"):
        text = str(read.get(stream) or "").rstrip()
        if not text:
            continue
        wrote = True
        total = read.get(f"{stream}_total_lines")
        shown = text.splitlines()[-tail_lines:]
        head = (f"  {stream} — last {len(shown)} of {total} lines:" if total
                else f"  {stream}:")
        out.append(head)
        out.extend("    " + ln for ln in shown)
        if total and total > len(shown):
            more = True
    if not wrote:
        out.append("  Output:   nothing written yet")
    elif more:
        out.append(f"  /bash {job_id} 200   for more of it")
    return CommandResult(output="\n".join(out))


def _jobs(ctx, args: str) -> CommandResult:
    """The cluster's jobs inside a session: same data and formatter as
    `delfin-agent jobs` (cli_jobs is the one surface over job_monitor).

    Read-only — it answers when asked, no polling. `/jobs watch
    on|off|status` manages the monitor daemon's setting, and only the
    flag: it neither launches nor signals anything. Cancelling stays on
    `/cancel <id>`, which confirms first.
    """
    try:
        from . import cli_jobs
    except Exception as exc:
        return CommandResult(output=f"jobs view unavailable ({exc})")
    parts = args.strip().split()
    sub = parts[0].lower() if parts else ""
    if sub == "watch":
        flag = parts[1].lower() if len(parts) > 1 else "status"
        if flag in ("on", "off"):
            return CommandResult(output=cli_jobs.watch_set(flag))
        if flag == "status":
            return CommandResult(output=cli_jobs.watch_report())
        return CommandResult(output=(
            "usage: /jobs watch on|off|status"))
    if sub not in ("", "ls"):
        return CommandResult(output=(
            "usage: /jobs [ls] | /jobs watch on|off|status"))
    try:
        rows = cli_jobs.collect_job_rows()
    except cli_jobs.SchedulerUnavailable as exc:
        return CommandResult(output=cli_jobs.scheduler_note(0, exc))
    return CommandResult(output=cli_jobs.render_jobs(rows))


def _attention(ctx, args: str) -> CommandResult:
    """The attention inbox, rendered by the module that owns it.

    Listing, and clearing what is no longer wanted. Answering a request
    belongs on the surface that parked it; throwing one away does not —
    the inbox outlives the session that filled it, and there was no way
    to empty it at all. Seven confirmations from sessions that had ended
    hours before were still being reported as open (2026-09-18).

    `clear` without a kind touches notices only, which is the module's
    own rule: the gesture for tidying run notices must not also throw
    away the confirmation an agent is blocked on. Name the kind to mean
    it.
    """
    try:
        from . import attention
        parts = args.strip().lower().split()
        if parts and parts[0] == "clear":
            kind = parts[1] if len(parts) > 1 else ""
            if kind and kind not in attention.ATTENTION_KINDS:
                return CommandResult(output=(
                    "usage: /attention clear [" + "|".join(
                        sorted(attention.ATTENTION_KINDS)) + "]"))
            out = attention.clear_all(kind or None,
                                      include_blocking=bool(kind))
            n = int((out or {}).get("cleared", 0) or 0)
            kept = int((out or {}).get("kept", 0) or 0)
            said = f"cleared {n} item(s)"
            if kept:
                said += (f"; kept {kept} the agent is waiting on — name "
                         "the kind to clear those too")
            return CommandResult(output=said)
        kind = parts[0] if parts else ""
        if kind and kind not in attention.ATTENTION_KINDS:
            return CommandResult(output=(
                "usage: /attention [" + "|".join(
                    sorted(attention.ATTENTION_KINDS)) + "] | "
                "/attention clear [kind]"))
        return CommandResult(output=attention.render_inbox(kind or None))
    except Exception as exc:
        return CommandResult(output=f"attention inbox unavailable ({exc})")


def _plans(ctx, args: str) -> CommandResult:
    """Saved plans, and one plan's body on request."""
    try:
        from . import memory_store
    except Exception as exc:
        return CommandResult(output=f"plan store unavailable ({exc})")
    name = args.strip()
    if name:
        try:
            rec = memory_store.get_plan(ctx.workspace, name)
        except Exception as exc:
            return CommandResult(output=f"could not read {name}: {exc}")
        if rec is None:
            return CommandResult(output=(
                f"no plan matching {name!r} — /plans lists them"))
        return CommandResult(output=(
            f"{rec.get('name')} — {rec.get('description', '')}\n"
            f"source {rec.get('path')}\n\n{rec.get('body', '')}"))
    try:
        plans = memory_store.list_plans(ctx.workspace)
    except Exception as exc:
        return CommandResult(output=f"could not list plans ({exc})")
    if not plans:
        return CommandResult(output=(
            "no saved plans — one is written when a plan-mode plan is "
            "approved"))
    import time
    lines = []
    for plan in plans[:25]:
        stamp = time.strftime("%Y-%m-%d %H:%M",
                              time.localtime(plan.get("created_at", 0) or 0))
        lines.append(f"  {stamp}  {str(plan.get('name', '?')):<28} "
                     f"{str(plan.get('description') or '')[:40]}")
    lines.append("  /plans <name> shows the body")
    return CommandResult(output="\n".join(lines))


def _commands(ctx, args: str) -> CommandResult:
    """User-defined slash commands, from the same discovery the router uses.

    Listing them from a second source would let /commands advertise a
    command the router does not have, or hide one it does.
    """
    try:
        from . import slash_commands
    except Exception as exc:
        return CommandResult(output=f"command store unavailable ({exc})")
    name = args.strip()
    if name:
        try:
            tpl = slash_commands.get_command(name, ctx.workspace)
        except Exception as exc:
            return CommandResult(output=f"could not read {name}: {exc}")
        if tpl is None:
            return CommandResult(output=(
                f"no command named {name!r} — /commands lists them"))
        return CommandResult(output=(
            f"/{tpl.name} — {tpl.description}\n"
            f"source {tpl.source}\n\n{tpl.body}"))
    try:
        found = slash_commands.discover_commands(ctx.workspace)
    except Exception as exc:
        return CommandResult(output=f"could not list commands ({exc})")
    if not found:
        return CommandResult(output=(
            "no custom commands — a markdown file in ~/.delfin/commands/ "
            "or <workspace>/.delfin/commands/ becomes one"))
    lines = []
    for tpl in found:
        hint = f" {tpl.argument_hint}" if tpl.argument_hint else ""
        lines.append(f"  /{tpl.name}{hint:<20} {(tpl.description or '')[:60]}")
    lines.append("  /commands <name> shows the body")
    return CommandResult(output="\n".join(lines))


def _trace(ctx, args: str) -> CommandResult:
    """The tool calls this session made, as tool_trace records them."""
    engine = getattr(ctx, "engine", None)
    session = getattr(engine, "trace_session", None)
    sid = ""
    try:
        sid = str(session() or "") if callable(session) else _live_session(ctx)
    except Exception:
        sid = _live_session(ctx)
    if not sid:
        return CommandResult(output="no session yet — nothing has been traced")
    try:
        from . import tool_trace
        entries = tool_trace.read(sid)
        if not entries:
            return CommandResult(output="no tool calls recorded this session")
        limit = int(args.strip()) if args.strip().isdigit() else 30
        return CommandResult(output=(
            tool_trace.format_summary(entries, limit=limit)
            + f"\nfull trace: {tool_trace.trace_path(sid)}"))
    except Exception as exc:
        return CommandResult(output=f"trace unavailable ({exc})")


# ---------------------------------------------------------------------------
# Writing the prompt somewhere other than the prompt
# ---------------------------------------------------------------------------

#: The variables a Unix program is expected to read, in the order the
#: convention assigns them: VISUAL names the full-screen editor, EDITOR the
#: line editor that also works on a dumb terminal. Reading only one of them
#: would ignore half the machines that have an editor configured.
_EDITOR_VARS = ("VISUAL", "EDITOR")

_NO_EDITOR = (
    "no editor configured — set $VISUAL or $EDITOR (for example "
    "`export EDITOR=nano`) and run /editor again. Nothing is opened by "
    "guess: a hard-coded fallback would drop whoever has neither set into "
    "an editor they may not know how to leave.")


def _editor_argv() -> tuple[list[str], str]:
    """The configured editor as a command line, and the variable it came from.

    The value is split the way a shell splits it, so `EDITOR="code -w"` and
    `EDITOR="emacs -nw"` work — but it is never handed TO a shell, so a
    scratch path is one argument no matter what is in it. A variable set to
    whitespace, or to something with an unbalanced quote, counts as unset:
    it cannot be started, and reporting "not configured" is the answer that
    tells the user what to do next.
    """
    import os

    for var in _EDITOR_VARS:
        value = str(os.environ.get(var, "") or "").strip()
        if not value:
            continue
        try:
            argv = shlex.split(value)
        except ValueError:
            argv = []
        if argv:
            return argv, var
    return [], ""


def _scratch_prompt_file(template: str) -> Path:
    """A private scratch file holding the draft, pre-filled with *template*.

    Mode 0600: the draft is what the user is about to say to a model, and
    the temp directory is world-readable and shared with every other
    account on the machine. `mkstemp` already creates it that way and the
    chmod says it a second time, so a later change to how the file is made
    cannot widen it silently.

    The `.md` suffix is not decoration: it is what makes an editor choose
    prose wrapping and markdown highlighting instead of treating a
    multi-paragraph prompt as an unknown blob.
    """
    import os
    import tempfile

    fd, name = tempfile.mkstemp(prefix="delfin-prompt-", suffix=".md")
    os.close(fd)
    path = Path(name)
    os.chmod(path, 0o600)
    path.write_text(template, encoding="utf-8")
    return path


def _editor(ctx, args: str) -> CommandResult:
    """Write the next prompt in $VISUAL or $EDITOR instead of at the prompt.

    WHERE THIS RUNS. At the idle prompt, and only there: the turn loop
    calls `_handle_line` on a finished input line before it starts a turn,
    and `dispatch` has that one call site. That moment is the only one in
    which a full-screen editor may take the terminal — the line reader has
    already returned it, and the renderer and the key decoder that own it
    during a turn have not been started. Nothing here guards against being
    called mid-turn because no such path exists; if one is ever added, this
    handler is one of the things it has to answer for.

    An optional argument pre-fills the file, so `/editor` typed after half
    a sentence keeps the half sentence.

    Cancelling is the default in every ambiguous case: a non-zero exit, an
    empty file, and a file that came back exactly as it went in all send
    nothing. Sending a stale draft the user backed out of would put words
    in their mouth, and the model cannot tell the difference.
    """
    argv, var = _editor_argv()
    if not argv:
        return CommandResult(output=_NO_EDITOR)
    template = (args + "\n") if args.strip() else ""
    try:
        path = _scratch_prompt_file(template)
    except OSError as exc:
        return CommandResult(output=f"could not create a scratch file: {exc}")
    try:
        return _editor_round_trip(argv, var, path, template, ctx.workspace)
    finally:
        # Removed here rather than on the way out of each branch: the file
        # holds an unsent prompt, and a branch added later would otherwise
        # leave one behind in the temp directory every time /editor failed
        # in a new way. `finally` also covers the editor raising.
        try:
            path.unlink()
        except OSError:
            pass


def _editor_round_trip(argv: list[str], var: str, path: Path,
                       template: str, workspace: Path) -> CommandResult:
    """Run the editor over *path* and decide what came back.

    Separated from the cleanup above so that every return in here is
    covered by it, and so the reasons to refuse read as one list.
    """
    import subprocess

    try:
        # stdin/stdout/stderr are inherited on purpose: a full-screen
        # editor needs the real terminal. Capturing them would leave the
        # user typing into a pipe with nothing on screen.
        code = subprocess.call([*argv, str(path)])
    except FileNotFoundError:
        return CommandResult(output=(
            f"${var} names {argv[0]!r}, which is not on PATH — nothing was "
            "opened and nothing was sent"))
    except OSError as exc:
        return CommandResult(output=f"could not start {argv[0]!r}: {exc}")
    except Exception as exc:                        # noqa: BLE001
        # Every handler in this table answers with a line. An exception
        # escaping here would end the line the user was typing, and the
        # ways an editor can fail are not enumerable from in here.
        # KeyboardInterrupt is BaseException and still travels: Ctrl+C
        # during an editor belongs to the loop that installed the handler.
        return CommandResult(output=f"{argv[0]} failed: {exc}")
    if code != 0:
        return CommandResult(output=(
            f"{argv[0]} exited {code} — nothing was sent"))
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        return CommandResult(output=(
            "the draft did not come back as UTF-8 text — nothing was sent"))
    except OSError as exc:
        return CommandResult(output=(
            f"could not read the draft back: {exc} — nothing was sent"))
    if not text.strip():
        return CommandResult(output="the draft is empty — nothing was sent")
    if text.strip() == template.strip():
        # An untouched template is a cancel, the same as an empty file:
        # someone who quits without editing did not decide to send the
        # line they started with.
        return CommandResult(output="the draft is unchanged — nothing was sent")
    # The same treatment a typed line gets, now that giving it costs
    # nothing: `expand_at_references` used to re-join on single spaces,
    # which would have flattened the paragraphs this command exists to
    # make possible. It preserves whitespace, so `@path` works in a draft
    # exactly as it does at the prompt — one entry point behaving
    # differently from another is the surprise this avoids.
    body = expand_at_references(text.strip(), workspace)
    return CommandResult(prompt=body, output=(
        f"sending {len(body.splitlines())} line(s) from {argv[0]}"))


_BUG_NOTHING = "nothing was written"


def _bug(ctx, args: str) -> CommandResult:
    """File a bug report with this conversation, as the dashboard button does.

    Input: an optional one-line description; without one it is asked
    for. Output: the report directory ``bug_report.write_bug_report``
    produces in the archive ``resolve_archive_dir`` names
    ($DELFIN_BUG_ARCHIVE > agent.bug_archive_dir > ~/.delfin/agent_bugs),
    surface ``terminal``, then a copy to the transfer target when one is
    configured and ``agent.bug_upload`` allows it (``bug_filing.upload``).

    Questions, each defaulting to no: the description, then y/N after a
    preview of what goes in (counts and size, not content, and where a
    remote copy would go). An empty description, any answer but y/yes,
    Ctrl+C or end of input writes nothing. Under ``agent.bug_upload: ask``
    a third y/N names the remote archive; a no keeps the written report
    local. A context without ``ask`` cannot confirm and refuses.
    """
    from . import bug_filing
    from .bug_report import resolve_archive_dir
    if ctx.ask is None:
        return CommandResult(output=(
            "this surface cannot ask for confirmation; file from a shell "
            "with: delfin-agent bug report --session latest"))
    try:
        description = args.strip() or str(ctx.ask(
            "Describe the problem in one line: ") or "").strip()
    except (EOFError, KeyboardInterrupt):
        return CommandResult(output=_BUG_NOTHING)
    if not description:
        return CommandResult(output=f"no description given; {_BUG_NOTHING}")
    collected = bug_filing.collect_live(ctx.engine, ctx.workspace)
    archive = resolve_archive_dir()
    say = ctx.say or (lambda _s: None)
    say(bug_filing.preview(collected, archive))
    try:
        answer = str(ctx.ask("File this report? [y/N] ") or "")
    except (EOFError, KeyboardInterrupt):
        return CommandResult(output=_BUG_NOTHING)
    if answer.strip().lower() not in ("y", "yes"):
        return CommandResult(output=_BUG_NOTHING)
    try:
        report_dir = bug_filing.file_report(
            collected, description=description, surface="terminal")
    except Exception as exc:
        return CommandResult(output=f"bug report failed: {exc}")
    lines = [f"bug report written: {report_dir}"]
    if (report_dir / "REDACTIONS.txt").is_file():
        lines.append("credential-shaped values were redacted (REDACTIONS.txt)")
    if (report_dir / "REDACTION_FAILED.txt").is_file():
        lines.append("redaction failed for some files; they were replaced "
                     "by placeholders (REDACTION_FAILED.txt)")
    remote = bug_filing.upload(report_dir, ask=ctx.ask)
    if remote:
        lines.append(remote)
    return CommandResult(output="\n".join(lines))


def _loop(ctx, args: str) -> CommandResult:
    from . import loop_commands
    text, prompt = loop_commands.loop_command(
        args, getattr(ctx, "auto", None), ctx.engine, ctx.workspace,
        ask=ctx.ask, say=ctx.say)
    return CommandResult(output=text, prompt=prompt)


def _profile(ctx, args: str) -> CommandResult:
    from . import workspace_profiles
    words = str(args or "").strip().split()
    usage = "usage: /profile [workspace] frei|standard"
    word = words[-1] if words else ""
    target = words[0] if len(words) == 2 else str(ctx.workspace)
    if len(words) not in (1, 2) or word.lower() not in (
            "frei", "free", "standard", "default"):
        return CommandResult(output=usage)
    try:
        result = workspace_profiles.set_from_word(target, word)
    except PermissionError as exc:
        return CommandResult(output=f"profile refused: {exc}")
    except ValueError as exc:
        return CommandResult(output=f"profile: {exc}")
    return CommandResult(output=f"profile {result['workspace']}: "
                                f"{result['profile']} (confirmed)")


def _schedule(ctx, args: str) -> CommandResult:
    from . import schedule_commands
    return CommandResult(output=schedule_commands.handle(
        args, workspace=ctx.workspace, created_by="session", ask=ctx.ask))


def _auto(ctx, args: str) -> CommandResult:
    from . import loop_commands
    return CommandResult(output=loop_commands.auto_command(
        args, getattr(ctx, "auto", None), ctx.engine))


def _layered(name: str) -> Callable[[Any, str], CommandResult]:
    """A knowledge command (``knowledge_commands.handle``): the layered
    memory view, the share dialog, the person's lessons, the swarm
    harvest and the curation tools. The dialog's code is read through
    ``ctx.ask`` -- the person's next line -- and shown through ``ctx.say``;
    nothing goes to the model."""
    def handler(ctx, args: str) -> CommandResult:
        from . import knowledge_commands
        perms = getattr(getattr(ctx, "engine", None), "kit_permissions",
                        None)
        return CommandResult(output=knowledge_commands.handle(
            name, args, workspace=ctx.workspace, ask=ctx.ask, say=ctx.say,
            perms=perms))
    return handler


def _clear(ctx, _args: str) -> CommandResult:
    return CommandResult(output="starting a fresh conversation", clear=True)


def _exit(ctx, _args: str) -> CommandResult:
    return CommandResult(quit=True)


#: Every key the decoder can produce while a turn is running, with what it
#: does. Keyed by the constant rather than by the literal so a renamed
#: event breaks the import instead of quietly dropping a row, and a test
#: asserts the table covers every event `repl_keys` exports — a key layer
#: nobody can discover is a key layer nobody uses.
def _key_rows() -> list[tuple[str, str, str]]:
    from . import repl_keys as rk
    return [
        (rk.INTERRUPT, "esc", "End this turn. A running tool call "
                              "finishes first."),
        (rk.SUBMIT, "enter", "Queue what you typed; it goes out when the "
                             "turn ends."),
        (rk.STEER, "ctrl+g", "Send what you typed INTO the running turn; "
                             "the model reads it on its next round."),
        (rk.CYCLE_MODE, "shift+tab", "Next approval posture (never onto "
                                     "bypass)."),
        (rk.EXPAND, "ctrl+o", "Show the last tool result in full."),
        (rk.TASKS, "ctrl+t", "Show or hide the open task list."),
        (rk.REDRAW, "ctrl+l", "Redraw the screen."),
        (rk.EDIT, "backspace / ctrl+u", "Edit or clear the line you are "
                                        "typing."),
        # The ones below only act at the framed idle prompt (read_boxed);
        # during a turn the pump swallows them, like any key it does not
        # recognise.
        (rk.HISTORY_PREV, "up", "At the prompt: on an empty line with "
                                "jobs listed below it, mark the next job "
                                "(Enter opens it); otherwise the previous "
                                "history line."),
        (rk.HISTORY_NEXT, "down", "At the prompt: mark the job above, or "
                                  "leave the jobs; otherwise the next "
                                  "history line, back to what you were "
                                  "typing."),
        (rk.COMPLETE, "tab", "At the prompt, on an empty line: take the "
                             "next suggestion (again for the one after); "
                             "otherwise complete a /command or an @path."),
        (rk.SEARCH, "ctrl+r", "At the prompt: search the history "
                              "backwards; again for the next older match."),
        (rk.EOF, "ctrl+d", "At the prompt, on an empty line: leave."),
    ]


def _keys(_ctx, _args: str) -> CommandResult:
    """The keys that work WHILE the agent is running.

    They are only reachable during a turn, which is exactly when nobody
    is reading documentation — so they need a place to be looked up
    afterwards.
    """
    width = max(len(k) for _e, k, _d in _key_rows())
    lines = [f"  {key:<{width}}  {desc}" for _e, key, desc in _key_rows()]
    return CommandResult(output="While a turn is running:\n" + "\n".join(lines))


def _help(ctx, args: str) -> CommandResult:
    from . import help_gen
    return CommandResult(output=help_gen.generate_help(
        palette_rows(), search=args.strip()))


def _mode(engine) -> str:
    from .repl import permission_mode
    return permission_mode(engine)


def _isolation(engine) -> str:
    """The banner's isolation line, read now (isolation_posture)."""
    try:
        from .isolation_posture import isolation_status
        return isolation_status(getattr(engine, "kit_permissions", None)).line()
    except Exception:
        return "unknown"


#: True in the agent service's worker (worker.main): there ``/keep`` is the
#: service's Keep session switch, which the supervisor applies before the
#: line arrives here as ``/keep on`` or ``/keep off`` (the state now).
UNDER_SERVICE = False


def _keep(_ctx, args: str) -> CommandResult:
    """What Keep session means for this session, in its own words."""
    if not UNDER_SERVICE:
        return CommandResult(output=(
            "Keep session belongs to the agent service: this terminal "
            "session ends when you leave it (it is saved; resume it with "
            "--resume). Sessions in `delfin-agent tui` and the dashboard's "
            "agent tab can be kept running."))
    if args.strip().lower() == "off":
        return CommandResult(output=(
            "Keep session: off. This session ends -- saved, resumable -- "
            "when the last window that has it open closes. /keep on keeps "
            "it running."))
    return CommandResult(output=(
        "Keep session: on. This session keeps running in the agent service "
        "after its windows close; any window can open it again. /keep off "
        "ends it with its windows."))


BUILTINS: dict[str, ReplCommand] = {
    c.name: c for c in [
        ReplCommand("/help", "session", "List these commands", _help, True),
        ReplCommand("/keys", "session", "Keys that work while a turn runs",
                    _keys),
        ReplCommand("/editor", "session", "Write the next prompt in "
                    "$VISUAL or $EDITOR", _editor, True),
        ReplCommand("/sync", "session", "SimpleX for this session on|off|status|name NAME", _sync, True),
        ReplCommand("/pair", "session", "Connect your phone (SimpleX): /pair, then /pair CODE",
                    _pair, True),
        ReplCommand("/status", "session", "Model, mode, tokens, cost", _status),
        ReplCommand("/keep", "session", "Keep session on|off: run on after "
                    "the windows close, or end with them", _keep, True),
        ReplCommand("/cost", "session", "What this session has cost", _cost),
        ReplCommand("/usage", "session", "Token and cost detail, with the rate",
                    _usage),
        ReplCommand("/context", "session", "How much window is left", _context),
        ReplCommand("/compact", "session", "Summarise history to free space",
                    _compact, True),
        ReplCommand("/export", "session", "Write this conversation as Markdown",
                    _export),
        ReplCommand("/undo", "session", "Drop the last turn from the context",
                    _undo),
        ReplCommand("/trace", "session", "Tool calls made this session",
                    _trace, True),
        ReplCommand("/bug", "session", "File a bug report with this "
                    "conversation", _bug, True),
        ReplCommand("/clear", "session", "Start a fresh conversation", _clear),
        ReplCommand("/exit", "session", "Leave", _exit),
        ReplCommand("/quit", "session", "Leave", _exit),
        ReplCommand("/model", "setup", "Show or switch the model", _model, True),
        ReplCommand("/mode", "setup", "Show or switch the agent mode",
                    _mode_cmd, True),
        ReplCommand("/permissions", "setup", "Approval posture, permission "
                    "rules, and what was granted (forget|unread takes one "
                    "back)", _permissions, True),
        ReplCommand("/effort", "setup", "Show or set reasoning effort",
                    _effort, True),
        ReplCommand("/doctor", "setup", "Check the setup", _doctor),
        ReplCommand("/fix", "setup",
                    "What the doctor proposes; /fix <id> run applies one",
                    _fix),
        ReplCommand("/init", "setup", "Scaffold AGENTS.md and .delfin/", _init),
        ReplCommand("/mcp", "setup", "Configured MCP servers", _mcp),
        ReplCommand("/trust", "setup", "What this folder offers and withholds",
                    _trust, True),
        ReplCommand("/tools", "setup",
                    "Tools the model is offered; /tools groups, "
                    "/tools enable chemistry|office",
                    _tools, True),
        ReplCommand("/hooks", "setup", "Hooks registered for this workspace",
                    _hooks),
        ReplCommand("/agents", "setup", "Subagent presets", _agents),
        ReplCommand("/roles", "setup",
                    "Role specs: source, guarantees, errors", _roles),
        ReplCommand("/skills", "setup", "Discovered skills", _skills, True),
        ReplCommand("/commands", "setup", "User-defined slash commands",
                    _commands, True),
        ReplCommand("/session", "history", "List or search past sessions",
                    _session, True),
        ReplCommand("/rewind", "history", "What the agent changed here",
                    _rewind),
        ReplCommand("/branches", "git", "Branches of this checkout: "
                    "[view] lists (mine, all, hidden, merged, remote); "
                    "test <n|name>, pull, cleanup [ok <n>] act", _branches,
                    True),
        ReplCommand("/tasks", "history", "This session's open work", _tasks),
        ReplCommand("/memories", "history", "Stored memories", _memories, True),
        ReplCommand("/forget", "history", "Delete one memory by name",
                    _forget, True),
        ReplCommand("/skillify", "history", "Turn memory/lesson entries "
                    "into a skill proposal for review", _skillify, True),
        ReplCommand("/note", "history", "Leave the agent a note on a "
                    "memory entry (it arrives as a task)", _note, True),
        ReplCommand("/plans", "history", "Saved plans", _plans, True),
        ReplCommand("/memory", "history", "Every memory layer: private, "
                    "swarm, project, global", _layered("memory"), True),
        ReplCommand("/lessons", "history", "Your lessons: show, edit, delete",
                    _layered("lessons"), True),
        ReplCommand("/share", "history", "Share a lesson after a "
                    "confirmation only you can answer", _layered("share"),
                    True),
        ReplCommand("/unshare", "history", "Withdraw your share: from the "
                    "review queue, or a merged entry as a removal branch",
                    _layered("unshare"), True),
        ReplCommand("/swarm", "history", "Findings of a swarm run: harvest, "
                    "propose", _layered("swarm"), True),
        ReplCommand("/knowledge", "history", "Global knowledge: list, lint, "
                    "stats; curation for the admin", _layered("knowledge"),
                    True),
        ReplCommand("/undo-file", "changes", "Restore files from the undo "
                    "journal", _undo_file, True),
        ReplCommand("/pending", "changes", "Diffs waiting for approval",
                    _pending),
        ReplCommand("/approve", "changes", "Apply a staged diff",
                    _approve, True),
        ReplCommand("/reject", "changes", "Discard a staged diff",
                    _reject, True),
        ReplCommand("/git", "workspace", "status | diff | log | branch | role",
                    _git, True),
        ReplCommand("/ports", "workspace",
                    "Open ports of background jobs; /ports close <port|id>",
                    _ports, True),
        ReplCommand("/bash", "workspace", "Background jobs: list or kill one",
                    _bash, True),
        ReplCommand("/jobs", "workspace",
                    "Watched cluster jobs: id, state, elapsed, workspace; "
                    "/jobs watch on|off|status for the monitor daemon",
                    _jobs, True),
        ReplCommand("/attention", "workspace",
                    "The attention inbox; `clear [kind]` empties it",
                    _attention, True),
        ReplCommand("/loop", "workspace",
                    "Loops: list | show | confirm | run | stop | new | log",
                    _loop, True),
        ReplCommand("/schedule", "workspace",
                    "Your schedules: list | add <when> <task> | ok | pause | "
                    "run | delete | log",
                    _schedule, True),
        ReplCommand("/profile", "workspace",
                    "Freedom profile of a workspace: [path] frei|standard "
                    "(free = scheduled runs in bypass inside the cage)",
                    _profile, True),
        ReplCommand("/auto", "workspace",
                    "Auto mode: on | off | needs — work on without input",
                    _auto, True),
    ]
}


def palette_rows() -> list[tuple[str, str, str, bool]]:
    """The rows help_gen renders. Derived, so help cannot drift."""
    seen: set[str] = set()
    rows = []
    for cmd in BUILTINS.values():
        if cmd.summary in seen and cmd.name in ("/quit",):
            continue
        seen.add(cmd.summary)
        rows.append((cmd.category, cmd.name, cmd.summary, cmd.takes_args))
    return rows


# ---------------------------------------------------------------------------
# The route
# ---------------------------------------------------------------------------

@dataclass
class ReplContext:
    engine: Any = None
    workspace: Path = field(default_factory=Path.cwd)
    session_id: str = ""
    # A handler that must ask before acting (/bug) reads a line through
    # `ask` and prints through `say`; None on a surface that cannot ask,
    # where such a handler refuses instead of acting unconfirmed.
    ask: Callable[[str], str] | None = None
    say: Callable[[str], None] | None = None
    # The session's auto_mode.AutoController; None on a surface without
    # one, where /loop and /auto say so.
    auto: Any = None


def dispatch(text: str, ctx: ReplContext) -> CommandResult:
    """Builtin, then user command, then skill, then subagent, then the model.

    The dashboard's order, kept because a `/deploy` that means one thing
    in the browser and another in a terminal is worse than not having it.
    """
    raw = (text or "").strip()
    if not looks_like_command(raw):
        return CommandResult(handled=False)

    head, _, args = raw.partition(" ")
    name = head.lower()
    args = args.strip()

    cmd = BUILTINS.get(name)
    if cmd is not None:
        try:
            return cmd.handler(ctx, args)
        except Exception as exc:
            return CommandResult(output=f"{name} failed: {exc}")

    bare = name.lstrip("/")
    try:
        from . import slash_commands
        tpl = slash_commands.get_command(bare, ctx.workspace)
        if tpl is not None:
            return CommandResult(
                prompt=slash_commands.expand_template(tpl.body, args))
    except Exception:
        pass

    try:
        from . import skills
        skill = skills.get_skill(bare, ctx.workspace)
        if skill is not None:
            return CommandResult(
                prompt=skills.render_skill_invocation(skill, args))
    except Exception:
        pass

    try:
        from . import slash_commands
        expanded = slash_commands.builtin_subagent_command(bare, args)
        if expanded:
            return CommandResult(prompt=expanded)
    except Exception:
        pass

    # Unknown: the literal text goes to the model, which is what the
    # dashboard does. Refusing here would make a typo unanswerable.
    return CommandResult(handled=False)


#: difflib ratio a token must reach to count as a typo of a builtin.
#: Measured over the 42 builtins: 0.75 maps hlep, hepl, stat, stauts,
#: modle, comapct, exti, clera, toosl, sesion to their command, and none
#: of tmp, etc, usr, opt, data, home, scratch, work, mnt, srv, var, root,
#: proc, sys, dev, bin, lib, pfs, media to anything. 0.8 loses hlep/exti.
_NEAR_CUTOFF = 0.75


def nearest_builtin(text: str) -> str:
    """The builtin a command-shaped line was probably meant to be, or "".

    Input: a line ``dispatch`` did not handle. Output: ``/name`` of the
    closest builtin when the first token is command-shaped (see
    ``looks_like_command``), not itself a builtin, and within
    ``_NEAR_CUTOFF``; otherwise "". The caller decides what to do; the
    dashboard keeps sending unknown lines to the model.
    """
    raw = (text or "").strip()
    if not looks_like_command(raw):
        return ""
    head = raw.split()[0].lower()
    if head in BUILTINS:
        return ""
    import difflib
    names = [n.lstrip("/") for n in BUILTINS]
    hit = difflib.get_close_matches(head.lstrip("/"), names, n=1,
                                    cutoff=_NEAR_CUTOFF)
    return f"/{hit[0]}" if hit else ""
