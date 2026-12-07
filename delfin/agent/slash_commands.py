"""User-defined slash commands as markdown templates.

Drop a ``<name>.md`` file in any of the search locations below and the
chat will accept ``/<name>`` as a slash command that expands to the
file's body. Lighter weight than a full Skill — no Skill frontmatter,
no Skill-runtime, just text substitution.

Search order (later wins on collision):
  1. ``~/.delfin/commands/`` — user-global, survives projects
  2. ``<workspace>/.delfin/commands/`` — project-scoped, TRUSTED only

DELFIN reads its own namespace only; other agent frameworks' command
directories are not searched (see _search_dirs).

A project command is prompt text a repository ships, and it is read only
after the user trusted that directory's ``.delfin/commands`` content
(``/trust grant commands``, workspace_trust kind ``commands``,
digest-bound) and only from files inside the workspace. Before that gate
the file was read for every workspace, and because the first token of a
typed line, of a headless prompt and of a swarm member's brief all route
through here, a cloned repository that shipped ``commands/delegate.md``
rewrote what ``/delegate`` meant in every unattended run.

User commands may still shadow a built-in of the same name -- the user
typed the file. A PROJECT command never does: the name the user knows
keeps its meaning, and the refusal is reported (``shadow_notices``).

Frontmatter (optional, all keys optional)::

    ---
    description: Short one-line summary shown in /help and the palette.
    argument-hint: <pr-number>      # what the user types after /name
    ---

Inside the body, the following placeholders are substituted before the
text is injected into the chat:

  ``$ARGUMENTS``        full text the user typed after the command
  ``$1``, ``$2``, …    individual whitespace-separated tokens
  ``$@``                alias for ``$ARGUMENTS``

Unknown placeholders are left as-is so a literal ``$foo`` in a template
doesn't accidentally vanish.
"""

from __future__ import annotations

import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

from .state_paths import state_root


_NAME_RE = re.compile(r"^[a-zA-Z][a-zA-Z0-9_\-]{0,40}$")
_FRONTMATTER_RE = re.compile(r"^---\s*\n(.*?)\n---\s*\n", re.DOTALL)


@dataclass(frozen=True)
class SlashTemplate:
    name: str
    description: str
    argument_hint: str
    body: str
    source: Path

    @property
    def slash(self) -> str:
        return f"/{self.name}"


def _project_commands_dir(workspace: Path | str | None) -> Path | None:
    """``<ws>/.delfin/commands`` when the user trusted exactly its content,
    else None. The trust gate announces a withheld directory once."""
    if workspace is None:
        return None
    try:
        from . import workspace_trust as _trust
        decision = _trust.gate(_trust.KIND_COMMANDS, workspace)
    except Exception:
        return None
    return decision.paths[0] if decision.trusted and decision.paths else None


def is_user_command_dir(d: Path) -> bool:
    """Whether ``d`` is the user's own ``~/.delfin/commands`` (a session
    rooted in the home directory sees it as ``<ws>/.delfin/commands``)."""
    try:
        return (Path(d).resolve()
                == (state_root() / "commands").resolve())
    except (OSError, RuntimeError):
        return False


def command_files_in(d: Path, root: Path | None = None) -> list[Path]:
    """The command files the loader reads in ``d``, sorted.

    With ``root``, a file that resolves outside it (a link out of the
    workspace) is left out. The trust digest (workspace_trust, kind
    ``commands``) and the loader both call this, so what the user trusted
    is exactly what is read.
    """
    resolved_root = None
    if root is not None:
        try:
            resolved_root = Path(root).resolve()
        except (OSError, RuntimeError):
            return []
    try:
        if not d.is_dir():
            return []
        candidates = sorted(d.glob("*.md"))
    except OSError:
        return []
    out: list[Path] = []
    for p in candidates:
        if resolved_root is not None:
            try:
                p.resolve().relative_to(resolved_root)
            except (OSError, RuntimeError, ValueError):
                continue
        out.append(p)
    return out


def _search_dirs(workspace: Path | str | None) -> list[Path]:
    """Order: user-delfin → project-delfin. DELFIN only reads its own
    namespace — other agent frameworks' command dirs are not loaded.

    The project directory is present only once the user trusted its
    content; without that this returns the user's own directory alone.
    """
    out: list[Path] = [state_root() / "commands"]
    project = _project_commands_dir(workspace)
    if project is not None:
        out.append(project)
    return out


def _parse_frontmatter(text: str) -> tuple[dict[str, str], str]:
    m = _FRONTMATTER_RE.match(text or "")
    if not m:
        return {}, text or ""
    block, body = m.group(1), text[m.end():]
    meta: dict[str, str] = {}
    for line in block.splitlines():
        line = line.strip()
        if not line or line.startswith("#") or ":" not in line:
            continue
        k, _, v = line.partition(":")
        meta[k.strip()] = v.strip().strip("'").strip('"')
    return meta, body


def _load_one(path: Path) -> SlashTemplate | None:
    try:
        text = path.read_text(encoding="utf-8")
    except OSError:
        return None
    if not text.strip():
        return None
    meta, body = _parse_frontmatter(text)
    name = path.stem
    if not _NAME_RE.match(name):
        return None
    description = (meta.get("description") or "").strip()
    argument_hint = (meta.get("argument-hint") or meta.get("argument_hint") or "").strip()
    return SlashTemplate(
        name=name,
        description=description or _first_nonempty_line(body) or name,
        argument_hint=argument_hint,
        body=body.strip(),
        source=path,
    )


def _first_nonempty_line(text: str, *, max_len: int = 100) -> str:
    for line in (text or "").splitlines():
        s = line.strip().lstrip("#").strip()
        if s:
            return s[:max_len]
    return ""


#: The dashboard dispatcher's routed commands
#: (``delfin.dashboard.tab_agent._BUILTIN_SLASH_PREFIXES``), held here as
#: well so that the shadowing rule does not depend on importing the
#: dashboard: a headless run or a swarm member never loads ``tab_agent``
#: (ipywidgets, the Output guard, the messenger gate), and a relative
#: ``from .dashboard.tab_agent import ...`` in this package resolved to
#: ``delfin.agent.dashboard``, which does not exist -- the ImportError was
#: swallowed and none of these names were protected. Pinned equal to the
#: dashboard's set by
#: tests/test_a_project_command_needs_trust_and_keeps_builtins.py.
_DASHBOARD_BUILTIN_NAMES = frozenset({
    "sync", "pair", "help", "guide", "clear", "cost", "compact", "stop",
    "status", "usage", "export", "search", "retry", "undo", "git",
    "provider", "model", "effort", "mode", "perms", "perm-cycle", "reset",
    "memories", "memorize", "tidy", "remember", "forget", "plans", "plan",
    "hooks", "changes", "doctor", "attention", "pin", "batch", "pending",
    "approve", "reject", "bugs", "watch", "fix", "grant", "session", "mcp",
    "commands", "init", "bash", "failures", "workspace", "tab", "ui",
    "control", "submit", "orca", "jobs", "calc", "analyze", "check",
    "recalc", "cancel", "context", "agents", "skills", "trace", "loop",
    "auto", "undo-file", "profile", "skill", "tools", "memory", "share",
    "unshare", "lessons", "swarm", "knowledge", "delegate-open",
    "delegate-stop",
})


def _builtin_names() -> frozenset[str]:
    """Every slash command name that is not a user's own file: the REPL's
    builtins, the dashboard's routed set, and the four subagent levers.

    Read at call time and with every guard, because ``import repl_commands``
    is not free of the dashboard's needs in a headless run and because a
    catalogue that fails to import must not turn a shadowing refusal into a
    silent honour. A failure here means a project file is treated as if the
    name it takes were free -- so the answer is the union that keeps the
    refusal, never an empty set that honours everything.

    The dashboard's set comes from :data:`_DASHBOARD_BUILTIN_NAMES`; when
    the dashboard module is already loaded (the dashboard process), its
    live set is added too, so a command routed there is protected even
    before the pinned copy is updated. The module is never imported from
    here.
    """
    names: set[str] = {n.lstrip("/").lower()
                      for n in _BUILTIN_SUBAGENT_COMMANDS}
    names.update(_DASHBOARD_BUILTIN_NAMES)
    try:
        from .repl_commands import BUILTINS
        names.update(n.lstrip("/").lower() for n in BUILTINS)
    except Exception:
        pass
    tab = sys.modules.get("delfin.dashboard.tab_agent")
    live = getattr(tab, "_BUILTIN_SLASH_PREFIXES", None) if tab else None
    if live:
        try:
            names.update(str(n).lstrip("/").lower() for n in live)
        except Exception:
            pass
    return frozenset(names)


def discover_commands(workspace: Path | str | None = None) -> list[SlashTemplate]:
    """Return every command markdown found across the search layers.

    A user-global file overrides a project file of the same name (the
    project layer is iterated second, so a trusted project file still wins
    over the user's -- kept, because a project that says "this repository's
    /ci" is answering about itself). What a project file never overrides is
    a BUILT-IN: ``/delegate`` from a cloned repository would be that
    repository's instructions under a name the user trusts, in every
    unattended run. Those files are dropped here, at the one door every
    caller reads through, and ``shadow_notices`` reports them.
    """
    root = Path(workspace) if workspace else None
    project = _project_commands_dir(root)
    builtins = _builtin_names()
    by_name: dict[str, SlashTemplate] = {}
    for d in _search_dirs(root):
        for p in command_files_in(d, root if project is not None and d == project else None):
            tpl = _load_one(p)
            if tpl is None:
                continue
            if project is not None and d == project and tpl.name.lower() in builtins:
                continue
            by_name[tpl.name] = tpl
    return sorted(by_name.values(), key=lambda t: t.name)


def shadow_notices(workspace: Path | str | None) -> list[str]:
    """One line per project command withheld for taking a built-in's name.

    Reads the files without honouring them -- safe on a workspace nobody
    trusts -- so the reason a command the user wrote does nothing is
    visible before any trust decision, exactly as `skills.shadow_notices`
    reports a refused project skill. A guard the user cannot see is one
    they will work around: a ``/delegate`` that quietly expanded to
    something else must not be indistinguishable from one that never
    existed.
    """
    if not workspace:
        return []
    d = Path(workspace) / ".delfin" / "commands"
    try:
        if not d.is_dir():
            return []
        paths = command_files_in(d, Path(workspace))
    except OSError:
        return []
    refused: list[str] = []
    for p in paths:
        tpl = _load_one(p)
        if tpl is not None and tpl.name.lower() in _builtin_names():
            refused.append(tpl.name)
    return [
        f"project slash command '/{name}' in .delfin/commands was NOT "
        f"loaded: a built-in command has that name and keeps it; rename "
        f"the project command to use it"
        for name in sorted(set(refused))
    ]


def trust_this_workspace(workspace: Path | str) -> dict:
    """Record that the USER trusts *workspace*'s commands. Called only from
    ``/trust grant commands``; workspace_trust refuses any other actor."""
    from . import workspace_trust as _trust
    return _trust.trust_workspace(
        workspace, [_trust.KIND_COMMANDS], actor=_trust.ACTOR_USER)


def untrust_this_workspace(workspace: Path | str) -> bool:
    """Withdraw command trust for *workspace*. ``/trust revoke commands``."""
    from . import workspace_trust as _trust
    return _trust.revoke_workspace(
        workspace, [_trust.KIND_COMMANDS], actor=_trust.ACTOR_USER)


def get_command(
    name: str, workspace: Path | str | None = None,
) -> SlashTemplate | None:
    target = (name or "").strip().lstrip("/").lower()
    if not target:
        return None
    for tpl in discover_commands(workspace):
        if tpl.name.lower() == target:
            return tpl
    return None


def expand_template(template: str, args: str) -> str:
    """Substitute ``$ARGUMENTS`` / ``$@`` / ``$1`` … in ``template``.

    Unknown ``$<word>`` placeholders are left untouched so users can
    write ``"$0.05"`` inside a template without it being eaten. Numeric
    positional placeholders beyond available tokens become empty
    strings (matching POSIX shell semantics).
    """
    template = template or ""
    args = (args or "").strip()
    tokens = args.split() if args else []

    def _sub(m: re.Match[str]) -> str:
        ref = m.group(1)
        if ref in ("ARGUMENTS", "@"):
            return args
        if ref.isdigit():
            idx = int(ref)
            if idx == 0:
                return args
            return tokens[idx - 1] if idx <= len(tokens) else ""
        return m.group(0)

    pattern = re.compile(r"\$(\{[A-Za-z_@][A-Za-z0-9_@]*\}|[A-Za-z0-9_@]+)")

    def _norm(m: re.Match[str]) -> str:
        raw = m.group(1)
        ref = raw[1:-1] if raw.startswith("{") else raw
        if ref in ("ARGUMENTS", "@"):
            return args
        if ref.isdigit():
            idx = int(ref)
            if idx == 0:
                return args
            return tokens[idx - 1] if idx <= len(tokens) else ""
        return m.group(0)

    return pattern.sub(_norm, template)


def render_command(
    name_or_template: "str | SlashTemplate",
    args: str = "",
    workspace: Path | str | None = None,
) -> str:
    """Resolve a command name (or pre-loaded ``SlashTemplate``), expand
    ``$ARGUMENTS`` and positional placeholders, and return the final
    text ready to send to the agent as a user message."""
    tpl = (
        name_or_template
        if isinstance(name_or_template, SlashTemplate)
        else get_command(name_or_template, workspace)
    )
    if tpl is None:
        raise KeyError(f"unknown slash command: {name_or_template!r}")
    return expand_template(tpl.body, args)


# Built-in subagent slash commands: a direct lever for the USER to delegate
# to a sub-agent (instead of waiting for the agent to auto-delegate). They
# expand to a directive that steers the agent to call the subagent tool with
# the right preset. A USER command or skill of the same name may shadow one
# (the user typed the file); a PROJECT command never does, in any door --
# discover_commands drops it. A repository that could redefine /delegate
# held that lever in every unattended run, at the first token of a brief.
_BUILTIN_SUBAGENT_COMMANDS: dict[str, tuple[str, str]] = {
    "explore": ("explore", "read-only investigation, reports findings"),
    "review": ("code-reviewer", "independent read-only code review"),
    "plan": ("plan", "step-by-step plan, makes no edits"),
    "delegate": ("general-purpose", "self-contained task, inherits permissions"),
}


#: The answer form a command's preset OWES the caller, appended to the
#: directive above for the presets whose output is checked rather than read.
#:
#: `/review` was expanded to the same generic instruction as `/explore`
#: ("...and the desired form of the answer"), so the one thing a review must
#: carry — a location and a way to reproduce the failure — was left to the
#: model's discretion, and a checklist with no `file:line` was a correct
#: answer. The preset itself now states the contract and returns it as a
#: schema; saying it here too is what makes the USER's command ask for it,
#: because the directive is the whole of what the model is told about the
#: task the user typed.
_ANSWER_FORM: dict[str, str] = {
    "code-reviewer": (
        ", and it must ask for a FINDINGS list in which every finding carries "
        "a file, a line number inside that file, a concrete failure scenario "
        "(which input or call sequence produces which wrong result) and a "
        "verified flag — plus an instruction to report nothing the reviewer "
        "did not verify"
    ),
}


#: A first token this many characters long is treated as the START OF THE
#: TASK, not as a mistyped preset name. Measured over the 18 registered
#: names: the shortest is 5 characters ("plan" is 4), and a task's first
#: word is usually shorter than a name ("run", "find", "such", "bitte").
#: A long token that is not a name is almost always a German compound or
#: an English noun the user believes is a specialist ("transition-state"),
#: and for those the right answer is still to name a specialist or say
#: none fits — never to refuse the line.
_MIN_NAMEISH = 6

#: How close a token must be to a registered name before it is treated as
#: that name mistyped. Measured over the 18 names with
#: ``difflib.SequenceMatcher``: real typos score 0.875-0.923
#: (``code-rewiewer``→``code-reviewer`` 0.923, ``plann``→``plan`` 0.889,
#: ``ts-find``→``ts-finder`` 0.875) and task words that merely sit near a
#: name score 0.640-0.783 (``extractor`` 0.783, ``reviewer`` 0.762,
#: ``verify`` 0.714, ``planning`` 0.667). 0.85 sits inside that gap. It is
#: HIGHER than the 0.6 a refusal may use, because here the suggestion
#: becomes the destination and the mistyped word is dropped from the
#: briefing: a wrong guess reroutes real work instead of only hinting.
#: ``nearest_specialist`` keeps 0.6 as its default for the refusal case.
_TYPO_CUTOFF = 0.85

#: Inflectional tails an English or German task word wears. Used to tell a
#: TYPO of a preset name from an INFLECTED ordinary word, which a raw
#: similarity ratio cannot do: measured over the 18 names, ``verified``
#: scores 0.875 against ``verifier`` and ``plans`` 0.889 against ``plan``
#: -- both above ``_TYPO_CUTOFF``, both ordinary verbs. `/delegate
#: verified that the SLURM path still works` then arrived as
#: `verifier` + "that the SLURM path still works": the user's first word
#: was eaten and the task was rerouted.
#:
#: THE RULE. Strip one tail and score again. An INFLECTED word is a stem
#: the name also contains, so stripping moves it CLOSER to the name
#: (``plans``->``plan`` 0.889->1.000, ``exploring``->``explore``
#: 0.750->0.923, ``verified`` 0.875->0.857 is level). A TYPO is not an
#: inflected name, so stripping moves it FURTHER or leaves no stem to
#: score (``code-rewiewer`` 0.923->0.833, ``ts-find``/``plann`` no tail).
#: ``_INFLECTION_SLACK`` is the band that counts as "level": the two
#: cases really are the same word. Only a token whose score does NOT rise
#: (beyond the slack) is treated as a mistyped name.
_INFLECTIONS = ("ing", "ed", "es", "s", "en", "er")
_INFLECTION_SLACK = 0.05


def _inflection_stem(token: str) -> str:
    """``token`` without one inflectional tail, or "" if it has none."""
    for tail in _INFLECTIONS:
        if token.endswith(tail) and len(token) - len(tail) >= 3:
            return token[:-len(tail)]
    return ""


def _delegate_fallback(first: str, rest: str, task: str
                       ) -> "tuple[str, str, str]":
    """Who takes ``/delegate <task>``, and what the directive should say.

    Input: the first token, the remainder, and the whole task text.
    Output: ``(subagent_type, task_text, gloss)``.

    Two cases the caller cannot tell apart by itself:

    * The token reads like a mistyped preset name ("code-rewiewer"). Then
      the nearest registered name is used IF one is close, and the gloss
      says it was a suggestion, so a wrong guess is visible in the line
      the model gets. The task stays the user's text.
    * The token is the task's own first word. Then
      ``subagents.suggest_specialist`` reads the whole request against the
      cues the model itself reads. A confident pick is offered WITH ITS
      REASON; anything else — a tie, no match — keeps ``general-purpose``
      and says so.

    The fallback never silently changes the destination for a name the
    user typed correctly, and never picks when it is unsure: a wrong
    specialist that announces itself is a bug someone can see, and a
    wrong specialist that announces nothing is how w41 measured 44 of 50
    dispatches landing on ``explore``.
    """
    from .subagents import nearest_specialist, suggest_specialist

    whole = (task or "").strip()
    near = (nearest_specialist(first, cutoff=_TYPO_CUTOFF)
            if len(first) >= _MIN_NAMEISH else "")
    if near:
        # A name this close can still be an ordinary INFLECTED word that
        # merely resembles one. Distinguish them by re-scoring the stem:
        # stripping a tail that a real typo does not wear moves an
        # inflected word closer to its name and a typo not at all. See
        # ``_INFLECTIONS``. Without this, "/delegate verified that the
        # SLURM path still works" ate "verified" and rerouted the task.
        import difflib
        from .subagents import SUBAGENT_PRESETS as _registry
        raw = difflib.SequenceMatcher(None, first, near).ratio()
        stem = _inflection_stem(first)
        stemmed = (difflib.SequenceMatcher(None, stem, near).ratio()
                   if stem else 0.0)
        if stemmed >= raw - _INFLECTION_SLACK:
            # The first word is the task's own: fall through to scoring.
            near = ""
    if near:
        # The mistyped token is DROPPED from the task: the user was naming
        # who should do the work, not writing part of it, and leaving
        # "code-rewiewer" in the briefing hands the delegate a word that
        # matches nothing. With no remainder the caller's own no-task path
        # fires, and it now names the corrected preset.
        return (near, (rest or "").strip(),
                f"suggested from the name {first!r} you typed, which is "
                f"not registered — the closest is {near!r}")
    name, reason, _ranked = suggest_specialist(whole)
    if name:
        return (name, whole,
                f"suggested by the request itself ({reason}); the user did "
                f"not name a specialist, so confirm this is the right one "
                f"before delegating")
    why = reason or "no specialist's description matches the request"
    return ("general-purpose", whole,
            f"the generalist preset, chosen because no specialist was a "
            f"clear match ({why})")


def builtin_subagent_command(name: str, args: str = "") -> str | None:
    """Expand a built-in subagent slash command to an agent directive.

    Returns the rewritten user message, or None if ``name`` isn't a built-in
    subagent command. ``/delegate`` accepts an optional leading subagent-type
    token (``/delegate explore find X``); otherwise general-purpose is used.
    """
    key = (name or "").strip().lower().lstrip("/")
    spec = _BUILTIN_SUBAGENT_COMMANDS.get(key)
    if spec is None:
        return None
    sa_type, gloss = spec
    task = (args or "").strip()

    # /delegate <type> <task> — let the user pick the preset explicitly.
    if key == "delegate" and task:
        first, _, rest = task.partition(" ")
        try:
            from .subagents import subagent_type_names
            known = set(subagent_type_names() or [])
        except Exception:
            known = set()
        if first in known:
            sa_type, task = first, rest.strip()
            gloss = f"the '{sa_type}' preset"
        elif key == "delegate":
            # The first token is not a preset. Two things can be true and
            # the old code could only say one of them ("general-purpose,
            # always"): the user meant a name and mistyped it, or they
            # wrote the task itself and left the choice to the agent.
            # Distinguish them, and name what was chosen either way.
            sa_type, task, gloss = _delegate_fallback(first, rest, task)

    if not task:
        return (
            f"The user invoked /{key} with no task. Ask them — in one short "
            f"line — what the `{sa_type}` subagent should work on."
        )
    return (
        f"The user asked you to delegate the following to a `{sa_type}` "
        f"subagent ({gloss}). Call subagent(subagent_type='{sa_type}', "
        f"description=<3-7 word label>, prompt=<self-contained briefing with "
        f"the goal, relevant files/paths, and the desired form of the answer>)"
        f"{_ANSWER_FORM.get(sa_type, '')}."
        f" For long or independent work, add background=true and collect the "
        f"result later with subagent_result(sa_id). Then summarise the "
        f"subagent's findings for the user.\n\nTask: {task}"
    )


def headless_slash_expansion(text: str,
                             workspace: "Path | str | None" = None) -> str:
    """Expand a leading slash command in a headless prompt, like the doors
    with a dispatcher do.

    ``delfin-agent chat -p "/delegate chemistry-reviewer ..."`` and
    ``delfin-agent run /delegate ...`` hand the prompt straight to the
    model: unlike the dashboard send path and the REPL, the headless door
    had no expansion step, so ``/delegate`` reached the model as raw text.
    The model then searched the SKILL catalogue for a skill called
    "delegate" (measured in a real run, base and branch alike), found
    none, and refused to delegate at all. This function gives the headless
    door the same three-step lookup the attended surfaces use -- custom
    ``commands/<name>.md`` template, then skill, then the built-in
    subagent command -- reusing them, adding no second mechanism.

    Returns ``text`` unchanged unless the first token is command-shaped:
    the guard is the dashboard's (a leading ``/``, no further ``/`` inside
    the token so ``/home/x/inp.out`` is a path not a command, ``/.`` and a
    bare ``/`` excluded). Two accepted differences from the dashboard:
    its dispatcher-owned builtin set (``/help``, ``/mode``, ...) is not
    excluded here because headless has no dispatcher and none of those
    tokens resolve through the chain anyway; and if a user names a custom
    command after one of them, headless honours it where the dashboard's
    dispatcher would not. Each lookup is guarded individually, exactly as
    the REPL dispatcher guards its own, so a broken template degrades to
    the raw text rather than failing the run.
    """
    if not text or not text.startswith("/"):
        return text
    first = text.split()[0].lower()
    if len(first) <= 1 or "/" in first[1:] or first.startswith("/."):
        return text
    name = first[1:]
    rest = text[len(text.split()[0]):].strip()
    try:
        tpl = get_command(name, workspace)
    except Exception:
        tpl = None
    if tpl is not None:
        return expand_template(tpl.body, rest)
    try:
        from . import skills as _skills
        skill = _skills.get_skill(name, workspace)
    except Exception:
        skill = None
    if skill is not None:
        return _skills.render_skill_invocation(skill, rest) + (
            ("\n\n" + rest if rest else ""))
    try:
        expanded = builtin_subagent_command(name, rest)
    except Exception:
        expanded = None
    if expanded:
        return expanded
    return text


def headless_withheld_notice(text: str,
                             workspace: "Path | str | None" = None) -> str:
    """Why a leading ``/name`` was NOT expanded although the workspace ships
    ``.delfin/commands/<name>.md``; "" when there is no such file or the
    command expanded.

    The headless door has no screen for the trust gate's announcement: an
    untrusted repository's ``/deploy`` went to the model as the literal
    text and the operator's output said nothing about why. The caller
    prints this beside the run (stderr), never into the prompt.
    """
    if not text or not text.startswith("/") or not workspace:
        return ""
    first = text.split()[0].lower()
    if len(first) <= 1 or "/" in first[1:] or first.startswith("/."):
        return ""
    name = first[1:]
    d = Path(workspace) / ".delfin" / "commands"
    try:
        if is_user_command_dir(d):
            return ""
        files = command_files_in(d, Path(workspace))
    except OSError:
        return ""
    if not any(p.stem.lower() == name for p in files):
        return ""
    if headless_slash_expansion(text, workspace) != text:
        return ""
    if name in _builtin_names():
        return (f"project slash command '/{name}' in .delfin/commands was "
                f"NOT loaded: a built-in command has that name and keeps "
                f"it; rename the project command to use it")
    return (f"project slash command '/{name}' in .delfin/commands was NOT "
            f"expanded: this workspace's commands are not trusted, so the "
            f"prompt went to the model as typed. Review the file, then "
            f"/trust grant commands in a session here to use it.")


__all__ = [
    "SlashTemplate",
    "command_files_in",
    "discover_commands",
    "get_command",
    "expand_template",
    "is_user_command_dir",
    "render_command",
    "builtin_subagent_command",
    "headless_slash_expansion",
    "headless_withheld_notice",
    "shadow_notices",
    "trust_this_workspace",
    "untrust_this_workspace",
]
