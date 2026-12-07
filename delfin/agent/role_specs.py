"""Declarative role specs: what a specialist IS, read by the product.

A role spec is a markdown file whose YAML frontmatter states the
guarantees of one agent role, and whose body (optional) is that role's
prompt when the pack has no ``agents/<role>.md`` of its own::

    ---
    id: records_clerk
    description: Keeps one folder of records.
    scope_lock: true
    tool_group: office
    memory_domain: office
    ---
    You keep the records in this folder.

Each field has one consumer in the product:

* ``id`` -- the role, selectable as ``--mode <id>`` when no manifest mode
  has that name (``prompt_loader.PromptLoader.load_mode``).
* ``scope_lock`` -- the session may not leave its workspace
  (``api_client.KitToolPermissions.scope_locked``).
* ``tools`` -- the tools the role may call, comma-separated bare names
  (``api_client._role_allowlist``). With the field, every other tool is
  refused except ``api_client._ALWAYS_ALLOWED_TOOLS``; without it the
  role keeps whatever restriction it already had, which for a role
  defined only by a spec is none. An empty value allows nothing. A bare
  name admits the native tool and the same tool on DELFIN's own MCP
  servers (``TRUSTED_MCP_SERVERS``); ``mcp__server__tool`` admits that
  server's tool only (:func:`admits`).
* ``tool_group`` -- tool groups the role is always offered
  (``toolsets.WorkspaceToolsets.offered``); comma-separated. This is
  ADVERTISING, not authorisation: a group shows tools, it never permits
  one. Restriction is ``tools``.
* ``description`` -- the mode description of a spec-defined role.
* the body -- that role's prompt (``PromptLoader.load_role_prompt``).
* ``memory_domain`` -- the memory domain its turns read and write
  (``memory_store.domain_for_role`` and the recall blocks of
  ``prompt_loader``).

* ``<id>.hooks.json`` -- a sibling file in the same spec directory, with
  the schema of the ``hooks`` object of ``settings.json`` (``hooks``
  module). Its hooks run only while ``<id>`` is the active role
  (``api_client._session_hooks`` and ``api_client._pre_tool_use_block``).
  The frontmatter reader is line-based and cannot carry the nested
  structure, so hooks live in the sibling file and only there.

Role hooks
----------
Role hooks are the hooks of ``hooks.py`` -- the same schema, the same
runner, the same stripped child environment (no provider key, no token)
-- with these rules of their own:

* They are read only next to a spec in the shipped pack. A hooks file
  beside a spec in the state root is ignored and reported in the spec's
  ``warnings``: user hooks that run unconditionally belong in
  ``~/.delfin/settings.json``, and a second user-writable source of
  commands would add only a per-role scope. The workspace is never read;
  workspace hooks keep their own trust rule (``workspace_trust``).
* No environment is passed through. A hook entry that names ``env`` is an
  error of the spec (``hook_errors``): a role hook runs with the scrubbed
  child environment and nothing added to it.
* They can only add checks. A hook can block a call and nothing more
  (``hooks.HookResult.blocks``; an ``approve`` decision is not read by
  any caller). The PreToolUse role hooks run AFTER the gate's deny chain
  (``api_client._DocToolExecutor.execute`` and
  ``api_client._mcp_call_refusal``): a call refused by the role's tool
  list, a deny rule, auto mode, a session list or plan mode starts no
  hook process and its arguments reach no hook.
* Sub-agents inherit them through ``agent_role``, not through their
  preset. ``subagents._derive_perms`` copies the parent's ``agent_role``
  into the child's permissions, so a sub-agent of a guarded role runs the
  parent role's hooks, lock and tool list. A sub-agent spawned with a
  preset of its own (explorer, reviewer) still carries the parent's role
  id for the gate; the spec of the child's preset name is NOT consulted.
  A spec therefore attaches to the session's role, never to a delegate.
* A PreToolUse role hook fails CLOSED: a hook that times out, crashes,
  cannot be started, or a hooks file that cannot be read or holds an
  entry that was dropped, refuses the call. A role hook is part of the
  role's guarantee, like ``scope_lock``, and a guard that silently stops
  running looks exactly like a guard that found nothing. Settings hooks
  keep their tolerant behaviour; only the role's guard is held to this.

Where specs come from
---------------------
Two directories and no others: the shipped pack (``pack/role_specs``) and
the user's state root (``~/.delfin/role_specs``, or ``$DELFIN_STATE``),
and the hooks file beside a pack spec (role hooks are pack-only, above).
The workspace is never consulted. A spec decides whether a session is
contained, and a workspace is exactly the text the agent and anything it
downloaded can write: a spec read from there would let the contained
party draw its own boundary.

How two specs of one role combine
---------------------------------
A user spec for a role the pack also specifies can only TIGHTEN it:
``scope_lock`` is the OR of both, ``tools`` the intersection (a user
list narrows a pack list, or restricts a pack spec that had none), the
pack's ``tool_group`` and ``memory_domain`` are kept as shipped (a group is a capability, so a user
file adding one would widen the role), and the pack's prompt stays. A user
file therefore cannot drop a lock, a group or a domain the shipped spec
states. The role's hooks are the pack's; a user hooks file is ignored
(above), so it can neither remove a pack hook nor add one.
The directories themselves are protected paths
(``api_client._is_role_spec_path`` and the ``.delfin/role_specs`` globs):
no write tool or shell command of the agent writes them unasked.
Subagent presets (``~/.delfin/subagents``) are a separate registry and are
not read here, so a preset of the same name cannot shadow a spec either.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Optional

from .state_paths import state_root

#: The directory name, the same under the pack and under the state root.
SPEC_DIRNAME = "role_specs"

_PACK_SPEC_DIR = Path(__file__).resolve().parent / "pack" / SPEC_DIRNAME

#: The suffix of a spec's hooks file: ``<id>.hooks.json`` beside ``<id>.md``.
HOOKS_SUFFIX = ".hooks.json"

_ID_RE = re.compile(r"^[a-z][a-z0-9_-]{0,63}$")


@dataclass(frozen=True)
class RoleSpec:
    """The resolved guarantees of one role."""

    id: str
    description: str = ""
    scope_lock: bool = False
    tool_groups: tuple[str, ...] = ()
    memory_domain: str = ""
    prompt: str = ""
    #: ``(event, hooks.HookCommand)`` pairs from the spec's hooks file,
    #: pack first.
    hooks: tuple[tuple[str, Any], ...] = ()
    #: What could not be read from a hooks file. Non-empty means the
    #: role's guard is incomplete, and its PreToolUse calls are refused.
    hook_errors: tuple[str, ...] = ()
    #: What could not be read from the spec file itself: a file that is
    #: present but not a spec, or a guarantee field whose value is not
    #: recognised. Non-empty means the role's guarantees are unknown, so
    #: the role is locked and every call it makes is refused
    #: (:func:`resolved_spec_or_refusal`).
    errors: tuple[str, ...] = ()
    #: The tools the role may call (bare names), or None when the spec
    #: has no ``tools:`` field and states no tool restriction.
    tools: Optional[tuple[str, ...]] = None
    #: Notices that do not refuse anything: a user-side hooks file that
    #: was ignored. Shown by ``/roles`` and with the session's hooks.
    warnings: tuple[str, ...] = ()
    #: The spec files this resolution was read from, pack first.
    sources: tuple[str, ...] = ()


def spec_dirs() -> tuple[Path, ...]:
    """The two directories specs are read from, pack first.

    Never the workspace or the process's working directory (see the
    module docstring).
    """
    return (_PACK_SPEC_DIR, state_root() / SPEC_DIRNAME)


_TRUE = ("true", "yes", "on", "1")
_FALSE = ("false", "no", "off", "0", "")


def _parse_bool(raw: object) -> Optional[bool]:
    """``true``/``yes``/``on``/``1`` is True, ``false``/``no``/``off``/``0``
    or an absent field is False, and anything else is None.

    None is an error, not False: ``scope_lock: ture`` states an intention
    to lock that a reader taking it for False would silently drop.
    """
    value = str(raw if raw is not None else "").strip().lower()
    if value in _TRUE:
        return True
    if value in _FALSE:
        return False
    return None


def _parse_groups(raw: object) -> tuple[str, ...]:
    from .toolsets import GROUPS
    out: list[str] = []
    for part in str(raw or "").replace("[", "").replace("]", "").split(","):
        name = part.strip().strip("'\"")
        if name in GROUPS and name not in out:
            out.append(name)
    return tuple(out)


_TOOL_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_-]{0,127}$")


def _parse_tools(raw: object) -> tuple[Optional[tuple[str, ...]], list[str]]:
    """``(tools, bad)`` from a ``tools:`` value; ``tools`` is None when
    the field is absent.

    Comma-separated, brackets and quotes allowed (``[read_file, ls]``).
    Two forms (:func:`admits`):

    * a bare name, ``read_file`` -- the native tool, and the same tool
      served by one of DELFIN's own MCP servers (``TRUSTED_MCP_SERVERS``),
      never one of the same name on any other server;
    * a pinned name, ``mcp__server__tool`` -- that tool on that server
      only, kept as written.

    A name that is not a tool name at all is returned in *bad*, an error
    of the spec: a list with a typo in it would otherwise read as a
    shorter list than its author wrote, or the field as absent.
    """
    if raw is None:
        return None, []
    out: list[str] = []
    bad: list[str] = []
    for part in str(raw).replace("[", "").replace("]", "").split(","):
        name = part.strip().strip("'\"")
        if not name:
            continue
        if name.startswith("mcp__"):
            server, _, tool = name[5:].partition("__")
            ok = (bool(server) and _TOOL_RE.match(server) is not None
                  and _TOOL_RE.match(tool) is not None)
        else:
            ok = _TOOL_RE.match(name) is not None
        if not ok:
            bad.append(part.strip())
        elif name not in out:
            out.append(name)
    return tuple(out), bad


#: MCP servers whose tools a bare name in ``tools:`` also admits: DELFIN's
#: built-in servers (``mcp_client._BUILTIN_SERVERS``) and the KIT
#: provider's coding backend, which serves the native tools under its own
#: namespace (``mcp__kit-coding__bash``). Any other server's tool must be
#: named with its server to be admitted.
TRUSTED_MCP_SERVERS: frozenset[str] = frozenset(
    {"delfin-tools", "delfin-ops", "kit-coding"})


def bare_names(tools: tuple[str, ...]) -> frozenset[str]:
    """The tool names a list admits on some route, judged by base name
    (the form ``api_client._role_allowlist`` returns)."""
    return frozenset(t.rsplit("__", 1)[-1] for t in tools)


def admits(tools: tuple[str, ...], name: str) -> bool:
    """Whether the ``tools:`` list *tools* admits a call of *name*.

    A native name is admitted by its bare entry. ``mcp__server__tool``
    is admitted by that exact pinned entry, or by the bare ``tool`` when
    *server* is one of ``TRUSTED_MCP_SERVERS``.
    """
    if not name.startswith("mcp__"):
        return name in tools
    if name in tools:
        return True
    server, _, tool = name[5:].partition("__")
    return server in TRUSTED_MCP_SERVERS and tool in tools


def _parse_domain(raw: object) -> str:
    from .memory_store import MEMORY_DOMAINS
    value = str(raw or "").strip().lower()
    return value if value in MEMORY_DOMAINS else ""


def _hooks_path(spec_path: Path) -> Path:
    return spec_path.with_name(spec_path.stem + HOOKS_SUFFIX)


def _read_spec_hooks(spec_path: Path) -> tuple[tuple, tuple[str, ...]]:
    """``(hooks, errors)`` from the hooks file beside *spec_path*.

    No file is no hooks and no error. Everything that is present but not
    loaded -- unreadable JSON, no ``hooks`` object, an unknown event, an
    entry the hooks loader dropped or would skip -- is an error, because
    for a role's guard a dropped entry is a removed check.
    """
    hp = _hooks_path(spec_path)
    if not hp.is_file():
        return (), ()
    try:
        raw = json.loads(hp.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        return (), (f"{hp}: unreadable ({exc.__class__.__name__})",)
    from .hooks import HooksConfig, _VALID_EVENTS, _merge_hooks
    errors: list[str] = []
    events = raw.get("hooks") if isinstance(raw, dict) else None
    if not isinstance(events, dict):
        return (), (f"{hp}: no 'hooks' object",)
    for event, entries in events.items():
        if event not in _VALID_EVENTS:
            errors.append(f"{hp}: unknown event {event!r}")
        elif not isinstance(entries, list):
            errors.append(f"{hp}: [{event}] is not a list")
    cfg = HooksConfig()
    _merge_hooks(cfg, raw, source=hp)
    errors.extend(cfg.warnings)
    pairs = []
    for event, cmds in cfg.by_event.items():
        for cmd in cmds:
            if cmd.type != "command" or not cmd.command.strip():
                errors.append(f"{hp}: [{event}] entry without a command")
                continue
            if cmd.env:
                # No pass-through: a role hook runs with the scrubbed
                # child environment and nothing added. A guard that needs
                # a provider key or a token is not a guard.
                errors.append(f"{hp}: [{event}] entry names 'env', which "
                              "a role hook may not")
                continue
            pairs.append((event, cmd))
    return tuple(pairs), tuple(errors)


def _broken_spec(path: Path, error: str) -> RoleSpec:
    """The spec of a file that exists but cannot be read as a spec.

    Locked and carrying the error: the file may be the one that declared
    a lock, and an unreadable guarantee must not read as no guarantee.
    """
    return RoleSpec(id=path.stem, scope_lock=True,
                    errors=(f"{path}: {error}",), sources=(str(path),))


def _read_spec(path: Path) -> Optional[RoleSpec]:
    """Parse one spec file; None only when no file is there.

    A file that is present but not a valid spec -- unreadable, not UTF-8,
    no frontmatter, an id that is not its file stem, a guarantee field
    with an unrecognised value -- is returned as a spec with ``errors``
    and ``scope_lock`` set (:func:`_broken_spec`), never as None.

    The id must equal the file stem: a file cannot claim another role's
    name and so attach its fields to a role a reader would not look for.
    """
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        return None
    except UnicodeDecodeError:
        return _broken_spec(path, "not UTF-8 text")
    except OSError as exc:
        return _broken_spec(path, f"unreadable ({exc.__class__.__name__})")
    from .skills import _parse_frontmatter
    meta, body = _parse_frontmatter(text)
    if not meta:
        return _broken_spec(path, "no frontmatter")
    role_id = str(meta.get("id") or meta.get("name") or "").strip()
    if role_id != path.stem or not _ID_RE.match(role_id):
        return _broken_spec(
            path, f"id {role_id!r} does not match the file name")
    errors: list[str] = []
    lock = _parse_bool(meta.get("scope_lock"))
    if lock is None:
        errors.append(f"{path}: scope_lock: {meta.get('scope_lock')!r} "
                      "is neither true nor false")
        lock = True
    tools, bad_tools = _parse_tools(meta.get("tools"))
    if bad_tools:
        errors.append(f"{path}: tools: not tool names: {bad_tools}")
    hooks, hook_errors = _read_spec_hooks(path)
    return RoleSpec(
        id=role_id,
        description=str(meta.get("description") or "").strip(),
        scope_lock=lock,
        tool_groups=_parse_groups(meta.get("tool_group")),
        memory_domain=_parse_domain(meta.get("memory_domain")),
        prompt=body.strip(),
        hooks=hooks,
        hook_errors=hook_errors,
        errors=tuple(errors),
        tools=tools,
        sources=(str(path),),
    )


def _narrow_tools(base: Optional[tuple[str, ...]],
                  extra: Optional[tuple[str, ...]]
                  ) -> Optional[tuple[str, ...]]:
    """The intersection of two allow-lists, None standing for "all"."""
    if extra is None:
        return base
    if base is None:
        return extra
    return tuple(t for t in base if t in extra)


def _merge(base: RoleSpec, extra: RoleSpec) -> RoleSpec:
    """*base* (the pack's) tightened by *extra* (the user's), never loosened."""
    return RoleSpec(
        tools=_narrow_tools(base.tools, extra.tools),
        id=base.id,
        description=base.description,
        scope_lock=base.scope_lock or extra.scope_lock,
        tool_groups=base.tool_groups,
        memory_domain=base.memory_domain,
        prompt=base.prompt,
        hooks=base.hooks + extra.hooks,
        hook_errors=base.hook_errors + extra.hook_errors,
        errors=base.errors + extra.errors,
        sources=base.sources + extra.sources,
        warnings=base.warnings + extra.warnings,
    )


# (path, mtime_ns, size, hooks mtime_ns, hooks size) -> parsed spec. The
# lookups run on every tool offer and every permission check, so a file
# is parsed once per change of the spec or of its hooks file.
_CACHE: dict[tuple, Optional[RoleSpec]] = {}
_CACHE_MAX = 256


def _cached_spec(path: Path) -> Optional[RoleSpec]:
    try:
        st = path.stat()
    except FileNotFoundError:
        return None
    except OSError as exc:
        return _broken_spec(path,
                            f"cannot be read ({exc.__class__.__name__})")
    try:
        hst = _hooks_path(path).stat()
        hkey = (hst.st_mtime_ns, hst.st_size)
    except OSError:
        hkey = (0, -1)
    key = (str(path), st.st_mtime_ns, st.st_size, *hkey)
    hit = _CACHE.get(key)
    if hit is None and key not in _CACHE:
        if len(_CACHE) >= _CACHE_MAX:
            # Every edit of a spec adds a key; the stale ones are never
            # read again, so a full cache is simply emptied.
            _CACHE.clear()
        hit = _CACHE[key] = _read_spec(path)
    return hit


def spec_for_role(role_id: str) -> Optional[RoleSpec]:
    """The resolved spec of *role_id*, or None when no spec names it.

    None means "no declared guarantees", which callers combine with their
    own fixed floor (e.g. ``api_client._SCOPE_LOCKED_ROLES``); it never
    means "no restrictions".
    """
    key = (role_id or "").strip()
    if not _ID_RE.match(key):
        return None
    resolved: Optional[RoleSpec] = None
    for i, d in enumerate(spec_dirs()):
        spec = _cached_spec(d / f"{key}.md")
        if spec is None:
            continue
        if i > 0:
            spec = _without_user_hooks(spec, d / f"{key}.md")
            if resolved is None and key in _builtin_role_ids():
                spec = _tightening_only(spec)
        resolved = spec if resolved is None else _merge(resolved, spec)
    return resolved


def _builtin_role_ids() -> frozenset[str]:
    """Roles the product ships without a spec: the built-in subagent
    presets and the pack's agents (``pack/agents/<id>.md`` and
    ``<id>_subagent.md``). Never raises."""
    ids: set[str] = set()
    try:
        from .subagents import _BUILTIN_PRESETS
        ids |= set(_BUILTIN_PRESETS)
    except Exception:                                   # noqa: BLE001
        pass
    try:
        agents = Path(__file__).resolve().parent / "pack" / "agents"
        for p in agents.glob("*.md"):
            ids.add(p.stem[:-len("_subagent")]
                    if p.stem.endswith("_subagent") else p.stem)
    except OSError:
        pass
    return frozenset(ids)


def _tightening_only(spec: RoleSpec) -> RoleSpec:
    """A user spec for a shipped role that the pack gives no spec.

    Merged onto an empty pack spec, so it keeps what tightens -- a lock,
    a tool list, its errors -- and drops what would redefine the role:
    the prompt, the description, tool groups and the memory domain. A
    user file must not replace the prompt of a built-in preset or pack
    agent (``PromptLoader.load_role_prompt`` reads a spec body first).
    """
    merged = _merge(RoleSpec(id=spec.id, sources=()), spec)
    if spec.prompt or spec.tool_groups or spec.memory_domain:
        where = spec.sources[0] if spec.sources else spec.id
        merged = replace(merged, warnings=merged.warnings + (
            f"{where}: names the shipped role {spec.id!r}; only scope_lock "
            "and tools are read from it (its prompt, tool_group and "
            "memory_domain are not)",))
    return merged


def _without_user_hooks(spec: RoleSpec, path: Path) -> RoleSpec:
    """*spec* read from the state root, with its hooks file ignored.

    Role hooks come from the pack only. The user's unconditional hooks
    stay in ``~/.delfin/settings.json``; a user-side role hook would add
    only a per-role scope, at the cost of a second user-writable source
    of commands the harness runs. The file is reported, not run.
    """
    hp = _hooks_path(path)
    if not (spec.hooks or spec.hook_errors or hp.exists()):
        return spec
    return replace(spec, hooks=(), hook_errors=(), warnings=spec.warnings + (
        f"{hp}: ignored; role hooks are read from the shipped pack only "
        "(user hooks belong in ~/.delfin/settings.json)",))


def spec_refusal(spec: Optional[RoleSpec]) -> Optional[str]:
    """Why every call of *spec*'s role is refused, or None.

    A spec whose file or hooks file could not be read completely: the
    role's guarantees are not known, so none of its calls run.
    """
    if spec is None:
        return None
    if spec.errors:
        return (f"the role spec of {spec.id!r} is not valid "
                f"({'; '.join(spec.errors)[:600]}); the role is locked and "
                "its calls are refused until the file is fixed")
    if spec.hook_errors:
        return (f"the hooks file of role {spec.id!r} is not valid "
                f"({'; '.join(spec.hook_errors)[:600]}); its calls are "
                "refused until it is fixed")
    return None


def resolved_spec_or_refusal(
        role_id: str) -> tuple[Optional[RoleSpec], Optional[str]]:
    """``(spec, refusal)`` for *role_id*: the one lookup the gate uses.

    * ``(None, None)`` -- no spec names the role; the caller's fixed
      floor decides.
    * ``(spec, None)`` -- a valid spec.
    * ``(spec, reason)`` -- a spec that is present but not valid
      (:func:`spec_refusal`).
    * ``(None, reason)`` -- the registry itself failed while a spec file
      of that name exists.

    In both refusal cases the role is treated as locked and its calls are
    refused. A registry failure for a role with no spec file anywhere is
    ``(None, None)``, so a broken install does not lock every ordinary
    session.
    """
    key = (role_id or "").strip()
    if not key:
        return None, None
    try:
        spec = spec_for_role(key)
    except Exception as exc:                            # noqa: BLE001
        try:
            present = any((d / f"{key}.md").exists() for d in spec_dirs())
        except Exception:                               # noqa: BLE001
            present = False
        if not present:
            return None, None
        return None, (f"the role spec of {key!r} could not be read "
                      f"({exc.__class__.__name__}); the role is locked and "
                      "its calls are refused")
    return spec, spec_refusal(spec)


def list_specs() -> list[RoleSpec]:
    """Every role a spec file names, resolved, sorted by id.

    For inspection (``/roles``): each entry carries its sources, its
    guarantees and its errors, so a guarantee that is broken is visible
    rather than merely absent.
    """
    ids: set[str] = set()
    for d in spec_dirs():
        try:
            for p in d.glob("*.md"):
                if _ID_RE.match(p.stem):
                    ids.add(p.stem)
        except OSError:
            continue
    out: list[RoleSpec] = []
    for rid in sorted(ids):
        spec, _refusal = resolved_spec_or_refusal(rid)
        if spec is None:
            spec = RoleSpec(id=rid, scope_lock=True,
                            errors=(_refusal or "unreadable",))
        out.append(spec)
    return out


def hooks_config(spec: Optional[RoleSpec]):
    """*spec*'s hooks as a ``hooks.HooksConfig`` (empty for None); its
    ``warnings`` carry the spec's ``hook_errors``."""
    from .hooks import HooksConfig
    cfg = HooksConfig()
    if spec is None:
        return cfg
    for event, cmd in spec.hooks:
        cfg.by_event.setdefault(event, []).append(cmd)
    cfg.warnings.extend(spec.hook_errors)
    cfg.warnings.extend(spec.warnings)
    return cfg


def scope_lock(role_id: str) -> bool:
    """Whether *role_id*'s spec locks its session to the workspace."""
    spec = spec_for_role(role_id)
    return bool(spec and spec.scope_lock)


def tool_groups(role_id: str) -> tuple[str, ...]:
    """Tool groups *role_id*'s spec always offers (may be empty)."""
    spec = spec_for_role(role_id)
    return spec.tool_groups if spec else ()


def memory_domain(role_id: str) -> str:
    """The memory domain *role_id*'s spec declares, or ""."""
    spec = spec_for_role(role_id)
    return spec.memory_domain if spec else ""


def hooks_for_role(role_id: str):
    """The hooks *role_id*'s spec declares, as a ``hooks.HooksConfig``.

    Empty for a role without a spec or without a hooks file. The
    config's ``warnings`` carry the spec's ``hook_errors``; a caller that
    runs the role's PreToolUse guard refuses the call when they are
    non-empty (``api_client._role_spec_pre_tool_block``).
    """
    return hooks_config(spec_for_role(role_id))


#: At most this many spec-defined modes one listing may name. A listing that
#: grows without bound pushes the shipped modes off the screen and the help
#: off a terminal page, so the rest are counted and reported rather than
#: dropped silently. ``tests/test_a_spec_defined_mode_is_listed_wherever_modes_are_listed.py``
#: places more specs than this and asserts the remainder line is true.
MODE_LIST_MAX = 12


@dataclass(frozen=True)
class ModeRow:
    """One spec-defined mode, as every listing shows it.

    ``selectable`` is what makes a row a CHOICE rather than a note: a spec
    without a body has no prompt, so ``PromptLoader.load_mode`` refuses it,
    and a picker that offered it would offer a choice that cannot be taken.
    ``/roles`` still lists it, marked ``not a mode``, because its guarantees
    are real and in force for a session that names the role another way.
    """

    id: str
    #: "pack", "user", "pack+user" -- which directory the spec was read from.
    source: str = ""
    scope_lock: bool = False
    selectable: bool = True
    description: str = ""
    #: True for a row that came from a spec file rather than the manifest.
    #: A listing shows the two groups differently -- the shipped modes are the
    #: fixed head, the spec modes the part that grows -- and needs to say which
    #: is which without guessing from the source string ("pack" is both a
    #: shipped spec and a shipped manifest mode).
    from_spec: bool = False

    @property
    def detail(self) -> str:
        """The one line a picker shows beside the name.

        What the mode is for, then the two facts that change what choosing it
        does. The source is not decoration: a user spec is editable by the
        person who wrote it and a pack spec is shipped to everyone, so where it
        came from decides whether they can change it; the lock decides whether
        choosing it keeps the session inside one folder. The description is
        clipped to a picker's width, as the model picker clips the description
        it puts in the same field, since a spec's author writes that line and
        its length is theirs to choose.
        """
        desc = " ".join(self.description.split())[:60]
        return " · ".join(([desc] if desc else []) + self._parts())

    @property
    def token(self) -> str:
        """The same information as one word: ``solo(user,locked)``.

        The CLI's ``--mode`` help needs it this way. argparse re-wraps its
        help text at the terminal width, so anything with a space inside can
        be broken across two lines and read as two modes; one word cannot.
        """
        parts = self._parts()
        return f"{self.id}({','.join(parts)})" if parts else self.id

    def _parts(self) -> list[str]:
        return [part for part in (self.source,
                                  "locked" if self.scope_lock else "") if part]


def _spec_source(spec: RoleSpec) -> str:
    """Which of the two spec directories *spec*'s files came from.

    The state root is tested first and by containment, not by a substring of
    the path: a state root may sit under the pack directory (a temporary tree
    in a test, an unpacked checkout in the field), and a test for the word
    "pack" would then call the person's own spec a shipped one.
    """
    from .state_paths import state_root
    try:
        pack_root = _PACK_SPEC_DIR.parent.resolve()
        user_root = state_root().resolve()
    except Exception:                                     # noqa: BLE001
        return ""
    from_pack = from_user = False
    for raw in spec.sources:
        try:
            path = Path(raw).resolve()
        except Exception:                                 # noqa: BLE001
            continue
        if user_root in path.parents:
            from_user = True
        elif pack_root in path.parents:
            from_pack = True
    if from_pack and from_user:
        return "pack+user"
    if from_pack:
        return "pack"
    if from_user:
        return "user"
    return ""


def mode_rows() -> list[ModeRow]:
    """Every spec-defined mode, sorted by id, for the places modes are listed.

    A spec is a mode when it has a body -- the same condition
    ``PromptLoader.load_mode`` applies through ``_spec_mode``, so a row here
    is a mode there. It is read from ``list_specs()`` rather than guessed
    from the file, so a spec whose guarantees could not be parsed (and is
    therefore locked and refused) is still listed as the locked thing it is,
    instead of vanishing from the picker while remaining selectable.
    """
    rows: list[ModeRow] = []
    try:
        specs = list_specs()
    except Exception:                                     # noqa: BLE001
        # A registry that cannot be read lists nothing: the shipped modes
        # stay listed by every caller, and inventing rows from unreadable
        # files would put a choice here that the loader then refuses.
        return rows
    for spec in specs:
        errors = tuple(spec.errors) + tuple(spec.hook_errors)
        rows.append(ModeRow(
            id=spec.id,
            source=_spec_source(spec),
            scope_lock=bool(spec.scope_lock) or bool(errors),
            # A body is the prompt, and an unparsable spec is refused by name
            # (`_spec_mode` raises on `errors`): either way the name cannot be
            # chosen, so it must not sit in a picker as if it could.
            selectable=bool(spec.prompt) and not spec.errors,
            description=spec.description,
            from_spec=True,
        ))
    return rows


def all_mode_rows() -> list[ModeRow]:
    """Every mode the product has -- the manifest's, then the specs'.

    The one call every listing of modes makes. It lives here rather than in
    each view because the views drifted: the CLI help, the REPL's ``/mode``,
    the service's picker and the dashboard's dropdown each carried their own
    list, and a specialist added as one spec file appeared in none of them
    while remaining selectable with ``--mode <id>``.
    """
    from .prompt_loader import PromptLoader
    return PromptLoader().mode_rows()


def cap_mode_rows(rows: list[ModeRow],
                  limit: int = MODE_LIST_MAX) -> tuple[list[ModeRow], int]:
    """The rows a listing may name, and how many it had to leave out.

    Rows that cannot be chosen (``selectable``) are never listed: a name in a
    picker has to be a name ``load_mode`` accepts, and a spec without a body is
    not. The cap then falls on the SPEC rows only -- the shipped modes are six
    and every view must keep all of them, while a directory of specialists can
    hold dozens. Which ones were left out is reported as a count, because a
    listing that shows twelve of fifteen and says nothing reads as a complete
    list: the same silent truncation this repository already refuses for tables.
    """
    if limit < 0:
        limit = 0
    rows = [r for r in rows if r.selectable]
    shipped = [r for r in rows if not r.from_spec]
    specs = [r for r in rows if r.from_spec]
    return shipped + specs[:limit], max(0, len(specs) - limit)


def spec_mode_help(rows: Optional[list[ModeRow]] = None,
                   limit: int = MODE_LIST_MAX) -> str:
    """The words that tell a person which modes exist.

    One implementation because every view of this drifted on its own: the CLI
    help, the REPL's ``/mode`` and the two dashboard pickers each carried their
    own list, and a mode declared at one hop stayed missing at the next. The
    shipped modes come first, then every spec-defined one that fits, each with
    its source and its lock, and the number left out after that -- so the list
    a person reads matches the list ``load_mode`` accepts, and says when it
    cannot show all of it.

    The rows are asked for when not given, from the same enumeration
    ``load_mode`` reads.
    """
    kept, hidden = cap_mode_rows(
        all_mode_rows() if rows is None else rows, limit)
    parts = [row.token if row.from_spec else row.id for row in kept]
    if hidden:
        parts.append(f"+{hidden} more")
    return " / ".join(parts) if parts else "no modes"

