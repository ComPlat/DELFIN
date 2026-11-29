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
* ``tool_group`` -- tool groups the role is always offered
  (``toolsets.WorkspaceToolsets.offered``); comma-separated.
* ``description`` -- the mode description of a spec-defined role.
* the body -- that role's prompt (``PromptLoader.load_role_prompt``).
* ``memory_domain`` -- the memory domain its turns read and write
  (``memory_store.domain_for_role`` and the recall blocks of
  ``prompt_loader``).

Where specs come from
---------------------
Two directories and no others: the shipped pack (``pack/role_specs``) and
the user's state root (``~/.delfin/role_specs``, or ``$DELFIN_STATE``).
The workspace is never consulted. A spec decides whether a session is
contained, and a workspace is exactly the text the agent and anything it
downloaded can write: a spec read from there would let the contained
party draw its own boundary.

How two specs of one role combine
---------------------------------
A user spec for a role the pack also specifies can only TIGHTEN it:
``scope_lock`` is the OR of both, the pack's ``tool_group`` and
``memory_domain`` are kept as shipped (a group is a capability, so a user
file adding one would widen the role), and the pack's prompt stays. A user
file therefore cannot drop a lock, a group or a domain the shipped spec
states -- the failure that would otherwise be silent, since a role without
its lock still runs.
Subagent presets (``~/.delfin/subagents``) are a separate registry and are
not read here, so a preset of the same name cannot shadow a spec either.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .state_paths import state_root

#: The directory name, the same under the pack and under the state root.
SPEC_DIRNAME = "role_specs"

_PACK_SPEC_DIR = Path(__file__).resolve().parent / "pack" / SPEC_DIRNAME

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


def spec_dirs() -> tuple[Path, ...]:
    """The two directories specs are read from, pack first.

    Never the workspace or the process's working directory (see the
    module docstring).
    """
    return (_PACK_SPEC_DIR, state_root() / SPEC_DIRNAME)


def _parse_bool(raw: object) -> bool:
    """``true``/``yes``/``on``/``1`` is True; anything else is False.

    A guarantee is switched on by saying so. An unreadable value grants
    nothing, which for a lock means the pack's own value still stands
    (the OR in :func:`_merge`).
    """
    return str(raw or "").strip().lower() in ("true", "yes", "on", "1")


def _parse_groups(raw: object) -> tuple[str, ...]:
    from .toolsets import GROUPS
    out: list[str] = []
    for part in str(raw or "").replace("[", "").replace("]", "").split(","):
        name = part.strip().strip("'\"")
        if name in GROUPS and name not in out:
            out.append(name)
    return tuple(out)


def _parse_domain(raw: object) -> str:
    from .memory_store import MEMORY_DOMAINS
    value = str(raw or "").strip().lower()
    return value if value in MEMORY_DOMAINS else ""


def _read_spec(path: Path) -> Optional[RoleSpec]:
    """Parse one spec file, or None when it is not a valid spec.

    The id must equal the file stem: a file cannot claim another role's
    name and so attach its fields to a role a reader would not look for.
    """
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return None
    from .skills import _parse_frontmatter
    meta, body = _parse_frontmatter(text)
    if not meta:
        return None
    role_id = str(meta.get("id") or meta.get("name") or "").strip()
    if role_id != path.stem or not _ID_RE.match(role_id):
        return None
    return RoleSpec(
        id=role_id,
        description=str(meta.get("description") or "").strip(),
        scope_lock=_parse_bool(meta.get("scope_lock")),
        tool_groups=_parse_groups(meta.get("tool_group")),
        memory_domain=_parse_domain(meta.get("memory_domain")),
        prompt=body.strip(),
    )


def _merge(base: RoleSpec, extra: RoleSpec) -> RoleSpec:
    """*base* (the pack's) tightened by *extra* (the user's), never loosened."""
    return RoleSpec(
        id=base.id,
        description=base.description,
        scope_lock=base.scope_lock or extra.scope_lock,
        tool_groups=base.tool_groups,
        memory_domain=base.memory_domain,
        prompt=base.prompt,
    )


# (path, mtime_ns, size) -> parsed spec. The lookups run on every tool
# offer and every permission check, so a file is parsed once per change.
_CACHE: dict[tuple[str, int, int], Optional[RoleSpec]] = {}


def _cached_spec(path: Path) -> Optional[RoleSpec]:
    try:
        st = path.stat()
    except OSError:
        return None
    key = (str(path), st.st_mtime_ns, st.st_size)
    if key not in _CACHE:
        _CACHE[key] = _read_spec(path)
    return _CACHE[key]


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
    for d in spec_dirs():
        spec = _cached_spec(d / f"{key}.md")
        if spec is None:
            continue
        resolved = spec if resolved is None else _merge(resolved, spec)
    return resolved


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
