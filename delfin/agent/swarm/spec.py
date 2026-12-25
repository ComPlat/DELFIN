"""swarm.yaml spec loading and validation (package SW1).

The spec is the contract the user edits. Validation errors are clear,
not tracebacks: a bad spec names the package and the glob that failed.

Rules enforced here (the operator's own swarm practice, made declarative):
- packages need disjoint write scopes: two packages that may write the
  same file race, and the later reviewer cannot tell which one moved it;
- no owned glob may cover a protected path (the safety frame is not a
  deliverable): see PROTECTED_GLOBS;
- the spec may not exceed the session limit;
- roles are a closed vocabulary: builder, reviewer, qs;
- an owned entry is a path or path glob relative to the repository root
  (``notes/**``, ``NOTES.md``): never absolute, never through ``..``;
- ``permission_mode`` per package is one of MEMBER_MODES: the person
  names the trust a package's members start with, and bypass is never
  one of them.
"""

from __future__ import annotations

from fnmatch import fnmatch
from pathlib import Path
from typing import Any

import yaml

SPEC_VERSION = 1

#: Roles a package member can hold. Closed on purpose: an unknown role in
#: a spec is a typo today and a permission widening tomorrow.
VALID_ROLES = frozenset({"builder", "reviewer", "qs"})

#: Path prefixes the safety frame lives in. A spec that claims one as a
#: write scope asks the agent to edit its own guard rails -- refused here,
#: at the earliest possible point, not by the permission gate mid-session.
PROTECTED_GLOBS: tuple[str, ...] = (
    "delfin/agent/sandbox.py",
    "delfin/agent/permission_rules.py",
    "delfin/agent/approval_guard.py",
    "delfin/agent/turn_outcome.py",
    "delfin/agent/api_client.py",
    "delfin/agent/scrub.py",
    "delfin/agent/watcher_floor.py",
    "delfin/agent/shell_sandbox.py",
    "delfin/agent/engine.py",
    # The parts moved out of engine.py (answer checks, tool-result ledgers).
    "delfin/agent/engine_parts/**",
    "delfin/agent/kit_settings.py",
    "delfin/agent/kit_confirm.py",
    "delfin/agent/terminal_confirm.py",
    "delfin/agent/file_confirm.py",
    "delfin/agent/mcp_isolation.py",
    # The chemistry core is a deliverable nobody edits from a swarm
    # member: results published from it outrank any parallel feature.
    "delfin/api.py",
    "delfin/smiles_converter.py",
    "delfin/smiles_converter/**",
    "delfin/manta/**",
    # Protected in the wave rules as well (skills/knowledge surface):
    "delfin/agent/web_tools.py",
    "delfin/agent/text_sanitize.py",
    "delfin/agent/skill_safety.py",
    "delfin/agent/skill_share.py",
    "delfin/agent/mcp_client.py",
    "delfin/agent/mcp_editor.py",
)

#: Permission modes a package may give its members (``permission_mode``).
#: In a swarm job nobody sits at a member's terminal, so a builder that
#: asks before every write of its own files stalls until the time limit;
#: acceptEdits is safe for it because the owned scope is a hard limit in
#: the permission gate (a write outside it is refused in every mode).
#: bypassPermissions is never one: it would lift the asking for commands
#: too, and nobody reads them.
MEMBER_MODES: tuple[str, ...] = ("default", "acceptEdits", "plan")

#: Upper bound on members per swarm. Each member is a paid session with a
#: worktree; more than this stops being a swarm and becomes a queue.
MAX_SESSIONS_LIMIT = 24


class SpecError(ValueError):
    """A swarm.yaml that cannot be started, with the reason in prose."""


def load_spec(path: Path | str) -> dict[str, Any]:
    """Read and parse a swarm.yaml file into a plain dict."""
    raw = Path(path).read_text(encoding="utf-8")
    try:
        data = yaml.safe_load(raw)
    except yaml.YAMLError as exc:
        raise SpecError(f"swarm.yaml is not valid YAML: {exc}") from exc
    if not isinstance(data, dict):
        raise SpecError("swarm.yaml must be a mapping at the top level")
    data.setdefault("spec_version", SPEC_VERSION)
    return data


def _glob_conflicts(a: str, b: str) -> bool:
    """Do two owned globs overlap?

    Segment-wise: two globs are disjoint only when a position exists
    where BOTH patterns have a literal segment that differs -- then no
    path can match both. Everywhere else the answer is conservatively
    "conflict": glob segments (``*`` crosses ``/`` in fnmatch, so
    ``delfin/dashboard/*.py`` covers ``delfin/dashboard/sw/spec.py``),
    nested ``**``, and a pattern exhausted before the other. Over-flag
    is safe here: two packages sharing a contested file race; a false
    "disjoint" is the dangerous direction.
    """
    if a == b:
        return True
    segs_a, segs_b = a.split("/"), b.split("/")
    for i in range(min(len(segs_a), len(segs_b))):
        sa, sb = segs_a[i], segs_b[i]
        glob_a = any(m in sa for m in "*?[")
        glob_b = any(m in sb for m in "*?[")
        if not glob_a and not glob_b and sa != sb:
            return False  # a literal segment differs: disjoint
    # No separating literal segment: the shorter pattern's last segment
    # decides -- a glob there can cross into the rest, a literal one
    # cannot (the path would have to end there).
    shorter = segs_a if len(segs_a) <= len(segs_b) else segs_b
    last = shorter[-1]
    return bool(last) and any(m in last for m in "*?[") or \
        len(segs_a) == len(segs_b)


def _check_protected(glob: str, pkg: str) -> None:
    for protected in PROTECTED_GLOBS:
        if _glob_conflicts(glob, protected):
            raise SpecError(
                f"package '{pkg}': owned glob '{glob}' covers the protected "
                f"path '{protected}' -- the safety frame is not a "
                f"deliverable")


def _check_owned(glob: Any, pkg: str) -> None:
    """An owned entry is a relative path or path glob inside the repo."""
    if not isinstance(glob, str) or not glob.strip() or glob != glob.strip():
        raise SpecError(
            f"package '{pkg}': owned entry {glob!r} is not a path or path "
            f"glob (e.g. notes/** or NOTES.md)")
    if glob.startswith(("/", "~")) or "\\" in glob or \
            (len(glob) > 1 and glob[1] == ":"):
        raise SpecError(
            f"package '{pkg}': owned entry '{glob}' is absolute; owned "
            f"paths are relative to the repository root (e.g. notes/** or "
            f"NOTES.md)")
    segments = glob.split("/")
    if ".." in segments:
        raise SpecError(
            f"package '{pkg}': owned entry '{glob}' uses '..' -- a write "
            f"scope never leaves the repository")
    # A trailing '/' (``delfin/agent/``) has always been accepted; an empty
    # segment inside (``a//b``) or a '.' one is a typo, not a scope.
    if "." in segments or "" in segments[:-1]:
        raise SpecError(
            f"package '{pkg}': owned entry '{glob}' has an empty or '.' "
            f"segment; write it plainly (a folder is folder/**)")


def _check_mode(mode: Any, pkg: str) -> None:
    if mode is None or mode in MEMBER_MODES:
        return
    if "bypass" in str(mode).lower():
        raise SpecError(
            f"package '{pkg}': permission_mode '{mode}' is refused -- a "
            f"swarm member never runs in bypass. Nobody sits at its "
            f"terminal to see what it runs. Use acceptEdits: it writes the "
            f"package's owned files without asking, and anything outside "
            f"them stays refused.")
    raise SpecError(
        f"package '{pkg}': permission_mode {mode!r} is not one of "
        f"{', '.join(MEMBER_MODES)}")


def validate_spec(spec: dict[str, Any]) -> None:
    """Validate a parsed swarm spec in place; raise SpecError on any rule."""
    if not spec.get("goal"):
        raise SpecError("spec is missing 'goal'")
    packages = spec.get("packages")
    if not packages or not isinstance(packages, list):
        raise SpecError("spec is missing 'packages' (a non-empty list)")

    limits = spec.get("limits")
    if limits is not None:
        if not isinstance(limits, dict):
            raise SpecError("'limits' must be a mapping")
        spec = dict(spec)
        spec.pop("limits")
        spec.update(limits)

    max_sessions = spec.get("max_sessions", MAX_SESSIONS_LIMIT)
    if not isinstance(max_sessions, int) or max_sessions < 1:
        raise SpecError("max_sessions must be a positive integer")
    if max_sessions > MAX_SESSIONS_LIMIT:
        raise SpecError(
            f"max_sessions is {max_sessions}; the limit is "
            f"{MAX_SESSIONS_LIMIT} -- each member is a paid session with "
            f"its own worktree")
    n_members = 0
    scopes: list[tuple[str, str]] = []
    seen_names: set[str] = set()

    for pkg in packages:
        if not isinstance(pkg, dict):
            raise SpecError("every package must be a mapping")
        name = pkg.get("name")
        if not name or not isinstance(name, str):
            raise SpecError("every package needs a 'name'")
        if name in seen_names:
            raise SpecError(
                f"duplicate package name '{name}' -- status and merge "
                f"order would be ambiguous")
        seen_names.add(name)
        owned = pkg.get("owned")
        if not owned or not isinstance(owned, list):
            raise SpecError(
                f"package '{name}': missing 'owned' (a non-empty list of "
                f"write globs)")
        for glob in owned:
            _check_owned(glob, name)
            _check_protected(glob, name)
            scopes.append((name, glob))

        _check_mode(pkg.get("permission_mode"), name)

        roles = pkg.get("roles")
        if roles is None:
            # A package without roles is one builder: the common case.
            roles = {"builder": True}
        if not isinstance(roles, dict):
            raise SpecError(
                f"package '{name}': 'roles' must be a mapping "
                f"(role -> true)")
        for role in roles:
            if role not in VALID_ROLES:
                raise SpecError(
                    f"package '{name}': unknown role '{role}' "
                    f"(valid: {sorted(VALID_ROLES)})")
        n_members += len(roles)

    seen: dict[str, str] = {}
    for name, glob in scopes:
        for other_name, other in seen.items():
            if other_name != name and _glob_conflicts(glob, other):
                raise SpecError(
                    f"write scopes overlap: package '{other_name}' ({other}) "
                    f"and package '{name}' ({glob})")
        seen[name] = glob

    if n_members > max_sessions:
        raise SpecError(
            f"max_sessions is {max_sessions} but the spec declares "
            f"{n_members} member roles; raise max_sessions or cut packages")
