"""What the bubblewrap cage itself holds for a shell command, whatever its spelling.

Input: the session's permissions, its resolved write roots and the home
directory, at the moment ``api_client._bash_isolation_argv`` builds a
bubblewrap argv. Output: the mount arguments placed after every bind
(:func:`bwrap_masks`) and, in ``bypassPermissions``, the workspace
configuration bound read-only (:func:`readonly_configs`).

Why. In bypass nobody reads a command before it runs, and the shell gates
read its TEXT. Every spelling the text readers do not model -- a program
outside the workspace (``../prog``), ``eval`` and ``source``, a pipe into
``sh``, a file name built by ``ls | grep`` and handed to ``wc``, ``stat``
or ``xargs cat``, a ``command cd``/``builtin cd``, a command substitution
in an assignment prefix -- was a new hole. Measured on the base tree with
the text gates switched off, the cage already held every write outside the
roots and every read of the home secrets; it did NOT hold a secret file
inside the roots (``.env``, ``*.key``, ``*.pem``, ``id_rsa``, ``.ssh``,
the rest of the secret deny globs) or the workspace configuration DELFIN
loads as commands (``.delfin/settings.json`` and its siblings). With the
gates on, four of those spellings still read a workspace ``.env`` and a
pipe into ``sh`` rewrote ``.delfin/settings.json``. Here the mounts make
both impossible, so the text gates stay what they should be: an early,
readable refusal, not the control.

Semantics, all of it bypass-only except the first item:

* every mode: the home secret masks (``sandbox._bwrap_home_mask_args``),
  the runtime masked directories and the run's hidden paths, as before --
  but a failure to build them now raises (:class:`CageIncomplete`) instead
  of starting the command with secrets unmasked;
* bypass: every path under a write root that the session's secret deny
  globs (``KitToolPermissions.matches_path_deny``) name is masked: a file
  by ``/dev/null``, a directory by an empty tmpfs (``sandbox._bwrap_hide_args``,
  the one mask builder). ``.git`` is never descended into or masked;
  installed environments (``site-packages``, a prefix holding
  ``pyvenv.cfg`` or ``conda-meta``) and caches are skipped, because a
  certificate bundle in them is not a secret and masking it breaks TLS;
* bypass: a file git tracked in that root when this process first built a
  cage for it is not masked. A tracked file is part of the repository
  (``delfin/agent/credentials.py``, a shipped ``paper_2026.env``), and
  masking it broke imports and tests. The set is taken once per root and
  process, so a file the agent adds later (``git add -f``) does not earn
  the exemption;
* bypass: the existing workspace configuration under ``.delfin`` that the
  protected globs name is bound read-only (through the caller's
  ``_caged_ro`` binds and pins, the same route the caged admission uses).

Cost, measured on this repository (7,600 entries): the walk takes about
40 ms per command; ``git ls-files`` once per root and process. The walk
stops after :data:`WALK_LIMIT` entries; the masks found so far are applied
and one security event says the walk was cut (a workspace that large is
rare and is listed under residual risks).

Rejected: masking every secret glob anywhere on the filesystem (bypass
reads outside the roots by the user's decision; the home secrets are
masked, the rest of the disk cannot be enumerated per command); masking a
tracked file (cost function, protects nothing the repository does not
already hold); refusing the command when the walk is cut (a workspace at a
large directory would refuse every command).
"""

from __future__ import annotations

import fnmatch
import os
import re
from pathlib import Path
from typing import Iterable

BYPASS = "bypassPermissions"

#: Entries a walk visits before it stops (one event says so).
WALK_LIMIT = 200_000

#: Directory names never descended into: git's own store (git needs it, and
#: it is held by its own binds), dependency trees and caches.
_PRUNE = frozenset({
    ".git", "node_modules", "__pycache__", ".mypy_cache", ".pytest_cache",
    ".ruff_cache", ".tox", ".nox", "site-packages", "dist-packages",
})

#: A directory holding one of these is an installed environment: skipped.
_ENV_MARKERS = ("pyvenv.cfg", "conda-meta")

#: The configuration DELFIN reads from a workspace as commands or trust.
_CONFIG_HEAD = ".delfin"


class CageIncomplete(RuntimeError):
    """A part of the cage could not be built; the command must not run."""


def applies(perms) -> bool:
    """True for a bypassPermissions session (swarm members included: their
    cage is this one, inside their own)."""
    return str(getattr(perms, "mode", "") or "") == BYPASS


def _literal(glob: str) -> str:
    g = str(glob)
    while g.startswith("**/"):
        g = g[3:]
    if g.endswith("/**"):
        g = g[:-3]
    return g


def _name_filter(globs: Iterable[str]) -> "re.Pattern[str]":
    """One case-insensitive pattern over the last component of every glob:
    a cheap first test per entry; the full glob test follows."""
    names = sorted({_literal(g).rsplit("/", 1)[-1] for g in globs})
    names = [n for n in names if n and n not in ("*", "**", ".git")]
    if not names:
        return re.compile(r"(?!)")
    return re.compile("|".join(fnmatch.translate(n) for n in names),
                      re.IGNORECASE)


_TRACKED: dict[str, frozenset] = {}


def _tracked_at_start(root: str) -> frozenset:
    """The files git tracked in ``root`` the first time this process asked,
    as resolved absolute paths. Empty for a directory that is not in a
    repository. Raises nothing silently: a git failure means "no
    exemption", which masks more, never less."""
    got = _TRACKED.get(root)
    if got is not None:
        return got
    paths: set[str] = set()
    try:
        from . import safe_git
        top = safe_git.out(root, "rev-parse", "--show-toplevel").strip()
        if top:
            listing = safe_git.out(root, "ls-files", "-z", "--full-name")
            for rel in listing.split("\0"):
                if rel:
                    paths.add(os.path.realpath(os.path.join(top, rel)))
    except Exception:  # best-effort: no exemption means more masks, never fewer
        paths = set()
    got = frozenset(paths)
    _TRACKED[root] = got
    return got


def _is_env_prefix(path: str) -> bool:
    return any(os.path.exists(os.path.join(path, m)) for m in _ENV_MARKERS)


def secret_paths(perms, roots: Iterable[str]) -> list[str]:
    """Every path under ``roots`` that the session's secret deny globs name,
    resolved: directories whole (their contents are not listed), files one
    by one. Tracked files (:func:`_tracked_at_start`) are left out. Never
    follows a link to a directory. The walk is capped at
    :data:`WALK_LIMIT` entries; when it is cut, one security event says
    so and what was found is returned."""
    globs = tuple(getattr(perms, "path_deny_globs", ()) or ())
    first = _name_filter(globs)
    out: list[str] = []
    seen: set[str] = set()
    visited = 0
    cut = ""
    for root in roots:
        root = os.path.realpath(str(root))
        if not os.path.isdir(root):
            continue
        tracked = _tracked_at_start(root)
        stack = [root]
        while stack:
            d = stack.pop()
            try:
                it = os.scandir(d)
            except OSError:
                continue
            with it:
                for e in it:
                    visited += 1
                    if visited > WALK_LIMIT:
                        cut = root
                        break
                    name = e.name
                    if name in _PRUNE:
                        continue
                    try:
                        is_dir = e.is_dir(follow_symlinks=False)
                    except OSError:
                        is_dir = False
                    if first.match(name):
                        rel = os.path.relpath(e.path, root).replace(os.sep, "/")
                        named = (perms.matches_path_deny(rel)
                                 or (is_dir and perms.matches_path_deny(
                                     rel + "/x")))
                        real = os.path.realpath(e.path)
                        if (named and real not in tracked
                                and real not in seen):
                            seen.add(real)
                            out.append(real)
                            continue
                    if is_dir and not _is_env_prefix(e.path):
                        stack.append(e.path)
            if cut:
                break
        if cut:
            break
    if cut:
        _record_once(
            "cage_walk_cut",
            f"the secret-file walk of {cut} stopped after {WALK_LIMIT} "
            "entries; secret files beyond it are held by the shell gates "
            "only for this command")
    return out


def _record_once(key: str, detail: str) -> None:
    from . import security_events as _se
    _se.record_once(("bypass_cage", key), "isolation_missing", "bash", detail,
                    blocked=False)


def readonly_configs(perms, roots: Iterable[str]) -> list[str]:
    """The existing workspace configuration under ``.delfin`` (and
    ``.delfin_settings.json``) that the protected globs name, under each
    root, resolved. These are bound read-only in a bypass cage; one that
    does not exist yet is not created here (``workspace_trust`` withholds
    a definition it has not seen trusted)."""
    rels: set[str] = set()
    for g in tuple(getattr(perms, "path_protected_globs", ()) or ()):
        lit = _literal(g)
        if (lit and not any(ch in lit for ch in "*?[")
                and lit.split("/", 1)[0].startswith(_CONFIG_HEAD)):
            rels.add(lit)
    out: list[str] = []
    for root in roots:
        for rel in sorted(rels):
            p = os.path.join(str(root), rel)
            if os.path.lexists(p):
                real = os.path.realpath(p)
                if real not in out and os.path.exists(real):
                    out.append(real)
    return out


def bwrap_masks(perms, roots: Iterable[str], home: Path) -> list[str]:
    """The masks a bubblewrap argv places after every bind.

    Every mode: the home secrets, the runtime masked directories (created
    now) and the run's hidden paths. Bypass: :func:`secret_paths` under the
    roots as well. Raises :class:`CageIncomplete` when any part cannot be
    built; the caller refuses the command (:func:`refusal`)."""
    try:
        from . import sandbox as _sandbox
        args = list(_sandbox._bwrap_home_mask_args(home))
        for d in _sandbox.runtime_masked_dirs():
            args += ["--tmpfs", d]
        args += _sandbox._bwrap_hide_args(_sandbox.run_hidden_paths())
        if applies(perms):
            args += _sandbox._bwrap_hide_args(secret_paths(perms, roots))
        return args
    except CageIncomplete:
        raise
    except Exception as exc:
        raise CageIncomplete(f"{type(exc).__name__}: {exc}") from exc


def refusal(exc: BaseException) -> str:
    """Record one security event for a cage that could not be built and
    return the reason the refusal argv prints."""
    from .security_events import _record_security_event
    reason = (f"the bubblewrap cage for this command could not be built "
              f"({exc}); it was not run rather than run with its secrets "
              "or protected files open")
    _record_security_event("isolation_missing", "bash", reason, blocked=True)
    return reason
