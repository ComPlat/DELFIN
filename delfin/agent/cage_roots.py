"""The data roots an agent cage hides, defined once for every cage.

Input: the account's home directories, the person's own settings
(``agent.swarm.hidden_roots``, read raw through ``gate_ratchet.person_setting``
and never written) and, for :func:`complement`, the paths a cage keeps.
Output: resolved absolute paths. Read by the swarm launcher (a member's
``DELFIN_CAGE_HIDE``, ``swarm/launch.py``), by the branch cage
(``swarm/branch_cage.py``) and by the member shell cage.

Why. Both cages bound ``/`` read-only and masked a list of known secrets
under ``$HOME``. Everything not on that list stayed readable: the SQC queue
data with its held-out acceptance gate (``~/sqc_data``), the SQC keys
(``~/.sqc``), drafts, other sessions' scratch trees and held-out stores under
``/schwarm/tmp``, a sibling member's worktree. A list of what to hide is
never complete; a list of what to keep is. So the rule is default-deny: a
cage sees its own worktree, the environments and tools it runs with, and
the system paths -- and of the roots named here only what it binds back.

* :data:`DEFAULT_HIDDEN_ROOTS`: the roots hidden on every host that has them;
  ``agent.swarm.hidden_roots`` in the person's own file can only ADD to it
  (absolute paths or ``~``-paths; anything else is ignored, never read as
  "hide less");
* :func:`deny_roots`: the homes plus the hidden roots, fewest entries (one
  beneath another is covered by it);
* :func:`complement`: for a cage that can only MASK after its binds (the
  member cage's ``DELFIN_CAGE_HIDE``), every path under the given roots that
  is neither a kept path nor on the way to one -- the same default-deny,
  spelled as masks.

Never raises: a part that cannot be read is left out of the keep side
(which hides more), never out of the hide side.
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Iterable

from delfin.common.paths import is_within as _under

#: Roots every cage hides where they exist: the SQC queue data, keys, drafts
#: and cross-check tree, the shared scratch disk (held-out stores, other
#: sessions' data). The waves root's operator directories are added from
#: their one definition (:func:`operator_roots`).
DEFAULT_HIDDEN_ROOTS: tuple[str, ...] = (
    "~/sqc_data", "~/.sqc", "~/draft_SQC", "~/sqc-xc",
    "/schwarm", "/schwarm/tmp",
)

#: The most entries :func:`complement` returns before it stops descending
#: and hides the rest whole (a kept path below then stays hidden: the cage
#: fails closed, the caller sees its command fail, nothing is exposed). The
#: list travels in one environment string (``DELFIN_CAGE_HIDE``), which the
#: kernel caps at 128 KiB: 2000 paths of ~50 characters stay below it.
COMPLEMENT_LIMIT = 2000


def _real(p) -> str:
    return os.path.realpath(os.path.expanduser(str(p)))


#: Where the host keeps copies of the account homes, one folder per account
#: name (``<base>/<name of the home>``): a backup replica of /home owned by
#: the account is as readable to its cages as the home itself, secrets
#: included. ``agent.swarm.home_copies`` can only add bases.
DEFAULT_HOME_COPIES: tuple[str, ...] = ("/storage/home_replica",)


def configured(key: str = "hidden_roots") -> list[str]:
    """``agent.swarm.<key>`` (``hidden_roots`` or ``home_copies``) of the
    person's own file: the string entries that are absolute or start with
    ``~``. Anything else (a non-list, a relative entry) adds nothing; the
    defaults stay."""
    try:
        from delfin.agent.swarm import gate_ratchet
        raw = gate_ratchet.person_setting(key)
    except Exception:
        return []
    if not isinstance(raw, (list, tuple)):
        return []
    return [str(e) for e in raw if isinstance(e, str) and e.strip()
            and (e.strip().startswith("~") or os.path.isabs(e.strip()))]


def operator_roots() -> list[str]:
    """The waves root's operator directories, from the one definition every
    member cage already hides (``launch.operator_paths``: ``.operator``,
    ``ops``, ``reviews`` and ``agent.swarm.operator_dirs`` under
    ``waves_root``). Those keys are gate names, so they are read, like
    ``wave.settings`` reads them, from the person's own file alone -- raw,
    never through ``load_settings``, which writes the file back. Empty with
    ``hide_ops: false``, the person's switch for exactly these."""
    try:
        from delfin.agent.swarm import gate_ratchet, launch, wave
        own = gate_ratchet.person_swarm()
        cfg = {k: own.get(k, wave._DEFAULTS.get(k)) for k in
               ("waves_root", "hide_ops", "operator_dirs") if k in own or k in wave._DEFAULTS}
        if cfg.get("hide_ops") is False:
            return []
        base = Path(str(cfg.get("waves_root") or "~/delfin-waves")).expanduser()
        return [str(p) for p in launch.operator_paths(cfg, base)]
    except Exception:
        return []


def home_copies() -> list[str]:
    """Each account home's copy under every base of :data:`DEFAULT_HOME_COPIES`
    and ``agent.swarm.home_copies``: ``<base>/<name of the home>`` for each
    of :func:`account_homes` (no fixed account name)."""
    return [os.path.join(os.path.expanduser(b), os.path.basename(h.rstrip("/")))
            for b in (*DEFAULT_HOME_COPIES, *configured("home_copies"))
            for h in account_homes()]


def hidden_roots(extra: Iterable[str] = ()) -> list[str]:
    """:data:`DEFAULT_HIDDEN_ROOTS`, :func:`operator_roots`,
    :func:`home_copies`, :func:`configured` and ``extra``: existing paths,
    resolved, once each. Never ``/``."""
    out: list[str] = []
    for e in (*DEFAULT_HIDDEN_ROOTS, *operator_roots(), *home_copies(), *configured(), *extra):
        try:
            r = _real(str(e).strip())
        except (OSError, ValueError):
            continue
        if r != "/" and os.path.isabs(r) and os.path.exists(r) and r not in out:
            out.append(r)
    return out


def minimal(paths: Iterable[str]) -> list[str]:
    """``paths`` without the entries that lie beneath another entry."""
    ps = list(dict.fromkeys(paths))
    return [p for p in ps if not any(q != p and _under(p, q) for q in ps)]


def deny_roots(homes: Iterable[str], extra: Iterable[str] = ()) -> list[str]:
    """The homes and :func:`hidden_roots`, fewest entries, in that order."""
    return minimal([*[_real(h) for h in homes], *hidden_roots(extra)])


def nested_roots(trees: Iterable[str], homes: Iterable[str]) -> list[str]:
    """The :func:`hidden_roots` that lie under one of ``homes`` without being
    one of ``trees`` (``~/sqc_data`` under the home's tmpfs): a cage that
    replaced the trees masks these again after a bind that brings one back,
    and binds nothing writable inside one. A root under a data-root tree
    (``/schwarm/tmp`` under ``/schwarm``) is not one: that tree hides it
    whole, and what is bound into it is there by name (a worktree)."""
    ts, hs = list(trees), [_real(h) for h in homes]
    return [r for r in hidden_roots() if r not in ts and any(_under(r, h) for h in hs)]


def account_homes() -> list[str]:
    """The account's home directories: ``$HOME`` and the passwd entry's
    home, resolved, once each. Never ``/``."""
    out: list[str] = []
    cands = [str(Path.home())]
    try:
        import pwd
        cands.append(pwd.getpwuid(os.getuid()).pw_dir)
    except (ImportError, KeyError, OSError):
        pass
    for c in cands:
        r = _real(c)
        if r != "/" and os.path.isdir(r) and r not in out:
            out.append(r)
    return out


#: The variable the swarm launcher sets for a member's agent process
#: (``wave._launch``): where it is set, the shell cage's default-deny of the
#: homes applies (:func:`bwrap_deny`). A command in the cage cannot change
#: its agent's environment.
MEMBER_ENV = "DELFIN_SWARM_RUN"


def home_readable(homes: Iterable[str]) -> list[str]:
    """The home files a command of ordinary work reads for itself and that
    hold no credential: ``unasked_read_kept.CAGE_READABLE`` (shell start-up
    files and their drop-ins, the configuration of git, pip and conda) under
    each of ``homes``. What of them a run hides (``~/.delfin``, the waves
    root's ``ops``) is masked again after the binds (``DELFIN_CAGE_HIDE``)."""
    from delfin.agent.unasked_read_kept import CAGE_READABLE
    return [os.path.join(h, rel) for h in homes for rel in CAGE_READABLE]


def bind_back(paths: Iterable[str], trees: Iterable[str]) -> list[str]:
    """The entries of ``paths`` a cage that replaced ``trees`` by a fresh
    tmpfs binds back read-only: existing directories and regular files that
    lie under a tree and hold none, resolved, shallow first."""
    ts = list(trees)
    out: list[str] = []
    for p in paths:
        try:
            r = _real(p)
            if not (os.path.isdir(r) or os.path.isfile(r)):
                continue
        except (OSError, ValueError):
            continue
        if (r not in out and any(_under(r, t) for t in ts)
                and not any(_under(t, r) for t in ts)):
            out.append(r)
    return sorted(out, key=lambda q: q.rstrip("/").count("/"))


def complement(roots: Iterable[str], keep: Iterable[str],
               limit: int = COMPLEMENT_LIMIT) -> list[str]:
    """Every path under ``roots`` to mask so that only ``keep`` (and the
    directories on the way to it) stays: a root holding no kept path is one
    entry; a root holding one is replaced by its entries, each judged the
    same way. A kept path that is a root, or holds one, leaves that root
    unmasked. Symbolic links are not entries of their own: the walk reaches
    what they point to where it lies under a root. An entry that cannot be
    listed is masked whole. More than ``limit`` entries: the rest is masked
    whole (see :data:`COMPLEMENT_LIMIT`)."""
    keep = [k for k in dict.fromkeys(_real(k) for k in keep) if k != "/"]
    out: list[str] = []
    stack = [r for r in reversed(minimal(_real(r) for r in roots))]
    while stack:
        d = stack.pop()
        # Both sides are real paths already (``_real``, and every entry the
        # walk adds is a non-link entry of a real directory): compared as
        # text, not resolved again -- the walk visits thousands of entries.
        if any(d == k or d.startswith(k.rstrip("/") + "/") for k in keep):
            continue                          # kept whole
        inside = [k for k in keep if k.startswith(d.rstrip("/") + "/")]
        if not inside or len(out) + len(stack) >= limit:
            out.append(d)
            continue
        try:
            entries = sorted(os.scandir(d), key=lambda e: e.name, reverse=True)
        except OSError:
            out.append(d)
            continue
        kids = []
        for e in entries:
            try:
                if e.is_symlink():
                    continue
            except OSError:
                pass
            kids.append(e.path)
        # Descend only while the whole answer stays within ``limit``: every
        # entry pushed is one more mask, so a directory with more entries than
        # the rest of the limit is masked whole (its kept path with it).
        if len(out) + len(stack) + len(kids) > limit:
            out.append(d)
            continue
        stack.extend(kids)
    return out


def bwrap_deny(keep: Iterable[str]) -> tuple[list[str], list[str]]:
    """The default-deny of a swarm member's bubblewrap shell cage, which
    binds ``/`` read-only: ``(head, tail)``; both empty outside a member
    (:data:`MEMBER_ENV` unset). ``head`` goes right after the ``/`` bind: a
    fresh tmpfs over each of :func:`deny_roots` of :func:`account_homes`
    (one under ``/tmp`` is behind the cage's fresh ``/tmp`` already), then
    ``keep`` and :func:`home_readable` bound back read-only
    (:func:`bind_back`). Every later bind and mask comes after it and holds
    as before. ``tail`` goes after the last bind: each tmpfs remounted
    read-only. Raises when a part cannot be read; the caller refuses the
    command."""
    if not str(os.environ.get(MEMBER_ENV) or "").strip():
        return [], []
    homes = account_homes()
    trees = [t for t in deny_roots(homes) if not _under(t, "/tmp")]
    head: list[str] = []
    for t in trees:
        head += ["--tmpfs", t]
    for p in bind_back([*_programs_only(keep, homes), *home_readable(homes)], trees):
        head += ["--ro-bind", p, p]
    return head, [a for t in trees for a in ("--remount-ro", t)]


#: What of a home's user prefix (``~/.local``) a command runs with: its
#: programs and their libraries. The rest of it (``share``, ``state``) is the
#: XDG data and state of every application -- stores, not programs.
USER_PREFIX_PARTS = ("bin", "lib", "lib64")


def _programs_only(keep: Iterable[str], homes: Iterable[str]) -> list[str]:
    """``keep`` with each home's ``.local`` (granted whole when its ``bin``
    is on PATH) replaced by :data:`USER_PREFIX_PARTS` of it."""
    local = {os.path.join(h, ".local") for h in homes}
    out: list[str] = []
    for k in keep:
        r = _real(k)
        out += [os.path.join(r, part) for part in USER_PREFIX_PARTS] if r in local else [r]
    return out
