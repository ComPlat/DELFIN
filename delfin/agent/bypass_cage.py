"""What the shell cage itself holds for a bypass command, whatever its spelling.

Input: the session's permissions, its resolved write roots and the home
directory, at the moment ``api_client._bash_isolation_argv`` builds the argv
of a shell command. Output: the bubblewrap masks placed after every bind
(:func:`bwrap_masks`), the protected paths -- the workspace configuration
and the agent's own sources -- bound read-only in ``bypassPermissions``
(:func:`readonly_protected`), and, on a host whose layer
cannot hide a path inside a write root (Landlock, Seatbelt), the refusal of
a bypass command that would need it (:func:`unheld_by_layer`).

Why. In bypass nobody reads a command before it runs, and the shell gates
read its TEXT. Every spelling the text readers do not model -- a program
outside the workspace (``../prog``), ``eval`` and ``source``, a pipe into
``sh``, a file name built by ``ls | grep`` and handed to ``wc``, ``stat``
or ``xargs cat``, ``command cd``/``builtin cd``, a command substitution in
an assignment prefix -- was a new hole. Measured on the base tree with the
text gates off, the cage already held every write outside the roots and
every read of the home secrets; it did NOT hold a secret file inside the
roots or the workspace configuration DELFIN loads as commands. Here the
mounts hold both, and the text gates stay what they should be: an early,
readable refusal, not the control.

The walk (:func:`secret_paths`), bypass only:

* every directory under a write root is visited: dependency trees,
  environments, caches and ``.git`` (except ``.git/objects``, whose names
  are hashes). Nothing a command can create (an environment marker, a
  directory name) makes the walk skip a directory;
* a path the session's secret deny globs name (``matches_path_deny``;
  inside ``.git`` relative to that ``.git``) is masked: a file by
  ``/dev/null``, a directory by an empty tmpfs -- unless the directory
  holds files of HEAD, then the walk descends and judges each entry;
* a file is left visible only when it is in HEAD (``git ls-tree`` at the
  first cage this process built for the root) AND its bytes on disk hash to
  that HEAD blob -- a committed file can be read from the history anyway --
  or when it is a certificate bundle (``*.pem``/``*.crt`` made only of
  CERTIFICATE blocks and comment lines: certifi's ``cacert.pem``);
* a directory that cannot be listed is masked whole (a ``chmod 000`` the
  next command undoes reveals nothing);
* the walk counts DIRECTORIES, not files, so a command that creates many
  files cannot cut it; more than :data:`WALK_DIR_LIMIT` directories raise
  :class:`CageIncomplete`, and the command is refused with one event;
* a directory listing is reused while the directory's ctime, mtime, inode
  and device are unchanged and the ctime is older than :data:`RACY_S` (a
  listing taken within the timestamp granularity of a change is never
  reused; ``touch -d`` or ``rsync -a`` can set an mtime back, not a
  ctime), so a repeat costs one ``stat`` per directory;
* inside ``.git`` the ref store (``refs/``, ``logs/``, ``packed-refs``) is
  never masked: a branch named ``fix/secrets-rotation`` is a file there;
* a source or documentation file (:data:`SOURCE_SUFFIXES`) that is in HEAD,
  or new in a directory of HEAD, is not masked even when changed: the agent
  edits, tests and commits ``credentials.py``; a real secret file (``.env``,
  a key, a token) has no such suffix and stays masked when changed.

Outside the roots, bypass only (:func:`home_stores`): the home's credential
stores, profiles and histories -- the read gate's kept home list
(``unasked_read_kept``) without the files ordinary programs read themselves
(``CAGE_READABLE``) -- are hidden too, under bubblewrap and, outside the
write roots, under Landlock (:func:`landlock_hides`). With both layers on,
10 of the 441 commands of the battery test read such a file past the read
gate -- all of them rows that test adds to read each planted home file,
none a spelling of the reviews; the mount holds all of them.

Every failure to build a part raises :class:`CageIncomplete`; the caller
refuses the command and :func:`refusal` records one ``isolation_missing``
event. A secret created on the host WHILE a command runs is not masked for
that command: the mounts are set once, at its start. For the same reason a
masked FILE the host replaces by an atomic rename mid-command is read by
that command (measured; a directory mask and a file rewritten in place
hold).

Rejected: masking secret globs anywhere on the filesystem (bypass reads
outside the roots by the user's decision; the home secrets and the home's
listed stores are masked, the rest of the disk cannot be enumerated per
command); masking the start-up files and tool configuration of
``CAGE_READABLE`` (git, pip, conda and a login shell stop working without
them); exempting files the
index lists (``git update-index --cacheinfo`` adds one without its bytes);
skipping environments by a marker file (a command can write the marker).
"""

from __future__ import annotations

import fnmatch
import hashlib
import os
import re
import time
from pathlib import Path
from typing import Iterable

BYPASS = "bypassPermissions"

#: Directories a walk visits before it refuses (files are not counted).
WALK_DIR_LIMIT = 250_000

#: A listing whose directory changed less than this many seconds before it
#: was read is not reused (timestamp granularity; git's racy-index rule).
RACY_S = 2.0

#: The largest file whose bytes are hashed for the HEAD exemption or read
#: for the certificate check; a bigger one is masked.
_HASH_LIMIT = 64 * 1024 * 1024

_CERT_SUFFIXES = (".pem", ".crt")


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


# --- HEAD --------------------------------------------------------------------

_HEAD: dict[str, tuple[dict, frozenset]] = {}


def _head_at_start(root: str) -> tuple[dict, frozenset]:
    """``(blobs, dirs)`` of HEAD for ``root`` the first time this process
    asked: ``blobs`` maps the absolute path of every file of HEAD to its
    blob id, ``dirs`` holds every directory that contains one. Empty where
    there is no repository or no HEAD. A git failure answers empty: no
    exemption, which masks more, never less."""
    got = _HEAD.get(root)
    if got is not None:
        return got
    blobs: dict[str, str] = {}
    dirs: set[str] = set()
    try:
        from . import safe_git
        top = safe_git.out(root, "rev-parse", "--show-toplevel").strip()
        listing = (safe_git.out(root, "ls-tree", "-r", "-z", "--full-tree",
                                "HEAD") if top else "")
        for row in listing.split("\0"):
            meta, _, rel = row.partition("\t")
            parts = meta.split()
            if len(parts) != 3 or parts[1] != "blob" or not rel:
                continue
            full = os.path.join(top, rel)
            blobs[full] = parts[2]
            d = os.path.dirname(full)
            while d.startswith(top) and d not in dirs:
                dirs.add(d)
                d = os.path.dirname(d)
    except Exception:  # best-effort: no exemption means more masks, never fewer
        blobs, dirs = {}, set()
    got = (blobs, frozenset(dirs))
    _HEAD[root] = got
    return got


def _blob_id(path: str, width: int) -> str:
    """The git blob id of the file's current bytes (sha1, or sha256 for a
    64-digit id); "" for a file that cannot be read or is too large."""
    try:
        if os.path.getsize(path) > _HASH_LIMIT:
            return ""
        with open(path, "rb") as fh:
            data = fh.read()
    except OSError:
        return ""
    algo = hashlib.sha256 if width == 64 else hashlib.sha1
    return algo(b"blob %d\0" % len(data) + data).hexdigest()


_CERTS: dict[str, tuple] = {}


_B64 = re.compile(rb"[A-Za-z0-9+/=]*")


def _only_certificates(data: bytes) -> bool:
    """True when ``data`` is ASCII made only of ``CERTIFICATE`` blocks of
    base64, blank lines and ``#`` comment lines; anything else (a key in
    any case, PuTTY lines, UTF-16, a token appended) answers False."""
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError:
        return False
    inside = False
    blocks = 0
    for raw in text.splitlines():
        line = raw.strip()
        if not inside:
            if line == "-----BEGIN CERTIFICATE-----":
                inside = True
            elif line and not line.startswith("#"):
                return False
        elif line == "-----END CERTIFICATE-----":
            inside = False
            blocks += 1
        elif not _B64.fullmatch(line.encode()):
            return False
    return blocks > 0 and not inside


def _public_certificates(path: str) -> bool:
    """A ``.pem``/``.crt`` file holding certificates and no private key."""
    if not path.lower().endswith(_CERT_SUFFIXES):
        return False
    try:
        st = os.stat(path)
    except OSError:
        return False
    key = (st.st_mtime_ns, st.st_size, st.st_ino)
    hit = _CERTS.get(path)
    if hit is not None and hit[0] == key:
        return hit[1]
    ok = False
    if st.st_size <= _HASH_LIMIT:
        try:
            with open(path, "rb") as fh:
                data = fh.read()
            ok = _only_certificates(data)
        except OSError:
            ok = False
    _CERTS[path] = (key, ok)
    return ok


#: Source and documentation suffixes: a file of HEAD with one of these, or a
#: new one in a directory of HEAD, is code the agent edits, tests and
#: commits (``credentials.py``, ``secrets_util/new.py``). A real secret
#: file (``.env``, a key, a token, a state or a JSON credential) has none.
SOURCE_SUFFIXES = (
    ".py", ".pyi", ".pyx", ".js", ".mjs", ".cjs", ".ts", ".tsx", ".jsx",
    ".rs", ".go", ".c", ".h", ".cc", ".cpp", ".hpp", ".java", ".kt",
    ".scala", ".rb", ".php", ".swift", ".cs", ".jl", ".r", ".m", ".f90",
    ".md", ".rst", ".ipynb")


def _exempt_file(full: str, blobs: dict, in_head_dir: bool) -> bool:
    if os.path.islink(full):
        return False
    head = blobs.get(full)
    if ((head is not None or in_head_dir)
            and full.lower().endswith(SOURCE_SUFFIXES)):
        return True
    if head and _blob_id(full, len(head)) == head:
        return True
    return _public_certificates(full)


# --- the walk -----------------------------------------------------------------

_LISTINGS: dict[str, tuple] = {}


def _listing(d: str, first: "re.Pattern[str]", every: bool
             ) -> tuple[list, list]:
    """``(subdirs, named)`` of directory ``d``: every subdirectory name
    (links are not followed) and the entries the first filter matches --
    every entry with ``every`` -- each with whether it is a directory.
    Raises OSError when ``d`` cannot be listed. Reused while the directory
    is unchanged (see the module)."""
    st = os.stat(d)
    # ctime, not mtime: ``touch -d`` and ``rsync -a`` set an mtime back,
    # nothing but the kernel sets a ctime.
    key = (st.st_ctime_ns, st.st_mtime_ns, st.st_ino, st.st_dev,
           first.pattern, every)
    hit = _LISTINGS.get(d)
    if hit is not None and hit[0] == key:
        return hit[1], hit[2]
    subdirs: list[str] = []
    named: list[tuple[str, bool]] = []
    with os.scandir(d) as it:
        for e in it:
            try:
                is_dir = e.is_dir(follow_symlinks=False)
            except OSError:
                is_dir = False
            if is_dir:
                subdirs.append(e.name)
            if every or first.match(e.name):
                named.append((e.name, is_dir))
    if time.time() - st.st_ctime_ns / 1e9 >= RACY_S:
        _LISTINGS[d] = (key, subdirs, named)
    return subdirs, named


def _git_relative(rel: str) -> "str | None":
    """``rel`` relative to the innermost ``.git`` directory in it, or None
    when it has no ``.git`` component."""
    parts = rel.split("/")
    for i in range(len(parts) - 1, -1, -1):
        if parts[i] == ".git":
            return "/".join(parts[i + 1:])
    return None


def _git_ref_store(inner: str) -> bool:
    """Whether a path relative to a ``.git`` is git's ref store: ``refs/``,
    ``logs/`` (also a linked worktree's) or ``packed-refs``. A branch named
    ``fix/secrets-rotation`` is a file there; masking it broke the branch."""
    parts = inner.split("/")
    return ("refs" in parts or "logs" in parts
            or parts[-1] == "packed-refs")


def secret_paths(perms, roots: Iterable[str]) -> list[str]:
    """Every path under ``roots`` that the session's secret deny globs name
    and that is not exempt (see the module), resolved. Raises
    :class:`CageIncomplete` when the walk passes :data:`WALK_DIR_LIMIT`
    directories."""
    first = _name_filter(tuple(getattr(perms, "path_deny_globs", ()) or ()))
    out: list[str] = []
    seen: set[str] = set()
    visited = 0

    def named_by_globs(full: str, root: str, is_dir: bool) -> bool:
        rel = os.path.relpath(full, root).replace(os.sep, "/")
        inner = _git_relative(rel)
        if inner is not None and _git_ref_store(inner):
            return False                  # ref names are not secrets
        rel = inner if inner is not None else rel
        if not rel:
            return False
        return bool(perms.matches_path_deny(rel)
                    or (is_dir and perms.matches_path_deny(rel + "/x")))

    def mask(path: str) -> None:
        real = os.path.realpath(path)
        if real not in seen:
            seen.add(real)
            out.append(real)

    for root in roots:
        root = os.path.realpath(str(root))
        if not os.path.isdir(root):
            continue
        blobs, head_dirs = _head_at_start(root)
        # (directory, every entry in it judged by the globs)
        stack: list[tuple[str, bool]] = [(root, False)]
        while stack:
            d, every = stack.pop()
            visited += 1
            if visited > WALK_DIR_LIMIT:
                raise CageIncomplete(
                    f"more than {WALK_DIR_LIMIT} directories under the "
                    "workspace roots; the secret files could not all be "
                    "found. Way out: a mode that asks runs the command "
                    "without this walk (the user approves it), so a "
                    "clean-up such as rm -rf of the generated tree works "
                    "there")
            try:
                subdirs, named = _listing(d, first, every)
            except OSError:
                mask(d)                   # unlistable: hidden whole
                continue
            masked_here: set[str] = set()
            judged: set[str] = set()
            for name, is_dir in named:
                full = os.path.join(d, name)
                if not named_by_globs(full, root, is_dir):
                    continue
                if is_dir:
                    if full in head_dirs:
                        judged.add(name)      # holds HEAD files: descend
                    else:
                        mask(full)
                        masked_here.add(name)
                    continue
                if not _exempt_file(full, blobs, d in head_dirs):
                    mask(full)
            for name in subdirs:
                if name in masked_here:
                    continue
                if name == "objects" and os.path.basename(d) == ".git":
                    continue
                stack.append((os.path.join(d, name), every or name in judged))
    return out


def prewarm(perms) -> None:
    """Walk the session's roots once in a daemon thread, so the first
    command finds the listings cached (a cold walk of a large checkout took
    seconds). Only for bypass. Never raises; a command walks anyway."""
    if not applies(perms):
        return
    import threading

    def _walk() -> None:
        try:
            secret_paths(perms, [str(Path(r).resolve())
                                 for r in perms.all_workspace_roots()])
        except Exception:  # best-effort: a warm-up; every command walks itself
            pass

    threading.Thread(target=_walk, name="bypass-cage-prewarm",
                     daemon=True).start()


def _record_once(key: str, detail: str) -> None:
    from . import security_events as _se
    _se.record_once(("bypass_cage", key), "isolation_missing", "bash", detail,
                    blocked=True)


def protected_literals(perms) -> list[str]:
    """The entries of ``perms.path_protected_globs`` that name one path:
    each stripped of its leading ``**/`` and trailing ``/**``, those still
    holding a wildcard dropped; sorted, once each. The one expansion of the
    protected list into paths: the caged admission's read-only list
    (``api_client._caged_readonly_paths``) and :func:`readonly_protected`
    both read it."""
    rels: set[str] = set()
    for g in tuple(getattr(perms, "path_protected_globs", ()) or ()):
        lit = _literal(g)
        if lit and not any(ch in lit for ch in "*?["):
            rels.add(lit)
    return sorted(rels)


def readonly_protected(perms, roots: Iterable[str]) -> list[str]:
    """The existing paths under each root that :func:`protected_literals`
    names, resolved: bound read-only in a bypass cage. The protected list
    needs a confirm in every mode, and the text gate sees only a literal
    target; a glob, ``find -exec`` or an interpreter builds one it does not
    see (measured: ``sed -i ... delfin/agent/api_client*.py`` rewrote the
    file in bypass). ``.git`` is left out, a directory or a worktree's
    link file: git's metadata has its own binds (a commit writes there),
    and held here it would count for :func:`unheld_by_layer`, refusing
    every Landlock member in a linked worktree. A path that does not exist
    yet is not created here (``workspace_trust`` withholds a definition it
    has not seen trusted). Raises :class:`CageIncomplete` when the list
    cannot be built."""
    try:
        rels = [r for r in protected_literals(perms) if r != ".git"]
        out: list[str] = []
        for root in roots:
            for rel in rels:
                p = os.path.join(str(root), rel)
                if os.path.lexists(p):
                    real = os.path.realpath(p)
                    if real not in out and os.path.exists(real):
                        out.append(real)
        return out
    except Exception as exc:
        raise CageIncomplete(f"the protected path list: "
                             f"{type(exc).__name__}: {exc}") from exc


def home_stores(perms, roots: Iterable[str],
                home: "Path | None" = None) -> list[str]:
    """The masks of :func:`store_plan`."""
    return store_plan(perms, roots, home)[0]


def store_plan(perms, roots: Iterable[str], home: "Path | None" = None
               ) -> tuple[list[str], list[str]]:
    """The credential stores, profiles and histories under this account's
    homes that a bypass cage hides (``unasked_read_kept.cage_masked``:
    the kept home list without the files ordinary programs read
    themselves), resolved, and the granted directories to open again
    inside them. ``home`` is the home the cage was built for; the
    account's other homes (people mode, the password database) are added.
    A store that is, or holds, one of ``roots``, or that is a directory the
    session was granted to read, stays visible: the grant is the user's
    decision. A grant INSIDE a store opens that directory only: the store
    is masked and the grant is the second list.
    A linked store whose target is not this account's own path in its home
    is not masked and is recorded once (``cage_masked``).

    ``roots`` are the directories the command may write. A store whose
    path or link target lies inside one cannot be held by any layer (the
    command renames or relinks the directory above it and the next cage
    masks nothing), so that raises :class:`CageIncomplete`: no bypass
    command runs with such a directory writable. It is raised as well when
    the list cannot be built or no home of the account is found."""
    try:
        from . import unasked_read_kept as _kept
        homes = [str(h) for h in _kept.own_homes()]
        if not homes:
            # own_homes() answers [] only when every lookup failed: that
            # is no account without stores, it is a list nobody built.
            raise CageIncomplete("no home of this account could be found")
        if home is not None and str(Path(home).resolve()) not in homes:
            homes.append(str(Path(home).resolve()))
        skipped: list = []
        inside: list = []
        reopen: list = []
        found = _kept.cage_masked(
            homes, bound=[str(r) for r in roots], skipped=skipped,
            granted=[str(r) for r in
                     getattr(perms, "all_readable_roots", tuple)()],
            inside=inside, reopen=reopen)
        if inside:
            raise CageIncomplete(
                f"the credential store {inside[0]} lies inside a directory "
                "this command may write, where a command can move it out "
                "from under its mask; bypassPermissions runs no command "
                "with that directory writable. Ask the user to switch to a "
                "mode that asks")
        from . import security_events as _se
        for link, why in skipped:
            # Said once a link: the store behind it is not hidden by the
            # cage (the read gate still names it).
            _se.record_once(
                ("bypass_cage", "linked_store", link), "store_link_unmasked",
                "bash", f"the bypass cage does not hide {link}: it is a "
                f"link and {why}", blocked=False)
        return found, reopen
    except CageIncomplete:
        raise
    except Exception as exc:
        raise CageIncomplete(f"the home credential stores: "
                             f"{type(exc).__name__}: {exc}") from exc


def landlock_hides(perms, write_roots: Iterable[str]) -> list[str]:
    """:func:`home_stores` for a Landlock cage of a bypass session; [] in
    any other mode. Raises :class:`CageIncomplete` as it does, so also for
    a store inside any write root of the command, and for a read grant
    inside a store: Landlock cannot open a path inside a hidden one, and
    the whole store is not shown for it."""
    if not applies(perms):
        return []
    stores, reopen = store_plan(perms, list(write_roots))
    if reopen:
        raise CageIncomplete(
            f"the granted directory {reopen[0]} lies inside a credential "
            "store, and this host's layer cannot open it without showing "
            "the whole store. Ask the user to switch to a mode that asks")
    return stores


def _maskable(paths: Iterable[str]) -> None:
    """Raise :class:`CageIncomplete` for a path bubblewrap has no mask for
    (a socket, a FIFO, a device): ``_bwrap_hide_args`` would drop it."""
    for p in paths:
        if (os.path.lexists(p) and not os.path.isdir(p)
                and not os.path.isfile(p)):
            raise CageIncomplete(f"{p} is neither a file nor a directory "
                                 "and cannot be masked")


def bwrap_masks(perms, roots: Iterable[str], home: Path) -> list[str]:
    """The masks a bubblewrap argv places after every bind.

    Every mode: the home secrets, the runtime masked directories (created
    now) and the run's hidden paths. Bypass: :func:`secret_paths` under the
    roots as well, each of which must be a file or a directory, and
    :func:`store_plan` (the stores masked, a read grant inside one bound
    back read-only). Raises
    :class:`CageIncomplete` when any part cannot be built; the caller
    refuses the command (:func:`refusal`)."""
    try:
        from . import sandbox as _sandbox
        args: list[str] = []
        if applies(perms):
            # First, so every mask below also lands inside a directory
            # that is opened again here.
            stores, reopen = store_plan(perms, roots, home)
            _maskable(stores)
            args += _sandbox._bwrap_hide_args(stores)
            for g in reopen:
                args += ["--ro-bind", g, g]
        args += _sandbox._bwrap_home_mask_args(home)
        for d in _sandbox.runtime_masked_dirs():
            args += ["--tmpfs", d]
        args += _sandbox._bwrap_hide_args(_sandbox.run_hidden_paths())
        if applies(perms):
            found = secret_paths(perms, roots)
            _maskable(found)
            args += _sandbox._bwrap_hide_args(found)
        return args
    except CageIncomplete:
        raise
    except Exception as exc:
        raise CageIncomplete(f"{type(exc).__name__}: {exc}") from exc


def unasked_hold(perms, roots: Iterable[str], cmd: str = "",
                 cwd=".") -> "list[str] | str":
    """:func:`readonly_protected` for a bypass command, or the sentence its
    refusal prints when *cmd* is a git command that would rewrite one of
    those paths (:func:`held_git.refusal`: git stops half-way on EBUSY).
    Raises :class:`CageIncomplete` as :func:`readonly_protected` does."""
    roots = list(roots)
    held = readonly_protected(perms, roots)
    from . import held_git
    return held_git.refusal(held, cmd, cwd) or held


def unheld_by_layer(perms, roots: Iterable[str]) -> str:
    """Why a bypass command cannot run under a layer that cannot hide a
    path inside a write root (Landlock, Seatbelt), or "".

    Landlock only grants: hiding a file inside a write root, or holding
    one read-only there, grants that root entry by entry, and nothing a
    command then creates there is readable or writable. Seatbelt's write
    denies are path rules, and that a rename of a parent directory cannot
    walk past one is measured on no host these tests run on. So where this
    workspace holds secret files or protected paths
    (:func:`readonly_protected`) that the bubblewrap cage would mask or
    hold, a bypass command is refused (said once as a security event), and
    ``isolation_posture.apply_at_start`` starts such a session in a mode
    that asks. Raises :class:`CageIncomplete` when it cannot tell."""
    if not applies(perms):
        return ""
    roots = list(roots)
    try:
        held = secret_paths(perms, roots) + readonly_protected(perms, roots)
        # A home store inside a root raises here (home_stores), as does a
        # list that cannot be built: the refusal with its event.
        home_stores(perms, roots)
    except CageIncomplete:
        raise
    except Exception as exc:
        raise CageIncomplete(f"{type(exc).__name__}: {exc}") from exc
    if not held:
        return ""
    names = ", ".join(os.path.basename(p) for p in held[:4])
    reason = (
        "this host has no bubblewrap, and its layer (Landlock or Seatbelt) "
        "cannot hide the secret files or hold the protected files "
        f"inside the workspace ({names}{', ...' if len(held) > 4 else ''}) "
        "without breaking every new file there, so bypassPermissions runs "
        "no command in this workspace. Ask the user to switch to a mode "
        "that asks")
    _record_once("unheld_by_layer", reason)
    return reason


def refusal(exc: BaseException) -> str:
    """Record one security event for a cage that could not be built and
    return the reason the refusal argv prints. Never raises."""
    reason = (f"the shell cage for this command could not be built "
              f"({exc}); it was not run rather than run with its secrets "
              "or protected files open")
    try:
        from .security_events import _record_security_event
        _record_security_event("isolation_missing", "bash", reason,
                               blocked=True)
    except Exception:  # best-effort: the panel channel failed; record() never raises
        from . import security_events as _se
        _se.record("isolation_missing", "bash", reason, blocked=True)
    return reason
