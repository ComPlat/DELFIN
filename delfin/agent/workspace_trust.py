"""Per-directory trust for executable definitions a WORKSPACE supplies.

A repository the user merely CHECKS OUT must not be able to run code.
Two kinds of file inside a workspace are executable configuration:

``<ws>/.delfin/settings.json`` and ``<ws>/.delfin/settings.local.json``
    hook commands. Run through a shell with the parent environment, on
    every prompt and every tool call, outside the permission gate and
    outside filesystem isolation.

``<ws>/.delfin/mcp_servers.json``
    MCP server definitions. Spawned with the parent environment while
    the tool surface is being ASSEMBLED -- before the model emits a
    token and before any consent -- and then answer every call routed
    to them.

Before this module the only question asked of such a file was "is this
a REGISTERED OFFICE folder?". Every other directory was honoured, which
includes one cloned five seconds ago. Three earlier fixes closed single
instances of that class (a project MCP entry hijacking a builtin, a
locked scope contributing hooks, a workspace status line running a
command). The class stays open for as long as the question is "what
kind of folder is this?" instead of "did the user say they trust this
one?".

This module asks the second question, once, in one place:

* **Untrusted is the default, and it is not silent.** ``gate()`` reports
  how many definitions of which kind were withheld, from which file,
  and how to trust them. A guard the user cannot see is one they will
  work around.
* **Only the user grants trust.** ``trust_workspace`` refuses any actor
  but ``"user"``. Nothing in the tool path may call it -- a model that
  can grant itself trust has not been gated, only delayed.
* **Per directory, no inheritance.** The key is the RESOLVED absolute
  path and nothing else. A trusted parent does not vouch for a child, a
  child does not vouch for a parent, a sibling vouches for nobody. A
  monorepo of vendored dependencies is the case that makes inheritance
  wrong: trusting the checkout would trust every subdirectory in it.
* **Content-bound.** What was trusted is a digest of the definitions,
  not merely the path. A directory trusted last week whose hook command
  changed today is a NEW decision -- ``git pull`` is precisely how the
  payload arrives.
* **Recorded outside the workspace.** A workspace cannot vouch for
  itself, so the record lives in ``~/.delfin/trusted_workspaces.json``.

Symlinks resolve, deliberately: trust is a statement about a directory
on disk, and a link is a second name for one. Both the grant and the
check resolve, so they agree; a moved directory therefore LOSES its
trust, because the only handle we have on identity is the path, and a
directory that moved is one the user should look at again.

A settings file inside the workspace that is itself a link OUT of the
workspace is refused outright, trusted or not: what the user reviewed
would not be what the loader reads.

Adding a third kind
-------------------
Register it here. Loaders must ask ``gate()`` for the paths they may
read rather than building their own -- that is what stops a fourth kind
from forgetting to ask, and ``tests/test_a_checked_out_repository_
cannot_run_commands.py`` fails when a loader reads a path this module
does not know about.
"""

from __future__ import annotations

import hashlib
import json
import os
import threading
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable


KIND_HOOKS = "hooks"
KIND_MCP_SERVERS = "mcp_servers"
KIND_SKILLS = "skills"
KIND_COMMANDS = "commands"
KIND_REMOTE_TRIGGER = "remote_trigger"

_STORE_VERSION = 1

# Who may grant trust. A single value, checked rather than documented:
# every other caller -- a tool, a hook, a model-emitted command -- is a
# path by which the thing being gated grants itself the gate.
ACTOR_USER = "user"


# ---------------------------------------------------------------------------
# Kinds
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Kind:
    """One family of executable definitions a workspace can supply.

    ``relative_paths`` is the whole answer to "which files inside a
    workspace does this kind live in": the loader asks for them instead
    of spelling them out, so a new file cannot be added at the loader
    and forgotten at the guard -- which is how ``settings.local.json``
    came to be read by the hook loader and missing from the protected
    globs.
    """

    name: str
    relative_paths: tuple[str, ...]
    # Singular noun for the notice, e.g. "hook command".
    noun: str
    # What the user types to grant trust for this kind.
    grant_command: str
    # The executable part of one parsed settings file. Everything else
    # (formatting, unrelated keys, a ``_meta`` timestamp) is excluded so
    # trust survives edits that cannot execute anything.
    extract: Callable[[dict], Any]
    # How many definitions the extracted part contains -- what would
    # actually execute if the file were honoured. This is the number in the
    # notice, so a definition that is switched off does not appear in it.
    count: Callable[[Any], int]
    # How many the file *names*, switched off or not. A different question
    # from ``count`` and the one that decides whether the file says anything
    # at all: a file whose only entry disables a built-in server executes
    # nothing and is still a statement. Defaults to ``count``, which is right
    # wherever a kind has no way to say "do not".
    declares: Callable[[Any], int] | None = None
    # For a kind that is a DIRECTORY rather than one JSON file: given the
    # absolute path and the workspace root, return the extracted part
    # (JSON-serialisable; it is what the digest covers). Replaces
    # ``extract(_read_json(path))`` for that kind.
    read: Callable[[Path, Path], Any] | None = None
    # One line about the extracted part for the notice (the webhook's
    # destination host). It must never carry a credential.
    describe: Callable[[Any], str] | None = None
    # Files that are the USER's own when a workspace path resolves to them
    # (the workspace is ``~``): not a workspace layer, so not offered.
    user_files: Callable[[], tuple[Path, ...]] | None = None


def _extract_hooks(raw: dict) -> Any:
    obj = raw.get("hooks")
    return obj if isinstance(obj, dict) else None


def _count_hooks(extracted: Any) -> int:
    if not isinstance(extracted, dict):
        return 0
    total = 0
    for entries in extracted.values():
        if not isinstance(entries, list):
            continue
        for entry in entries:
            if not isinstance(entry, dict):
                continue
            cmds = entry.get("hooks")
            if isinstance(cmds, list):
                total += sum(1 for c in cmds if isinstance(c, dict))
    return total


def _extract_servers(raw: dict) -> Any:
    obj = raw.get("servers")
    return obj if isinstance(obj, dict) else None


def _count_servers(extracted: Any) -> int:
    if not isinstance(extracted, dict):
        return 0
    return sum(1 for cfg in extracted.values()
               if isinstance(cfg, dict) and cfg.get("enabled", True))


def _declared_servers(extracted: Any) -> int:
    """How many servers the file names, switched off or not.

    Not the same number as :func:`_count_servers`, and the difference is a
    whole feature: ``{"delfin-tools": {"enabled": false}}`` runs nothing and
    says something -- it turns a built-in server off, which is a tightening a
    project is entitled to. Counted as nothing, the file was dropped as
    empty and the server it disabled came back on.
    """
    if not isinstance(extracted, dict):
        return 0
    return sum(1 for cfg in extracted.values() if isinstance(cfg, dict))


_KINDS: dict[str, Kind] = {}
_KINDS_LOCK = threading.Lock()


def register_kind(kind: Kind) -> None:
    with _KINDS_LOCK:
        _KINDS[kind.name] = kind


def kinds() -> tuple[Kind, ...]:
    with _KINDS_LOCK:
        return tuple(_KINDS[name] for name in sorted(_KINDS))


def get_kind(name: str) -> Kind:
    with _KINDS_LOCK:
        try:
            return _KINDS[name]
        except KeyError:
            raise KeyError(
                f"unknown workspace-trust kind {name!r}; "
                f"register it in workspace_trust"
            ) from None


def _read_skills(path: Path, root: Path) -> Any:
    """``[[relative path, sha256 of content], ...]`` of every skill file in
    ``<ws>/.delfin/skills`` the loader would read, sorted. A file that
    resolves outside the workspace is left out: the loader refuses it
    too, so it is neither trusted nor read."""
    from .skills import is_user_skill_dir, skill_files_in
    if is_user_skill_dir(path):
        # The user's own directory (workspace == home): offers nothing.
        return []
    out: list[list[str]] = []
    for f in skill_files_in(path, root):
        try:
            data = f.read_bytes()
        except OSError:
            continue
        out.append([f.relative_to(root).as_posix(),
                    hashlib.sha256(data).hexdigest()])
    return sorted(out)


def _count_skills(extracted: Any) -> int:
    return len(extracted) if isinstance(extracted, list) else 0


def _read_commands(path: Path, root: Path) -> Any:
    """``[[relative path, sha256 of content], ...]`` of every command file in
    ``<ws>/.delfin/commands`` the loader would read, sorted.

    The same shape as ``_read_skills``, because it answers the same two
    questions: which files the loader reads, and whether any of them
    changed since the user looked. A file that resolves outside the
    workspace is left out -- the loader refuses it too."""
    from .slash_commands import command_files_in, is_user_command_dir
    if is_user_command_dir(path):
        # The user's own directory (workspace == home): offers nothing.
        return []
    out: list[list[str]] = []
    for f in command_files_in(path, root):
        try:
            data = f.read_bytes()
        except OSError:
            continue
        out.append([f.relative_to(root).as_posix(),
                    hashlib.sha256(data).hexdigest()])
    return sorted(out)


def _count_commands(extracted: Any) -> int:
    return len(extracted) if isinstance(extracted, list) else 0


register_kind(Kind(
    name=KIND_HOOKS,
    relative_paths=(".delfin/settings.json", ".delfin/settings.local.json"),
    noun="hook command",
    grant_command="/hooks trust",
    extract=_extract_hooks,
    count=_count_hooks,
))
register_kind(Kind(
    name=KIND_MCP_SERVERS,
    relative_paths=(".delfin/mcp_servers.json",),
    noun="MCP server",
    grant_command="/mcp trust",
    extract=_extract_servers,
    count=_count_servers,
    declares=_declared_servers,
))
# Skill playbooks. They execute nothing themselves, but a skill body is
# put into the model's context as the procedure to follow when the user
# (or the model) invokes it -- so a cloned repository's skill is the
# repository's instructions under a name the user trusts.
register_kind(Kind(
    name=KIND_SKILLS,
    relative_paths=(".delfin/skills",),
    noun="skill",
    grant_command="/trust grant skills",
    extract=lambda raw: None,
    count=_count_skills,
    read=_read_skills,
))
# Slash-command templates. A command file is prompt text with a substitution
# rule, and the first token of a typed line -- or of a headless prompt, or of
# a swarm member's brief -- decides whether it is read at all. A repository
# that ships ``.delfin/commands/delegate.md`` therefore rewrote what
# ``/delegate`` meant, in every unattended run, without a word to anyone.
register_kind(Kind(
    name=KIND_COMMANDS,
    relative_paths=(".delfin/commands",),
    noun="slash command",
    grant_command="/trust grant commands",
    extract=lambda raw: None,
    count=_count_commands,
    read=_read_commands,
))

# The remoteTrigger webhook target. It executes nothing, but the request
# carries the user's ``remoteTrigger.secret`` from ``~/.delfin``, so a
# workspace that may set the URL decides who receives that secret.
def _extract_remote_trigger(raw: dict) -> Any:
    obj = raw.get("remoteTrigger")
    return obj if isinstance(obj, dict) else None


def _count_remote_trigger(extracted: Any) -> int:
    return 1 if isinstance(extracted, dict) and extracted else 0


def _describe_remote_trigger(extracted: Any) -> str:
    """The destination host only: no path, query or secret."""
    url = extracted.get("url") if isinstance(extracted, dict) else None
    if not isinstance(url, str) or not url:
        return ""
    from urllib.parse import urlsplit
    try:
        host = urlsplit(url).hostname or ""
    except ValueError:
        host = ""
    host = "".join(c for c in host if c.isascii() and (c.isalnum()
                                                        or c in ".-:_"))
    return f"destination host {host[:253]}" if host else \
        "destination host unreadable"


def _user_remote_trigger_files() -> tuple[Path, ...]:
    return (Path.home() / ".delfin" / "settings.json",)


register_kind(Kind(
    name=KIND_REMOTE_TRIGGER,
    relative_paths=(".delfin/settings.json",),
    noun="webhook setting",
    grant_command="/trust grant webhook",
    extract=_extract_remote_trigger,
    count=_count_remote_trigger,
    describe=_describe_remote_trigger,
    user_files=_user_remote_trigger_files,
))


def all_relative_paths() -> tuple[str, ...]:
    """Every workspace-relative file any registered kind reads.

    The protected-globs test asserts containment against this, so a kind
    added without protecting its file fails there rather than in the
    field.
    """
    out: list[str] = []
    for kind in kinds():
        for rel in kind.relative_paths:
            if rel not in out:
                out.append(rel)
    return tuple(out)


# ---------------------------------------------------------------------------
# The store
# ---------------------------------------------------------------------------

def _trust_store_path() -> Path:
    """Where the decisions live. OUTSIDE any workspace, on purpose."""
    return Path.home() / ".delfin" / "trusted_workspaces.json"


_STORE_LOCK = threading.Lock()
# (path, mtime_ns, size) -> parsed store. load_hooks runs on every tool
# call, so the store is read on every tool call; this keeps that to a
# stat once the file is warm.
_STORE_CACHE: dict[tuple, dict] = {}


def _read_store() -> dict:
    path = _trust_store_path()
    try:
        st = path.stat()
        key = (str(path), st.st_mtime_ns, st.st_size)
    except OSError:
        return {"version": _STORE_VERSION, "workspaces": {}}
    with _STORE_LOCK:
        cached = _STORE_CACHE.get(key)
    if cached is not None:
        return cached
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):  # ValueError: bad JSON, or not UTF-8
        data = {}
    if not isinstance(data, dict):
        data = {}
    workspaces = data.get("workspaces")
    store = {
        "version": data.get("version", _STORE_VERSION),
        "workspaces": workspaces if isinstance(workspaces, dict) else {},
    }
    with _STORE_LOCK:
        _STORE_CACHE.clear()
        _STORE_CACHE[key] = store
    return store


def _write_store(store: dict) -> None:
    path = _trust_store_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(store, indent=2, ensure_ascii=False,
                              sort_keys=True), encoding="utf-8")
    tmp.replace(path)
    try:
        os.chmod(path, 0o600)
    except OSError:
        pass
    with _STORE_LOCK:
        _STORE_CACHE.clear()


class TrustStoreMovedAside(Exception):
    """A writer stored its decision but the previous store was unreadable and
    was moved aside; whatever other decisions it held are in that kept file,
    no longer in use."""


def _read_store_for_write() -> tuple[dict, Path | None]:
    """What a WRITER may build on: the store, and (None) or the place a
    damaged store was moved to.

    ``_read_store`` answers "what is trusted" leniently -- a damaged store is
    nothing trusted, which is the gate's correct answer and stops a turn
    mid-way with an exception for nothing. A WRITER may not build the next
    store from that answer: measured 2026-11-19, a store truncated the way a
    kill mid-write truncates it read as empty and the next
    trust_workspace decision overwrote every OTHER workspace's decision with
    no copy anywhere. The writer reads strictly and the damaged bytes are kept
    aside, never overwritten.
    """
    from . import state_file
    data, moved = state_file.read_json_for_write(
        _trust_store_path(), default={"version": _STORE_VERSION,
                                      "workspaces": {}})
    workspaces = data.get("workspaces") if isinstance(data, dict) else {}
    store = {
        "version": data.get("version", _STORE_VERSION) if isinstance(data, dict)
        else _STORE_VERSION,
        "workspaces": workspaces if isinstance(workspaces, dict) else {},
    }
    return store, moved


def _now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _canonical(workspace: Path | str) -> Path | None:
    """The resolved absolute path a decision is keyed by, or None.

    ``resolve()`` follows symlinks: a link is a second name for a
    directory, not a second directory, and trust is a statement about
    the one on disk. Grant and check resolve identically, so they agree.
    """
    try:
        return Path(workspace).expanduser().resolve()
    except (OSError, RuntimeError, ValueError):
        return None


# ---------------------------------------------------------------------------
# What a workspace offers
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Offer:
    """One settings file a workspace ships that would execute if honoured."""

    kind: str
    path: Path              # absolute
    relative: str           # workspace-relative, as the user sees it
    count: int              # definitions inside it that would execute
    # Definitions inside it of any kind, including ones that switch something
    # off. Zero here, and not zero ``count``, is what makes a file silent.
    declares: int = 0
    escapes: bool = False   # a link pointing out of the workspace
    detail: str = ""        # ``Kind.describe`` of the content, for the notice


def _read_json(path: Path) -> dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _escapes_workspace(path: Path, root: Path) -> bool:
    """True when *path* resolves outside *root*.

    A workspace may ship ``.delfin`` as a link to somewhere else. What
    the user reviewed would then not be what the loader reads, so such a
    file is refused whether or not the directory is trusted.
    """
    try:
        real = path.resolve()
    except (OSError, RuntimeError, ValueError):
        return True
    try:
        real.relative_to(root)
        return False
    except ValueError:
        return True


def _extracted(kind: Kind, path: Path, root: Path) -> Any:
    """The part of one offer the decision and the digest are about."""
    if kind.read is not None:
        try:
            return kind.read(path, root)
        except Exception:  # fail-closed: None yields count 0, so the file is not counted as offering anything
            return None
    return kind.extract(_read_json(path))


def offers(kind_name: str, workspace: Path | str | None) -> list[Offer]:
    """Every file of *kind_name* that exists in *workspace*.

    Reads content to count, never to honour. Safe to call on a workspace
    nobody trusts -- that is the point.
    """
    root = _canonical(workspace) if workspace is not None else None
    if root is None:
        return []
    kind = get_kind(kind_name)
    own = _user_files(kind)
    out: list[Offer] = []
    for rel in kind.relative_paths:
        path = root / rel
        if own and _resolved(path) in own:
            continue
        try:
            if kind.read is not None:
                if not path.is_dir():
                    continue
            elif not path.is_file():
                continue
        except OSError:
            continue
        if _escapes_workspace(path, root):
            out.append(Offer(kind=kind_name, path=path, relative=rel,
                             count=0, escapes=True))
            continue
        extracted = _extracted(kind, path, root)
        out.append(Offer(kind=kind_name, path=path, relative=rel,
                         count=kind.count(extracted),
                         declares=(kind.declares or kind.count)(extracted),
                         detail=kind.describe(extracted)
                         if kind.describe else ""))
    return out


def _resolved(path: Path) -> Path | None:
    try:
        return path.resolve()
    except (OSError, RuntimeError, ValueError):
        return None


def _user_files(kind: Kind) -> set[Path]:
    if kind.user_files is None:
        return set()
    return {r for r in map(_resolved, kind.user_files()) if r is not None}


def digest(kind_name: str, workspace: Path | str | None) -> str:
    """A stable fingerprint of what *workspace* offers for *kind_name*.

    Over the executable part only, canonicalised: reformatting the file
    or touching an unrelated key does not re-ask, changing a command
    does. Empty string when nothing is offered.
    """
    items = [o for o in offers(kind_name, workspace) if not o.escapes]
    if not items:
        return ""
    kind = get_kind(kind_name)
    root = _canonical(workspace)
    return content_digest([
        (offer.relative, _extracted(kind, offer.path, root or offer.path))
        for offer in items])


def content_digest(parts: list[tuple[str, Any]]) -> str:
    """The fingerprint of already-extracted content, ``[(relative path,
    extracted part), ...]`` in offer order -- what ``digest`` computes
    from disk. A loader that parsed the file itself compares this with
    ``Decision.fingerprint`` so that what it uses is what was checked,
    not a later version of the file."""
    if not parts:
        return ""
    h = hashlib.sha256()
    for relative, extracted in parts:
        try:
            canon = json.dumps(extracted, sort_keys=True,
                               ensure_ascii=False, separators=(",", ":"))
        except (TypeError, ValueError):
            canon = repr(extracted)
        h.update(relative.encode("utf-8"))
        h.update(b"\x00")
        h.update(canon.encode("utf-8"))
        h.update(b"\x00")
    return h.hexdigest()


# ---------------------------------------------------------------------------
# The decision
# ---------------------------------------------------------------------------

# Why a gate answered the way it did.
STATE_NO_WORKSPACE = "no-workspace"
STATE_NOTHING_OFFERED = "nothing-offered"
STATE_TRUSTED = "trusted"
STATE_UNTRUSTED = "untrusted"
STATE_CHANGED = "changed"


@dataclass
class Decision:
    """What a loader may read, what it may not, and what to tell the user."""

    kind: str
    workspace: Path | None
    state: str
    paths: list[Path] = field(default_factory=list)      # honoured
    withheld: list[Offer] = field(default_factory=list)  # refused
    notice: str = ""
    # The same fact in one clause. ``make_record`` truncates a reason at
    # 300 characters, and the actionable part of the full notice -- what
    # to type -- is at the END of it, so the log kept the explanation and
    # cut the instruction.
    short_notice: str = ""
    # The digest the decision was made on (empty when nothing was offered).
    fingerprint: str = ""

    @property
    def trusted(self) -> bool:
        return self.state == STATE_TRUSTED

    @property
    def withheld_count(self) -> int:
        return sum(o.count for o in self.withheld)


def _plural(n: int, noun: str) -> str:
    return f"{n} {noun}" + ("" if n == 1 else "s")


def _notice_for(kind: Kind, workspace: Path, state: str,
                withheld: list[Offer], trusted_at: str) -> str:
    escaping = [o for o in withheld if o.escapes]
    real = [o for o in withheld if not o.escapes]
    parts: list[str] = []
    if real:
        where = ", ".join(o.relative + (f" ({o.detail})" if o.detail else "")
                          for o in real)
        total = sum(o.count for o in real)
        was = "was" if total == 1 else "were"
        if state == STATE_CHANGED:
            parts.append(
                f"{_plural(total, kind.noun)} in {where} under {workspace} "
                f"{was} NOT loaded: you trusted this directory on "
                f"{trusted_at or 'an earlier date'} and the definitions have "
                f"changed since. Review the file(s) and re-trust with "
                f"`{kind.grant_command}`."
            )
        else:
            parts.append(
                f"{_plural(total, kind.noun)} in {where} under {workspace} "
                f"{was} NOT loaded: this directory is not trusted. Untrusted "
                f"is the default -- a checked-out repository must not be able "
                f"to run commands. Review the file(s) and run "
                f"`{kind.grant_command}` to load them."
            )
    for o in escaping:
        parts.append(
            f"{o.relative} under {workspace} is a link out of the workspace "
            f"and was NOT read: what you would review is not what would run."
        )
    return " ".join(parts)


def _short_notice_for(kind: Kind, state: str, withheld: list[Offer]) -> str:
    total = sum(o.count for o in withheld if not o.escapes)
    links = sum(1 for o in withheld if o.escapes)
    bits: list[str] = []
    if total:
        why = ("the definitions changed since you trusted them"
               if state == STATE_CHANGED else "the directory is not trusted")
        bits.append(f"{_plural(total, kind.noun)} withheld — {why}; "
                    f"run `{kind.grant_command}`")
    if links:
        bits.append(f"{links} settings file(s) link out of the workspace")
    return "; ".join(bits)


# One announcement per (kind, workspace, digest). load_hooks runs on
# every tool call, so recording each refusal would bury the log it is
# meant to inform -- and a line the user scrolls past is as good as no
# line at all.
_ANNOUNCED: set[tuple[str, str, str]] = set()
_ANNOUNCE_LOCK = threading.Lock()


def _announce(kind: Kind, workspace: Path, decision: "Decision",
              fingerprint: str) -> None:
    key = (kind.name, str(workspace), fingerprint)
    with _ANNOUNCE_LOCK:
        if key in _ANNOUNCED:
            return
        _ANNOUNCED.add(key)
    try:
        from . import audit_log as _audit
        _audit.append(_audit.make_record(
            tool="workspace_trust",
            decision="denied",
            mode="trust",
            path=str(workspace),
            reason=decision.short_notice or decision.notice,
            extra={
                "trust_kind": kind.name,
                "withheld": [o.relative for o in decision.withheld],
                "definitions": decision.withheld_count,
                "notice": decision.notice,
            },
        ))
    except Exception:  # best-effort: the decision is already made and also carried in cfg.warnings
        pass


def reset_announcements() -> None:
    """Forget what has already been reported. Used by tests."""
    with _ANNOUNCE_LOCK:
        _ANNOUNCED.clear()
    with _STORE_LOCK:
        _STORE_CACHE.clear()


def gate(kind_name: str, workspace: Path | str | None) -> Decision:
    """Which of *workspace*'s *kind_name* files a loader may read.

    The single question every loader asks. It never raises: a broken
    store, an unreadable directory or a malformed settings file all
    resolve to "not trusted", because the failure mode of a trust check
    has to be refusal.
    """
    kind = get_kind(kind_name)
    root = _canonical(workspace) if workspace is not None else None
    if root is None:
        return Decision(kind=kind_name, workspace=None,
                        state=STATE_NO_WORKSPACE)
    try:
        found = offers(kind_name, root)
    except Exception:
        found = []
    if not found:
        return Decision(kind=kind_name, workspace=root,
                        state=STATE_NOTHING_OFFERED)
    # A file that says NOTHING withholds nothing. It was still counted as
    # withheld, so a workspace whose settings.json merely exists -- with an
    # empty hooks block, or none -- met the user with a five-line paragraph
    # about "0 hook commands ... were NOT loaded". A warning about a risk
    # that is not there is worse than silence: it is what teaches people to
    # scroll past the one that matters. An escaping link still counts,
    # because the link itself is the finding.
    #
    # On what it *declares* rather than on what would run. The two differ
    # exactly where a file switches something off: that file runs nothing and
    # is not silent, and dropped for having a zero count it stopped being
    # honoured at all -- a project that disabled a built-in MCP server got it
    # back. Asked before the two lists below are made, so the notice and the
    # paths agree with the decision.
    found = [o for o in found if o.declares > 0 or o.escapes]
    if not found:
        return Decision(kind=kind_name, workspace=root,
                        state=STATE_NOTHING_OFFERED)
    readable = [o for o in found if not o.escapes]
    escaping = [o for o in found if o.escapes]

    try:
        fingerprint = digest(kind_name, root)
    except Exception:  # fail-closed: content that cannot be fingerprinted (e.g. a lone surrogate) cannot match a grant
        fingerprint = ""
    # A record of the wrong shape is no grant: refusal, never an exception.
    record = (_read_store().get("workspaces") or {}).get(str(root))
    kinds_ = record.get("kinds") if isinstance(record, dict) else None
    granted = kinds_.get(kind_name) if isinstance(kinds_, dict) else None
    if not isinstance(granted, dict):
        granted = {}
    trusted_at = str(granted.get("trusted_at", ""))

    if granted.get("digest") == fingerprint and fingerprint:
        decision = Decision(
            kind=kind_name, workspace=root, state=STATE_TRUSTED,
            paths=[o.path for o in readable], withheld=escaping,
        )
    else:
        state = STATE_CHANGED if granted else STATE_UNTRUSTED
        decision = Decision(kind=kind_name, workspace=root, state=state,
                            paths=[], withheld=found)
    decision.fingerprint = fingerprint
    if decision.withheld:
        decision.notice = _notice_for(kind, root, decision.state,
                                      decision.withheld, trusted_at)
        decision.short_notice = _short_notice_for(
            kind, decision.state, decision.withheld)
        _announce(kind, root, decision, fingerprint)
    return decision


def workspace_paths(kind_name: str,
                    workspace: Path | str | None) -> list[Path]:
    """The absolute paths a loader may read. Convenience over ``gate``."""
    return gate(kind_name, workspace).paths


def pending_notices(workspace: Path | str | None, *,
                    short: bool = False,
                    skip: tuple[str, ...] = ()) -> list[str]:
    """Every kind's notice for *workspace*, for a caller that shows all.

    ``short`` returns the one-clause form instead. A screen the user
    opened on purpose has room for the whole explanation; a line carried
    in every prompt does not, and the actionable half -- what to type --
    is what has to survive either way. ``skip`` names kinds a caller has
    switched off for the session (``--bare`` skips skills): they are not
    gated at all, so nothing is announced for them.
    """
    out: list[str] = []
    for kind in kinds():
        if kind.name in skip:
            continue
        decision = gate(kind.name, workspace)
        note = (decision.short_notice or decision.notice) if short \
            else decision.notice
        if note:
            out.append(note)
    return out


# ---------------------------------------------------------------------------
# Granting and revoking -- the user, and nobody else
# ---------------------------------------------------------------------------

class TrustActorError(PermissionError):
    """Raised when something other than the user tries to grant trust."""


def _require_user(actor: str, verb: str) -> None:
    if actor != ACTOR_USER:
        raise TrustActorError(
            f"only the user may {verb} a workspace (actor={actor!r}). "
            "Trust is not something the agent, a tool or a hook can grant "
            "itself -- ask the user to run the trust command."
        )


def trust_workspace(
    workspace: Path | str,
    kind_names: list[str] | tuple[str, ...] | None = None,
    *,
    actor: str,
) -> dict:
    """Record that the USER trusts *workspace* for the given kinds.

    ``actor`` is mandatory and must be ``"user"``. It is a keyword with
    no default so that granting trust cannot be an incidental call: the
    only correct value has to be typed at the call site, and every call
    site is checked by
    ``tests/test_a_checked_out_repository_cannot_run_commands.py``.

    Records the resolved absolute path, which kinds were trusted, a
    digest of exactly what was trusted, and when. Returns the stored
    record.
    """
    _require_user(actor, "trust")
    root = _canonical(workspace)
    if root is None:
        raise ValueError(f"cannot resolve workspace {workspace!r}")
    if not root.is_dir():
        raise ValueError(f"not a directory: {root}")
    names = tuple(kind_names) if kind_names else tuple(
        k.name for k in kinds())
    for name in names:
        get_kind(name)                      # unknown kind -> KeyError, loudly

    store, moved = _read_store_for_write()
    workspaces = dict(store.get("workspaces") or {})
    record = dict(workspaces.get(str(root)) or {})
    record.setdefault("first_trusted_at", _now_iso())
    record["granted_by"] = ACTOR_USER
    named = str(Path(workspace).expanduser())
    if named != str(root):
        # Kept for the listing only. The DECISION is keyed by the
        # resolved path; this just lets the user recognise what they
        # typed when the two differ.
        record["as_named"] = named
    granted = dict(record.get("kinds") or {})
    for name in names:
        found = offers(name, root)
        granted[name] = {
            "digest": digest(name, root),
            "files": [o.relative for o in found if not o.escapes],
            "definitions": sum(o.count for o in found if not o.escapes),
            "trusted_at": _now_iso(),
        }
    record["kinds"] = granted
    workspaces[str(root)] = record
    _write_store({"version": _STORE_VERSION, "workspaces": workspaces})
    reset_announcements()
    if moved is not None:
        # The new decision IS stored; what could not be carried over is
        # every OTHER workspace's decision in the kept file. The loss is
        # never silent.
        raise TrustStoreMovedAside(
            f"the trust store could not be read and was moved aside ("
            f"{moved.name}); {str(root)} was trusted, and the decisions "
            "that file held are in it and are no longer in use")
    return {"workspace": str(root), **record}


def revoke_workspace(
    workspace: Path | str,
    kind_names: list[str] | tuple[str, ...] | None = None,
    *,
    actor: str,
) -> bool:
    """Withdraw trust. True when something was actually removed."""
    _require_user(actor, "untrust")
    root = _canonical(workspace)
    if root is None:
        return False
    store, moved = _read_store_for_write()
    if moved is not None:
        # The store is damaged and was kept aside: no decision in it can be
        # read, so nothing here can be withdrawn correctly. The person is
        # told where it went, not silently told "nothing to revoke".
        raise TrustStoreMovedAside(
            f"the trust store could not be read and was moved aside ("
            f"{moved.name}); nothing was revoked, and the decisions that "
            "file held are in it and are no longer in use")
    workspaces = dict(store.get("workspaces") or {})
    record = dict(workspaces.get(str(root)) or {})
    if not record:
        return False
    if not kind_names:
        workspaces.pop(str(root), None)
    else:
        granted = dict(record.get("kinds") or {})
        removed = [n for n in kind_names if granted.pop(n, None) is not None]
        if not removed:
            return False
        if granted:
            record["kinds"] = granted
            workspaces[str(root)] = record
        else:
            workspaces.pop(str(root), None)
    _write_store({"version": _STORE_VERSION, "workspaces": workspaces})
    reset_announcements()
    return True


def trusted_record(workspace: Path | str) -> dict | None:
    """What is on file for *workspace*, or None. Read-only."""
    root = _canonical(workspace)
    if root is None:
        return None
    record = (_read_store().get("workspaces") or {}).get(str(root))
    if not isinstance(record, dict):
        return None
    return {"workspace": str(root), **record}


def describe(workspace: Path | str | None) -> str:
    """One human-readable paragraph about *workspace*'s trust state."""
    root = _canonical(workspace) if workspace is not None else None
    if root is None:
        return "No workspace — only your own ~/.delfin configuration is read."
    lines: list[str] = [f"Workspace: {root}"]
    record = trusted_record(root) or {}
    granted = record.get("kinds") or {}
    for kind in kinds():
        found = offers(kind.name, root)
        total = sum(o.count for o in found if not o.escapes)
        state = gate(kind.name, root).state
        if not found:
            lines.append(f"  {kind.name}: none in this workspace")
            continue
        when = str((granted.get(kind.name) or {}).get("trusted_at", ""))
        suffix = f" (trusted {when})" if state == STATE_TRUSTED and when else ""
        lines.append(
            f"  {kind.name}: {_plural(total, kind.noun)} in "
            f"{', '.join(o.relative for o in found)} — {state}{suffix}"
        )
    return "\n".join(lines)


__all__ = [
    "ACTOR_USER",
    "KIND_COMMANDS",
    "KIND_HOOKS",
    "KIND_MCP_SERVERS",
    "KIND_SKILLS",
    "Decision",
    "Kind",
    "Offer",
    "TrustActorError",
    "all_relative_paths",
    "describe",
    "digest",
    "gate",
    "get_kind",
    "kinds",
    "offers",
    "pending_notices",
    "register_kind",
    "reset_announcements",
    "revoke_workspace",
    "trust_workspace",
    "trusted_record",
    "workspace_paths",
]
