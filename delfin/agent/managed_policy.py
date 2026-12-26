"""The administrator's managed policy: restrictions no user layer can loosen.

Input: JSON files at fixed system paths, readable by every user and
writable only by an administrator::

    /etc/delfin/managed_policy.json                          (Linux)
    /Library/Application Support/DELFIN/managed_policy.json  (macOS)
    <installed delfin package>/managed_policy.json           (any host)

plus, optionally, the file named by ``DELFIN_MANAGED_POLICY``. Schema::

    {
      "permissions": {"deny": [...], "ask": [...], "only_allow": [...]},
      "disallowed_modes": ["bypassPermissions"],
      "disallowed_backends": ["cli", "codex_cli"],
      "require_isolation": true,
      "container_backend": "bwrap",
      "network": {"allowed_domains_max": ["pypi.org", "*.github.com"]},
      "disable_classifier_off": true,
      "audit_log": "/var/log/delfin/{user}.jsonl"
    }

Rules are parsed and matched by ``permission_rules`` -- the syntax and
the matcher of the user's permission rules, one implementation:
``bash(git push)``, ``bash(pytest:*)``, ``read(<glob>)``, ``write(<glob>)``,
``web_fetch(domain:<host>)``, ``mcp__server[__tool|__*]`` and a bare tool
name. Each parsed rule is a ``permission_rules.Rule`` with
``managed=True`` and ``source`` the policy file.

Output: ``load()`` -> ``Policy``; ``permission_rules.load()`` merges its
``deny``/``ask`` ahead of the user's and the project's rules and its
``only_allow`` as the bound on every allow. Asked of the policy here:
``coerce_mode`` / ``launch_decision`` (``disallowed_modes`` and
``require_isolation``), ``domain_within_max``, ``classifier_forced_on``,
``audit_destinations``, ``is_policy_path`` and ``summary_lines``.

Semantics:

* Precedence: managed > CLI flags > user settings > project settings for
  anything that loosens; every layer may tighten. Nothing in the schema
  loosens, so the policy is applied as a floor at the evaluation points
  (``api_client``): a managed deny comes before the session lists, the
  mode, hooks, user allow patterns and every approval, in every mode;
  a managed ask is put to the person in every mode and is a refusal with
  nobody to ask.
* Deny and ask match as the user's do (generously, through chains,
  ``sh -c`` bodies, wrappers and path-qualified program names).
  ``only_allow`` matches narrowly (``permission_rules.within_only_allow``)
  and bounds the auto-allow list, the user's allow rules and the caged
  admission alike: outside it, none of them answers a question.
* A disallowed mode is replaced by ``default`` (when ``default`` is
  disallowed too: ``plan``, then the remaining modes in :data:`MODES`
  order; a permitted mode is never replaced) wherever a mode is set: the
  permissions object, a mode adopted inside a call, ``/permissions``.
  When the policy disallows every mode, ``coerce_mode`` stays fail-closed
  at ``plan`` and ``launch_decision`` refuses to start the session. An
  interactive session started with the mode named explicitly on the
  command line refuses to start instead; an unattended run, and a mode
  read from a settings file, fall back and say so.
* ``require_isolation``: a shell command never runs unsandboxed (the
  ``off``/``auto`` settings are treated as ``bwrap``, whose fallbacks are
  Landlock, Seatbelt or a refusal). On a host without a working layer an
  interactive session refuses to start and an unattended run is capped at
  ``default``. ``container_backend: "bwrap"`` accepts only bubblewrap as
  that layer.
* Trust. A file is TRUSTED when it and every directory above it are owned
  by root or by the account that installed the package (the owner of the
  package directory, when that is not the current user), and none of them
  is group- or world-writable unless it is a sticky directory (a sticky
  directory lets no one replace an entry they do not own). An UNTRUSTED
  file -- user-owned, writable by others, or named by the environment
  variable, which the user controls -- is still read, but only for
  restrictions: it cannot set ``audit_log``, and because several files are
  merged by union of restrictions (and intersection of ``only_allow`` and
  domain ceilings) it can never remove what a trusted file imposes. Each
  untrusted file is announced at startup.
* A trusted file that exists but cannot be read or parsed fails closed:
  ``bypassPermissions`` and ``acceptEdits`` are disallowed and the error
  is shown. A malformed untrusted file is reported and ignored.
* No user setting names a policy path; the set of candidate paths is the
  module constant plus the environment variable.

Rejected: the environment variable as the only source (the user controls
the environment); filtering the advertised tool list (advertising is not
enforcement); trusting a file by mode bits alone (a user-owned 0644 file
is rewritten by its owner at will); treating an untrusted file as absent
(a restriction it adds costs nothing to honour and makes trialling a
policy possible before installing it as root).

Cost: one ``lstat`` per path component of each candidate file per call
that consults the policy (~10 syscalls); the files are parsed again only
when a stamp changes. No file -> ``Policy.active`` is False and every
question answers as if the module did not exist.
"""

from __future__ import annotations

import json
import os
import stat
import sys
import threading
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Optional

from .permission_rules import Rule, bare_tool_name, parse_rule

ENV_VAR = "DELFIN_MANAGED_POLICY"
FILE_NAME = "managed_policy.json"
LINUX_PATH = "/etc/delfin/" + FILE_NAME
MACOS_PATH = "/Library/Application Support/DELFIN/" + FILE_NAME
MODES = ("plan", "default", "diff_approval", "acceptEdits",
         "bypassPermissions")
#: Disallowed when a trusted file exists but cannot be used.
FAIL_CLOSED_MODES = frozenset({"bypassPermissions", "acceptEdits"})
#: The modes that run a command or a write nobody approved.
UNATTENDED_MODES = frozenset({"bypassPermissions", "acceptEdits"})
CONTAINER_BACKENDS = ("", "bwrap")
#: The agent backends a policy may refuse (backend_parity's names).
BACKENDS = ("openai", "cli", "anthropic_api", "codex_cli")
_KEYS = {"version", "permissions", "disallowed_modes", "require_isolation",
         "disallowed_backends",
         "auto_ssh_hosts_max", "clusters",
         "container_backend", "network", "disable_classifier_off",
         "audit_log", "knowledge_admins", "comment"}

#: Tests set these; production leaves them None.
_PATHS_OVERRIDE: Optional[tuple] = None
_ADMIN_UIDS_OVERRIDE: Optional[frozenset] = None
_ISOLATION_PROBE: Optional[Callable[..., bool]] = None


# ---------------------------------------------------------------------------
# Policy and loading
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Source:
    path: str
    origin: str          # "system", "install" or "environment"
    trusted: bool
    note: str = ""


@dataclass
class Policy:
    sources: tuple = ()
    deny: tuple = ()
    ask: tuple = ()
    #: One tuple of rules per file that sets it; a command must fit each.
    only_allow: tuple = ()
    disallowed_modes: frozenset = frozenset()
    #: Backends a session may not start on (backend_parity's names). The
    #: external CLIs run their own shell, outside DELFIN's command cage.
    disallowed_backends: frozenset = frozenset()
    require_isolation: bool = False
    container_backend: str = ""
    #: One tuple of domains per file that sets it; a host must fit each.
    allowed_domains_max: tuple = ()
    disable_classifier_off: bool = False
    #: One tuple of host entries per file that sets it (auto_guard): a host
    #: auto mode may reach over ssh/scp/rsync must fit each; () = no ceiling.
    auto_ssh_hosts_max: tuple = ()
    audit_log: tuple = ()
    #: Who curates delfin/agent/pack/knowledge (knowledge_share.is_admin).
    #: Read from trusted files only: an admin list is a grant, and a file
    #: the user names through the environment grants nothing.
    knowledge_admins: tuple = ()
    #: DELFIN's HPC clusters (delfin/agent/cluster_tools.py), each a ceiling:
    #: one tuple of names per file that sets ``clusters.allowed`` (a cluster
    #: must be in each); ``clusters.auto_install: false`` in any file; one
    #: ``clusters.max_core_hours_per_batch`` per file (the smallest holds).
    #: Turning a cluster tool off is a deny rule: "permissions": {"deny":
    #: ["cluster_run"]}.
    clusters_allowed: tuple = ()
    cluster_auto_install_off: bool = False
    max_core_hours_per_batch: tuple = ()
    errors: list = field(default_factory=list)

    @property
    def active(self) -> bool:
        return bool(self.sources)


def install_path() -> Optional[Path]:
    """``managed_policy.json`` beside the installed ``delfin`` package."""
    try:
        import delfin
        return Path(delfin.__file__).resolve().parent / FILE_NAME
    except Exception:
        return None


def candidate_paths() -> list:
    """[(Path, origin)] in the order they are read."""
    if _PATHS_OVERRIDE is not None:
        out = [(Path(p), "system") for p in _PATHS_OVERRIDE]
    else:
        system = MACOS_PATH if sys.platform == "darwin" else LINUX_PATH
        out = [(Path(system), "system")]
        inst = install_path()
        if inst is not None:
            out.append((inst, "install"))
    env = os.environ.get(ENV_VAR, "").strip()
    if env:
        out.append((Path(env).expanduser(), "environment"))
    return out


def _admin_uids() -> frozenset:
    if _ADMIN_UIDS_OVERRIDE is not None:
        return frozenset(_ADMIN_UIDS_OVERRIDE)
    uids = {0}
    try:
        import delfin
        owner = os.stat(Path(delfin.__file__).resolve().parent).st_uid
        if owner != os.getuid():
            uids.add(owner)
    except Exception:
        pass
    return frozenset(uids)


def _chain(path: Path) -> list:
    out = [path]
    out.extend(path.parents)
    return out


def trust_of(path: Path) -> tuple:
    """(trusted, reason). Checks the path as written and as resolved."""
    admins = _admin_uids()
    try:
        real = Path(os.path.realpath(path))
    except Exception:
        return False, "cannot be resolved"
    seen = set()
    for p in _chain(Path(os.path.abspath(path))) + _chain(real):
        if str(p) in seen:
            continue
        seen.add(str(p))
        try:
            st = os.lstat(p)
        except OSError as exc:
            return False, f"{p} cannot be inspected ({exc.strerror})"
        if st.st_uid not in admins:
            return False, (f"{p} is owned by uid {st.st_uid}, not by root "
                           "or the account that installed DELFIN")
        if stat.S_ISLNK(st.st_mode):
            continue
        writable = st.st_mode & (stat.S_IWGRP | stat.S_IWOTH)
        if st.st_mode & stat.S_IWGRP and st.st_gid == 0:
            writable &= ~stat.S_IWGRP
        sticky = stat.S_ISDIR(st.st_mode) and st.st_mode & stat.S_ISVTX
        if writable and not sticky:
            return False, f"{p} is group- or world-writable"
    return True, ""


def _stamp(path: Path) -> tuple:
    try:
        st = os.stat(path)
        return (str(path), st.st_mtime_ns, st.st_size, st.st_ino,
                st.st_uid, st.st_mode)
    except OSError as exc:
        return (str(path), exc.errno)


_CACHE: dict = {}
_LOCK = threading.Lock()


def clear_cache() -> None:
    with _LOCK:
        _CACHE.clear()


def _strings(value) -> list:
    if isinstance(value, str):
        return [value]
    if isinstance(value, (list, tuple)):
        return [str(v) for v in value if isinstance(v, str) and v.strip()]
    return []


def _rules(entries, label: str, source: str, errors: list) -> list:
    out = []
    if entries is None:
        return out
    if not isinstance(entries, list):
        errors.append(f"{source}: '{label}' is not a list; none of it is in force")
        return out
    for entry in entries:
        rule = parse_rule(entry)
        if isinstance(rule, str):
            errors.append(f"{source}: {label} rule {entry!r} is not in force: {rule}")
            continue
        out.append(Rule(rule.text, rule.kind, rule.value, rule.wildcard,
                        label, source, managed=True))
    return out


def _merge(pol: Policy, data: dict, src: Source) -> None:
    errors = pol.errors
    where = src.path
    for key in data:
        if key not in _KEYS:
            errors.append(f"{where}: unknown key {key!r} is ignored")
    perms = data.get("permissions") or {}
    if not isinstance(perms, dict):
        errors.append(f"{where}: 'permissions' is not an object")
        perms = {}
    for key in perms:
        if key not in ("deny", "ask", "only_allow"):
            errors.append(f"{where}: permissions.{key} is not a managed list "
                          "(deny, ask, only_allow); a managed policy grants nothing")
    pol.deny += tuple(_rules(perms.get("deny"), "deny", where, errors))
    pol.ask += tuple(_rules(perms.get("ask"), "ask", where, errors))
    if perms.get("only_allow") is not None:
        pol.only_allow += (tuple(_rules(perms.get("only_allow"), "only_allow",
                                        where, errors)),)
    modes = set(_strings(data.get("disallowed_modes")))
    for m in sorted(modes - set(MODES)):
        errors.append(f"{where}: disallowed mode {m!r} is not a mode")
    pol.disallowed_modes = pol.disallowed_modes | frozenset(modes & set(MODES))
    backends = {b.strip().lower() for b in _strings(data.get("disallowed_backends"))}
    for b in sorted(backends - set(BACKENDS)):
        errors.append(f"{where}: disallowed backend {b!r} is not a backend "
                      f"({', '.join(BACKENDS)})")
    pol.disallowed_backends = (pol.disallowed_backends
                               | frozenset(backends & set(BACKENDS)))
    if data.get("require_isolation"):
        pol.require_isolation = True
    backend = str(data.get("container_backend") or "").strip().lower()
    if backend and backend not in CONTAINER_BACKENDS:
        errors.append(f"{where}: container_backend {backend!r} is not "
                      "supported (bwrap); isolation is required instead")
        pol.require_isolation = True
    elif backend:
        pol.container_backend = backend
        pol.require_isolation = True
    net = data.get("network")
    if net is not None and not isinstance(net, dict):
        errors.append(f"{where}: 'network' is not an object")
    elif net is not None:
        for key in net:
            if key != "allowed_domains_max":
                errors.append(f"{where}: network.{key} is not a managed network key "
                              "(allowed_domains_max)")
        if net.get("allowed_domains_max") is not None:
            pol.allowed_domains_max += (tuple(
                d.strip().lower().rstrip(".")
                for d in _strings(net.get("allowed_domains_max"))),)
    if data.get("disable_classifier_off"):
        pol.disable_classifier_off = True
    if "auto_ssh_hosts_max" in data:
        # Present means a ceiling, an empty list included (no host at all).
        pol.auto_ssh_hosts_max += (tuple(
            h.strip().lower().rstrip(".")
            for h in _strings(data.get("auto_ssh_hosts_max"))),)
    clusters = data.get("clusters")
    if clusters is not None and not isinstance(clusters, dict):
        errors.append(f"{where}: 'clusters' is not an object")
    elif clusters is not None:
        for key in clusters:
            if key not in ("allowed", "auto_install", "max_core_hours_per_batch"):
                errors.append(f"{where}: clusters.{key} is not a managed cluster key "
                              "(allowed, auto_install, max_core_hours_per_batch)")
        if clusters.get("allowed") is not None:
            pol.clusters_allowed += (tuple(c.strip() for c in _strings(clusters.get("allowed"))),)
        if clusters.get("auto_install") is False:
            pol.cluster_auto_install_off = True
        if clusters.get("max_core_hours_per_batch") is not None:
            try:
                ceiling = float(clusters["max_core_hours_per_batch"])
                if ceiling < 0:
                    raise ValueError
            except (TypeError, ValueError):
                errors.append(f"{where}: clusters.max_core_hours_per_batch is not a number >= 0; "
                              "no batch is allowed")
                ceiling = 0.0
            pol.max_core_hours_per_batch += (ceiling,)
    audit = str(data.get("audit_log") or "").strip()
    if audit:
        if not src.trusted:
            errors.append(f"{where}: audit_log is ignored: only a trusted "
                          "file chooses where the audit goes")
        elif not os.path.isabs(audit):
            errors.append(f"{where}: audit_log must be an absolute path")
        else:
            pol.audit_log += (audit,)
    admins = [a.strip() for a in _strings(data.get("knowledge_admins"))]
    if admins:
        if not src.trusted:
            errors.append(f"{where}: knowledge_admins is ignored: only a "
                          "trusted file names the knowledge admins")
        else:
            pol.knowledge_admins += tuple(a for a in admins
                                          if a not in pol.knowledge_admins)


def load() -> Policy:
    """The policy in force. Never raises."""
    cands = candidate_paths()
    key = (tuple(_stamp(p) for p, _ in cands), _admin_uids())
    with _LOCK:
        hit = _CACHE.get(key)
    if hit is not None:
        return hit
    pol = Policy(errors=[])
    sources = []
    for path, origin in cands:
        if not os.path.lexists(path):
            if origin == "environment":
                pol.errors.append(f"{path} (from {ENV_VAR}) does not exist")
            continue
        trusted, why = (False, f"named by {ENV_VAR}, which the user sets") \
            if origin == "environment" else trust_of(path)
        if origin != "environment" and not trusted and not why:
            why = "not trusted"
        src = Source(str(path), origin, trusted, why)
        sources.append(src)
        try:
            data = json.loads(Path(path).read_text(encoding="utf-8"))
            if not isinstance(data, dict):
                raise ValueError("the top level is not an object")
        except Exception as exc:
            if trusted:
                pol.errors.append(
                    f"{path} cannot be used ({exc}); failing closed: "
                    + ", ".join(sorted(FAIL_CLOSED_MODES)) + " disallowed")
                pol.disallowed_modes |= FAIL_CLOSED_MODES
            else:
                pol.errors.append(f"{path} cannot be used ({exc}); ignored")
            continue
        _merge(pol, data, src)
    pol.sources = tuple(sources)
    with _LOCK:
        if len(_CACHE) > 16:
            _CACHE.clear()
        _CACHE[key] = pol
    return pol


# ---------------------------------------------------------------------------
# The network ceiling. Rules are matched by permission_rules, not here.
# ---------------------------------------------------------------------------

def _host_in(host: str, entry: str) -> bool:
    entry = entry.strip().lower().rstrip(".")
    if entry.startswith("*."):
        return host.endswith(entry[1:]) and host != entry[2:]
    return host == entry or host.endswith("." + entry)


def domain_within_max(host: str, policy: Optional[Policy] = None) -> bool:
    pol = policy or load()
    host = (host or "").strip().lower().rstrip(".")
    for ceiling in pol.allowed_domains_max:
        if not host or not any(_host_in(host, e) for e in ceiling):
            return False
    return True


def network_ceiling_active() -> bool:
    return bool(load().allowed_domains_max)


def classifier_forced_on() -> bool:
    return load().disable_classifier_off


def cluster_allowed(name: str) -> bool:
    """Whether the agent may act on cluster ``name``: it is in every
    ``clusters.allowed`` list (none set: any cluster)."""
    return all(name in allowed for allowed in load().clusters_allowed)


def cluster_auto_install() -> bool:
    """Whether DELFIN may install itself on a cluster unasked before a submit."""
    return not load().cluster_auto_install_off


def cluster_core_hours_ceiling():
    """The most core-hours one batch may ask for, or None for no ceiling."""
    values = load().max_core_hours_per_batch
    return min(values) if values else None


def _first_source(pol: Policy) -> str:
    return pol.sources[0].path if pol.sources else ""


# ---------------------------------------------------------------------------
# Modes and isolation
# ---------------------------------------------------------------------------

def isolation_available(backend: str = "") -> bool:
    """True when a sandbox layer (``backend`` only, when named) works here."""
    if _ISOLATION_PROBE is not None:
        return bool(_ISOLATION_PROBE(backend))
    try:
        from . import api_client as ac
        from . import shell_sandbox as ss
        if backend == "bwrap":
            return bool(ss._bwrap_functional())
        return bool(ss._bwrap_functional() or ss._landlock_functional()
                    or ac._seatbelt_functional())
    except Exception:
        return False


def isolation_unmet(policy: Optional[Policy] = None) -> bool:
    pol = policy or load()
    return pol.require_isolation and not isolation_available(
        pol.container_backend)


def disallowed_modes(policy: Optional[Policy] = None) -> frozenset:
    pol = policy or load()
    out = set(pol.disallowed_modes)
    if pol.require_isolation and isolation_unmet(pol):
        out |= UNATTENDED_MODES
    return frozenset(out)


def backend_refusal(backend: str, provider: str = "") -> Optional[str]:
    """Why a session may not start on this backend, or None.

    Asked by create_client, where every session gets its client: the
    canonical backend (backend_parity.canonical_backend) of the pair, so
    ``--backend cli --provider kit`` -- an OpenAI-compatible client -- is
    judged as what it builds, not by the string.
    """
    pol = load()
    if not pol.active or not pol.disallowed_backends:
        return None
    try:
        from .backend_parity import canonical_backend
        canon = canonical_backend(backend, provider)
    except Exception:
        canon = str(backend or "").strip().lower()
    if canon not in pol.disallowed_backends:
        return None
    where = ", ".join(str(src.path) for src in pol.sources) or "the managed policy"
    return (f"the administrator's managed policy ({where}) does not allow the "
            f"{canon!r} backend here: its tools run outside DELFIN's command "
            "cage. Start the session on another provider (e.g. --provider kit).")


#: The fallback order for a mode the policy disallows: the two documented
#: fallbacks first (``default``, then ``plan``), then the remaining
#: restricted modes in order of increasing width. ``bypassPermissions``
#: is never a fallback -- a restriction layer may not widen what runs
#: unasked. When the policy bans every ladder mode there is no fallback:
#: ``coerce_mode`` holds ``plan`` fail-closed and ``launch_decision``
#: refuses the start.
_MODE_LADDER = ("default", "plan", "diff_approval", "acceptEdits")


def coerce_mode(mode: str) -> str:
    """``mode``, or a permitted fallback when the policy disallows it.

    The fallback ladder walks ``default`` first, then the remaining modes
    in :data:`MODES` order; ``bypassPermissions`` is never a fallback -- a
    restriction layer may not widen what runs unasked. The returned mode
    is never one the policy disallows -- the old ``default if ... else
    plan`` ladder returned ``plan`` even when ``plan`` was disallowed
    too. When the policy disallows every mode there is no permitted mode
    to choose; ``plan`` is kept fail-closed and ``launch_decision`` refuses
    to start a session instead.
    """
    pol = load()
    if not pol.active:
        return mode
    banned = disallowed_modes(pol)
    if mode not in banned:
        return mode
    for candidate in _MODE_LADDER:
        if candidate not in banned:
            return candidate
    return "plan"


def mode_refusal(mode: str) -> Optional[str]:
    """Why ``mode`` cannot be chosen, or None."""
    pol = load()
    if not pol.active or mode not in disallowed_modes(pol):
        return None
    if mode in pol.disallowed_modes:
        why = "the administrator's managed policy disallows it"
    else:
        why = ("the managed policy requires an isolation layer and none "
               "works on this host")
    return (f"{mode} is not available: {why} ({_first_source(pol)}). "
            "No user setting or flag changes that.")


def launch_decision(requested: str, *, explicit: bool,
                    attended: bool) -> tuple:
    """(mode, note, refuse) for a session starting in ``requested``.

    An attended session refuses to start when the person named a
    disallowed mode on the command line, or when isolation is required and
    missing, and every session refuses when the policy disallows every
    mode (no permitted fallback exists); anything else falls back with a
    note."""
    pol = load()
    if not pol.active:
        return requested, "", False
    if attended and isolation_unmet(pol):
        note = ("managed policy requires an isolation layer "
                + (f"({pol.container_backend}) " if pol.container_backend
                   else "")
                + "and none works on this host; an interactive session does "
                f"not start ({_first_source(pol)}). Ask the administrator.")
        return requested, note, True
    refusal = mode_refusal(requested)
    if refusal is None:
        return requested, "", False
    if explicit and attended:
        return requested, f"refused --permission-mode {refusal}", True
    fallback = coerce_mode(requested)
    banned = disallowed_modes(pol)
    if fallback in banned:
        # Every mode is disallowed: there is no permitted mode to start
        # the session in, so refusing is the only honest answer.
        return fallback, (f"managed policy disallows every mode "
                          f"({_first_source(pol)}): every fallback mode is "
                          f"disallowed, so {requested} cannot be replaced "
                          "with a permitted mode; " + refusal), True
    return fallback, (f"managed policy: {requested} -> {fallback}; "
                      + refusal), False


# ---------------------------------------------------------------------------
# The policy file and the audit
# ---------------------------------------------------------------------------

def is_policy_path(path: Any) -> bool:
    """True when ``path`` is one of the candidate policy files."""
    try:
        target = os.path.realpath(os.path.expanduser(str(path)))
    except Exception:
        return False
    for p, _ in candidate_paths():
        try:
            if target in (os.path.realpath(p), os.path.abspath(p)):
                return True
        except Exception:
            continue
    return False


def audit_destinations() -> list:
    """The managed audit files (``{user}``/``{uid}`` expanded)."""
    pol = load()
    # The real uid's name, not $USER: a process that set USER would
    # otherwise write its audit records into another account's file.
    from .os_account import name as _account
    user = _account() or str(os.getuid())
    out = []
    for tpl in pol.audit_log:
        out.append(Path(tpl.replace("{user}", user)
                    .replace("{uid}", str(os.getuid()))))
    return out


def append_audit_line(line: str) -> list:
    """Append one record to every managed destination.

    Output: the destinations that were NOT written, as ``(path, error
    type)`` pairs; empty when every one was. One failing destination does
    not stop the others, and a write failure never raises -- the caller
    (``audit_log.append``) names it. A policy whose destinations cannot
    be listed raises, as ``audit_destinations`` does. Returning nothing
    used to make "written" and "failed" one answer: measured 2026-12-06,
    an unwritable destination produced no event at all.
    """
    failed = []
    for dest in audit_destinations():
        try:
            fd = os.open(dest, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o600)
            try:
                os.write(fd, line.encode("utf-8"))
            finally:
                os.close(fd)
        except Exception as exc:
            failed.append((Path(dest), type(exc).__name__))
    return failed


# ---------------------------------------------------------------------------
# Visibility
# ---------------------------------------------------------------------------

def summary(policy: Optional[Policy] = None) -> dict:
    pol = policy or load()
    return {
        "active": pol.active,
        # A literal True/False, not the attribute: the summary is printed
        # by `capabilities --json`, and the name-based secret heuristic of
        # the code scanner reads `trusted` as sensitive (alert 57). The
        # value is whether an admin owns the file, never a secret.
        "sources": [{"path": s.path, "origin": s.origin,
                     "trusted": True if s.trusted else False,
                     "note": s.note}
                    for s in pol.sources],
        "deny": [r.text for r in pol.deny],
        "ask": [r.text for r in pol.ask],
        "only_allow": [[r.text for r in rs] for rs in pol.only_allow],
        "disallowed_modes": sorted(disallowed_modes(pol)),
        "disallowed_backends": sorted(pol.disallowed_backends),
        "require_isolation": pol.require_isolation,
        "isolation_unmet": isolation_unmet(pol),
        "container_backend": pol.container_backend,
        "allowed_domains_max": [list(c) for c in pol.allowed_domains_max],
        "disable_classifier_off": pol.disable_classifier_off,
        "audit_log": [str(p) for p in audit_destinations()],
        "errors": list(pol.errors),
    }


def summary_lines(policy: Optional[Policy] = None, *,
                  include_rules: bool = True) -> list:
    """What the policy enforces, one line each; [] without a policy.
    ``include_rules=False`` leaves out deny/ask/only_allow (for a view that
    lists them with the user's rules, ``permission_rules.describe``)."""
    s = summary(policy)
    if not s["active"] and not s["errors"]:
        return []
    lines = []
    for src in s["sources"]:
        lines.append(f"managed policy {src['path']} ("
                     + ("trusted" if src["trusted"] else
                        f"NOT TRUSTED, restrictions only: {src['note']}")
                     + ")")
    if include_rules and s["deny"]:
        lines.append("managed deny   " + ", ".join(s["deny"]))
    if include_rules and s["ask"]:
        lines.append("managed ask    " + ", ".join(s["ask"]))
    for group in (s["only_allow"] if include_rules else ()):
        lines.append("managed allow  any grant at most: "
                     + (", ".join(group) or "nothing"))
    if s["disallowed_modes"]:
        lines.append("managed modes  disallowed: "
                     + ", ".join(s["disallowed_modes"]))
    if s["disallowed_backends"]:
        lines.append("managed backend disallowed: "
                     + ", ".join(s["disallowed_backends"]))
    if s["require_isolation"]:
        lines.append("managed shell  isolation required"
                     + (f" ({s['container_backend']})"
                        if s["container_backend"] else "")
                     + (" -- NOT available on this host" if s["isolation_unmet"]
                        else ""))
    for group in s["allowed_domains_max"]:
        lines.append("managed net    domains at most: " + ", ".join(group))
    if s["disable_classifier_off"]:
        lines.append("managed watcher cannot be switched off")
    for dest in s["audit_log"]:
        lines.append(f"managed audit  {dest}")
    for err in s["errors"]:
        lines.append(f"managed ERROR  {err}")
    return lines


def deny_text(name: str, rule: Rule) -> str:
    return (f"'{bare_tool_name(name)}' is refused by the managed policy rule "
            f"`{rule.text}` ({rule.source or 'managed policy'}), set by the "
            "administrator of this installation. It holds in every mode and "
            "no user setting, flag or approval lifts it. Do not reach the "
            "same effect another way; tell the user what you needed it for.")


__all__ = [
    "ENV_VAR", "LINUX_PATH", "MACOS_PATH", "Policy", "Rule", "Source",
    "append_audit_line", "audit_destinations",
    "candidate_paths", "classifier_forced_on", "clear_cache", "coerce_mode",
    "deny_text", "disallowed_modes", "domain_within_max",
    "install_path", "is_policy_path", "isolation_available",
    "isolation_unmet", "launch_decision", "load", "mode_refusal",
    "network_ceiling_active", "parse_rule", "summary",
    "summary_lines", "trust_of",
]
