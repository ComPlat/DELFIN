"""The one way out to the network for a sandboxed command.

A command that runs isolated (a locked session, an unattended run, a forced
isolation) reaches the network only through this proxy, which runs in the
agent process, outside every sandbox. It lets through the domains the user
allows and nothing else: a command cannot post a workspace file to an
arbitrary host, reach an internal service, or ask the cloud metadata
endpoint for credentials. The sandbox makes the proxy the only door --
a network namespace under bubblewrap, the socket guard under Landlock --
so a tool that ignores the proxy settings simply has no network.

The proxy listens on a Unix socket in a private (0700) directory, and the
sandbox helper forwards a loopback port to it. Every request must carry the
proxy token (``Proxy-Authorization``); the token reaches the command through
its environment only. Supported: ``CONNECT host:port`` (HTTPS, git over
HTTPS) and plain ``http://`` requests. A refused request answers 403 with
the reason and the setting that would allow it.

Settings (``agent.sandbox_network``): ``allowed_domains`` adds domains
(``example.org`` or ``*.example.org``), ``allowed_ports`` replaces the port
list, ``mode`` is ``"proxy"`` (default), ``"none"`` or ``"open"``,
``upload_ask_bytes`` the request body size above which a request counts
as an upload (default 1 MiB), ``upload_domains`` the hosts (same forms as
``allowed_domains``) that may receive uploads when nobody can be asked.

Decisions per request (``EgressProxy.decide``), for the session whose
token the request carries (``token_for``):

0. a server of the session's own on the loopback (``_own_server``: a
   LISTENER its background jobs hold at the address the request goes to,
   or one only processes of the command that sent the request hold, told
   apart by the sending helper's pid) passes in every mode, writes
   included, and is connected to the loopback directly;
1. a port outside ``allowed_ports`` is refused;
2. a ``web_fetch(domain:...)`` permission rule (``permission_rules``,
   when that module is present) denies, asks or allows first;
3. a KNOWN host -- the defaults, ``allowed_domains``, and what the
   session itself is configured to use (its model endpoint, its git
   remotes, its pip and conda indexes) -- passes; an upload to it
   (a body above ``upload_ask_bytes``) is asked when someone can be
   asked. With nobody to ask (plan, bypass, no approval channel, the
   process token) a WRITE to it -- POST/PUT/PATCH/DELETE in plain HTTP,
   a body above ``upload_ask_bytes``, or more than that many bytes sent
   inside a CONNECT tunnel -- is refused, recorded as
   ``egress_upload_refused`` (a blocked event: it reaches the attention
   inbox), unless the host is in ``upload_domains`` or is a model
   endpoint this process registered (``note_endpoint``); those pass and
   are recorded as ``egress_upload``. A read (GET, a tunnel that sends
   less than the limit) passes as before. Inside TLS the method is not
   visible, so a write below the limit cannot be told from a read; the
   limit bounds what one connection carries, it does not make a small
   write visible;
4. an UNKNOWN host, and any POST/PUT/PATCH to one, is asked when the
   session has an approval channel and is not in plan or bypass mode;
   otherwise refused with a message naming the host and the rule that
   would allow it. An answer is kept for the session.

5. a plain-HTTP request to a host steps 1-4 let through whose URL carries
   encoded data (``web_tools.url_payload_reason``: a long query, or a run
   that looks like hex, a UUID or base64 in the query or the host name)
   is asked once per host where someone can be asked and refused
   otherwise (``egress_payload_refused``), unless the host is named for
   uploads.

Known hosts include the hosts of URLs the user wrote in a typed message
of the session (``user_named_hosts``). ``web_fetch``, which reads in the
agent process and not through the proxy, takes the same host decision
before it resolves anything (``settle_fetch``); a question answered for
one of them holds for the other.

What a session sends is counted per host (``note_sent``: every byte a
command writes through the proxy, and each web_fetch's request) and
recorded when the total crosses 1 byte, 64 KiB, 1 MiB, 16 MiB or 256
MiB: a non-blocking ``egress_sent`` event and an ``egress`` line in the
audit log. ``sent_by_host`` reads the totals.

The process-wide token (``self.token``) carries no session: allow-list
only, unknown refused -- the behaviour before sessions existed.

The mode is read when the process first asks; a later change to the
settings file may tighten it at once but loosens it only at the next
start, so a command that edits the file cannot switch the proxy off for
the session it runs in. ``upload_domains`` follows the same rule: the
list read when the proxy starts is a ceiling, a host removed from the
file later loses uploads at once, a host added waits for the next start.

Rejected: a lower tunnel limit for API hosts such as ``api.github.com``
(a small authenticated write still fits under any limit a read needs);
refusing every write method attended as well (the person is there to be
asked, and a refused question would cost function for no gain).
"""
from __future__ import annotations

import base64
import ipaddress
import os
import re
import secrets
import select
import socket
import struct
import tempfile
import threading
import weakref
from typing import Callable, Optional
from urllib.parse import urlsplit

DEFAULT_ALLOWED_DOMAINS = (
    # Python packages
    "pypi.org", "files.pythonhosted.org",
    # conda / micromamba
    "conda.anaconda.org", "repo.anaconda.com", "repo.prefix.dev",
    # git over HTTPS and release downloads
    "github.com", "api.github.com", "codeload.github.com",
    "objects.githubusercontent.com", "raw.githubusercontent.com",
    "release-assets.githubusercontent.com",
    # A project's own environment in other languages: the npm registry and
    # the two CDNs browser pages load their libraries from, Rust's and Go's
    # package indexes. Read-only like the rest: an upload to them is still
    # held by the rules below. Measured 2026-10-19: a browser game could
    # not fetch three.js (curl exit 56, the CDN unknown under Bypass), and
    # the agent rewrote a 3D renderer by hand instead.
    "registry.npmjs.org", "cdn.jsdelivr.net", "unpkg.com",
    "crates.io", "static.crates.io", "index.crates.io",
    "proxy.golang.org", "sum.golang.org",
)
DEFAULT_ALLOWED_PORTS = (80, 443)
DEFAULT_UPLOAD_ASK_BYTES = 1024 * 1024

_MAX_HEADER = 64 * 1024
_UPLOAD_METHODS = ("POST", "PUT", "PATCH")
# What counts as a write to a KNOWN host when nobody can be asked.
_WRITE_METHODS = ("POST", "PUT", "PATCH", "DELETE")


def _is_loopback(host: str) -> bool:
    h = str(host or "").strip("[]").lower()
    return h in ("localhost", "::1") or h.startswith("127.")


def _own_inodes(perms) -> set:
    """Listener inodes the background jobs of ``perms``'s session hold."""
    try:
        from .bash_jobs import own_listening_sockets
        return own_listening_sockets(
            str(getattr(perms, "task_session_id", "") or ""))
    except Exception:
        return set()


def _loopback_addr(host: str) -> str:
    """The address the proxy connects to for a loopback ``host``.

    A literal loopback ADDRESS is kept as written: ``127/8`` is a subnet,
    and a program that runs two servers on one port number puts them on two
    of its addresses (``127.0.0.2:8080`` next to ``127.0.0.1:8080``). The
    rule that decides whether a listener is the session's own asks the
    kernel about one address, so collapsing every ``127.*`` to
    ``127.0.0.1`` would lose the session's own listener at the address it
    bound -- and, at the connect site, reach a different server than the
    one that was judged. Only a NAME (``localhost``) and a bracketed or
    unbracketed IPv6 loopback have no address of their own here, and they
    resolve to the loopback the session's jobs are told about.
    """
    text = str(host or "").strip().strip("[]")
    try:
        if ipaddress.ip_address(text).is_loopback:
            return text
    except ValueError:
        pass
    return "127.0.0.1"


def _peer_pid(conn) -> int:
    """The process on the other end of a Unix-socket connection (the
    sandbox helper whose forwarder carries the command's request), or 0."""
    try:
        cred = conn.getsockopt(socket.SOL_SOCKET, socket.SO_PEERCRED,
                               struct.calcsize("3i"))
        pid, _uid, _gid = struct.unpack("3i", cred)
        return pid if pid > 0 else 0
    except (OSError, AttributeError, struct.error):
        return 0


def _own_server(perms, host: str, port: int, peer_pid: int = 0) -> bool:
    """Whether ``host:port`` is a server of the requesting session's own on
    the loopback: a listener one of its running background jobs holds
    (``_own_inodes``), or one only processes below the sandbox helper that
    sent the request hold (``peer_pid``, ``socket_guard.owns_loopback``):
    a test that serves a fake endpoint to itself, a server started in the
    same command. Such a request stays on this machine between the
    session's own processes: it is let through for a session's token in
    every mode, writes included, and connected to the loopback itself.

    Judged at the ADDRESS the proxy connects to (``_loopback_addr``), never
    by the port number alone. ``[::1]:P`` and ``127.0.0.1:P`` are two
    endpoints in one network namespace and both bind at once, so a session
    whose job listens on one of them must not open the other, where a host
    service may sit. The listener's inode says which address it is on; a
    port number does not.

    The helper's own sockets (the forwarder) do not count. The process
    token, other ports and every other host go on to the rules. Measured
    2026-11-15: 118 refusals in one unattended swarm run, each a POST of a
    test to the scripted endpoint it served itself."""
    if perms is None or not _is_loopback(host):
        return False
    try:
        from . import socket_guard as _sg
        address = ipaddress.ip_address(_loopback_addr(host))
        if _sg.owns_loopback(address, port, _own_inodes(perms)):
            return True
        if not peer_pid:
            return False
        # The helper forwards for the command below it; its own sockets (the
        # forwarder listening for the proxy itself) are excluded.
        return _sg.owns_loopback(address, port, (), peer_pid,
                                 include_root=False)
    except Exception:
        return False


def _settings() -> dict:
    try:
        from delfin.user_settings import load_settings
        agent = (load_settings() or {}).get("agent") or {}
        net = agent.get("sandbox_network") or {}
        return net if isinstance(net, dict) else {}
    except Exception:
        return {}


def _string_list(value) -> list:
    """A settings value as a list of non-empty strings; [] for anything else."""
    if isinstance(value, str):
        value = [value]
    if not isinstance(value, (list, tuple)):
        return []
    return [str(v).strip() for v in value if str(v or "").strip()]


_MODE_ORDER = {"none": 0, "proxy": 1, "open": 2}
_MODE_AT_START: Optional[str] = None


def network_mode() -> str:
    """``proxy`` (default), ``none`` or ``open``, from the settings.

    The first answer in a process is kept as its ceiling: a later value
    that is stricter applies, a looser one waits for the next start."""
    global _MODE_AT_START
    mode = str(_settings().get("mode") or "proxy").strip().lower()
    mode = mode if mode in _MODE_ORDER else "proxy"
    # A managed domain ceiling holds only behind the proxy, so "open" is
    # not available under one (managed_policy.allowed_domains_max).
    if mode == "open":
        try:
            from . import managed_policy as _mp
            if _mp.network_ceiling_active():
                mode = "proxy"
        except Exception:
            mode = "proxy"
    if _MODE_AT_START is None:
        _MODE_AT_START = mode
        return mode
    if _MODE_ORDER[mode] > _MODE_ORDER[_MODE_AT_START]:
        return _MODE_AT_START
    return mode


# -- what the session itself is configured to reach ------------------------

_ENDPOINT_HOSTS: set = set()


def _host_of(url: str) -> str:
    try:
        return (urlsplit(str(url or "").strip()).hostname or "").lower()
    except ValueError:
        return ""


#: ``(host, port)`` of each model endpoint this process talks to. Kept
#: separately from ``_ENDPOINT_HOSTS`` because the port gate runs before
#: any host reasoning: a known host on an unlisted port never reaches it.
_ENDPOINT_ADDRESSES: set = set()


def note_endpoint(url: str) -> None:
    """Register a model endpoint this process talks to, so a script the
    agent starts can call the same endpoint.

    The host AND the port: a local model server listens on neither 80 nor
    443 (Ollama 11434, vLLM 8000, llama.cpp 8080), and the port gate
    refuses before the host is considered. Registering the host alone
    therefore left every local endpoint unreachable from anything the
    agent starts, while the configured remote endpoints on 443 worked --
    so the gap appeared only in a local-only installation.
    """
    host = _host_of(url)
    if not host:
        return
    _ENDPOINT_HOSTS.add(host)
    try:
        parts = urlsplit(str(url or "").strip())
        port = parts.port or (443 if parts.scheme == "https" else 80)
    except ValueError:
        return
    _ENDPOINT_ADDRESSES.add((host, int(port)))


def _is_endpoint_address(host: str, port: int) -> bool:
    """Whether ``(host, port)`` is a model endpoint this process uses.

    Exact pair only: a configured endpoint on 11434 does not open 11434
    on any other host, and does not open another port on its own host.
    """
    return (str(host or "").lower(), int(port)) in _ENDPOINT_ADDRESSES


def _index_urls() -> list[str]:
    """pip and conda index URLs from the environment and their config files."""
    urls: list[str] = []
    for var in ("PIP_INDEX_URL", "PIP_EXTRA_INDEX_URL", "UV_INDEX_URL",
                "UV_EXTRA_INDEX_URL", "CONDA_CHANNEL_ALIAS"):
        urls += (os.environ.get(var) or "").split()
    home = os.path.expanduser("~")
    files = [os.path.join(home, ".config", "pip", "pip.conf"),
             os.path.join(home, ".pip", "pip.conf"), "/etc/pip.conf",
             os.path.join(home, ".condarc"), os.path.join(home, ".mambarc"),
             os.environ.get("CONDARC") or "", os.environ.get("PIP_CONFIG_FILE") or ""]
    for path in files:
        if not path:
            continue
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                urls += re.findall(r"https?://[^\s'\",]+", fh.read(65536))
        except OSError:
            continue
    return urls


_GIT_REMOTES: dict = {}


def git_remotes(workspace) -> list[str]:
    """The workspace repository's remote URLs (fetch and push). Cached per
    process and workspace: the first network decision of a session takes
    the snapshot, so a remote a command adds later widens nothing. Read
    with ``safe_git`` (the repository is the workspace's; no program it
    names runs)."""
    key = str(workspace or "")
    if not key:
        return []
    if key not in _GIT_REMOTES:
        out: list[str] = []
        try:
            from . import safe_git
            done = safe_git.run(["remote", "-v"], key, timeout=5)
            if done.returncode == 0:
                for line in done.stdout.splitlines():
                    parts = line.split()
                    if len(parts) >= 2 and parts[1] not in out:
                        out.append(parts[1])
        except Exception:
            out = []
        _GIT_REMOTES[key] = out
    return _GIT_REMOTES[key]


def configured_domains(workspace=None) -> list[str]:
    """Hosts the session is configured to use beyond the defaults: the
    ``allowed_domains`` setting, the model endpoints, the pip/conda indexes
    and the workspace's HTTPS git remotes.

    A remote is the workspace's to name (a cloned or unpacked repository
    names any), so it widens only reads: its host passes the proxy as a
    known host, where an upload is judged as for every known host (asked,
    or with nobody to ask refused unless ``upload_domains`` names it). An
    ``http://`` remote names no host here: a plain-HTTP POST to a known
    host passes in an attended session, and a remote must not grant that.
    A remote host reaches public addresses only (``_connect_public`` is
    asked without the workspace)."""
    out = [str(d) for d in (_settings().get("allowed_domains") or [])]
    out += sorted(_ENDPOINT_HOSTS)
    out += [h for h in (_host_of(u) for u in _index_urls()) if h]
    out += [h for h in (_host_of(u) for u in git_remotes(workspace)
                        if u.startswith("https://")) if h]
    return out


def named_domains() -> list[str]:
    """The hosts the user's configuration names for reads: the default
    allow-list and ``agent.sandbox_network.allowed_domains``. Not the
    workspace's remotes or the model endpoints (``configured_domains``
    adds those): a repository names its remotes itself."""
    return list(DEFAULT_ALLOWED_DOMAINS) + _string_list(
        _settings().get("allowed_domains"))


def upload_named_domains() -> list[str]:
    """The hosts ``agent.sandbox_network.upload_domains`` names: where the
    user said uploads may go."""
    return _string_list(_settings().get("upload_domains"))


_NETWORK_ASK_LOCKS: dict = {}
_NETWORK_ASK_GUARD = threading.Lock()


def network_ask_lock(scope, key: str) -> threading.Lock:
    """The lock one question about ``key`` is asked under, for the session
    whose shared answers are ``scope`` (``KitToolPermissions.
    network_answers``, the same object in its sub-agents). A caller that
    finds it held waits for the first answer instead of asking again."""
    k = (id(scope), str(key))
    with _NETWORK_ASK_GUARD:
        lock = _NETWORK_ASK_LOCKS.get(k)
        if lock is None:
            if len(_NETWORK_ASK_LOCKS) > 4096:
                for old in [o for o, l in _NETWORK_ASK_LOCKS.items()
                            if not l.locked()]:
                    del _NETWORK_ASK_LOCKS[old]
            lock = _NETWORK_ASK_LOCKS[k] = threading.Lock()
        return lock


def _shared_answers(perms):
    """The session's shared answers (``network_answers``), or None."""
    got = getattr(perms, "network_answers", None)
    return got if isinstance(got, set) else None


def user_named_hosts(perms) -> list[str]:
    """Hosts of the http(s) URLs the user wrote in a typed message of this
    session (``KitToolPermissions.user_named_urls``, filled only from the
    person's own words: never a sub-agent's prompt or harness text). The
    user asked for them, so they count as known: reads pass unasked, and
    an upload to them is judged as for every known host."""
    out: list[str] = []
    for url in list(getattr(perms, "user_named_urls", None) or ()):
        host = _host_of(url)
        if host and host not in out:
            out.append(host)
    return out


# -- bytes sent, per session and host ---------------------------------------

#: Totals at which a session's bytes to one host are recorded (security
#: event ``egress_sent`` and an ``egress`` line in the audit log): the
#: first byte, then 64 KiB, 1 MiB, 16 MiB and 256 MiB.
_SENT_REPORT_AT = (1, 64 * 1024, 1024 * 1024, 16 * 1024 * 1024,
                   256 * 1024 * 1024)
_SENT: dict = {}
_SENT_LOCK = threading.Lock()


def _session_key(perms) -> str:
    """The count's key: the session id, else a token kept on the
    permissions object itself. Not id(perms): CPython reuses an id once
    the object is gone, and a new session then inherited the old one's
    total (and missed its own first-byte record)."""
    sid = str(getattr(perms, "task_session_id", "") or "")
    if sid:
        return sid
    if perms is None:
        return "process"
    token = getattr(perms, "_egress_count_key", "")
    if not token:
        token = "perms-" + secrets.token_hex(8)
        try:
            setattr(perms, "_egress_count_key", token)
        except Exception:
            return f"perms-{id(perms)}"
    return token


def note_sent(perms, host: str, nbytes: int, via: str) -> None:
    """Count ``nbytes`` the session of ``perms`` sent to ``host`` (through
    the proxy, or a web tool's request). Records the total when it crosses
    one of ``_SENT_REPORT_AT``. Never raises."""
    try:
        n = int(nbytes)
        host = str(host or "").lower()
        if n <= 0 or not host:
            return
        key = (_session_key(perms), host)
        with _SENT_LOCK:
            before = _SENT.get(key, 0)
            after = before + n
            _SENT[key] = after
        if not any(before < t <= after for t in _SENT_REPORT_AT):
            return
        detail = f"{host}: {after} bytes sent this session ({via})"
        _note_event("egress_sent", detail, False)
        from . import audit_log
        audit_log.append({"tool": "egress", "decision": "ok",
                          "command": detail, "host": host,
                          "bytes_sent": after, "via": via},
                         session_id=str(getattr(perms, "task_session_id", "")
                                        or ""))
    except Exception:
        pass


def sent_by_host(perms) -> dict:
    """``{host: bytes}`` the session of ``perms`` has sent so far."""
    key = _session_key(perms)
    with _SENT_LOCK:
        return {h: n for (k, h), n in _SENT.items() if k == key}


def _resolve(host: str, port: int) -> list[str]:
    try:
        return sorted({f"{info[4][0]}:{port}" for info in socket.getaddrinfo(
            host, port, 0, socket.SOCK_STREAM)})
    except (OSError, ValueError, UnicodeError):
        return []


def direct_tcp_endpoints(workspace=None) -> list[str]:
    """``ip:port`` a command may reach WITHOUT the proxy, because the
    protocol is not HTTP: the SLURM controller, git remotes over SSH, and
    license servers named in ``*_LICENSE_FILE`` (``port@host``; port 0 =
    every port of that host, since a FlexLM vendor daemon listens on a
    port of its own). Cached per workspace: it resolves names."""
    key = str(workspace or "")
    if key not in _DIRECT_TCP:
        _DIRECT_TCP[key] = _direct_tcp_endpoints(workspace)
    return list(_DIRECT_TCP[key])


_DIRECT_TCP: dict = {}


#: SSH remotes whose host no setting names, already said in this process.
_SSH_REMOTE_NOTED: set = set()


def _ssh_route_allowed(host: str, url: str) -> bool:
    """Whether an SSH remote's host may get a direct TCP route: named by
    the default allow-list or ``agent.sandbox_network.allowed_domains``,
    which the workspace does not write. A direct route bypasses the proxy
    (no upload limit, no question), so a host the repository alone names
    gets none; that is recorded once."""
    if domain_allowed(host, named_domains()):
        return True
    if host not in _SSH_REMOTE_NOTED:
        _SSH_REMOTE_NOTED.add(host)
        _note_event("network", f"the workspace's git remote {url[:80]} names "
                    f"{host}, which no setting names: no direct TCP route "
                    "for it (add it to agent.sandbox_network.allowed_domains "
                    "to reach it over SSH from a command)", False)
    return False


def _direct_tcp_endpoints(workspace) -> list[str]:
    out = list(slurm_controllers())
    for url in git_remotes(workspace):
        m = re.match(r"^ssh://(?:[^@/]+@)?(\[[^\]]+\]|[^:/]+)(?::(\d+))?/", url)
        if m:
            host = m.group(1).strip("[]")
            if _ssh_route_allowed(host, url):
                out += _resolve(host, int(m.group(2) or 22))
            continue
        m = re.match(r"^(?:[^@/:]+@)?([A-Za-z0-9.\-]+):(?!//)", url)
        if m and "://" not in url and _ssh_route_allowed(m.group(1), url):
            out += _resolve(m.group(1), 22)
    for var, value in os.environ.items():
        if not var.upper().endswith("LICENSE_FILE"):
            continue
        for entry in re.split(r"[:;]", value or ""):
            m = re.match(r"^\s*(\d*)@([A-Za-z0-9.\-]+)\s*$", entry)
            if m:
                out += [f"{hp.rsplit(':', 1)[0]}:0"
                        for hp in _resolve(m.group(2), int(m.group(1) or 27000))]
    return sorted(set(out))


def domain_allowed(host: str, allowed) -> bool:
    host = (host or "").strip().lower().rstrip(".")
    if not host:
        return False
    for entry in allowed:
        entry = str(entry or "").strip().lower().rstrip(".")
        if not entry:
            continue
        if entry.startswith("*."):
            if host.endswith(entry[1:]) and host != entry[2:]:
                return True
        elif host == entry:
            return True
    return False


def _short_base() -> Optional[str]:
    """A directory whose paths stay inside a Unix socket's 104-108 bytes.

    TMPDIR on a cluster is often a long job scratch path, where binding
    the proxy socket failed and an isolated command had no network."""
    candidates = [tempfile.gettempdir(), "/tmp", "/var/tmp", "/dev/shm"]
    for base in candidates:
        try:
            if (len(base) <= 60 and os.path.isdir(base)
                    and os.access(base, os.W_OK | os.X_OK)):
                return base
        except OSError:
            continue
    return None


class EgressProxy:
    """A minimal forward proxy with a domain allow-list. Thread per client."""

    def __init__(self, allowed_domains=None, allowed_ports=None, *,
                 connector: Optional[Callable[[str, int, float], socket.socket]] = None,
                 on_refusal: Optional[Callable[[str], None]] = None,
                 upload_ask_bytes: Optional[int] = None,
                 upload_domains=None):
        conf = _settings()
        extra = conf.get("allowed_domains") or []
        self.allowed_domains = tuple(allowed_domains if allowed_domains is not None
                                     else list(DEFAULT_ALLOWED_DOMAINS) + list(extra))
        # Hosts that may receive an upload with nobody to ask. Read once:
        # the settings file is a ceiling the session cannot raise for
        # itself (see the module docstring); a list passed in is final.
        self._upload_from_settings = upload_domains is None
        self.upload_domains = tuple(
            str(d) for d in (upload_domains if upload_domains is not None
                             else _string_list(conf.get("upload_domains"))))
        ports = allowed_ports if allowed_ports is not None else conf.get("allowed_ports")
        self.allowed_ports = tuple(int(p) for p in (ports or DEFAULT_ALLOWED_PORTS))
        try:
            limit = int(upload_ask_bytes if upload_ask_bytes is not None
                        else conf.get("upload_ask_bytes") or DEFAULT_UPLOAD_ASK_BYTES)
        except (TypeError, ValueError):
            limit = DEFAULT_UPLOAD_ASK_BYTES
        self.upload_ask_bytes = max(0, limit)
        self.token = secrets.token_urlsafe(32)
        self._connector = connector or self._connect_public
        self._on_refusal = on_refusal
        # token -> weakref to the session's permissions; id(perms) -> token.
        self._sessions: dict = {}
        self._session_tokens: dict = {}
        self._token_files: dict = {}
        # (id(perms), host, kind) -> the user's answer, kept for the session.
        self._answers: dict = {}
        self._ask_lock = threading.Lock()
        self._dir = tempfile.mkdtemp(prefix="dlf-egress-", dir=_short_base())
        os.chmod(self._dir, 0o700)
        self.socket_path = os.path.join(self._dir, "proxy.sock")
        # The sandbox helper reads the token from here (0600), never from
        # its command line, which every user on the machine can read.
        token_path = os.path.join(self._dir, "token")
        fd = os.open(token_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(fd, "w") as fh:
            fh.write(self.token)
        self._server = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
        self._server.bind(self.socket_path)
        os.chmod(self.socket_path, 0o600)
        self._server.listen(64)
        self._closed = False
        self.tcp_port = 0
        self._tcp = None
        threading.Thread(target=self._accept_loop, args=(self._server,),
                         name="delfin-egress-proxy", daemon=True).start()

    def ensure_tcp(self) -> int:
        """A loopback port as well, for a sandbox without a forwarder of its
        own (macOS Seatbelt). The token is required there as everywhere."""
        if self._tcp is None:
            self._tcp = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
            self._tcp.bind(("127.0.0.1", 0))
            self._tcp.listen(64)
            self.tcp_port = self._tcp.getsockname()[1]
            threading.Thread(target=self._accept_loop, args=(self._tcp,),
                             name="delfin-egress-proxy-tcp", daemon=True).start()
        return self.tcp_port

    # -- lifecycle ----------------------------------------------------------
    def close(self) -> None:
        self._closed = True
        for srv in (self._server, self._tcp):
            if srv is None:
                continue
            try:
                srv.close()
            except OSError:
                pass
        for p in (self.socket_path, os.path.join(self._dir, "token"),
                  *self._token_files.values()):
            try:
                os.unlink(p)
            except OSError:
                pass
        try:
            os.rmdir(self._dir)
        except OSError:
            pass

    def _accept_loop(self, server) -> None:
        while not self._closed:
            try:
                conn, _ = server.accept()
            except OSError:
                return
            threading.Thread(target=self._serve, args=(conn,), daemon=True).start()

    # -- policy -------------------------------------------------------------
    @staticmethod
    def _connect_public(host: str, port: int, timeout: float) -> socket.socket:
        """Public addresses only -- except for a host the user configured
        (a model endpoint, an index, ``allowed_domains``), which may be on
        the private network; a workspace's git remote is not asked here
        (no workspace is passed), so it reaches public addresses only.
        Link-local and the cloud metadata addresses never."""
        from .web_tools import _checked_create_connection
        if not domain_allowed(host, configured_domains()):
            return _checked_create_connection((host, port), timeout=timeout)
        last: Optional[BaseException] = None
        for af, socktype, proto, _c, sockaddr in socket.getaddrinfo(
                host, port, 0, socket.SOCK_STREAM):
            ip = ipaddress.ip_address(str(sockaddr[0]).split("%", 1)[0])
            if getattr(ip, "ipv4_mapped", None) is not None:
                ip = ip.ipv4_mapped
            if ip.is_link_local or str(ip) in ("100.100.100.200", "168.63.129.16"):
                last = OSError(f"refused: link-local / metadata address {ip}")
                continue
            sock = socket.socket(af, socktype, proto)
            sock.settimeout(timeout)
            try:
                sock.connect(sockaddr)
                return sock
            except OSError as exc:
                last = exc
                sock.close()
        raise last or OSError(f"cannot resolve {host}")

    # -- sessions -----------------------------------------------------------
    def token_for(self, perms) -> str:
        """The token that identifies ``perms``'s commands to the proxy; the
        process token for None."""
        if perms is None:
            return self.token
        key = id(perms)
        token = self._session_tokens.get(key)
        if token is not None and self._sessions.get(token, lambda: None)() is perms:
            return token
        token = secrets.token_urlsafe(32)
        self._session_tokens[key] = token
        try:
            self._sessions[token] = weakref.ref(perms)
            weakref.finalize(perms, self._forget, key, token)
        except TypeError:
            self._sessions[token] = lambda _p=perms: _p
        return token

    def token_file_for(self, perms) -> str:
        """A 0600 file holding ``token_for(perms)``: the sandbox helper reads
        it there, never from its command line."""
        if perms is None:
            return os.path.join(self._dir, "token")
        token = self.token_for(perms)
        path = self._token_files.get(token)
        if path is None:
            path = os.path.join(self._dir, "token-" + secrets.token_hex(8))
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            with os.fdopen(fd, "w") as fh:
                fh.write(token)
            self._token_files[token] = path
        return path

    def _forget(self, key: int, token: str) -> None:
        self._sessions.pop(token, None)
        if self._session_tokens.get(key) == token:
            self._session_tokens.pop(key, None)
        for k in [k for k in self._answers if k[0] == key]:
            self._answers.pop(k, None)
        path = self._token_files.pop(token, None)
        if path:
            try:
                os.unlink(path)
            except OSError:
                pass

    # -- decisions ----------------------------------------------------------
    @staticmethod
    def _rule_verdict(host: str, perms) -> Optional[tuple]:
        """``(verdict, rule text, error)`` from a ``web_fetch(domain:...)``
        permission rule, or None; ``error`` is "" for a rule that was read.
        Uses ``permission_rules`` when present; without the module there
        are no rules to apply.

        A rule that cannot be read is answered ``("deny", "", <error
        type>)``, not None: returning None here means "no rule named this
        host", and the caller would then treat a host a user rule may have
        denied as merely unknown and offer it as a question. None is
        reserved for the two cases where the absence is the truth."""
        try:
            from . import permission_rules as pr
        except ImportError:
            return None
        try:
            ws = getattr(perms, "workspace", None)
            rs = pr.load(ws)
            args = {"url": f"https://{host}/"}
            hit = pr.friction(rs, "web_fetch", args, ws)
            if hit:
                return hit[0], str(getattr(hit[1], "text", hit[1])), ""
            rule = pr.allows(rs, "tool", "web_fetch", args, ws)
            if rule is not None:
                return "allow", str(getattr(rule, "text", rule)), ""
        except Exception as exc:                   # noqa: BLE001
            return "deny", "", type(exc).__name__
        return None

    def known(self, host: str, perms=None) -> bool:
        return domain_allowed(host, list(self.allowed_domains) + configured_domains(
            getattr(perms, "workspace", None)) + user_named_hosts(perms))

    def upload_allowed(self, host: str) -> bool:
        """Whether ``host`` may receive an upload when nobody can be asked:
        named in ``upload_domains`` (and still named in the settings file,
        when the list came from there), or a model endpoint this process
        registered itself."""
        if domain_allowed(host, sorted(_ENDPOINT_HOSTS)):
            return True
        allowed = list(self.upload_domains)
        if self._upload_from_settings:
            now = set(_string_list(_settings().get("upload_domains")))
            allowed = [d for d in allowed if d in now]
        return domain_allowed(host, allowed)

    @staticmethod
    def _can_ask(perms, rule_ask: bool = False) -> bool:
        """Whether the session has someone to ask: an approval channel, in
        a mode that asks (a permission rule's ask holds in every mode)."""
        mode = str(getattr(perms, "mode", "") or "")
        return getattr(perms, "confirm_callback", None) is not None and (
            rule_ask or mode not in ("plan", "bypassPermissions"))

    def _unattended_write(self, host: str, port: int, method: str,
                          body_bytes: int) -> Optional[str]:
        """The refusal for a write to a known host with nobody to ask, or
        None when ``host`` is named for uploads (recorded, not blocked)."""
        size = (f"{body_bytes} bytes" if body_bytes > self.upload_ask_bytes
                else f"a {method} request")
        if self.upload_allowed(host):
            _note_event("egress_upload", f"{host}: {size} (upload_domains)",
                        False)
            return None
        _note_event("egress_upload_refused",
                    f"{host}:{port}: {size}, nobody to ask", True)
        return (f"blocked by DELFIN's egress proxy: {size} to {host} is an "
                "upload, and nobody can be asked about it. Reads from "
                f"{host} still work. To let this session upload to {host} "
                f"unattended, the user adds {host} to "
                "agent.sandbox_network.upload_domains in "
                "~/.delfin_settings.json. Do not retry it or send the same "
                "data another way.")

    def _refused_port_note(self, host: str, port: int) -> str:
        """The sentence on a refused LOOPBACK port: the route that exists,
        so the command stops retrying the same connect.

        Measured 2026-11-26 on ONE host, in this project's own development
        cage: the agent's own servers on the loopback were already
        reachable with no setting at all (a listener of the command
        itself: raw connect CONNECTED, GET and POST through the proxy 200;
        a listener of the session's background jobs, used from a later
        command: 200), while host services on the same loopback were
        refused with EACCES on the ports 11434, 5432, 631 and 8088 --
        because on that host the cage shares the host's network namespace.
        That is one configuration on one day, not a law: on a host whose
        cage has its own network namespace, or that runs no services on
        the loopback, the same requests behave differently.

        What the sentence below may state as general is the part the
        product itself guarantees, not the measurement: a loopback port is
        not opened by naming it in ``allowed_ports`` alone, and a command
        carries no provider key (``_scrubbed_bash_env`` removes them,
        ``_SECRET_ENV_MARKERS``), so posting to a model endpoint from a
        script cannot work at ANY port. Saying only "add it to
        allowed_ports" sent agents to ask the user for exactly that.

        Only the sentence changes; no verdict here depends on it. Empty for
        a non-loopback host, where this note would be wrong.
        """
        if not _is_loopback(host):
            return ""
        return (" A server THIS session started is let through on the loopback "
                "with no setting at all: a listener of the command itself, or "
                "one of the session's background jobs. This port is not one of "
                "them, so whatever answers there was not started by this "
                "session -- on a shared host's loopback that is a service of "
                "the machine or of another user, and it stays refused. A model "
                "endpoint is not reachable from a command at any port either: "
                "the command gets no provider key (DELFIN makes its own model "
                "calls), so a script that posts to a model server cannot work. "
                "Do not retry it; if this session genuinely has a server on "
                "this port, the user can name it in "
                "agent.sandbox_network.allowed_ports.")

    def decide(self, host: str, port: int, *, method: str = "CONNECT",
               body_bytes: int = 0, perms=None,
               peer_pid: int = 0) -> tuple[str, str, bool]:
        """``(verdict, reason, upload)``; verdict is allow, ask or deny."""
        # The session's own server on this machine (_own_server), for a
        # session's token only -- the process token and every other port
        # and host go on below.
        if _own_server(perms, host, port, peer_pid):
            return "allow", "", False
        # The port of a model endpoint the session is configured to use,
        # for that host only. Everything below still judges it as any
        # known host: the administrator's ceiling, the host allow-list and
        # the upload rules are unchanged, and no other host gains the port.
        if port not in self.allowed_ports and not _is_endpoint_address(host, port):
            return "deny", (
                f"blocked by DELFIN's egress proxy: port {port} is not allowed "
                f"(allowed: {', '.join(map(str, self.allowed_ports))}; "
                "setting agent.sandbox_network.allowed_ports)"
                + self._refused_port_note(host, port)), False
        # The administrator's ceiling comes before every user rule, known
        # host and question: outside it nothing reaches the host. An
        # unreadable trusted policy is handled (closed) by managed_policy;
        # a ceiling that cannot be evaluated at all is refused here rather
        # than assumed to hold -- a ceiling nobody could read is not a
        # ceiling that admitted the host.
        try:
            from . import managed_policy as _mp
            within = _mp.domain_within_max(host)
        except Exception as exc:
            return "deny", (
                f"blocked by DELFIN's egress proxy: whether {host} is within "
                "the administrator's managed policy could not be checked "
                f"({type(exc).__name__}); ask the administrator to check "
                "network.allowed_domains_max"), False
        if not within:
            return "deny", (
                f"blocked by DELFIN's egress proxy: {host} is outside the "
                "domains the administrator's managed policy allows "
                "(network.allowed_domains_max); no user setting adds it"), False
        method = (method or "").upper()
        rule = self._rule_verdict(host, perms)
        if rule and rule[0] == "deny" and rule[2]:
            return "deny", ("blocked by DELFIN's egress proxy: the permission "
                            f"rules could not be read ({rule[2]}), so a rule "
                            f"that denies {host} cannot be ruled out"), False
        if rule and rule[0] == "deny":
            return "deny", (f"blocked by DELFIN's egress proxy: the permission "
                            f"rule {rule[1]} denies {host}"), False
        known = self.known(host, perms) or bool(rule and rule[0] == "allow")
        big = body_bytes > self.upload_ask_bytes
        upload = (method in _UPLOAD_METHODS and not known) or big
        if rule and rule[0] == "ask":
            return "ask", f"the permission rule {rule[1]} asks for {host}", upload
        if known and not big:
            return "allow", "", False
        if known:
            return "ask", f"an upload of {body_bytes} bytes to {host}", True
        return "ask", f"{host} is not an allowed domain", upload

    def _no_one_to_ask(self, host: str, why: str) -> str:
        return (f"blocked by DELFIN's egress proxy: {why}, and nobody can be "
                f"asked. To allow {host}, the user adds the permission rule "
                f"web_fetch(domain:{host}) or adds {host} to "
                "agent.sandbox_network.allowed_domains in ~/.delfin_settings.json. "
                f"If {host} is a model endpoint: a command gets no provider "
                "key (DELFIN makes its own model calls), so a script "
                "calling a model API cannot work even once the domain is "
                "allowed; a task that needs a real model answer is run by "
                "DELFIN itself, not by a command. Do not retry it.")

    def settle(self, host: str, port: int, *, method: str = "CONNECT",
               body_bytes: int = 0, perms=None,
               peer_pid: int = 0) -> Optional[str]:
        """Apply ``decide``: None to proceed, else the refusal reason. Asks
        the session's approval channel where there is one and the mode
        allows a question; a known host's upload passes unasked otherwise."""
        # A write to the session's own server is not an upload: it stays
        # between the session's processes on this machine.
        if _own_server(perms, host, port, peer_pid):
            return None
        verdict, why, upload = self.decide(host, port, method=method,
                                           body_bytes=body_bytes, perms=perms)
        if verdict == "deny":
            return why
        rule_ask = verdict == "ask" and why.startswith("the permission rule")
        can_ask = self._can_ask(perms, rule_ask)
        method_u = (method or "").upper()
        writes = (method_u in _WRITE_METHODS
                  or body_bytes > self.upload_ask_bytes)
        if verdict == "allow":
            if not can_ask and writes:
                return self._unattended_write(host, port, method_u or "CONNECT",
                                              body_bytes)
            return None
        known = self.known(host, perms)
        callback = getattr(perms, "confirm_callback", None)
        if not can_ask:
            if known and upload and not rule_ask:
                return self._unattended_write(host, port, method_u or "CONNECT",
                                              body_bytes)
            return self._no_one_to_ask(host, why)
        kind = "upload" if upload else "domain"
        key = (id(perms), host.lower(), kind)
        with self._ask_lock:
            if key not in self._answers:
                what = (f"UPLOAD {body_bytes or 'an unknown number of'} bytes "
                        f"({method or 'CONNECT'}) to {host}:{port}" if upload
                        else f"connect to {host}:{port}")
                preview = (f"A program started by the bash tool wants to {what} "
                           f"through DELFIN's egress proxy ({why}).")
                args = {"url": f"https://{host}:{port}/", "method": method,
                        "bytes": int(body_bytes), "source": "bash child process"}
                try:
                    ok = bool(callback("web_fetch", args, preview))
                except Exception:
                    ok = False
                self._answers[key] = ok
                _note_event("egress_asked", f"{host} {kind}: "
                            + ("approved" if ok else "refused"), not ok)
            ok = self._answers[key]
        if ok:
            return None
        return (f"blocked by DELFIN's egress proxy: the user refused "
                f"{'the upload to ' if upload else ''}{host}. Do not retry it "
                "or reach the same host another way.")

    def settle_fetch(self, url: str, perms) -> Optional[str]:
        """The host decision of ``decide`` for a URL a web tool would read
        in the agent process (``web_fetch``): None to proceed, else the
        refusal. Taken before anything is resolved or sent.

        A known host passes, as for a command. An unknown host is asked
        once per session where someone can be asked; the answer is the
        one ``settle`` keeps for the same host, so one question covers a
        command and a fetch. With nobody to ask it is refused. A
        ``web_fetch(domain:...)`` ask rule was already put to the person
        when the call was dispatched, so it is not asked twice here."""
        try:
            parts = urlsplit(str(url or "").strip())
            host = (parts.hostname or "").lower()
            port = parts.port or (443 if parts.scheme == "https" else 80)
        except ValueError:
            return None          # the fetch itself reports the bad URL
        if not host or parts.scheme not in ("http", "https"):
            return None
        verdict, why, _upload = self.decide(host, port, method="GET",
                                            perms=perms)
        if verdict == "deny":
            return why
        if verdict == "allow" or why.startswith("the permission rule"):
            return None
        key = (id(perms), host, "domain")
        shared = _shared_answers(perms)
        if shared is not None and f"web_fetch:{host}" in shared:
            return None          # allowed once this session (any gate)
        with self._ask_lock:
            answered = self._answers.get(key)
        if answered is None and not self._can_ask(perms):
            return (f"web_fetch refused: {host} is not a host this session "
                    "knows, and nobody can be asked. Nothing was sent, not "
                    f"even a name lookup. A URL can be read when the user "
                    "wrote it in a message, when a web_search result or a "
                    "page fetched in this session showed it, or when its "
                    "host is known (the permission rule "
                    f"web_fetch(domain:{host}) or "
                    "agent.sandbox_network.allowed_domains). For a paper, "
                    "use verify_source or the literature tools; to find a "
                    "page, use web_search and fetch one of its results.")
        if answered is None:
            callback = getattr(perms, "confirm_callback", None)
            preview = (f"web_fetch wants to read {url[:300]} -- {host} is not "
                       "a host this session knows (not an allowed domain, "
                       "not named by you). Allowing it lets this session "
                       f"read from {host} for the rest of the session.")
            scope = shared if shared is not None else perms
            with network_ask_lock(scope, f"web_fetch:{host}"):
                if shared is not None and f"web_fetch:{host}" in shared:
                    return None  # answered while this call waited
                with self._ask_lock:
                    answered = self._answers.get(key)
                if answered is None:
                    try:
                        answered = bool(callback("web_fetch", {"url": url},
                                                 preview))
                    except Exception:
                        answered = False
                    if answered and shared is not None:
                        shared.add(f"web_fetch:{host}")
            with self._ask_lock:
                self._answers[key] = answered
            _note_event("egress_asked", f"{host} domain (web_fetch): "
                        + ("approved" if answered else "refused"),
                        not answered)
        if answered:
            return None
        return (f"web_fetch refused: the user refused {host}. Do not retry "
                "it or reach the same host another way.")

    def host_answers(self, perms) -> dict:
        """``{host: answer}``: the person's answers to the unknown-host
        question (``settle_fetch``) for the session of ``perms``.

        For a caller whose permissions object lives for one decision only
        -- the external CLI backend's gate hook, one process per tool call
        (cli_gate) -- and which keeps the answers in its own session
        state, so the person is asked once per host and session there as
        here. ``restore_host_answers`` puts them back."""
        key = id(perms)
        with self._ask_lock:
            return {k[1]: bool(v) for k, v in self._answers.items()
                    if k[0] == key and k[2] == "domain"}

    def restore_host_answers(self, perms, answers) -> None:
        """Answers ``host_answers`` returned earlier, for ``perms``."""
        key = id(perms)
        with self._ask_lock:
            for host, ok in dict(answers or {}).items():
                if isinstance(host, str) and host:
                    self._answers[(key, host.lower(), "domain")] = bool(ok)

    def _refuse(self, conn: socket.socket, code: int, reason: str) -> None:
        body = (reason + "\n").encode("utf-8", "replace")
        head = (f"HTTP/1.1 {code} {'Forbidden' if code == 403 else 'Proxy Authentication Required' if code == 407 else 'Bad Gateway'}\r\n"
                "Content-Type: text/plain; charset=utf-8\r\n"
                f"Content-Length: {len(body)}\r\n"
                + ('Proxy-Authenticate: Basic realm="delfin"\r\n' if code == 407 else "")
                + "Connection: close\r\n\r\n").encode()
        # The refusal is recorded BEFORE the answer goes out. Recorded after
        # it, a client could read its 403 and look at the record before the
        # serving thread had written it (SLURM 7210626: proxy.refused == []
        # beside a correct 403) -- a security record trailing the event.
        if code == 403 and self._on_refusal is not None:
            try:
                self._on_refusal(reason)
            except Exception:
                pass
        try:
            conn.sendall(head + body)
        except OSError:
            pass

    def _authorised(self, headers: dict) -> tuple[bool, object]:
        """``(ok, perms)``: perms is None for the process token."""
        value = headers.get("proxy-authorization", "")
        if not value.lower().startswith("basic "):
            return False, None
        try:
            user_pass = base64.b64decode(value[6:].strip()).decode("utf-8", "replace")
        except Exception:
            return False, None
        _user, _, password = user_pass.partition(":")
        if secrets.compare_digest(password, self.token):
            return True, None
        ref = self._sessions.get(password)
        if ref is None:
            return False, None
        perms = ref()
        return perms is not None, perms

    def _check(self, host: str, port: int) -> Optional[str]:
        """The session-less decision (process token)."""
        return self.settle(host, port)

    # -- serving ------------------------------------------------------------
    def _serve(self, conn: socket.socket) -> None:
        upstream = None
        try:
            conn.settimeout(30)
            data = b""
            while b"\r\n\r\n" not in data:
                chunk = conn.recv(4096)
                if not chunk:
                    return
                data += chunk
                if len(data) > _MAX_HEADER:
                    self._refuse(conn, 400, "request header too large")
                    return
            head, _, rest = data.partition(b"\r\n\r\n")
            lines = head.decode("latin-1").split("\r\n")
            parts = lines[0].split(" ")
            if len(parts) != 3:
                self._refuse(conn, 400, "malformed request line")
                return
            method, target, version = parts
            headers = {}
            for line in lines[1:]:
                name, _, value = line.partition(":")
                headers[name.strip().lower()] = value.strip()
            ok, perms = self._authorised(headers)
            if not ok:
                self._refuse(conn, 407, "proxy token missing or wrong")
                return
            if method.upper() != "CONNECT":
                # Stand-in substitution (egress_keys): a plain request
                # carrying a bound stand-in is served WHOLE through the
                # cage's own machinery (swarm.branch_cage._serve_injected):
                # the method/path allow-list, the drop of every credential
                # header the command sent, the real credential added, and
                # a response scanned so the value never flows back. One
                # solution, one place — the inline header rewrite that
                # relayed the response unfiltered is gone. A request
                # carrying a stand-in bound elsewhere (or an unbound
                # lookalike) is refused and audited; the check itself
                # fails closed inside serve_plain.
                from . import egress_keys as _ek
                _u = urlsplit(target)
                if _u.scheme == "http" and _u.hostname:
                    _why = _ek.plain_refusal(head, _u.hostname)
                    if _why:
                        self._refuse(conn, 403, _why)
                        return
                    lines = head.decode("latin-1").split("\r\n")
                    _rec = _ek.bound_in_head(head, _u.hostname)
                    if _rec is not None:
                        # One solution, one place: the cage's own serving
                        # machinery answers this connection — the method
                        # and path allow-list, the drop of every credential
                        # header the command sent, the real credential
                        # added, and a response scanned so the value never
                        # flows back. The inline rewrite below is not run:
                        # the record already carries everything needed.
                        from .swarm import branch_cage as _bc
                        _inj = _bc.Injection(
                            _u.hostname, _u.port or 80, header=_rec.header,
                            value=_rec.form.format(_rec.value),
                            routes=[("GET", "/.*"), ("POST", "/.*"),
                                    ("PUT", "/.*"), ("PATCH", "/.*"),
                             ("HEAD", "/.*")],
                            secret=_rec.value, tls=False)
                        _bc._serve_injected(conn, _inj, data,
                                            self._connector, self._on_refusal,
                                            absolute=True)
                        return
                    lines = head.decode("latin-1").split("\r\n")
            peer = _peer_pid(conn) if perms is not None else 0
            meter = None
            if method.upper() == "CONNECT":
                host, _, port_s = target.rpartition(":")
                host = host.strip("[]")
                try:
                    port = int(port_s)
                except ValueError:
                    self._refuse(conn, 400, "CONNECT target needs host:port")
                    return
                why = self.settle(host, port, perms=perms, peer_pid=peer)
                if why:
                    self._refuse(conn, 403, why)
                    return
                if self.upload_ask_bytes and (
                        not self.known(host, perms)
                        or not (self._can_ask(perms)
                                or self.upload_allowed(host))):
                    # Inside a tunnel the method is not visible; what leaves
                    # is. A host the user admitted by answering a question
                    # is asked again once its upload passes the limit; a
                    # known host with nobody to ask is cut there unless it
                    # is named for uploads.
                    meter = (lambda sent, _h=host, _p=port, _perms=perms:
                             self.settle(_h, _p, method="CONNECT",
                                         body_bytes=sent, perms=_perms,
                                         peer_pid=peer) is None)
                upstream = self._open(conn, host, port, perms, peer)
                if upstream is None:
                    return
                conn.sendall(b"HTTP/1.1 200 Connection established\r\n\r\n")
                if rest:
                    upstream.sendall(rest)
                    note_sent(perms, host, len(rest), "proxy")
            else:
                url = urlsplit(target)
                if url.scheme != "http" or not url.hostname:
                    self._refuse(conn, 400, "only absolute http:// URLs or CONNECT")
                    return
                port = url.port or 80
                if "chunked" in headers.get("transfer-encoding", "").lower():
                    size = self.upload_ask_bytes + 1      # unknown: counts as large
                else:
                    try:
                        size = int(headers.get("content-length") or 0)
                    except ValueError:
                        size = self.upload_ask_bytes + 1
                why = self.settle(url.hostname, port, method=method,
                                  body_bytes=size, perms=perms, peer_pid=peer)
                if not why and not _own_server(perms, url.hostname, port, peer):
                    why = self._payload_refusal(target, url.hostname, perms)
                if why:
                    self._refuse(conn, 403, why)
                    # Read and drop the body the client is still sending, so
                    # it reaches the 403 instead of a reset connection.
                    try:
                        conn.shutdown(socket.SHUT_WR)
                        conn.settimeout(5)
                        while conn.recv(65536):
                            pass
                    except OSError:
                        pass
                    return
                upstream = self._open(conn, url.hostname, port, perms, peer)
                if upstream is None:
                    return
                path = url.path or "/"
                if url.query:
                    path += "?" + url.query
                kept = [line for line in lines[1:]
                        if line.split(":", 1)[0].strip().lower()
                        not in ("proxy-authorization", "proxy-connection", "connection")]
                request = "\r\n".join([f"{method} {path} {version}", *kept,
                                       "Connection: close"]) + "\r\n\r\n"
                first = request.encode("latin-1") + rest
                upstream.sendall(first)
                note_sent(perms, url.hostname, len(first), "proxy")
                host = url.hostname
            self._relay(conn, upstream, meter, self.upload_ask_bytes,
                        on_sent=lambda n, _h=host, _p=perms: note_sent(
                            _p, _h, n, "proxy"))
        except OSError:
            pass
        finally:
            for s in (conn, upstream):
                if s is not None:
                    try:
                        s.close()
                    except OSError:
                        pass

    def _open(self, conn, host: str, port: int, perms=None, peer_pid: int = 0):
        try:
            if _own_server(perms, host, port, peer_pid):
                # The session's own server (decide): the loopback itself,
                # never a name that resolves elsewhere.
                return socket.create_connection((_loopback_addr(host), port),
                                                timeout=30.0)
            return self._connector(host, port, 30.0)
        except OSError as exc:
            reason = str(exc)
            if reason.startswith("refused:"):
                self._refuse(conn, 403, f"blocked by DELFIN's sandbox: {reason[8:].strip()}")
            else:
                self._refuse(conn, 502, f"could not reach {host}:{port}: {exc}")
            return None

    def _payload_refusal(self, url: str, host: str, perms) -> Optional[str]:
        """For a plain-HTTP request to a host the decision let through: the
        refusal when its URL carries data (``web_tools.url_payload_reason``)
        and nobody can be asked, None otherwise. Where someone can be
        asked, asked once per host and session; a host named for uploads
        (``upload_allowed``) is not looked at."""
        try:
            from .web_tools import url_payload_reason
            why = url_payload_reason(url)
        except Exception:
            why = None
        if not why or self.upload_allowed(host):
            return None
        key = (id(perms), str(host).lower(), "payload")
        with self._ask_lock:
            answered = self._answers.get(key)
        if answered is None and self._can_ask(perms):
            preview = (f"A program started by the bash tool wants to send "
                       f"{url[:300]} through DELFIN's egress proxy: {why}.")
            try:
                answered = bool(perms.confirm_callback(
                    "web_fetch", {"url": url, "source": "bash child process"},
                    preview))
            except Exception:
                answered = False
            with self._ask_lock:
                self._answers[key] = answered
        if answered:
            return None
        _note_event("egress_payload_refused", f"{host}: {why}", True)
        return (f"blocked by DELFIN's egress proxy: the request to {host} was "
                f"not sent because {why}, and nobody can be asked. A lookup "
                "carries words, not encoded data; do not retry it or send "
                "the same data another way.")

    @staticmethod
    def _relay(a: socket.socket, b: socket.socket, meter=None, limit: int = 0,
               on_sent=None) -> None:
        """Copy both ways. ``meter(sent)`` is consulted once when the bytes
        from ``a`` (the command) pass ``limit``; False ends the tunnel.
        ``on_sent(n)`` is told every chunk ``a`` sends that is passed on."""
        a.settimeout(None)
        b.settimeout(None)
        socks = [a, b]
        sent = 0
        while True:
            readable, _, broken = select.select(socks, [], socks, 300)
            if broken or not readable:
                return
            for s in readable:
                other = b if s is a else a
                try:
                    chunk = s.recv(65536)
                except OSError:
                    return
                if not chunk:
                    return
                if s is a and meter is not None:
                    sent += len(chunk)
                    if sent > limit:
                        if not meter(sent):
                            return
                        meter = None
                try:
                    other.sendall(chunk)
                except OSError:
                    return
                if s is a and on_sent is not None:
                    on_sent(len(chunk))


def _note_event(kind: str, detail: str, blocked: bool) -> None:
    try:
        from .api_client import _record_security_event
        _record_security_event(kind, "bash", detail[:200], blocked=blocked)
    except Exception:
        pass


_PROXY: Optional[EgressProxy] = None
_LOCK = threading.Lock()


class _External:
    """The proxy of another, longer-lived process, as the cage sees it.

    A short-lived process that only builds a command's cage (the CLI
    backend's gate hook, ``cli_gate``) cannot run a proxy of its own: it
    would close when the hook exits, before the command runs. It binds the
    socket of the DELFIN process that started the CLI instead, with the
    token file that process issued for the session's permissions; the
    decisions stay with that process. Only what the cage argv reads
    (``socket_path``, ``token_file_for``) exists here."""

    _closed = False

    def __init__(self, socket_path: str, token_file: str) -> None:
        self.socket_path = socket_path
        self._token_file = token_file

    def token_file_for(self, perms) -> str:
        return self._token_file

    def close(self) -> None:
        pass


def use_external(socket_path: str, token_file: str) -> None:
    """Route this process's cages to another process's proxy (_External).

    A live proxy of this very process is never replaced: the gate code
    can run inside the DELFIN process that owns the proxy (tests do; any
    in-process caller could), and swapping its own proxy for a stub left
    every later cage binding a socket nobody served any more."""
    global _PROXY
    with _LOCK:
        if (isinstance(_PROXY, EgressProxy) and not _PROXY._closed):
            return
        _PROXY = _External(socket_path, token_file)  # type: ignore[assignment]


def get_proxy() -> EgressProxy:
    """The agent process's proxy, started on first use."""
    global _PROXY
    with _LOCK:
        if _PROXY is None or _PROXY._closed:
            def _record(reason: str) -> None:
                try:
                    from .api_client import _record_security_event
                    _record_security_event("egress_blocked", "bash", reason[:200],
                                           blocked=True)
                except Exception:
                    pass
            _PROXY = EgressProxy(on_refusal=_record)
            import atexit
            atexit.register(_PROXY.close)
        return _PROXY


def slurm_controllers() -> list[str]:
    """``host:port`` of the SLURM controller(s) from slurm.conf, so sbatch,
    squeue and scancel keep working inside the sandbox. Empty without SLURM."""
    path = os.environ.get("SLURM_CONF") or "/etc/slurm/slurm.conf"
    hosts: list[str] = []
    port = "6817"
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                line = raw.split("#", 1)[0].strip()
                if not line or "=" not in line:
                    continue
                key, _, value = line.partition("=")
                key = key.strip().lower()
                value = value.strip()
                if key in ("slurmctldhost", "controlmachine", "backupcontroller"):
                    name = value.split("(", 1)[0].strip()
                    if name:
                        hosts.append(name)
                elif key == "slurmctldport":
                    port = value.split("-", 1)[0].strip() or port
    except OSError:
        return []
    out = []
    for name in hosts:
        try:
            for info in socket.getaddrinfo(name, int(port), 0, socket.SOCK_STREAM):
                out.append(f"{info[4][0]}:{port}")
        except (OSError, ValueError):
            continue
    return sorted(set(out))
