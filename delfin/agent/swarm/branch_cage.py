"""Code from a member's branch runs here, in a cage, or it does not run.

The harness executes code a swarm member wrote: the land gate runs the
branch's test files (``land.check``, ``land.proof_refusal``) and the
real-run stage starts the branch's own DELFIN (``realrun``). Both did so
with a plain ``subprocess.run`` as the person's account -- outside every
cage, with the person's credentials readable at their absolute paths
(``~/.delfin/credentials.json``, ``~/.config/gh``), $HOME writable and the
network open. A test file is a program; whoever wrote the branch chose
what it does. This module is the one path through which the harness runs
such code, so that a new caller (a benchmark grader, a repository-wide
scanner run on a branch) inherits the cage by calling :func:`run`.

What the cage holds (bubblewrap, the mechanism DELFIN's other cages use;
the secret list and the hide list are ``sandbox``'s):

* filesystem -- ``/`` read-only; ``/tmp`` and ``/run`` fresh tmpfs (no
  agent, bus, tmux or docker socket of the host); every home directory of
  the account (``$HOME`` and the passwd entry's) and every data root of
  ``cage_roots.hidden_roots`` outside them (``/schwarm``; the person's
  ``agent.swarm.hidden_roots`` adds) a fresh tmpfs, remounted read-only
  (``cage_roots.deny_roots``). Bound back: the worktree and the caller's ``write`` dirs
  read-write; the interpreter's prefix, the ``PYTHONPATH`` and ``PATH``
  entries under a hidden home, the worktree's git metadata and the
  caller's ``read`` paths read-only. The git ``config`` files are masked
  (a remote URL can carry a token), and every ``sandbox`` home secret and
  ``DELFIN_CAGE_HIDE`` / ``agent.swarm.branch_cage_hide`` path that a bind
  brings back is masked again after the binds.
* home -- a fresh directory (HOME and the XDG directories point there)
  holding a ``.gitconfig`` with a neutral identity and nothing else; the
  person's own git configuration names a credential helper.
* network -- a namespace of its own (loopback only, which reaches nothing
  on the host). A caller that names an ``endpoint`` gets a way to that one
  host and port and to nothing else: a proxy of the harness's
  (``egress_proxy.EgressProxy``, allowing exactly the endpoint) listens on
  a unix socket in a private directory bound read-only into the cage, and
  ``landlock_exec.py`` -- the sandbox helper DELFIN's other cages run,
  here with ``python -I`` from a copy beside that socket -- leads a
  loopback port inside the namespace to it and sets the proxy variables
  for the command. The namespace is not shared: a real run reaches its
  model endpoint through the forwarder, and a service on the host's
  loopback (a local model server, a message broker, a dashboard) is as
  unreachable as from the land gate. ``network=True`` shares the host's
  network for a caller that must have it and says so; no caller in the
  harness does.
* credentials -- never in the cage. A target named in ``inject``
  (:class:`Injection`: the model endpoint, a host an operator granted) is
  served by the forwarder itself instead of tunnelled: a ``CONNECT`` to it
  is answered with TLS the forwarder terminates (a certificate for that
  name from a CA made for this one cage, whose key stays in the harness;
  the command trusts that CA alone, ``SSL_CERT_FILE``), a plain-http
  request to it is read as it is. Either way the forwarder reads one
  request, refuses a method or path outside the injection's list, drops
  every credential header the command sent, adds the real one, and sends
  the request on over TLS of its own that verifies the upstream
  certificate normally. The command holds a placeholder where the key
  would be; the real value exists in this process only. A response that
  carries the value back is not relayed (:class:`Injection`).
* environment -- an allow-list (locale, PATH, the Python variables); a
  variable the caller adds is dropped when its name looks like a secret,
  unless it is handed in on purpose through ``grant``. Values never appear
  in the argv, which every local account can read.
* processes -- own PID, IPC, UTS and cgroup namespaces, a new session (no
  terminal to type into), the cage dies with the harness, and the whole
  process group ends with the command (``contained_run``).

It fails CLOSED: where bubblewrap is missing or cannot build this cage,
:class:`CageUnavailable` is raised and the caller refuses; nothing here
falls back to running the code uncaged. ``agent.swarm.branch_code`` can
only make it stricter: ``"refuse"`` refuses every execution of branch
code; any other value means the cage.
"""
from __future__ import annotations

import os
import re
import shutil
import socket
import stat
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Callable, Iterable, Mapping, Optional, Sequence
from urllib.parse import urlsplit

from delfin.agent import cage_roots, mcp_credentials
from delfin.agent.swarm.branch_cage_spread import Spread as _Spread

#: Connections the endpoint forwarder serves at once; one above it is
#: answered 503 and closed. A branch can open the proxy's socket directly
#: (it is bound into the cage), so the number of harness threads it can
#: hold is this and not the number of connections it opens (measured
#: 2026-11-29: 4000 connections, 4005 harness threads, before this).
_MAX_CONNECTIONS = 48
#: Seconds a connection has to finish its request header; a trickled
#: header held a serving thread for as long as it trickled.
_HEADER_SECONDS = 10.0
_MAX_HEADER = 64 * 1024

#: Variables a caged command inherits from the harness, by exact name.
_KEEP_ENV = frozenset({
    "PATH", "LANG", "LANGUAGE", "TZ", "TERM", "COLUMNS", "LINES",
    "USER", "LOGNAME", "SHELL",
    "PYTHONPATH", "PYTHONHASHSEED", "PYTHONIOENCODING", "PYTHONUNBUFFERED",
    "PYTHONWARNINGS", "PYTHONDONTWRITEBYTECODE",
    "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS", "CONDA_PREFIX", "CONDA_DEFAULT_ENV",
    "SOURCE_DATE_EPOCH", "CI",
})
#: Name prefixes inherited the same way.
_KEEP_ENV_PREFIXES = ("LC_",)
#: Name prefixes never passed in, whoever adds them: forge and git
#: credentials, SSH agents, the session bus.
_NEVER_ENV_PREFIXES = ("GH_", "GITHUB_", "GIT_", "SSH_", "DBUS_", "XDG_RUNTIME")
#: Variables the outer wrapper may need (``systemd-run --user`` reaches the
#: user manager through them) and the cage removes before the command runs.
_OUTER_ONLY_ENV = ("XDG_RUNTIME_DIR", "DBUS_SESSION_BUS_ADDRESS")

#: Identity the fresh home's git configuration carries: tests that commit
#: in a scratch repository need one, and the person's own file is not
#: brought in (it names a credential helper).
_GITCONFIG = ("[user]\n\tname = DELFIN branch test\n"
              "\temail = branch-test@localhost.invalid\n"
              "[init]\n\tdefaultBranch = main\n")

_PROBE_OK: Optional[bool] = None
_PROBE_WHY = ""

#: The sandbox helper that forwards a loopback port inside the cage to the
#: endpoint proxy's socket: the harness's own copy, never the branch's.
_HELPER_SRC = Path(__file__).resolve().parents[1] / "landlock_exec.py"


class CageUnavailable(RuntimeError):
    """The cage cannot be built on this host, or policy refuses branch code.

    The message is one sentence a refusal can carry as it is."""


def _endpoint_address(url: str) -> tuple[str, int]:
    """``(host, port)`` of an endpoint URL; the port from the URL, else the
    scheme's. Raises ``CageUnavailable`` for anything but an http(s) URL
    with a host, because a forwarder to nowhere is not a forwarder."""
    parts = urlsplit(str(url or "").strip())
    try:
        port = parts.port
    except ValueError:
        port = None
        parts = parts._replace(scheme="")
    if parts.scheme not in ("http", "https") or not parts.hostname:
        raise CageUnavailable(f"the endpoint {str(url)[:80]!r} is not an http(s) URL "
                              "with a host; the code was not run")
    return parts.hostname, int(port or (443 if parts.scheme == "https" else 80))


def _public_connect(host: str, port: int, timeout: float):
    """The forwarder's one way out: ``web_tools._checked_create_connection``,
    which resolves ``host`` once and connects to a public address only --
    a loopback, private, link-local, multicast or CGNAT answer is refused
    (``OSError("refused: ...")``, which the proxy answers 403). Whatever
    the person's settings say about the host: an endpoint whose name is
    pointed at the host's loopback (DNS rebinding) must not become a door
    to the services there."""
    from delfin.agent.web_tools import _checked_create_connection
    return _checked_create_connection((host, port), timeout=timeout)


class _Buffered:
    """A socket whose first ``recv`` calls return bytes read already (the
    request header the forwarder read under its deadline); everything else
    is the socket's."""

    def __init__(self, sock, data: bytes) -> None:
        self._sock = sock
        self._data = data

    def recv(self, n: int, *a):
        # The whole buffer at once, whatever ``n``: the header reader takes
        # the request's first bytes after the header end as ``rest`` and
        # sends them on; bytes left here would never have been sent
        # (measured: a POST split so that its body stayed buffered).
        if self._data:
            out, self._data = self._data, b""
            return out
        return self._sock.recv(n, *a)

    def __getattr__(self, name):
        return getattr(self._sock, name)


#: Request headers the forwarder never passes on from a caged command to an
#: injected target: every way a credential is sent (the injection adds its
#: own), the hop-by-hop headers whose framing is the forwarder's, and the
#: ones that change what the upstream thinks the request is: a Rails
#: upstream (``Rack::MethodOverride``) takes the METHOD from the override
#: headers, so a POST on an allowed route would be a DELETE there; the
#: forwarding and rewrite headers name another host, client or path.
_DROP_REQUEST = frozenset({
    "authorization", "x-api-key", "api-key", "proxy-authorization", "cookie",
    "proxy-connection", "connection", "keep-alive", "te", "trailer",
    "transfer-encoding", "upgrade", "host", "content-length", "accept-encoding",
    "expect", "x-http-method-override", "x-http-method", "x-method-override",
    "forwarded", "x-real-ip", "x-original-url", "x-rewrite-url"})
#: Request header name prefixes dropped the same way (``X-Forwarded-Host``,
#: ``-For``, ``-Proto``, ``-Prefix`` and the rest).
_DROP_REQUEST_PREFIXES = ("x-forwarded-",)
#: A header name as HTTP defines it (a token). Any other byte in a name
#: (``Authorization\x00``) makes it a name the strip does not compare, and
#: one an upstream that cleans names could read as a credential.
_HEADER_NAME = re.compile(r"^[!#$%&'*+.^_`|~0-9A-Za-z-]+$")
#: Response headers whose framing is the forwarder's own.
_DROP_RESPONSE = frozenset({
    "connection", "keep-alive", "proxy-authenticate", "proxy-connection", "te",
    "trailer", "transfer-encoding", "upgrade", "content-length"})
#: The largest request body and the largest buffered (scanned) response.
_MAX_BODY = 32 << 20
#: Seconds the upstream may take to answer: a queued model endpoint holds a
#: request for minutes before its first byte (bounded by the run's timeout).
_UPSTREAM_SECONDS = 1800.0
#: A path segment a route may name; no ``%`` (an encoded ``/`` or ``..``
#: would mean one thing here and another upstream), no dot segments, and no
#: ``;``: a path parameter, where a Java or Rails-era router cuts the path
#: (``/allowed;/../admin`` is ``/allowed`` here and something else there).
_PATH = re.compile(r"^(?:/[A-Za-z0-9._~:@!$&'()*+,=-]+)+/?$")


def _json_body(types: Sequence[str]) -> bool:
    """Whether a request's ``Content-Type`` headers declare one JSON body.
    The ELN and model clients send nothing else (``eln_api._transfer``,
    the provider SDKs); a form body -- or one without a type, which Rack
    parses as a form -- may carry ``_method`` and change the method."""
    if len(types) != 1:
        return False
    media = types[0].split(";", 1)[0].strip().lower()
    return media == "application/json" or (
        media.startswith("application/") and media.endswith("+json"))


def _compressed_start(data: bytes) -> bool:
    """Whether ``data`` begins the way a gzip or a zlib stream does: such a
    body is compressed whatever its ``Content-Encoding`` says, and no scan
    reads through it."""
    return data[:2] == b"\x1f\x8b" or (
        data[:1] == b"\x78" and data[1:2] in (b"\x01", b"\x5e", b"\x9c", b"\xda"))


class _RawInflate:
    """A body read as a raw deflate stream as it arrives -- the compression
    with no header and no first bytes to know it by -- so that what it
    inflates to is scanned like the body. Text that is not deflate fails
    within its first bytes (measured: 4 to 17 on JSON and event-stream
    text) and is read no further; ``over`` once the inflated size passes
    ``limit``."""

    _PIECE = 64

    def __init__(self, limit: int) -> None:
        import zlib
        self._d = zlib.decompressobj(-15)
        self.live = True
        self.over = False
        self.size = 0
        self.limit = limit

    def feed(self, data: bytes) -> bytes:
        import zlib
        out = []
        while self.live and data:
            # In pieces: zlib raises at the first bad byte and drops what
            # that one call inflated, so one piece is all an error can hide.
            piece, data = data[:self._PIECE], data[self._PIECE:]
            try:
                got = self._d.decompress(piece)
            except zlib.error:
                self.live = False
                break
            self.size += len(got)
            out.append(got)
            if self.size > self.limit:
                self.over, self.live = True, False
                break
            if self._d.eof:
                # A second stream may follow the first.
                data = self._d.unused_data + data
                self._d = zlib.decompressobj(-15)
        return b"".join(out)


class Injection:
    """One target the forwarder answers itself and sends on with a
    credential the caged command never holds.

    ``host``/``port`` the target as the command names it (and as it is
    reached upstream); ``tls`` whether the upstream leg is https (verified,
    :func:`_upstream_context`); ``header``/``value`` the credential header
    added to every request; ``routes`` the ``(METHOD, path regex)`` pairs
    that are sent on at all (the path without its query, matched whole);
    ``secret`` the raw credential, so that a response carrying it back is
    stopped; ``scan`` an optional ``text -> form`` that finds it in other
    spellings too. A response is BUFFERED (read whole, scanned, then
    relayed or refused) unless ``stream``: a model's answer arrives over
    minutes, so it is relayed as it comes, with the last
    ``8 * len(secret) + 64`` bytes held back until the next read and the
    stream cut where the value appears in any form that fits that window,
    or where one of ``spellings`` (the value itself when none are given)
    is whole in everything relayed so far with its separators taken out
    (:class:`_Spread`). On both paths a compressed answer is refused: a
    ``Content-Encoding`` other than identity, a body that starts as gzip
    or zlib does, and a body whose raw-deflate reading holds the value
    (:class:`_RawInflate`). Values never appear in a ``repr``."""

    __slots__ = ("host", "port", "tls", "header", "value", "routes", "secret", "scan",
                 "stream", "spellings")

    def __init__(self, host: str, port: int, *, header: str, value: str,
                 routes: Sequence, secret: str, tls: bool = True,
                 scan: Optional[Callable[[str], str]] = None,
                 stream: bool = False, spellings: Sequence[str] = ()) -> None:
        self.host = str(host).lower()
        self.port = int(port)
        if not 0 < self.port < 65536:
            raise ValueError(f"port {port} is not a port")
        self.tls = bool(tls)
        self.header = str(header)
        self.value = str(value)
        if not secret or str(secret) not in self.value:
            raise ValueError("an injection's header value carries its secret")
        self.secret = str(secret)
        self.routes = tuple((str(m).upper(), re.compile(str(p))) for m, p in routes)
        if not self.routes:
            raise ValueError("an injection names the routes it serves")
        self.scan = scan
        self.stream = bool(stream)
        self.spellings = tuple(str(x) for x in spellings) or (self.secret,)

    def __repr__(self) -> str:
        return (f"Injection({self.host}:{self.port}, header={self.header}, "
                f"routes={len(self.routes)}, value=<withheld>)")

    def allows(self, method: str, path: str) -> bool:
        return bool(_PATH.match(path)) and not any(
            seg in (".", "..") for seg in path.split("/")) and any(
            m == method and rx.fullmatch(path) for m, rx in self.routes)

    def leaked(self, data: bytes) -> str:
        """The form in which the secret is in ``data``, or ""."""
        raw = self.secret.encode("utf-8", "surrogateescape")
        if raw in data:
            return "plain"
        if self.scan is not None:
            try:
                return self.scan(data.decode("utf-8", "replace")) or ""
            except Exception:
                return "unchecked"
        return ""


def _upstream_context():
    """The TLS context of the forwarder's upstream leg: the system's trust
    store, hostname checked -- an injected credential goes only to a
    server that proves the name. A test's stand-in replaces this."""
    import ssl
    ctx = ssl.create_default_context()
    ctx.minimum_version = ssl.TLSVersion.TLSv1_2
    return ctx


def _mint_tls(names: Sequence[str], dest: str):
    """``(server SSLContext, CA certificate path)`` for the names the
    forwarder answers itself: a CA made for this cage alone, and one leaf
    certificate for every name, signed by it, valid for a day. Made with
    the ``openssl`` program in a private directory that is removed before
    this returns: no private key outlives the call on disk, and none is
    ever where the cage can read it. The CA certificate (public) is
    written to ``dest``, the directory the cage reads the forwarder's
    socket from. Raises ``CageUnavailable`` when it cannot be done."""
    import ipaddress
    import ssl
    exe = shutil.which("openssl")
    if not exe:
        raise CageUnavailable("the openssl program is missing, so the forwarder cannot "
                              "hold the run's credentials for it; the code was not run")
    sans = []
    for n in names:
        try:
            sans.append(f"IP:{ipaddress.ip_address(n)}")
        except ValueError:
            sans.append(f"DNS:{n}")
    work = tempfile.mkdtemp(prefix="delfin-realrun-tls-")
    try:
        os.chmod(work, 0o700)
        cfg = os.path.join(work, "x.cnf")
        Path(cfg).write_text(
            "[req]\ndistinguished_name = dn\nprompt = no\n[dn]\nCN = x\n"
            "[ca]\nbasicConstraints = critical, CA:TRUE, pathlen:0\n"
            "keyUsage = critical, keyCertSign, cRLSign\n"
            "subjectKeyIdentifier = hash\n"
            "[leaf]\nbasicConstraints = critical, CA:FALSE\n"
            "keyUsage = critical, digitalSignature\n"
            "extendedKeyUsage = serverAuth\n"
            "subjectKeyIdentifier = hash\nauthorityKeyIdentifier = keyid:always\n"
            f"subjectAltName = {', '.join(sans)}\n")
        p = {k: os.path.join(work, k) for k in ("ca.key", "ca.pem", "leaf.key",
                                                  "leaf.csr", "leaf.pem")}
        ec = ["-newkey", "ec", "-pkeyopt", "ec_paramgen_curve:prime256v1", "-nodes"]
        steps = [
            [exe, "req", "-x509", *ec, "-keyout", p["ca.key"], "-out", p["ca.pem"],
             "-days", "1", "-subj", "/CN=DELFIN real-run forwarder", "-config", cfg,
             "-extensions", "ca"],
            [exe, "req", "-new", *ec, "-keyout", p["leaf.key"], "-out", p["leaf.csr"],
             "-subj", f"/CN={names[0]}", "-config", cfg],
            [exe, "x509", "-req", "-in", p["leaf.csr"], "-CA", p["ca.pem"], "-CAkey",
             p["ca.key"], "-set_serial", str(int.from_bytes(os.urandom(8), "big")),
             "-days", "1", "-extfile", cfg, "-extensions", "leaf", "-out", p["leaf.pem"]],
        ]
        for argv_ in steps:
            r = subprocess.run(argv_, capture_output=True, text=True, timeout=60,
                               stdin=subprocess.DEVNULL, env={"PATH": "/usr/bin:/bin"})
            if r.returncode != 0:
                raise CageUnavailable("the forwarder's certificate could not be made ("
                                      + ((r.stderr or "").strip().splitlines() or [""])[-1][:160]
                                      + "); the code was not run")
        ctx = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
        ctx.minimum_version = ssl.TLSVersion.TLSv1_2
        ctx.load_cert_chain(p["leaf.pem"], p["leaf.key"])
        ca = os.path.join(dest, "ca.pem")
        shutil.copyfile(p["ca.pem"], ca)
        # Public, but nobody outside the run needs it; the cage runs as
        # the same user, so the owner alone may read it.
        os.chmod(ca, 0o600)
        return ctx, ca
    except (OSError, subprocess.SubprocessError, ssl.SSLError) as exc:
        raise CageUnavailable(f"the forwarder's certificate could not be made "
                              f"({type(exc).__name__}); the code was not run")
    finally:
        remove_tree(work)


def _read_head(sock, data: bytes, deadline: float) -> tuple[bytes, bytes]:
    """``(head, rest)`` of one HTTP message: ``data`` plus what ``sock``
    sends until the blank line, within ``deadline`` and ``_MAX_HEADER``.
    Raises ``ValueError`` with the reason."""
    while b"\r\n\r\n" not in data:
        left = deadline - time.monotonic()
        if left <= 0:
            raise ValueError("request header not finished in time")
        sock.settimeout(min(left, 2.0))
        try:
            chunk = sock.recv(16384)
        except socket.timeout:
            continue
        if not chunk:
            raise ValueError("connection closed in the request header")
        data += chunk
        if len(data) > _MAX_HEADER:
            raise ValueError("request header too large")
    head, _, rest = data.partition(b"\r\n\r\n")
    return head, rest


def _answer(sock, code: int, reason: str) -> None:
    from http import HTTPStatus
    try:
        phrase = HTTPStatus(code).phrase
    except ValueError:
        phrase = "Error"
    body = (reason + "\n").encode("utf-8", "replace")
    try:
        sock.sendall((f"HTTP/1.1 {code} {phrase}\r\nContent-Type: text/plain; charset=utf-8"
                      f"\r\nContent-Length: {len(body)}\r\nConnection: close\r\n\r\n").encode()
                     + body)
    except OSError:
        pass


def _serve_injected(sock, inj: Injection, data: bytes, connector: Callable,
                    note: Callable[[str], None], *, absolute: bool) -> None:
    """One request of a caged command to an injected target: read it from
    ``sock`` (``data`` holds what was read already: the whole request head
    for a plain-http request, ``absolute`` then; nothing after a CONNECT,
    whose TLS ``sock`` is), refuse what ``inj`` does not route, send it on
    with ``inj``'s credential in place of any the command sent, and relay
    the answer -- buffered and scanned, or streamed and cut, see
    :class:`Injection`. One request per connection. ``note`` hears each
    refusal, by reason only."""
    import http.client
    import ssl
    try:
        head, rest = _read_head(sock, data, time.monotonic() + _HEADER_SECONDS)
        lines = head.decode("latin-1").split("\r\n")
        parts = lines[0].split(" ")
        if len(parts) != 3 or parts[2] not in ("HTTP/1.1", "HTTP/1.0"):
            raise ValueError("malformed request line")
        method, target = parts[0].upper(), parts[1]
        if absolute:
            u = urlsplit(target)
            target = (u.path or "/") + (f"?{u.query}" if u.query else "")
        if not target.startswith("/") or "#" in target:
            raise ValueError("the request target is not a path")
        headers: list[tuple[str, str]] = []
        types: list[str] = []
        length = None
        for line in lines[1:]:
            if not line or line[0] in " \t" or ":" not in line:
                raise ValueError("malformed header line")
            name, _, value = line.partition(":")
            name, value = name.strip(), value.strip()
            if not _HEADER_NAME.match(name):
                raise ValueError("a header name that is not a token")
            low = name.lower()
            if low == "content-type":
                types.append(value)
            if low == "content-length":
                if length is not None or not value.isdigit():
                    raise ValueError("Content-Length missing a number or given twice")
                length = int(value)
            elif low == "transfer-encoding":
                _answer(sock, 411, "a request body to this target needs a Content-Length")
                return
            if (low not in _DROP_REQUEST and not low.startswith(_DROP_REQUEST_PREFIXES)
                    and low != inj.header.lower()):
                headers.append((name, value))
    except ValueError as exc:
        _answer(sock, 400, str(exc))
        return
    except OSError:
        return
    path = target.split("?", 1)[0]
    if not inj.allows(method, path):
        why = (f"blocked: {method} {path[:120]} is not a request this run may send to "
               f"{inj.host}:{inj.port}")
        note(why)
        _answer(sock, 403, why)
        return
    length = length or 0
    if length > _MAX_BODY:
        _answer(sock, 413, "request body too large")
        return
    body = rest
    try:
        sock.settimeout(60.0)
        while len(body) < length:
            chunk = sock.recv(min(1 << 20, length - len(body)))
            if not chunk:
                return
            body += chunk
    except OSError:
        return
    body = body[:length]
    # Refused once read whole: a refusal sent before the body would meet a
    # client still sending it.
    if body and not _json_body(types):
        why = (f"blocked: a {method} body to {inj.host}:{inj.port} that is not one "
               "JSON body (a form body may carry _method)")
        note(why)
        _answer(sock, 415, why)
        return
    hc = None
    try:
        try:
            raw = connector(inj.host, inj.port, 30.0)
        except OSError as exc:
            why = str(exc)
            if why.startswith("refused:"):
                note(why)
                _answer(sock, 403, f"blocked by DELFIN's sandbox: {why[8:].strip()}")
            else:
                _answer(sock, 502, f"could not reach {inj.host}:{inj.port}: {type(exc).__name__}")
            return
        try:
            up = (_upstream_context().wrap_socket(raw, server_hostname=inj.host)
                  if inj.tls else raw)
        except (ssl.SSLError, OSError) as exc:
            raw.close()
            note(f"upstream TLS to {inj.host}:{inj.port} failed")
            _answer(sock, 502, f"{inj.host}:{inj.port} did not prove its name over TLS "
                               f"({type(exc).__name__}); nothing was sent")
            return
        up.settimeout(_UPSTREAM_SECONDS)
        hc = http.client.HTTPConnection(inj.host, inj.port)
        hc.sock = up
        default = 443 if inj.tls else 80
        hc.putrequest(method, target, skip_host=True, skip_accept_encoding=True)
        hc.putheader("Host", inj.host if inj.port == default else f"{inj.host}:{inj.port}")
        for name, value in headers:
            hc.putheader(name, value)
        hc.putheader("Accept-Encoding", "identity")
        hc.putheader("Connection", "close")
        if body or method in ("POST", "PUT", "PATCH"):
            hc.putheader("Content-Length", str(len(body)))
        hc.putheader(inj.header, inj.value)
        hc.endheaders(body or None)
        resp = hc.getresponse()
        kept = [(k, v) for k, v in resp.getheaders() if k.lower() not in _DROP_RESPONSE]
        status = f"HTTP/1.1 {resp.status} {resp.reason}\r\n"
        no_body = resp.status in (204, 304) or 100 <= resp.status < 200
        # Encoded, the body is read by no scan: refused on both paths.
        enc = (resp.getheader("Content-Encoding") or "identity").strip().lower()
        if not inj.stream:
            got = resp.read(_MAX_BODY + 1)
            if len(got) > _MAX_BODY:
                _answer(sock, 502, "the response was too large to be checked; not relayed")
                return
            top = (status + "".join(f"{k}: {v}\r\n" for k, v in kept)).encode(
                "latin-1", "replace")
            raw = _RawInflate(_MAX_BODY)
            inflated = raw.feed(got)
            if enc != "identity":
                form = "an encoded body"
            elif _compressed_start(got):
                form = "a compressed body"
            elif raw.over:
                form = "a deflated body too large to be checked"
            else:
                form = inj.leaked(top + b"\r\n" + got) or (
                    inj.leaked(inflated) and "a deflated body")
            if form:
                why = (f"the response from {inj.host}:{inj.port} carried the run's "
                       f"credential ({form}); it was not relayed")
                note(why)
                _answer(sock, 502, why)
                return
            sock.sendall(top + (b"" if no_body else f"Content-Length: {len(got)}\r\n".encode())
                         + b"Connection: close\r\n\r\n" + got)
            return
        if enc != "identity":
            why = (f"the response from {inj.host}:{inj.port} was encoded ({enc[:40]}); "
                   "it was not relayed")
            note(why)
            _answer(sock, 502, why)
            return
        out = (status + "".join(f"{k}: {v}\r\n" for k, v in kept)).encode("latin-1", "replace")
        if inj.leaked(out):
            note(f"the response head from {inj.host}:{inj.port} carried the run's credential")
            _answer(sock, 502, "the response carried the run's credential; not relayed")
            return
        sock.sendall(out + (b"" if no_body else b"Transfer-Encoding: chunked\r\n")
                     + b"Connection: close\r\n\r\n")
        if no_body:
            return
        # The tail is held back until the next read: a value (or an
        # encoding of it) split over two reads is seen whole before any of
        # it goes out.
        keep = 8 * len(inj.secret.encode("utf-8", "surrogateescape")) + 64
        held = start = inflated = b""
        raw = _RawInflate(_MAX_BODY)
        spread = _Spread(inj.spellings)
        while True:
            chunk = resp.read1(65536)
            if chunk:
                held += chunk
                start = (start + chunk)[:2]
                # The raw-deflate reading, scanned in a window of its own.
                inflated = inflated[-keep:] + raw.feed(chunk)
            if len(start) == 2 and _compressed_start(start):
                form = "a compressed body"
            elif raw.over:
                form = "a deflated body too large to be checked"
            elif inj.leaked(held) or spread.seen(held):
                form = "the value"
            else:
                form = "a deflated body" if raw.size and inj.leaked(inflated) else ""
            if form:
                # Cut, not finished: the command sees a broken answer
                # rather than one with the value taken out.
                note(f"the response from {inj.host}:{inj.port} carried the run's "
                     f"credential ({form}); the stream was cut")
                return
            send, held = ((held[:-keep], held[-keep:]) if chunk and keep else (held, b""))
            if send:
                spread.relayed(send)
                sock.sendall(b"%x\r\n" % len(send) + send + b"\r\n")
            if not chunk:
                break
        sock.sendall(b"0\r\n\r\n")
    except (OSError, http.client.HTTPException, ValueError) as exc:
        _answer(sock, 502, f"the request to {inj.host}:{inj.port} failed "
                           f"({type(exc).__name__})")
    finally:
        if hc is not None:
            try:
                hc.close()
            except Exception:
                pass


def _endpoint_proxy(url: str, connector: Optional[Callable] = None,
                    inject: Iterable = ()):
    """A proxy that lets a caged command reach ``url``'s host and port and
    refuses every other target, built on ``egress_proxy.EgressProxy`` (the
    socket, the token, the serving and the relay are its). Replaced: the
    decision (one host and port, nobody to ask), the way out
    (:func:`_public_connect`, or ``connector`` -- a test's stand-in), and
    the accepting (at most ``_MAX_CONNECTIONS`` at once, a header within
    ``_HEADER_SECONDS`` and ``_MAX_HEADER`` bytes, a malformed request
    answered 400 rather than left to a thread). Raises ``CageUnavailable``
    when it cannot be started, so the caller refuses instead of running
    without it.

    ``inject`` are :class:`Injection` targets -- the endpoint itself, hosts
    an operator granted the run -- that the forwarder answers itself and
    sends on with their credential (:func:`_serve_injected`); a
    ``CONNECT`` to one meets TLS the forwarder terminates, with a
    certificate from a CA made for this proxy (``ca_file``, the one file
    the command is told to trust). No target is both tunnelled and
    injected: an injected endpoint is never tunnelled, so nothing the
    command sends reaches it without passing the route list. ``notes``
    collects each refusal's reason (no value is in one)."""
    host, port = _endpoint_address(url)
    injections: dict = {}
    for inj in inject:
        if not isinstance(inj, Injection):
            raise TypeError("inject= takes Injection objects")
        key = (inj.host, inj.port)
        if key in injections:
            raise ValueError(f"{inj.host}:{inj.port} is injected twice")
        injections[key] = inj
    extra = set(injections) - {(host.lower(), int(port))}
    try:
        from delfin.agent import egress_proxy as _ep
    except Exception as exc:
        raise CageUnavailable(f"the egress proxy cannot be imported ({type(exc).__name__}); "
                              "the code was not run")

    class _EndpointProxy(_ep.EgressProxy):
        """One ``(host, port)``: allowed; everything else: refused, with
        nobody to ask. No upload limit either way -- a chat request with
        a long context is an upload by size, and the endpoint is the one
        place the run is meant to send it."""

        def __init__(self) -> None:
            self._slots = threading.BoundedSemaphore(_MAX_CONNECTIONS)
            # Set before the base class starts accepting.
            self.injected = dict(injections)
            self.notes: list[str] = []
            self.ca_file = ""
            self._tls = None
            names = [host, *sorted({h for h, _ in extra})]
            super().__init__(allowed_domains=names,
                             allowed_ports=sorted({int(port), *(p for _, p in extra)}),
                             upload_ask_bytes=0, upload_domains=names,
                             connector=connector or _public_connect)
            self.endpoint = (host.lower(), int(port))
            if self.injected:
                try:
                    self._tls, self.ca_file = _mint_tls(
                        sorted({h for h, _ in self.injected}), os.path.dirname(self.socket_path))
                except BaseException:
                    super().close()
                    raise

        # -- accepting: bounded ------------------------------------------------
        def _accept_loop(self, server) -> None:
            while not self._closed:
                try:
                    conn, _ = server.accept()
                except OSError:
                    return
                if not self._slots.acquire(blocking=False):
                    try:
                        self._refuse(conn, 503, "too many connections to this run's "
                                                "forwarder; nothing else is served")
                    finally:
                        conn.close()
                    continue
                threading.Thread(target=self._serve_slot, args=(conn,), daemon=True).start()

        def _serve_slot(self, conn) -> None:
            try:
                self._serve(conn)
            except Exception as exc:   # never a thread traceback for a request
                try:
                    self._refuse(conn, 400, f"malformed request ({type(exc).__name__})")
                except Exception:
                    pass
            finally:
                try:
                    conn.close()
                except OSError:
                    pass
                self._slots.release()

        def _serve(self, conn) -> None:
            """The header under a deadline and a size, then the request
            line checked (three words; an http URL with a valid port, or a
            CONNECT target), then ``EgressProxy._serve`` on the bytes."""
            deadline = time.monotonic() + _HEADER_SECONDS
            data = b""
            while b"\r\n\r\n" not in data:
                left = deadline - time.monotonic()
                if left <= 0:
                    self._refuse(conn, 400, "request header not finished in time")
                    return
                conn.settimeout(min(left, 2.0))
                try:
                    chunk = conn.recv(4096)
                except socket.timeout:
                    continue
                if not chunk:
                    return
                data += chunk
                if len(data) > _MAX_HEADER:
                    self._refuse(conn, 400, "request header too large")
                    return
            parts = data.split(b"\r\n", 1)[0].decode("latin-1").split(" ")
            if len(parts) != 3:
                self._refuse(conn, 400, "malformed request line")
                return
            if parts[0].upper() != "CONNECT":
                try:
                    u = urlsplit(parts[1])
                    target = ((u.hostname or "").lower(), u.port or 80)
                except ValueError:
                    self._refuse(conn, 400, "invalid port in the request URL")
                    return
            else:
                h, _, p = parts[1].rpartition(":")
                target = (h.strip("[]").lower(), int(p) if p.isdigit() else -1)
            inj = self.injected.get(target)
            if inj is None:
                super()._serve(_Buffered(conn, data))
                return
            head = data.split(b"\r\n\r\n", 1)[0].decode("latin-1").split("\r\n")
            fields = {}
            for line in head[1:]:
                name, _, value = line.partition(":")
                fields[name.strip().lower()] = value.strip()
            if not self._authorised(fields)[0]:
                self._refuse(conn, 407, "proxy token missing or wrong")
                return
            if parts[0].upper() != "CONNECT":
                _serve_injected(conn, inj, data, self._connector, self._note,
                                absolute=True)
                return
            if data.split(b"\r\n\r\n", 1)[1]:
                self._refuse(conn, 400, "bytes sent before the tunnel was established")
                return
            # The tunnel ends here: TLS with the command, under this
            # proxy's certificate, and a request of its own upstream.
            try:
                conn.sendall(b"HTTP/1.1 200 Connection established\r\n\r\n")
                conn.settimeout(_HEADER_SECONDS)
                tls = self._tls.wrap_socket(conn, server_side=True)
            except OSError:
                return
            try:
                _serve_injected(tls, inj, b"", self._connector, self._note,
                                absolute=False)
            finally:
                try:
                    tls.close()
                except OSError:
                    pass

        def _note(self, why: str) -> None:
            # Bounded: a run that provokes refusals in a loop must not grow
            # the harness's memory with them.
            if len(self.notes) < 200:
                self.notes.append(why)

        # -- the decision: one host and port -------------------------------------
        def decide(self, h, p, *, method="CONNECT", body_bytes=0, perms=None,
                   peer_pid=0):
            # An injected target never gets here (``_serve`` answers it
            # itself); a tunnel is the endpoint's alone, and only when it
            # is not injected.
            target = (str(h or "").lower(), int(p))
            if target == self.endpoint and target not in self.injected:
                return "allow", "", False
            return "deny", (f"blocked: this real run reaches {host}:{port}"
                            + (" and the hosts its grant names" if extra else "")
                            + f" and nothing else; {h}:{p} is not one of them"), False

        def settle(self, h, p, *, method="CONNECT", body_bytes=0, perms=None,
                   peer_pid=0):
            verdict, why, _ = self.decide(h, p, method=method, body_bytes=body_bytes,
                                          perms=perms, peer_pid=peer_pid)
            return None if verdict == "allow" else why

        def known(self, h, perms=None):
            name = str(h or "").lower()
            return name == self.endpoint[0] or any(name == g for g, _ in self.injected)

        def upload_allowed(self, h):
            return self.known(h)

        def _payload_refusal(self, url, h, perms):
            return None

        def _refuse(self, conn, code: int, reason: str, *, record=True) -> None:
            """``EgressProxy._refuse`` knows 403 and 407 (it records the 403
            unless ``record`` is False); every other code it labelled "Bad
            Gateway". The 400 and 503 this proxy answers carry their own phrase."""
            if code in (403, 407):
                return super()._refuse(conn, code, reason, record=record)
            from http import HTTPStatus
            try:
                phrase = HTTPStatus(code).phrase
            except ValueError:
                phrase = "Error"
            body = (reason + "\n").encode("utf-8", "replace")
            head = (f"HTTP/1.1 {code} {phrase}\r\nContent-Type: text/plain; charset=utf-8\r\n"
                    f"Content-Length: {len(body)}\r\nConnection: close\r\n\r\n").encode()
            try:
                conn.sendall(head + body)
            except OSError:
                pass

        def close(self) -> None:
            # The helper copy and the CA certificate staged beside the socket
            # go with the directory.
            for name in ("landlock_exec.py", "ca.pem"):
                try:
                    os.unlink(os.path.join(os.path.dirname(self.socket_path), name))
                except OSError:
                    pass
            super().close()

    try:
        return _EndpointProxy()
    except (OSError, ValueError) as exc:
        raise CageUnavailable(f"the forwarder to {host}:{port} could not start ({exc}); "
                              "the code was not run")


def _forwarded(cmd: Sequence[str], proxy, status_fd: int) -> list[str]:
    """``cmd`` under the sandbox helper, which serves a loopback port inside
    the cage's network namespace leading to ``proxy``'s socket and sets the
    proxy variables for the command (``--netns 1``: the namespace is the
    caller's; ``--fs 0 --guard 0``: the cage's own layers hold the files
    and the sockets; ``--strict 1``: an unreachable proxy refuses the
    command, exit 126; ``--status-fd``: the pipe the helper reports on,
    see :func:`run`). The helper is a copy of the harness's own beside
    the socket, run with ``python -I`` so that the branch's ``PYTHONPATH``
    cannot put a module in front of the standard library it uses."""
    d = os.path.dirname(proxy.socket_path)
    helper = os.path.join(d, "landlock_exec.py")
    try:
        shutil.copyfile(_HELPER_SRC, helper)
    except OSError as exc:
        raise CageUnavailable(f"the sandbox helper cannot be staged ({exc}); "
                              "the code was not run")
    return [sys.executable, "-I", helper, "--fs", "0", "--guard", "0", "--netns", "1",
            "--net", "proxy", "--strict", "1", "--proxy-socket", proxy.socket_path,
            "--proxy-token-file", proxy.token_file_for(None),
            "--status-fd", str(status_fd), "--", *cmd]


def remove_tree(path) -> None:
    """Remove a directory tree that branch code may have shaped, without
    recursing into it: ``rm -rf --one-file-system``, with ``shutil.rmtree``
    as the fallback where that ``rm`` is not available. Never raises.

    Why: ``shutil.rmtree(..., ignore_errors=True)`` ignores ``OSError``
    only; a tree nested a few thousand directories deep -- which a conftest
    can make in any directory the cage lets it write -- raised
    ``RecursionError`` out of the cleanup and with it out of the gate
    (measured 2026-11-29)."""
    p = str(path)
    if not p or p == "/" or not os.path.lexists(p):
        return
    if os.path.islink(p):
        # The path itself a link: the link goes, what it points to stays
        # (chmod -R and rm -rf would both follow a link named on the line).
        try:
            os.unlink(p)
        except OSError:
            pass
        return
    try:
        # A directory the run left without permissions (mode 000) cannot be
        # listed, so rm leaves it and the tree stays (measured: one such
        # directory per gate run). GNU chmod -R changes no link it meets
        # while recursing, so nothing outside the tree is touched.
        subprocess.run(["chmod", "-R", "u+rwx", "--", p],
                       stdin=subprocess.DEVNULL, capture_output=True, timeout=600)
        r = subprocess.run(["rm", "-rf", "--one-file-system", "--", p],
                           stdin=subprocess.DEVNULL, capture_output=True, timeout=600)
        if r.returncode == 0 and not os.path.lexists(p):
            return
    except Exception:
        pass

    def _retry(func, target, _exc):
        # The fallback where no GNU rm exists: give the owner the bits a
        # removal needs and try the one step again; never raise out.
        try:
            parent = os.path.dirname(target.rstrip("/")) or target
            for q in (parent, target):
                if not os.path.islink(q):
                    os.chmod(q, 0o700)
            func(target)
        except Exception:
            pass

    try:
        shutil.rmtree(p, onerror=_retry)
    except Exception:
        pass


def _settings() -> dict:
    """``agent.swarm`` from the person's own file, no shipped default: what the
    cage hides and runs is the gate's (``gate_ratchet.person_swarm``)."""
    from . import gate_ratchet
    return gate_ratchet.person_swarm()


def policy() -> str:
    """``"refuse"`` when ``agent.swarm.branch_code`` says so, else ``"caged"``.

    Input: the person's settings. Only the stricter value is honoured: an
    ``"off"`` or ``"uncaged"`` there still means the cage, because the
    unattended path must not be one setting away from running a branch as
    the person."""
    value = str(_settings().get("branch_code") or "").strip().lower()
    return "refuse" if value == "refuse" else "caged"


def _bwrap() -> str:
    """The bubblewrap binary, or "" when the host has none."""
    return shutil.which("bwrap") or ""


def available() -> tuple[bool, str]:
    """Whether this cage can be built here: ``(ok, why not)``.

    Probes once per process with the namespace shape :func:`argv` uses (all
    namespaces unshared, read-only root, fresh /tmp); a host whose user
    namespaces are refused, or that has no bubblewrap, answers no. Never
    raises."""
    global _PROBE_OK, _PROBE_WHY
    exe = _bwrap()
    if not exe:
        return False, "bubblewrap (bwrap) is not installed on this host"
    if _PROBE_OK is None:
        try:
            r = subprocess.run(
                [exe, "--unshare-all", "--die-with-parent", "--new-session",
                 "--ro-bind", "/", "/", "--dev", "/dev", "--proc", "/proc",
                 "--tmpfs", "/tmp", "--", "true"],
                capture_output=True, text=True, timeout=20)
            _PROBE_OK = r.returncode == 0
            _PROBE_WHY = (r.stderr or "").strip().splitlines()[0][:200] if (
                r.returncode and (r.stderr or "").strip()) else ""
        except (OSError, subprocess.SubprocessError) as exc:
            # A slow start is not an answer: not cached, asked again next time.
            return False, f"bubblewrap did not start ({type(exc).__name__})"
    if not _PROBE_OK:
        return False, ("bubblewrap cannot build a namespace here"
                       + (f" ({_PROBE_WHY})" if _PROBE_WHY else
                          " (user namespaces refused)"))
    return True, ""


def _real(p) -> str:
    return os.path.realpath(os.path.expanduser(str(p)))


def _under(path: str, root: str) -> bool:
    root = root.rstrip("/") or "/"
    return path == root or path.startswith(root + "/")


def hidden_homes() -> list[str]:
    """The account's home directories the cage replaces (``cage_roots.account_homes``)."""
    return cage_roots.account_homes()


def _git_metadata(worktree: str) -> list[str]:
    """The git directories ``worktree`` reads from, without running git:
    ``.git`` itself, or the gitdir a linked worktree's ``.git`` file names
    and its ``commondir``. Existing directories only, resolved."""
    out: list[str] = []
    dot = Path(worktree) / ".git"
    try:
        if dot.is_dir():
            out.append(_real(dot))
        elif dot.is_file():
            line = dot.read_text(errors="replace").strip()
            if line.startswith("gitdir:"):
                gd = Path(line[len("gitdir:"):].strip())
                if not gd.is_absolute():
                    gd = Path(worktree) / gd
                if gd.is_dir():
                    out.append(_real(gd))
                    common = gd / "commondir"
                    if common.is_file():
                        cd = Path(common.read_text().strip())
                        if not cd.is_absolute():
                            cd = gd / cd
                        if cd.is_dir():
                            out.append(_real(cd))
    except OSError:
        pass
    return list(dict.fromkeys(out))


#: The git configuration keys a caged command sees: those that say how to
#: read the repository, none that names a program, a remote or a credential.
_GIT_FORMAT_KEYS = frozenset({
    "core.repositoryformatversion", "core.bare", "core.filemode",
    "core.logallrefupdates", "core.ignorecase", "core.precomposeunicode",
    "core.symlinks", "core.autocrlf", "core.eol", "core.safecrlf",
})


def _format_keys(config_file: str) -> str:
    """The format keys of one git configuration file, as configuration text.

    Input: a repository's ``config`` or ``config.worktree``. Output: its
    ``_GIT_FORMAT_KEYS`` and ``extensions.*`` entries, nothing else; "" when
    git is missing or the file cannot be read. ``git config -f --no-includes`` reads
    the file only (no include is followed, no program named in it runs)."""
    exe = shutil.which("git")
    if not exe:
        return ""
    try:
        r = subprocess.run([exe, "config", "-f", config_file, "--no-includes", "--null", "--list"],
                           capture_output=True, text=True, timeout=20,
                           stdin=subprocess.DEVNULL,
                           env={"PATH": os.environ.get("PATH", "/usr/bin:/bin"),
                                "GIT_CONFIG_NOSYSTEM": "1", "HOME": "/nonexistent"})
    except (OSError, subprocess.SubprocessError):
        return ""
    sections: dict[str, list[str]] = {}
    for item in (r.stdout or "").split("\0"):
        key, _, value = item.partition("\n")
        key = key.strip().lower()
        if key in _GIT_FORMAT_KEYS or (key.startswith("extensions.")
                                       and key.count(".") == 1):
            sec, _, name = key.partition(".")
            if value and not any(c in value for c in '\n"\\'):
                sections.setdefault(sec, []).append(f"\t{name} = {value}")
    return "".join(f"[{sec}]\n" + "\n".join(lines) + "\n"
                   for sec, lines in sections.items())


def _prefix_of(exe: str) -> list[str]:
    """The directories a program needs besides itself: its own directory and,
    for an interpreter in a conda environment or a venv, the environment's
    prefix (and a venv's base interpreter prefix)."""
    out: list[str] = []
    for p in dict.fromkeys([os.path.abspath(exe), _real(exe)]):
        d = os.path.dirname(p)
        out.append(d)
        prefix = os.path.dirname(d)
        if os.path.isdir(os.path.join(prefix, "conda-meta")):
            out.append(prefix)
        cfg = os.path.join(prefix, "pyvenv.cfg")
        if os.path.isfile(cfg):
            out.append(prefix)
            try:
                for line in Path(cfg).read_text().splitlines():
                    k, _, v = line.partition("=")
                    if k.strip() == "home" and v.strip():
                        out += _prefix_of(os.path.join(v.strip(), "python"))
            except OSError:
                pass
    return list(dict.fromkeys(out))


def _programs(cmd: Sequence[str], path: str) -> list[str]:
    """The executables ``cmd`` names: absolute paths that exist, and the
    first word looked up on ``path``."""
    out: list[str] = []
    for i, tok in enumerate(cmd):
        if os.path.isabs(tok) and os.path.isfile(tok) and os.access(tok, os.X_OK):
            out.append(tok)
        elif i == 0:
            found = shutil.which(tok, path=path)
            if found:
                out.append(found)
    return out


def scrub_env(extra: Optional[Mapping[str, str]] = None,
              grant: Optional[Mapping[str, str]] = None,
              base: Optional[Mapping[str, str]] = None) -> dict:
    """The environment a caged command gets.

    Input: ``base`` (default: the harness's own environment) filtered to the
    allow-list; ``extra`` added, minus every name that looks like a secret
    (``scrub.is_secret_env_name``, ``GH_*``, ``GITHUB_*``, ``GIT_*``,
    ``SSH_*``); ``grant`` added unfiltered -- the one way a variable with
    such a name reaches the command, so that doing it is visible at the
    call (a real run passes placeholders this way; the values themselves
    stay with the forwarder, :class:`Injection`). Output: a new dict."""
    # scrub imports nothing from api_client: no client import here.
    from delfin.agent.scrub import is_secret_env_name

    def secret(name: str) -> bool:
        return (name.upper().startswith(_NEVER_ENV_PREFIXES)
                or is_secret_env_name(name))

    src = os.environ if base is None else base
    env = {k: v for k, v in src.items()
           if (k in _KEEP_ENV or k.startswith(_KEEP_ENV_PREFIXES)) and not secret(k)}
    for k, v in (extra or {}).items():
        if not secret(str(k)):
            env[str(k)] = str(v)
    for k, v in (grant or {}).items():
        env[str(k)] = str(v)
    env.setdefault("PATH", "/usr/bin:/bin")
    return env


def special_file_in(top: str, *, max_entries: int = 200_000, max_depth: int = 40) -> str:
    """What below directory ``top`` a read-only bind must not bring into the
    cage, or "": a socket, fifo or device (``connect()`` works through a
    read-only bind), or "more than the walk checks" past ``max_entries``
    entries or ``max_depth`` levels (fail closed). Links are not followed:
    inside the cage a link resolves to the cage's own view."""
    seen, stack = 0, [(str(top), 0)]
    while stack:
        d, depth = stack.pop()
        try:
            with os.scandir(d) as it:
                entries = list(it)
        except OSError:
            return f"{d}, which cannot be listed"
        for e in entries:
            seen += 1
            if seen > max_entries or depth >= max_depth:
                return f"{top}, which is larger than the walk checks"
            try:
                st = e.stat(follow_symlinks=False)
            except OSError:
                return f"{e.path}, which cannot be read"
            if stat.S_ISDIR(st.st_mode):
                stack.append((e.path, depth + 1))
            elif not (stat.S_ISREG(st.st_mode) or stat.S_ISLNK(st.st_mode)):
                return f"{e.path}, which is a socket, fifo or device"
    return ""


#: Home entries this cage masks besides the sandbox's secrets: keyrings,
#: browser profiles, tokens and shell histories. Not in the sandbox's list,
#: because the person's own bypass cage may read them; branch code may not.
_BRANCH_HOME_MASKS = (".local/share/keyrings", ".mozilla", ".config/google-chrome",
                      ".config/chromium", ".cache/huggingface", ".huggingface",
                      ".password-store", ".vault-token", ".kaggle",
                      ".bash_history", ".zsh_history", ".python_history")


def masked_paths(homes: Iterable) -> list[str]:
    """What every cage masks after its binds: the sandbox's home secrets of
    each of ``homes`` and ``_BRANCH_HOME_MASKS``, the run's DELFIN_CAGE_HIDE
    and ``branch_cage_hide``."""
    masks = [_real(os.path.join(h, e)) for h in homes for e in _BRANCH_HOME_MASKS]
    try:
        from delfin.agent import sandbox as _sb
        for h in homes:
            masks += _sb.home_secret_paths(Path(h))
        masks += _sb.run_hidden_paths()
    except Exception:
        pass
    return masks + [_real(p) for p in (_settings().get("branch_cage_hide") or [])
                    if str(p).strip()]


def argv(cmd: Sequence[str], *, worktree, home: str, write: Iterable = (),
         read: Iterable = (), network: bool = False, cwd=None,
         env: Optional[Mapping[str, str]] = None, status_fd: int = -1,
         setenv: Optional[Mapping[str, str]] = None) -> list[str]:
    """The bubblewrap argv that runs ``cmd`` in the cage (see the module).

    Input: the command; the member's ``worktree`` (read-write); the cage's
    ``home`` (read-write, made by the caller); further ``write`` directories
    and ``read`` directories or files; ``network`` (False: a namespace of its own);
    ``cwd`` inside a writable or readable bind (default: the worktree);
    ``setenv``, variables bwrap sets for the command alone (``--setenv``:
    not in bwrap's or a wrapper's environment, but in bwrap's argv);
    ``env``, the environment the command will see (its PATH and PYTHONPATH
    entries are bound back read-only where a fresh mount hides them);
    ``status_fd``, a pipe the launcher (``_ANNOUNCE``, the harness
    interpreter under ``-I``) writes ``started`` to and closes right before
    it becomes the command (see :func:`run`; -1: none). Raises ``CageUnavailable``
    when a writable directory would re-expose a hidden home (a worktree at
    $HOME), or a path does not exist."""
    exe = _bwrap()
    if not exe:
        raise CageUnavailable("bubblewrap (bwrap) is not installed on this host")
    cmd, read = list(cmd), list(read)
    if status_fd >= 0:
        cmd = [sys.executable, "-I", "-c", _ANNOUNCE, str(int(status_fd)), *cmd]
    homes = hidden_homes()
    trees = cage_roots.deny_roots(homes)
    wt = _real(worktree)
    rw = [wt, _real(home)] + [_real(p) for p in write]
    for p in rw:
        if not os.path.isdir(p):
            raise CageUnavailable(f"the cage cannot bind {p}: it does not exist")
        if any(_under(h, p) for h in trees):
            raise CageUnavailable(
                f"the cage cannot make {p} writable: it holds the home directory")
    ro: list[str] = []
    ro += _git_metadata(wt)
    for p in read:      # a program brings what it runs with, as ``cmd``'s do
        ro += [_real(p)] + (_prefix_of(p) if os.access(p, os.X_OK) and os.path.isfile(p) else [])
    env = os.environ if env is None else env
    env_path = str(env.get("PATH") or "")
    for prog in _programs(cmd, env_path):
        ro += _prefix_of(prog)
    for entry in (str(env.get("PYTHONPATH") or "").split(os.pathsep)
                  + env_path.split(os.pathsep)):
        if entry and os.path.isabs(entry):
            ro.append(_real(entry))
            if os.path.basename(entry.rstrip("/")) == "bin":
                parent = os.path.dirname(_real(entry))
                if os.path.isdir(os.path.join(parent, "conda-meta")):
                    ro.append(parent)

    # Only what the fresh mounts hide needs binding back: a directory or a
    # regular file (no socket, fifo or device), never one that would bring a
    # whole home back, and never one under a mask (a mask covers only what
    # lies under a bind, so a bind under it would not be masked).
    masks = masked_paths(homes)
    # Data roots under a home (~/sqc_data): masked again where a bind brings
    # them back, unless the caller's ``read`` or the git metadata names them.
    explicit = {_real(p) for p in read} | set(_git_metadata(wt))
    data_masks = cage_roots.nested_roots(trees, homes)
    for p in rw:        # a writable bind inside one would open it
        if any(_under(p, m) for m in data_masks):
            raise CageUnavailable(f"the cage cannot make {p} writable: it lies in a hidden data root")

    def needed(p: str) -> bool:
        return ((os.path.isdir(p) or os.path.isfile(p))
                and not any(_under(h, p) for h in trees)
                and not any(_under(p, m) for m in masks)
                and (p in explicit or not any(_under(p, m) for m in data_masks))
                and (any(_under(p, h) for h in trees) or _under(p, "/tmp")))

    binds: list[tuple[str, str]] = [(p, "--bind") for p in dict.fromkeys(rw)]
    named = {p for p, _ in binds}
    for p in dict.fromkeys(ro):
        if p not in named and needed(p):
            binds.append((p, "--ro-bind"))
            named.add(p)
    # bwrap binds recursively and in order: a shallow bind placed after a
    # deep one would cover it, so the shallow ones go first (stable sort).
    binds.sort(key=lambda b: b[0].rstrip("/").count("/"))

    args = [exe, "--unshare-all"]
    if network:
        args.append("--share-net")
    args += ["--die-with-parent", "--new-session",
             "--ro-bind", "/", "/", "--dev", "/dev", "--proc", "/proc",
             "--tmpfs", "/tmp", "--tmpfs", "/run"]
    if network:
        # The host's stub resolver configuration (/etc/resolv.conf points
        # into /run/systemd/resolve on systemd hosts). The two files only:
        # the directory also holds resolved's Varlink sockets.
        for name in ("resolv.conf", "stub-resolv.conf"):
            f = os.path.join("/run/systemd/resolve", name)
            if os.path.isfile(f):
                args += ["--ro-bind", f, f]
    for h in trees:
        if not _under(h, "/tmp"):
            args += ["--tmpfs", h]
        else:
            args += ["--dir", h]        # already behind the fresh /tmp
    for p, flag in binds:
        args += [flag, p, p]
    # The git configuration files, replaced by their format keys alone: a
    # remote URL or an http header can carry a token, and the rest names
    # programs. git refuses a device in their place, so the stand-in is a
    # regular file in the cage's home.
    for n, g in enumerate(_git_metadata(wt)):
        for name in ("config", "config.worktree"):
            f = os.path.join(g, name)
            if os.path.isfile(f):
                stand_in = os.path.join(_real(home), f".git-{name}-{n}")
                Path(stand_in).write_text(_format_keys(f))
                args += ["--ro-bind", stand_in, f]
    # Secrets a bind brought back, masked after every bind (masked_paths).
    bound = [p for p, _ in binds]
    for m in dict.fromkeys(masks + [m for m in data_masks if not any(
            b in explicit and _under(b, m) for b in bound)]):
        if not any(_under(m, b) for b in bound):
            continue
        if os.path.isdir(m):
            args += ["--tmpfs", m]
        elif os.path.isfile(m):
            args += ["--ro-bind", "/dev/null", m]
    for h in trees:
        if not _under(h, "/tmp"):
            args += ["--remount-ro", h]
    for var in _OUTER_ONLY_ENV:
        args += ["--unsetenv", var]
    for k, v in (setenv or {}).items():
        args += ["--setenv", str(k), str(v)]
    # The command runs under a shell that waits for it (two statements, so
    # the shell does not exec the last one): in the PID namespace bwrap's
    # init is PID 1, and a command whose parent is PID 1 looks orphaned to
    # code that walks its ancestry (measured: a stop_all test failed caged
    # and passed uncaged until this).
    args += ["--chdir", _real(cwd or wt), "--",
             "/bin/sh", "-c", '"$@"; exit $?', "branch-code", *cmd]
    return args


#: The launcher that announces the command on the status pipe and becomes
#: it: ``python -I -c _ANNOUNCE <fd> <cmd...>``. It closes the pipe before
#: the exec, so the command inherits no end of it; a shell could not (dash
#: redirects one-digit descriptors only, and ``echo >/dev/fd/N`` left N
#: open in the command). Written before the command exists: the command can
#: append to the pipe through /proc, never write its first line.
_ANNOUNCE = ("import os, sys\n"
             "fd = int(sys.argv[1])\n"
             "os.write(fd, b'started\\n')\n"
             "os.close(fd)\n"
             "os.execvp(sys.argv[2], sys.argv[2:])\n")


def run(cmd: Sequence[str], *, worktree, write: Iterable = (), read: Iterable = (),
        env: Optional[Mapping[str, str]] = None,
        grant: Optional[Mapping[str, str]] = None,
        base_env: Optional[Mapping[str, str]] = None,
        home=None, network: bool = False, endpoint: str = "", cwd=None,
        inject: Iterable = (),
        timeout: Optional[float] = None,
        wrap: Optional[Callable[[list], list]] = None,
        outer_env: Optional[Mapping[str, str]] = None,
        setenv: Optional[Mapping[str, str]] = None) -> subprocess.CompletedProcess:
    """Run branch code ``cmd`` in the cage; the harness's only way to do so.

    Input: ``cmd`` an argv list; ``worktree`` the member's tree; ``write``
    further directories and ``read`` directories or files (read-only); ``env`` extra variables (filtered,
    see :func:`scrub_env`), ``grant`` variables handed in on purpose,
    ``base_env`` the environment to filter instead of the harness's own;
    ``home`` a directory to use as HOME (default: a fresh one, removed
    afterwards); ``endpoint`` an http(s) URL whose host and port are the
    one place the command may reach, through the forwarder (see the
    module); ``inject`` :class:`Injection` targets the same forwarder
    answers itself and sends on with a credential the command never holds
    (only together with ``endpoint``; the command is then told to trust the
    forwarder's CA, ``SSL_CERT_FILE``, and nothing else); ``network`` to share the host's network instead (never
    together with ``endpoint``); ``wrap`` a function that puts an outer
    wrapper around the finished argv (a ``systemd-run --scope``), whose
    own variables ``outer_env`` reach only it. Output: the
    ``CompletedProcess`` with text output, as
    ``subprocess.run(capture_output=True, text=True)`` gives it; raises
    ``subprocess.TimeoutExpired`` after ending the whole group.

    Raises ``CageUnavailable`` -- and runs nothing -- when policy refuses
    branch code, when bubblewrap cannot build the cage here, when the
    forwarder to ``endpoint`` cannot be started or refuses, or when the
    cage fails before the command (bwrap's setup): the caller refuses with
    that sentence. There is no uncaged fallback.

    Whether the command ran is read from a status pipe, not from the
    output: the launcher (or, with ``endpoint``, the sandbox helper)
    writes ``started`` to it and closes it right before the command, so
    the command inherits no end of it; the helper writes
    ``refused: ...`` when it does not run the command, and nothing is
    written when bwrap fails first. The command inherits no end of the
    pipe; what it can reach through ``/proc`` of the processes above it
    only appends after that first line. A command that prints ``bwrap:``
    or ``refused:`` and exits 126 is therefore a command that ran, and its
    exit code is returned as it is (measured 2026-11-29: before this, such
    a command turned a run into "not started")."""
    if network and endpoint:
        raise ValueError("network=True and endpoint= contradict each other")
    inject = list(inject)
    if inject and not endpoint:
        raise ValueError("inject= is served by the endpoint's forwarder and needs endpoint=")
    if policy() == "refuse":
        raise CageUnavailable("agent.swarm.branch_code is \"refuse\": no code "
                              "from a member's branch is run on this host")
    ok, why = available()
    if not ok:
        raise CageUnavailable(f"the cage for branch code cannot be built: {why}; "
                              "the code was not run")
    made = None
    proxy = None
    status_r, status_w = os.pipe()
    if home is None:
        made = tempfile.mkdtemp(prefix="delfin-branch-home-")
        home = made
    try:
        home = _real(home)
        if made:
            # Only in a home this call made: a caller's home is the caller's.
            (Path(home) / ".gitconfig").write_text(_GITCONFIG)
        announce = status_w
        if endpoint:
            proxy = (_endpoint_proxy(endpoint, inject=inject) if inject
                     else _endpoint_proxy(endpoint))
            cmd = _forwarded(cmd, proxy, status_w)
            read = [*read, os.path.dirname(proxy.socket_path)]
            announce = -1           # the helper reports, not the shell
        full_env = scrub_env(env, grant, base_env)
        full_env.update({"HOME": home, "TMPDIR": "/tmp", "TMP": "/tmp", "TEMP": "/tmp",
                         "XDG_CONFIG_HOME": os.path.join(home, ".config"),
                         "XDG_CACHE_HOME": os.path.join(home, ".cache"),
                         "XDG_DATA_HOME": os.path.join(home, ".local", "share"),
                         "XDG_STATE_HOME": os.path.join(home, ".local", "state")})
        if proxy is not None and proxy.ca_file:
            # The forwarder's CA (it answers every https target); Node adds it to its roots.
            for name in mcp_credentials._TRUST_VARS:
                full_env[name] = proxy.ca_file
        for inj in inject:
            # The invariant the injection exists for, checked where the
            # command is assembled: a value the forwarder adds is in no
            # variable and no argument of the command.
            if any(inj.secret in str(v) for v in full_env.values()) or any(
                    inj.secret in str(a) for a in cmd):
                raise CageUnavailable("the command would hold a credential the forwarder "
                                      "adds for it; the code was not run")
        cage = argv(cmd, worktree=worktree, home=home, write=write, read=read,
                    network=network, cwd=cwd, env=full_env, status_fd=announce,
                    setenv=setenv)
        full = list(wrap(cage)) if wrap is not None else cage
        popen_env = dict(full_env)
        for k in _OUTER_ONLY_ENV:
            if outer_env and outer_env.get(k):
                popen_env[k] = str(outer_env[k])
        from delfin.agent import contained_run
        r = contained_run.run(full, cwd="/", env=popen_env, timeout=timeout,
                              pass_fds=[status_w])
        os.close(status_w)
        status_w = -1
        first = _first_line(status_r)
        if first == "started":
            return r
        err = ((r.stderr or "").strip().splitlines() or [""])[0][:200]
        if first.startswith("refused:"):
            raise CageUnavailable("the forwarder to the endpoint refused to start: "
                                  + first[:200] + "; the code was not run")
        raise CageUnavailable("the cage for branch code did not start"
                              + (f" ({err})" if err else "") + "; the code was not run")
    finally:
        for fd in (status_r, status_w):
            if fd >= 0:
                try:
                    os.close(fd)
                except OSError:
                    pass
        if proxy is not None:
            proxy.close()
        if made:
            remove_tree(made)


def _first_line(fd: int) -> str:
    """The first line on a pipe whose writers have all exited: read to the
    end (bounded; the writers are gone, so this returns), the first line
    decoded. "" when nothing was written."""
    chunks: list[bytes] = []
    total = 0
    try:
        while total < 1 << 20:
            b = os.read(fd, 65536)
            if not b:
                break
            chunks.append(b)
            total += len(b)
    except OSError:
        pass
    return b"".join(chunks).split(b"\n", 1)[0].decode("utf-8", "replace").strip()
