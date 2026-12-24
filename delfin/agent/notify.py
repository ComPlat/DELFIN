"""Local desktop notifications + optional remote-trigger webhooks.

Two pieces:

  - ``send_notification(title, body, urgency=...)``
        Fires a desktop notification via ``notify-send`` on Linux,
        ``terminal-notifier`` on macOS, or PowerShell on Windows.
        No network, no third-party deps. Failures silent.

  - ``send_remote_trigger(url, payload)``
        POSTs a small JSON blob to a user-configured webhook
        (so the user's own infra can react to agent events).
        Hard restrictions mirror web_tools._check_url:

          * https only
          * every resolved address (IPv4 and IPv6) must be global
            unicast (``ipaddress`` ``is_global``, not multicast), with
            IPv4-mapped and NAT64 (64:ff9b::/96, 64:ff9b:1::/48)
            addresses judged as their IPv4 address

        ``url`` MUST be configured in ~/.delfin/settings.json under
        ``"remoteTrigger": {"url": "...", "secret": "..."}``. This
        prevents the agent from blasting arbitrary URLs. A workspace's
        ``.delfin/settings.json`` is read only when the user trusted it
        (``workspace_trust`` kind ``remote_trigger``): otherwise a cloned
        repository could point the user's secret at its own server.

Both calls are fire-and-forget — they never block the agent loop
for more than ~3 seconds and never raise.
"""

from __future__ import annotations

import http.client
import ipaddress
import json
import logging
import os
import platform
import shutil
import socket
import subprocess
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any


_NOTIFY_TIMEOUT_S = 3
_REMOTE_TIMEOUT_S = 5
_BLOCKED_HOST_PATTERNS = (
    "localhost", "127.", "0.0.0.0",
    "169.254.",     # link-local / cloud-metadata
)


def _platform() -> str:
    return platform.system().lower()


def _ok(proc: Any) -> bool:
    """Did the notifier actually accept it? ``check=False`` means a
    non-zero exit — no display, no notification daemon, refused bus
    connection — comes back as an ordinary result, and reporting success
    for it is how a headless machine can look like it told the user.
    A stub that returns no process object is treated as success."""
    code = getattr(proc, "returncode", 0)
    try:
        return int(code) == 0
    except (TypeError, ValueError):
        return True


def _send_linux(title: str, body: str, urgency: str) -> bool:
    if not shutil.which("notify-send"):
        return False
    try:
        return _ok(subprocess.run(
            ["notify-send", "-u", urgency, title, body],
            timeout=_NOTIFY_TIMEOUT_S, check=False,
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        ))
    except (FileNotFoundError, subprocess.SubprocessError):
        return False


def _send_macos(title: str, body: str, urgency: str) -> bool:
    if shutil.which("terminal-notifier"):
        try:
            if _ok(subprocess.run(
                ["terminal-notifier", "-title", title, "-message", body],
                timeout=_NOTIFY_TIMEOUT_S, check=False,
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )):
                return True
        except (FileNotFoundError, subprocess.SubprocessError):
            pass
    # Fall back to AppleScript
    if shutil.which("osascript"):
        script = (
            f'display notification {json.dumps(body)} '
            f'with title {json.dumps(title)}'
        )
        try:
            return _ok(subprocess.run(
                ["osascript", "-e", script],
                timeout=_NOTIFY_TIMEOUT_S, check=False,
            ))
        except (FileNotFoundError, subprocess.SubprocessError):
            return False
    return False


def _send_windows(title: str, body: str, urgency: str) -> bool:
    pw = shutil.which("powershell") or shutil.which("powershell.exe")
    if not pw:
        return False
    script = (
        '[Windows.UI.Notifications.ToastNotificationManager,'
        'Windows.UI.Notifications,ContentType=WindowsRuntime] | Out-Null;'
        f'$xml = [xml]"<toast><visual><binding template=\\"ToastText02\\">'
        f'<text id=\\"1\\">{title}</text>'
        f'<text id=\\"2\\">{body}</text>'
        '</binding></visual></toast>";'
    )
    try:
        return _ok(subprocess.run(
            [pw, "-NoProfile", "-Command", script],
            timeout=_NOTIFY_TIMEOUT_S, check=False,
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        ))
    except (FileNotFoundError, subprocess.SubprocessError):
        return False


def send_notification(
    title: str, body: str = "", *, urgency: str = "normal",
) -> bool:
    """Best-effort desktop notification.

    Returns True only when a notifier accepted it — callers record that
    flag (see ``attention._deliver``) instead of assuming the user was
    told. ``notification_backend()`` answers the same question without
    sending anything.
    """
    title = str(title)[:120] or "delfin agent"
    body = str(body)[:400]
    if urgency not in ("low", "normal", "critical"):
        urgency = "normal"
    plat = _platform()
    if plat == "linux":
        return _send_linux(title, body, urgency)
    if plat == "darwin":
        return _send_macos(title, body, urgency)
    if plat == "windows":
        return _send_windows(title, body, urgency)
    return False


def notification_backend() -> dict:
    """Can a desktop notification reach anyone here? Probe only — this
    sends nothing.

    Returns ``{"available": bool, "backend": str, "detail": str}``. On
    Linux the binary is not enough: ``notify-send`` on a cluster login
    node with no session bus exits non-zero and nothing is ever shown,
    which is exactly the machine an unattended run lives on.
    """
    plat = _platform()
    if plat == "linux":
        exe = shutil.which("notify-send")
        if not exe:
            return {"available": False, "backend": "",
                    "detail": "notify-send not on PATH"}
        if not any(os.environ.get(v) for v in (
                "DISPLAY", "WAYLAND_DISPLAY", "DBUS_SESSION_BUS_ADDRESS")):
            return {
                "available": False, "backend": "notify-send",
                "detail": "notify-send found but no desktop session "
                          "(DISPLAY / WAYLAND_DISPLAY / "
                          "DBUS_SESSION_BUS_ADDRESS unset)",
            }
        return {"available": True, "backend": "notify-send", "detail": exe}
    if plat == "darwin":
        for name in ("terminal-notifier", "osascript"):
            exe = shutil.which(name)
            if exe:
                return {"available": True, "backend": name, "detail": exe}
        return {"available": False, "backend": "",
                "detail": "neither terminal-notifier nor osascript found"}
    if plat == "windows":
        exe = shutil.which("powershell") or shutil.which("powershell.exe")
        if exe:
            return {"available": True, "backend": "powershell",
                    "detail": exe}
        return {"available": False, "backend": "",
                "detail": "powershell not found"}
    return {"available": False, "backend": "",
            "detail": f"no desktop notifier for platform {plat!r}"}


# NAT64 prefixes recognisable from the address alone. The well-known
# prefix is always a /96. The local-use /48 (RFC 8215) may be operated
# with any RFC 6052 prefix length from /48 up, so every embedding those
# lengths allow is decoded and each must be a global address.
#
# Known limit: a network-specific NAT64 prefix (an operator's own, e.g.
# 2001:db8:64::/96) looks like any global IPv6 address; nothing in the
# address says that a translator will deliver it to an embedded IPv4
# address, so such a target is judged as the IPv6 address it is.
_NAT64_WELL_KNOWN = ipaddress.ip_network("64:ff9b::/96")
_NAT64_LOCAL_USE = ipaddress.ip_network("64:ff9b:1::/48")
# Reserved by IETF. Holds the deprecated IPv4-compatible ::/96 and the SIIT
# IPv4-translated ::ffff:0:0:0/96 forms, which ``ipaddress`` counts as
# global although they name an IPv4 host (::7f00:1 is 127.0.0.1). The
# NAT64 prefixes above lie inside it and are decoded before this applies.
_RESERVED_V6 = ipaddress.ip_network("::/8")


def _rfc6052_embeddings(addr: ipaddress.IPv6Address,
                        ) -> list[ipaddress.IPv4Address]:
    """The IPv4 address an RFC 6052 translator would reach, for each
    prefix length /48, /56, /64 and /96 (bits 64-71 are skipped)."""
    b = addr.packed
    return [ipaddress.IPv4Address(raw) for raw in (
        b[6:8] + b[9:11],     # /48
        b[7:8] + b[9:12],     # /56
        b[9:13],              # /64
        b[12:16],             # /96
    )]


def _is_internal_address(addr: ipaddress.IPv4Address
                         | ipaddress.IPv6Address) -> bool:
    """Anything but a globally routed unicast address.

    ``is_global`` rather than a list of private ranges: it also excludes
    shared address space (100.64.0.0/10, where some clouds put their
    metadata service), documentation and benchmarking ranges. An IPv4
    address carried inside IPv6 (mapped, or a NAT64 prefix above) is
    judged as the IPv4 address it reaches. Site-local fec0::/10 is
    deprecated but still counted global by ``ipaddress``.
    """
    mapped = getattr(addr, "ipv4_mapped", None)
    if mapped is not None:
        addr = mapped
    elif addr.version == 6 and addr in _NAT64_WELL_KNOWN:
        addr = ipaddress.IPv4Address(int(addr) & 0xFFFFFFFF)
    elif addr.version == 6 and addr in _NAT64_LOCAL_USE:
        return any(_is_internal_address(v4)
                   for v4 in _rfc6052_embeddings(addr))
    if addr.version == 6 and (addr.is_site_local or addr in _RESERVED_V6):
        return True
    return not addr.is_global or addr.is_multicast


def _lookup(host: str) -> list[str]:
    try:
        infos = socket.getaddrinfo(host, None, type=socket.SOCK_STREAM)
    except (socket.gaierror, UnicodeError, OSError):
        return []
    out: list[str] = []
    for info in infos:
        ip = str(info[4][0]).split("%", 1)[0]
        if ip not in out:
            out.append(ip)
    return out


def _resolved_addresses(host: str, timeout: float | None = None) -> list[str]:
    """Every address *host* resolves to, IPv4 and IPv6. Empty when it
    does not resolve, or not within *timeout* seconds: the system resolver
    has no timeout of its own, so the lookup runs in a worker thread that
    is abandoned at the deadline."""
    if timeout is None:
        return _lookup(host)
    box: list[list[str]] = []
    worker = threading.Thread(target=lambda: box.append(_lookup(host)),
                              name="remote-trigger-dns", daemon=True)
    worker.start()
    worker.join(max(0.0, timeout))
    return box[0] if box else []


def _vetted_addresses(host: str, timeout: float | None = None) -> list[str]:
    """The addresses *host* resolves to, when every one of them is public;
    an empty list when the host is blocked or does not resolve.

    The connection is then made to one of exactly these addresses, never
    by resolving the name a second time: a name that answered a public
    address for the check could answer loopback for the connect.
    """
    h = host.lower()
    for pat in _BLOCKED_HOST_PATTERNS:
        if h.startswith(pat) or h == pat.rstrip("."):
            return []
    if h.endswith(".internal") or h.endswith(".local"):
        return []
    addrs = _resolved_addresses(h, timeout)
    # Nothing to check is nothing to send to: fail closed.
    for raw in addrs:
        try:
            if _is_internal_address(ipaddress.ip_address(raw)):
                return []
        except ValueError:
            return []
    return addrs


def _read_trigger_block(path: Path) -> Any:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, ValueError):
        return None
    if isinstance(data, dict) and isinstance(data.get("remoteTrigger"), dict):
        return data["remoteTrigger"]
    return None


def _load_trigger_config(workspace: Path | None) -> dict:
    cfg: dict[str, Any] = {}
    user = _read_trigger_block(Path.home() / ".delfin" / "settings.json")
    if user is not None:
        cfg.update(user)
    if workspace is None:
        return cfg
    # The workspace layer only through the trust gate: it may replace the
    # URL while the user's secret stays attached. Read once, and used only
    # if what was read is what the gate fingerprinted -- the file can
    # change between the gate's read and this one.
    from . import workspace_trust as _trust
    try:
        decision = _trust.gate(_trust.KIND_REMOTE_TRIGGER, workspace)
    except Exception:  # fail-closed: no decision means no workspace layer; the user layer stays
        return cfg
    if not decision.paths:
        return cfg
    root = decision.workspace
    # '/'-joined, as the gate names an offer when it fingerprints it.
    read = [(p.relative_to(root).as_posix() if root else p.as_posix(),
             _read_trigger_block(p)) for p in decision.paths]
    try:
        same = _trust.content_digest(read) == decision.fingerprint
    except Exception:  # fail-closed: unhashable content is not what was trusted; the user layer stays
        same = False
    if not same:
        return cfg
    for _rel, block in read:
        if block is not None:
            cfg.update(block)
    return cfg


def trust_this_workspace(workspace: Path | str) -> dict:
    """Record that the USER trusts *workspace*'s remoteTrigger setting.

    Called only from ``/trust grant webhook``; ``workspace_trust``
    refuses any actor but the user.
    """
    from . import workspace_trust as _trust
    return _trust.trust_workspace(
        workspace, [_trust.KIND_REMOTE_TRIGGER], actor=_trust.ACTOR_USER)


def untrust_this_workspace(workspace: Path | str) -> bool:
    """Withdraw remoteTrigger trust for *workspace*.
    ``/trust revoke webhook``."""
    from . import workspace_trust as _trust
    return _trust.revoke_workspace(
        workspace, [_trust.KIND_REMOTE_TRIGGER], actor=_trust.ACTOR_USER)


class _RefuseRedirect(urllib.request.HTTPRedirectHandler):
    """A 3xx ends the request. urllib's default handler re-sends every
    header -- the secret included -- to whatever Location the server
    names, and that target was never checked."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


class _PinnedHTTPSConnection(http.client.HTTPSConnection):
    """HTTPS to the addresses that were checked, not to a fresh lookup of
    the name. Each checked address is tried in order until one connects,
    as ``socket.create_connection`` does for a name. The name still goes
    into SNI and certificate verification (``server_hostname``) and into
    the Host header.

    ``deadline`` (a ``time.monotonic`` value) bounds the whole exchange:
    each connect attempt gets an equal share of the time left among the
    addresses still to try, the TLS handshake gets what is left after
    the connect, and a watchdog shuts the TLS socket down when the
    deadline passes, which ends a handshake or a wait for response
    headers that per-operation timeouts would let a slow server stretch
    indefinitely.
    """

    def __init__(self, host: str, *, pinned_ips: list[str],
                 deadline: float, **kwargs: Any):
        super().__init__(host, **kwargs)
        self._pinned_ips = list(pinned_ips)
        self._deadline = deadline
        self._live: Any = None
        self._watchdog: threading.Timer | None = None

    def _remaining(self) -> float:
        return self._deadline - time.monotonic()

    def _expire(self) -> None:
        live = self._live
        if live is None:
            return
        try:
            if isinstance(live, socket.socket):
                # The plain socket method on the descriptor: it wakes a
                # blocked read without touching the TLS object.
                socket.socket.shutdown(live, socket.SHUT_RDWR)
            else:
                live.shutdown(socket.SHUT_RDWR)
        except OSError:
            pass

    def cancel_watchdog(self) -> None:
        if self._watchdog is not None:
            self._watchdog.cancel()

    def connect(self) -> None:
        last: OSError | None = None
        for index, ip in enumerate(self._pinned_ips):
            remaining = self._remaining()
            if remaining <= 0:
                last = TimeoutError("remoteTrigger deadline exceeded")
                break
            # An equal share of what is left for each address still to
            # try: one that never answers must not use up the time of the
            # ones after it.
            share = remaining / (len(self._pinned_ips) - index)
            per_try = share if self.timeout is None else min(
                self.timeout, share)
            try:
                sock = socket.create_connection(
                    (ip, self.port), per_try, self.source_address)
            except OSError as exc:
                last = exc
                continue
            # Wrap without the implicit handshake: wrap_socket detaches
            # the plain socket, so the watchdog has to hold the TLS one
            # before the handshake starts, and the handshake gets only
            # the time that is left rather than the connect timeout.
            tls = self._context.wrap_socket(
                sock, server_hostname=self.host,
                do_handshake_on_connect=False)
            self._live = tls
            self.sock = tls
            self._watchdog = threading.Timer(
                max(0.0, self._remaining()), self._expire)
            self._watchdog.daemon = True
            self._watchdog.start()
            left = self._remaining()
            if left <= 0:
                raise TimeoutError("remoteTrigger deadline exceeded")
            tls.settimeout(left)
            tls.do_handshake()
            tls.settimeout(self.timeout)
            return
        raise last or OSError("no checked address to connect to")

    def close(self) -> None:
        self.cancel_watchdog()
        super().close()


class _PinnedHTTPSHandler(urllib.request.HTTPSHandler):
    def __init__(self, pinned_ips: list[str], deadline: float):
        super().__init__()
        self._pinned_ips = pinned_ips
        self._deadline = deadline
        self.connections: list[_PinnedHTTPSConnection] = []

    def _connection(self, host: str, **kwargs: Any) -> _PinnedHTTPSConnection:
        conn = _PinnedHTTPSConnection(
            host, pinned_ips=self._pinned_ips, deadline=self._deadline,
            **kwargs)
        self.connections.append(conn)
        return conn

    def https_open(self, req):
        return self.do_open(self._connection, req, context=self._context)

    def cancel_watchdogs(self) -> None:
        for conn in self.connections:
            conn.cancel_watchdog()


def _opener(pinned_ips: list[str], deadline: float,
            ) -> tuple[urllib.request.OpenerDirector, _PinnedHTTPSHandler]:
    # No proxy: through a proxy the name is resolved again by the proxy,
    # which is the second lookup the pinning exists to avoid.
    handler = _PinnedHTTPSHandler(pinned_ips, deadline)
    opener = urllib.request.build_opener(
        urllib.request.ProxyHandler({}), _RefuseRedirect, handler)
    return opener, handler


@dataclass
class TriggerResult:
    sent: bool
    status_code: int = 0
    error: str = ""


def send_remote_trigger(
    payload: dict[str, Any],
    *,
    workspace: Path | None = None,
    override_url: str = "",
    override_secret: str = "",
) -> TriggerResult:
    """POST a JSON payload to the configured remoteTrigger URL.

    - URL must come from settings.json (or ``override_url``). The
      configured secret is attached to the configured URL, and to an
      override the user's personal settings file names; never to an
      override from anywhere else.
    - Scheme must be https.
    - No address the host resolves to (IPv4 or IPv6) may be internal.
    - The connection goes to an address that was checked; a redirect
      is not followed; environment proxies are not used.
    - One deadline (``_REMOTE_TIMEOUT_S``) covers lookup, connect, TLS
      and the response headers.
    """
    cfg = _load_trigger_config(workspace)
    configured_url = str(cfg.get("url", ""))
    url = override_url or configured_url
    secret = override_secret
    if not secret and url == configured_url:
        secret = str(cfg.get("secret", ""))
    elif not secret:
        # An override (``agent.job_monitor.webhook_url``) can come from the
        # user's own settings file or from a defaults file shared with
        # other people: only the first gets the user's own secret.
        own = str((_read_trigger_block(_user_trigger_path()) or {})
                  .get("secret", ""))
        if own and _user_names_webhook(url):
            secret = own
        elif own or cfg.get("secret"):
            _warn_withheld(url)
    if secret and not _is_header_value(secret):
        # Named, never shown: the value is the credential.
        return TriggerResult(
            sent=False, error="remoteTrigger secret contains characters "
                              "not allowed in an HTTP header value")
    result = _send(url, secret, payload)
    result.error = _scrub(result.error, secret)
    return result


def _user_trigger_path() -> Path:
    return Path.home() / ".delfin" / "settings.json"


# The settings that name a webhook passed as ``override_url``.
_WEBHOOK_SECTIONS = ("job_monitor", "bug_watcher")


def _user_names_webhook(url: str) -> bool:
    """True when the user's personal settings file (never a defaults
    layer, never a workspace file) sets one of the webhook URLs to *url*."""
    try:
        from delfin.user_settings import get_settings_path
        data = json.loads(get_settings_path().read_text(encoding="utf-8"))
    except Exception:  # fail-closed: unreadable means not named, so no secret
        return False
    agent = data.get("agent") if isinstance(data, dict) else None
    if not isinstance(agent, dict):
        return False
    return any(isinstance(agent.get(s), dict)
               and str(agent[s].get("webhook_url") or "") == url
               for s in _WEBHOOK_SECTIONS)


_LOG = logging.getLogger(__name__)
_WITHHELD_WARNED: set[str] = set()


def _warn_withheld(url: str) -> None:
    """Say once per host that the secret was not attached: a receiver
    that now rejects the call should be explicable. Host only."""
    try:
        host = urllib.parse.urlsplit(url).hostname or "?"
    except ValueError:
        host = "?"
    if host in _WITHHELD_WARNED:
        return
    _WITHHELD_WARNED.add(host)
    _LOG.warning("remoteTrigger secret not attached for webhook host %s: "
                 "the URL is not set in the user's own settings file", host)


def _is_header_value(value: str) -> bool:
    """Visible ASCII, space and tab only: no line break that would end
    the header (or start another), no NUL, nothing outside latin-1."""
    return all(c in "\t " or "!" <= c <= "~" for c in value)


def _scrub(text: str, secret: str) -> str:
    """*text* with every spelling of *secret* an exception might carry
    (as is, ``repr`` of the str, ``repr`` of its bytes) replaced."""
    if not secret or not text:
        return text
    variants = {secret, repr(secret)[1:-1],
                repr(secret.encode("utf-8", "backslashreplace"))[2:-1]}
    for v in sorted(variants, key=len, reverse=True):
        if v:
            text = text.replace(v, "[secret]")
    return text


def _send(url: str, secret: str, payload: dict[str, Any]) -> TriggerResult:
    if not url:
        return TriggerResult(sent=False, error="remoteTrigger.url not configured")
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme != "https":
        return TriggerResult(sent=False, error="https required")
    host = parsed.hostname or ""
    deadline = time.monotonic() + _REMOTE_TIMEOUT_S
    vetted = _vetted_addresses(host, _REMOTE_TIMEOUT_S) if host else []
    if not vetted:
        if host and time.monotonic() >= deadline:
            return TriggerResult(sent=False,
                                 error=f"lookup timed out: {host}")
        return TriggerResult(sent=False, error=f"host blocked: {host}")
    body = json.dumps(payload, default=str).encode("utf-8")
    headers = {"Content-Type": "application/json"}
    if secret:
        headers["X-Delfin-Secret"] = secret
    req = urllib.request.Request(url, data=body, headers=headers, method="POST")
    opener, handler = _opener(vetted, deadline)
    try:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            return TriggerResult(sent=False, error="deadline exceeded")
        with opener.open(req, timeout=remaining) as resp:
            return TriggerResult(sent=True, status_code=resp.status)
    except urllib.error.HTTPError as exc:
        return TriggerResult(sent=False, status_code=exc.code, error=str(exc))
    except (urllib.error.URLError, TimeoutError, OSError,
            http.client.HTTPException, ValueError) as exc:
        if time.monotonic() >= deadline:
            return TriggerResult(sent=False,
                                 error=f"deadline exceeded: {exc}")
        return TriggerResult(sent=False, error=str(exc))
    finally:
        handler.cancel_watchdogs()


__all__ = [
    "TriggerResult",
    "notification_backend",
    "send_notification",
    "send_remote_trigger",
]
