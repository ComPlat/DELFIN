"""A stdio MCP server's configured credential, held by the cage's injecting
forwarder instead of by the server's process.

A server entry's ``env`` may name a credential back (``"env": {"API_TOKEN":
"${API_TOKEN}"}``); without more, that value enters the server's process
verbatim, where anything the server runs, or anything that reads its
``/proc/<pid>/environ``, can take it. An entry that also DECLARES where the
credential is spent::

    "inject": {"API_TOKEN": {"url": "https://api.example.org",
                             "header": "Authorization", "form": "Bearer {}",
                             "routes": [["GET", "/v1/.*"]]}}

has it held by the one injecting forwarder DELFIN already has, the real-run
cage's (``swarm.branch_cage``: :class:`~delfin.agent.swarm.branch_cage.Injection`,
``_endpoint_proxy`` and ``_serve_injected``). Nothing here injects: this
module only builds that forwarder's inputs from the configuration and points
the server at it.

* The server's variable keeps its name and holds ``realrun.PLACEHOLDER``.
* Its proxy variables lead to a loopback port of the agent process
  (``landlock_exec._Forwarder``, the sandbox helper's bridge) that carries
  the forwarder's proxy token; the forwarder answers each declared
  destination itself, on its routes only, adds the credential header, and
  stops an answer that carries the value back. Every other destination is
  refused by the forwarder.
* An https destination meets TLS the forwarder terminates with a CA made for
  this forwarder alone; the server's trust variables name that CA.

Fail closed: an entry that cannot be held (unknown name, empty value, a
malformed URL, header, form or route, a forwarder that does not start)
leaves the server NOT started, with the reason in ``last_error``; the real
value is never put into the server's environment as a fallback. ``hold``
and ``release`` are the two entries ``mcp_client.MCPServer`` calls.
"""
from __future__ import annotations

import ipaddress
import re
from typing import Any
from urllib.parse import urlsplit

#: Methods a declared destination serves when the entry lists no routes.
_DEFAULT_ROUTES = tuple((m, "/.*") for m in
                        ("GET", "HEAD", "POST", "PUT", "PATCH", "DELETE"))
_HEADER = re.compile(r"[!#$%&'*+\-.^_`|~0-9A-Za-z]+\Z")
_PROXY_VARS = ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY")
_UNSET = ("no_proxy", "NO_PROXY", "all_proxy", "ALL_PROXY")
_TRUST_VARS = ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE",
               "NODE_EXTRA_CA_CERTS")


class _Held:
    """The forwarder and its loopback bridge for one server process."""

    def __init__(self, proxy, bridge) -> None:
        self.proxy, self.bridge = proxy, bridge

    def close(self) -> None:
        for close in (self.bridge.server.close, self.proxy.close):
            try:
                close()
            except Exception:
                pass


def _injections(spec: Any, env: dict, configured: set) -> list:
    """The forwarder's ``Injection`` list for ``spec``; raises ``ValueError``
    naming the entry it cannot hold (never a value)."""
    from .swarm.branch_cage import Injection, _endpoint_address
    from .output_guard import credential_spellings, secret_in
    if not isinstance(spec, dict) or not spec:
        raise ValueError("'inject' is not an object naming credentials")
    out = []
    for name, use in spec.items():
        if not isinstance(use, dict):
            raise ValueError(f"inject {name}: not an object")
        if name not in configured:
            raise ValueError(f"inject {name}: the entry's env does not pass {name}")
        value = str(env.get(name) or "")
        if not value or any(c in value for c in "\r\n\x00"):
            raise ValueError(f"inject {name}: the configured value is empty or "
                             "not one header line")
        url = use.get("url")
        if not isinstance(url, str) or not url or url != url.strip() or any(
                c in url for c in "\t\r\n\x00"):
            # urlsplit strips surrounding space and drops tabs and newlines,
            # while a scheme test on the raw string does not: " https://x"
            # read as host x, port 443, tls False -- the credential header on
            # a cleartext leg to the TLS port (found 2026-12-24).
            raise ValueError(f"inject {name}: the destination url must be one "
                             "string with no surrounding space and no control "
                             "character")
        host, port = _endpoint_address(url)
        tls = urlsplit(url).scheme.lower() == "https"
        if not tls and not _reaches_no_network(host):
            raise ValueError(f"inject {name}: the destination {host} is named "
                             "over http, so the credential would leave this "
                             "host in the clear; name it over https")
        if "header" in use and not str(use.get("header") or "").strip():
            raise ValueError(f"inject {name}: header is written but names no "
                             "header; remove the key for Authorization")
        if "form" in use and not str(use.get("form") or "").strip():
            raise ValueError(f"inject {name}: form is written but names no "
                             "form; remove the key for the default")
        header = str(use.get("header") or "Authorization")
        form = str(use.get("form") or "Bearer {}")
        if not _HEADER.match(header):
            raise ValueError(f"inject {name}: {header[:40]!r} is not a header name")
        if form.count("{}") != 1 or any(c in form for c in "\r\n\x00"):
            raise ValueError(f"inject {name}: the form must hold the value once, "
                             "on one line")
        if "routes" in use:
            routes = use.get("routes")
            if not isinstance(routes, (list, tuple)) or not routes:
                # "routes": [] reads as "no route may carry this credential",
                # and the or-default turned it into every method on /.*
                # (found 2026-12-24).
                raise ValueError(f"inject {name}: routes is written but names "
                                 "no route, so nothing may carry the "
                                 "credential; remove the key to serve the "
                                 "default routes")
        else:
            routes = _DEFAULT_ROUTES
        try:
            routes = [(str(m), str(p)) for m, p in routes]
            out.append(Injection(
                host, port, header=header, value=form.replace("{}", value),
                secret=value, routes=routes, tls=tls,
                scan=lambda text, _v=value: secret_in(text, _v),
                spellings=[t for _, t in credential_spellings(value)]))
        except (TypeError, ValueError, re.error) as exc:
            raise ValueError(f"inject {name}: {type(exc).__name__} in its "
                             "routes or destination") from None
    return out


def _reaches_no_network(host: str) -> bool:
    """Whether a cleartext leg to *host* stays on this machine.

    A credential header on an http destination is sent unencrypted, so it
    is refused -- except where the leg cannot reach a network at all: a
    loopback address, and the names RFC 6761 reserves for exactly this
    (``.localhost`` resolves to loopback, ``.test`` is guaranteed never to
    be delegated, and a test harness uses it as its destination).
    """
    name = str(host).strip().lower().rstrip(".")
    if name in ("localhost",) or name.endswith((".localhost", ".test")):
        return True
    try:
        return ipaddress.ip_address(name).is_loopback
    except ValueError:
        return False


def declares(spec: Any) -> bool:
    """Whether the entry declares credentials that must be held.

    Absent, ``null`` or an empty object declares none and the server starts
    as any other. Anything else -- a list, a string, ``false``, a number --
    is a declaration this module cannot read, and refusing it is the job of
    :func:`hold`: the caller must not read a malformed declaration as "no
    credentials" and start the server with the real value in its
    environment (found 2026-12-24, when ``if self.inject:`` did exactly
    that for ``"inject": []``).
    """
    return spec is not None and spec != {}


def hold(server, env: dict) -> str:
    """Put ``server``'s declared credentials behind the injecting forwarder:
    ``env`` (the server's environment, built already) gets the placeholder,
    the forwarder's proxy route and, for https, its CA. Returns "" when the
    server may start, else the refusal (and ``env`` must not be used)."""
    from .api_client import env_spec
    from .landlock_exec import _Forwarder
    from .swarm import branch_cage
    from .swarm.realrun import PLACEHOLDER
    release(server)
    configured = set(env_spec(server.env or {}))
    try:
        injs = _injections(server.inject, env, configured)
    except (ValueError, branch_cage.CageUnavailable) as exc:
        return f"credential not held, server not started: {exc}"
    finally:
        # Whatever happens next, the real values leave ``env`` here.
        for name in (server.inject if isinstance(server.inject, dict) else ()):
            if name in env:
                env[name] = PLACEHOLDER
    first = injs[0]
    url = f"{'https' if first.tls else 'http'}://{first.host}:{first.port}"
    try:
        proxy = branch_cage._endpoint_proxy(url, inject=injs)
    except (ValueError, branch_cage.CageUnavailable) as exc:
        return f"credential not held, server not started: {exc}"
    try:
        bridge = _Forwarder(proxy.socket_path)
        bridge.start()
    except OSError as exc:
        proxy.close()
        return f"credential not held, server not started: {type(exc).__name__}"
    server._held = _Held(proxy, bridge)
    route = f"http://delfin:{proxy.token}@127.0.0.1:{bridge.port}"
    for key in _UNSET:
        env.pop(key, None)
    env.update({k: route for k in _PROXY_VARS})
    if proxy.ca_file and any(i.tls for i in injs):
        env.update({k: proxy.ca_file for k in _TRUST_VARS})
    return ""


def release(server) -> None:
    """Stop ``server``'s forwarder, when it has one. Never raises."""
    held, server._held = getattr(server, "_held", None), None
    if held is not None:
        held.close()
