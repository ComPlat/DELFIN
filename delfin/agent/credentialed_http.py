"""Where a provider credential may be sent, and the one send that pairs them.

Every operator-side request that carries a provider key is made in the
harness: the review roster (``swarm.land.kit_reviewer_models``) and the review
itself (``swarm.land.kit_chat``), the start gate's listings (``swarm.roster``),
the capability probe (``model_capabilities._http_get_json``), the agent tab's
model lists (``dashboard.tab_agent``) and ``delfin doctor --live``. The harness
runs main, so the URL such a request goes to is whatever main carries.
Measured 2027-01-02 (review of the endpoint ratchet): the URL was assembled in
a dozen places outside the land gate -- a default argument, an inline dict, a
table record, a doctor constant -- and any one of them, changed by a landed
branch, handed the key to another host.

This module holds the answer in one place and checks it where the key is
spent, not where the URL is assembled:

* :data:`ENDPOINTS` -- per provider, the base URL, the credential's name and
  the header that spends it. ``realrun``, ``provider_table`` and
  ``model_capabilities`` read their copies from here.
* :func:`send` -- the one send with a key. Before anything leaves it searches
  the URL, the key, every header value and the body for the value of every
  stored provider credential (:func:`held_values`, a substring counts: a key
  with a dot appended is still the key), and refuses with :class:`Refused`
  when one of them is to go anywhere but below its own endpoint
  (:func:`refusal`, :func:`_under`). The stored credentials are every
  provider's and every name in the person's ``agent.swarm.key_pool``; a
  value stored under a name no provider owns goes below no endpoint at all.
  It opens through an opener of its own (:func:`_guarded_opener`): a verified
  TLS context bound at load, no redirect (a 30x is an error, never a second
  request carrying the key), none of the process-wide
  ``urlopen``/``install_opener`` state, and a proxy only for ``https://`` (the
  environment's, reached by a ``CONNECT`` tunnel, so the proxy carries TLS it
  cannot read -- the caged real run and a site proxy reach the endpoint only
  this way); a plain-``http://`` request never goes through a proxy. The
  request's host is checked again immediately before it is opened.

Not covered, by design: the search finds a held value as it is stored. A
key sent reversed, base64- or otherwise encoded, or split over two fields is
not found; nor is global state a landed module changes in the harness
process (the land gate refuses a branch that binds attributes of ``socket``,
``ssl``, ``http.client`` or ``urllib.request``, and the landing review and
the key-in-proxy invariant cover the rest).

A key that is no stored provider credential -- a person's own server with a
key of its own -- is sent where the caller says: the person configured both.
The file is a land-gate self path, and its values and rules are ratchet rows.
"""
from __future__ import annotations

import json
import logging
import ssl
import urllib.request
from typing import Any, Optional
from urllib.parse import urlsplit

#: provider: (base URL, credential name, (header, value template)).
ENDPOINTS = {
    "kit": ("https://ki-toolbox.scc.kit.edu/api/v1", "KIT_TOOLBOX_API_KEY",
            ("Authorization", "Bearer {}")),
    "blablador": ("https://api.blablador.fz-juelich.de/v1", "BLABLADOR_API_KEY",
                  ("Authorization", "Bearer {}")),
    "openai": ("https://api.openai.com/v1", "OPENAI_API_KEY",
               ("Authorization", "Bearer {}")),
    "anthropic": ("https://api.anthropic.com/v1", "ANTHROPIC_API_KEY",
                  ("x-api-key", "{}")),
}
#: A stored value shorter than this is no key; searching for it would refuse
#: every request that happens to contain it.
MIN_HELD = 8

#: The handler classes the opener is built from, bound when this module loads
#: so a later rebinding of ``urllib.request``'s names does not reach the send.
_HANDLERS = (urllib.request.UnknownHandler, urllib.request.HTTPHandler,
             urllib.request.HTTPDefaultErrorHandler, urllib.request.HTTPErrorProcessor)
_DIRECTOR = urllib.request.OpenerDirector
_PROXY = urllib.request.ProxyHandler
_HTTPS = urllib.request.HTTPSHandler
_REQUEST = urllib.request.Request
#: The verified TLS context's maker and the environment's proxy reader, bound
#: at load like the handlers.
_TLS = ssl.create_default_context
_PROXIES = urllib.request.getproxies
_LOG = logging.getLogger(__name__)
#: Warnings already given in this process (each is said once, by name).
_WARNED: set = set()


def _warn_once(key: str, message: str, *args) -> None:
    if key not in _WARNED:
        _WARNED.add(key)
        _LOG.warning(message, *args)


class Refused(PermissionError):
    """A held credential was to be sent below another endpoint; nothing was sent."""


def endpoint(provider: str) -> str:
    """The base URL of *provider*, or "" when none is held here."""
    return ENDPOINTS.get(str(provider or "").strip().lower(), ("", "", ("", "")))[0]


def key_name(provider: str) -> str:
    """The credential name of *provider*, or ""."""
    return ENDPOINTS.get(str(provider or "").strip().lower(), ("", "", ("", "")))[1]


def header(provider: str) -> tuple:
    """``(header, value template)`` *provider*'s key is spent with, or ``("", "")``."""
    return ENDPOINTS.get(str(provider or "").strip().lower(), ("", "", ("", "")))[2]


def _under(url: str, base: str) -> bool:
    """Whether *url* is *base* or below it. Strict: the same scheme and the
    same netloc text (no userinfo, no other port spelling, no trailing dot),
    the host ``urllib`` itself would connect to equal to it, no fragment, no
    whitespace, backslash or percent-escape in the path, no ``.``/``..``
    segment, and a path that continues *base*'s at a ``/``."""
    text = str(url or "")
    if any(c.isspace() or c == "\\" or ord(c) < 32 for c in text):
        return False
    try:
        u, b = urlsplit(text), urlsplit(str(base or ""))
        host = _REQUEST(text).host
    except ValueError:
        return False
    if (not b.netloc or "@" in u.netloc or u.fragment or "#" in text
            or (u.scheme.lower(), u.netloc.lower()) != (b.scheme.lower(), b.netloc.lower())
            or str(host or "").lower() != b.netloc.lower()):
        return False
    path, root = u.path or "/", b.path.rstrip("/")
    if "%" in path or any(seg in (".", "..") for seg in path.split("/")):
        return False
    return path == root or path.startswith(root + "/")


def held_names() -> tuple:
    """``(credential name, provider)``: every provider's own credential, then
    every name of the person's ``agent.swarm.key_pool`` with the provider it
    is pooled for (read raw, ``gate_ratchet.person_swarm``), each name once.
    A pool under a provider :data:`ENDPOINTS` does not name keeps that name:
    its value then has no endpoint and is sent nowhere. A settings file that
    cannot be read, or a ``key_pool`` that is not a mapping, is warned about
    by name; the names a list-shaped pool carries are held with no provider
    (fail closed: refused everywhere)."""
    names = [(row[1], p) for p, row in ENDPOINTS.items()]
    try:
        from delfin.agent.swarm.gate_ratchet import person_file, person_swarm
        own = person_swarm()
        if not own and person_file().is_file():
            try:
                json.loads(person_file().read_text(encoding="utf-8"))
            except (OSError, ValueError):
                _warn_once("settings", "the person's settings file cannot be read: "
                           "agent.swarm.key_pool is not held")
        pool = own.get("key_pool") or {}
        if isinstance(pool, dict):
            pairs = [(n, str(p).strip().lower()) for p, ns in pool.items()
                     for n in (ns if isinstance(ns, (list, tuple)) else [ns])]
        else:
            _warn_once("pool", "agent.swarm.key_pool is not a mapping of provider to names: "
                       "its names are held with no endpoint")
            pairs = [(n, "") for n in (pool if isinstance(pool, (list, tuple)) else [pool])]
        names += [(str(n).strip(), p) for n, p in pairs if str(n or "").strip()]
    except Exception:  # fail-closed: no pool read, the providers' own names still held
        _warn_once("pool-read", "agent.swarm.key_pool could not be read; only the providers' "
                   "own keys are held")
    return tuple(dict.fromkeys(names))


def held_values() -> tuple:
    """``(stored value, provider)`` for every credential of :func:`held_names`
    that is set (one value stored under two names is held by both). A value
    shorter than :data:`MIN_HELD` is not searched for, and said so (by name,
    once per process)."""
    from delfin.agent.credential_read import read_credential
    out = []
    for name, provider in held_names():
        value = read_credential(name, strip=True)
        if value and len(value) < MIN_HELD:
            _warn_once(f"short:{name}", "%s is shorter than %d characters: not held by the "
                       "send check", name, MIN_HELD)
        elif value:
            out.append((value, provider))
    return tuple(out)


def owners(api_key: str) -> tuple:
    """The providers whose stored credential *api_key* is or contains; ``()``."""
    key = str(api_key or "")
    return tuple(p for v, p in held_values() if key and v in key)


def person_routes() -> dict:
    """``{credential name: base URL}`` the person's own settings file adds: the
    review gate's ``review_base_url`` for its ``review_key_name``, and only
    when the person's allow record (``land_gate_ratchet_allow``) also names
    ``review_base_url=<that URL>``. Read raw (``gate_ratchet.person_swarm``),
    never through shipped defaults a branch could land; an unreadable file
    adds nothing."""
    try:
        from delfin.agent.swarm.gate_ratchet import allowed, person_swarm
        own = person_swarm()
    except Exception:  # fail-closed: no record adds no route
        return {}
    url = str(own.get("review_base_url") or "")
    if not url or f"review_base_url={url}" not in allowed(own.get("land_gate_ratchet_allow")):
        return {}
    return {str(own.get("review_key_name") or "KIT_TOOLBOX_API_KEY"): url}


def route_hint() -> str:
    """What the person must add for their ``review_base_url`` to count, or ""
    when there is none, it is already named in the allow record, or it lies
    below its key's own endpoint anyway. Names the exact entry; reads the
    person's file (``gate_ratchet.person_swarm``), never writes it."""
    try:
        from delfin.agent.swarm.gate_ratchet import allowed, person_swarm
        own = person_swarm()
    except Exception:  # fail-closed: nothing readable, nothing to add
        return ""
    url = str(own.get("review_base_url") or "")
    name = str(own.get("review_key_name") or "KIT_TOOLBOX_API_KEY")
    entry = f"review_base_url={url}"
    if (not url or entry in allowed(own.get("land_gate_ratchet_allow"))
            or any(_under(url, endpoint(p)) for p, row in ENDPOINTS.items() if row[1] == name)):
        return ""
    return (f'add "{entry}" to agent.swarm.land_gate_ratchet_allow in the person\'s '
            f"settings file: {name} is sent to review_base_url only when the allow record names it")


def refusal(url: str, *texts: str) -> str:
    """Why a request to *url* carrying *texts* (the key, header values, the
    body) may not be sent, or "" when it may. A stored credential found in the
    URL or in any text goes only below its own endpoint (or a route of the
    person's, :func:`person_routes`). Names hosts only, never a value."""
    parts = [str(url or ""), *(str(t or "") for t in texts)]
    routes = person_routes()
    held = held_values()
    for value in {v for v, _p in held if any(v in part for part in parts)}:
        holders = [p for v, p in held if v == value]
        bases = [endpoint(p) for p in holders] + [
            u for n, u in routes.items() if n in {key_name(p) for p in holders}]
        if not any(_under(url, b) for b in bases):
            hint = route_hint()
            try:
                host = urlsplit(str(url)).hostname or ""
            except ValueError:
                host = ""
            # The host only, and not even that when a held value is in it
            # (``hostname`` is lowercased, so compare lowercased).
            if not host or any(v.lower() in host for v, _p in held):
                host = "another host"
            return (f"the {key_name(holders[0])} credential is sent only below "
                    f"{endpoint(holders[0]) or 'no endpoint'}; not to "
                    f"{host}" + (f" ({hint})" if hint else ""))
    return ""


def _guarded_opener():
    """An opener of this module's own: a verified TLS context, no redirect
    handler (a 30x raises ``HTTPError``), no global opener, and the
    environment's proxy for ``https://`` only (a ``CONNECT`` tunnel; its
    ``no_proxy`` is honoured). (The suite's conftest swaps it for one that
    opens through ``urllib.request.urlopen``, so its fakes and offline guard
    apply.)"""
    proxy = {"https": _PROXIES()["https"]} if _PROXIES().get("https") else {}
    director = _DIRECTOR()
    for handler in (_PROXY(proxy), _HTTPS(context=_TLS()),
                    *(cls() for cls in _HANDLERS)):
        director.add_handler(handler)
    return director


def send(url: str, *, timeout_s: float, api_key: str = "", provider: str = "",
         method: str = "GET", body: Optional[dict] = None) -> Any:
    """The JSON answer of *url* (``{}`` for an empty body), with *api_key*
    spent the way *provider* spends it (``Authorization: Bearer`` when no
    provider is named).

    Raises :class:`Refused` having sent nothing when a stored credential --
    in the key, the URL or the body -- is not to go below its own endpoint;
    otherwise what the opener raises (``HTTPError`` for a status, a redirect
    included)."""
    hdrs = {"Accept": "application/json"}
    if api_key:
        name, form = header(provider or next(iter(owners(api_key)), ""))
        if not name:
            name, form = "Authorization", "Bearer {}"
        hdrs[name] = form.format(api_key)
    data = None
    if body is not None:
        data = json.dumps(body).encode("utf-8")
        hdrs["Content-Type"] = "application/json"
    why = refusal(url, api_key, *hdrs.values(), (data or b"").decode("utf-8", "replace"))
    if why:
        raise Refused(why)
    req = _REQUEST(url, data=data, headers=hdrs, method=method)
    why = refusal(req.full_url, str(req.header_items()), (data or b"").decode("utf-8", "replace"))
    if why:
        raise Refused(why)
    with _guarded_opener().open(req, timeout=timeout_s) as resp:
        raw = resp.read()
    return json.loads((raw or b"{}").decode("utf-8"))
