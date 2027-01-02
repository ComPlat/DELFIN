"""Where a provider credential may be sent, and the one send that pairs them.

Every operator-side request that carries a provider key is made in the
harness: the review roster (``swarm.land.kit_reviewer_models``), the start
gate's listings (``swarm.roster``), the capability probe
(``model_capabilities._http_get_json``) and ``delfin doctor --live``. The
harness runs main, so the URL such a request goes to is whatever main
carries. Measured 2027-01-02 (review of the endpoint ratchet): the URL was
assembled in a dozen places outside the land gate -- a default argument, an
inline dict, a table record, a doctor constant -- and any one of them,
changed by a landed branch, handed the key to another host.

This module holds the answer in one place and checks it where the key is
spent, not where the URL is assembled:

* :data:`ENDPOINTS` -- per provider, the base URL, the credential's name and
  the header that spends it. ``realrun``, ``provider_table`` and
  ``model_capabilities`` read their copies from here.
* :func:`send` -- the one send with a key. It finds the provider whose
  stored credential the key IS (:func:`owners`) and refuses, before anything
  is sent, when the URL is not below that provider's endpoint
  (:func:`refusal`). So a URL moved anywhere upstream, a record whose key
  name was swapped or a reader that picks the wrong provider cannot take a
  held key anywhere but home: the send raises :class:`Refused`.

A key that is no stored provider credential -- a person's own server with a
key of its own -- is sent where the caller says: the person configured both.
The transport is the one ``model_capabilities`` and the doctor used before
(``urllib``, the reply read and parsed here), so their answers are unchanged.
The file is a land-gate self path, and its values and rules are ratchet rows.
"""
from __future__ import annotations

import json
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
    """Whether *url* is *base* or below it: same scheme, host and port, and
    a path that continues *base*'s at a ``/``."""
    try:
        u, b = urlsplit(str(url or "")), urlsplit(str(base or ""))
        same = (u.scheme.lower(), (u.hostname or "").lower(), u.port) == \
            (b.scheme.lower(), (b.hostname or "").lower(), b.port)
    except ValueError:
        return False
    path, root = u.path or "/", b.path.rstrip("/")
    return bool(b.hostname) and same and (path == root or path.startswith(root + "/"))


def owners(api_key: str) -> tuple:
    """The providers whose stored credential *api_key* is; ``()`` for none."""
    if not api_key:
        return ()
    from delfin.agent.credential_read import read_credential
    key = str(api_key).strip()
    return tuple(p for p, (_url, name, _hdr) in ENDPOINTS.items()
                 if read_credential(name, strip=True) == key)


def person_routes() -> dict:
    """``{credential name: base URL}`` the person's own settings file adds: the
    review gate's ``review_base_url`` for its ``review_key_name``. Read raw
    (``gate_ratchet.person_swarm``), never through shipped defaults a branch
    could land; an unreadable file adds nothing."""
    try:
        from delfin.agent.swarm.gate_ratchet import person_swarm
        own = person_swarm()
    except Exception:  # fail-closed: no record adds no route
        return {}
    url = str(own.get("review_base_url") or "")
    return {str(own.get("review_key_name") or "KIT_TOOLBOX_API_KEY"): url} if url else {}


def refusal(url: str, api_key: str) -> str:
    """Why *api_key* may not go to *url*, or "" when it may. Names hosts only."""
    held = owners(api_key)
    names = {key_name(p) for p in held}
    bases = [endpoint(p) for p in held] + [u for n, u in person_routes().items() if n in names]
    if held and not any(_under(url, b) for b in bases):
        return (f"the {key_name(held[0])} credential is sent only below "
                f"{endpoint(held[0])}; not to {urlsplit(str(url)).hostname or url!r}")
    return ""


def send(url: str, *, timeout_s: float, api_key: str = "", provider: str = "",
         method: str = "GET", body: Optional[dict] = None,
         headers: Optional[dict] = None) -> Any:
    """The JSON answer of *url* (``{}`` for an empty body), with *api_key*
    spent the way *provider* spends it (``Authorization: Bearer`` when no
    provider is named).

    Raises :class:`Refused` having sent nothing when the key is a held
    credential and *url* is not below that credential's endpoint; otherwise
    what ``urllib.request.urlopen`` raises (``HTTPError`` for a status)."""
    hdrs = {"Accept": "application/json", **dict(headers or {})}
    if api_key:
        why = refusal(url, api_key)
        if why:
            raise Refused(why)
        name, form = header(provider or next(iter(owners(api_key)), ""))
        if not name:
            name, form = "Authorization", "Bearer {}"
        hdrs[name] = form.format(api_key)
    data = None
    if body is not None:
        data = json.dumps(body).encode("utf-8")
        hdrs.setdefault("Content-Type", "application/json")
    req = urllib.request.Request(url, data=data, headers=hdrs, method=method)
    with urllib.request.urlopen(req, timeout=timeout_s) as resp:  # noqa: S310
        raw = resp.read()
    return json.loads((raw or b"{}").decode("utf-8"))
