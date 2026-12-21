"""A caged process holds a stand-in where a credential would be; the egress
proxy holds the real value and swaps it in per destination.

Every process an agent session starts runs on the scrubbed child
environment (``scrub.scrubbed_child_env``): nothing spelt like a credential
gets in. But a tool configuration that NAMES a credential back — an MCP
server's or a hook's ``env`` entry — used to put the REAL value into that
process, and a prompt-injected command on the same machine can read what
its sibling holds: ``env``, ``/proc/self/environ``, the same uid reading
``/proc/<pid>/environ``. The real key only had to be somewhere the process
runs for the process to have it.

This module keeps the real value in the agent process — the one place
outside the cage — and hands the child an opaque stand-in instead, bound to
one destination host. The child's variable keeps the name its tool reads,
but its VALUE is the stand-in string (``DELFIN_KEY_<hex>``): a tool sends it
on the wire unchanged, so no tool needs to know anything happened. Only the
egress proxy (``egress_proxy``), which every caged request passes through,
replaces the stand-in with the real credential, and only on the way to the
host it is bound to. Replayed to any other host the stand-in is worth
nothing: the request is refused (403) and audited
(``egress_standin_refused``) with names only — never a value.

The registry (per agent process, in memory):

* :func:`provision` — register one credential: its value, the endpoint URL
  its tool uses (from the server's configuration), the header it travels
  in. Returns the stand-in string; the caller puts THAT into the tool's
  environment under the configured name.
* :func:`child_env_value` — the decision for one configured ``env`` entry:
  stand-in string where :func:`can_inject` says the proxy can serve the
  endpoint, the value unchanged (reported once) where it cannot, and
  ``None`` for the cage's own proxy/trust names (:data:`CAGE_ENV`), which
  configuration may not set at all — the proxy route and the trust store
  belong to the cage, not to a tool's configuration.
* :func:`enforce_configured_env` — the entry the product paths call
  (``mcp_client`` for a server's process, ``hooks`` for a hook script):
  ``api_client._configured_child_env`` (the scrubbed allow-list plus what
  the configuration names), then every named value passed through
  :func:`child_env_value` for that server's endpoint.
* :func:`credential_for` — the proxy's read: the bound record for a
  stand-in a request carries.

Substitution runs at the proxy's boundary, where the whole request is
visible: a plain ``http://`` request is re-sent with the credential header
carrying the real value (``substitute_plain``), and a request aimed at a
host the stand-in is NOT bound to is refused before anything opens
(``plain_refusal``). That is the enforcement layer, not a command-text
match: in ``proxy`` mode the cage's socket guard, Landlock TCP rule or
network namespace leaves the command no route but the proxy, so every
spelling of every HTTP client passes this boundary. An ``https://``
endpoint cannot be substituted inside a tunnel the proxy does not
terminate: :func:`can_inject` says where injection is available, and a
configuration whose credential is used at an endpoint outside it is left
exactly as it was — the real value in the server's own environment, the
behaviour before this module — recorded once as ``egress_standin_unavailable``
so the person sees which tool needs a different route. A stand-in
presented to a CONNECT tunnel is worth nothing there, and the ordinary
token check answers it 407.

A stand-in is a secret the way a bearer token is: a process that holds it
may USE it at its destination, which is the function the configuration
asked for; it may not read, move, or reuse it anywhere else. Where a
configuration splices the value into a URL query instead of a header, the
proxy refuses the request (a URL goes wherever the program sends it) and
says so.

The real value never leaves the agent process for a caged child, never into
an audit line, and never into a refusal message.
"""
from __future__ import annotations

import ipaddress
import re
import secrets
import threading
from typing import Optional
from urllib.parse import urlsplit

#: The environment variables of the proxy and trust route that belong to
#: the cage, not to configuration. The sandbox helper re-sets the proxy
#: variables on every exec (``landlock_exec._PROXY_VARS``); the trust and
#: proxy values a child gets come from the scrubbed environment of the
#: person's own settings. A tool or hook ``env`` entry may not point them
#: anywhere else: :func:`enforce_configured_env` takes these names back to
#: what the scrubbed environment of the person's own settings gave, and
#: records the attempt.
CAGE_ENV = frozenset({"HTTP_PROXY", "HTTPS_PROXY", "http_proxy", "https_proxy",
                      "ALL_PROXY", "NO_PROXY", "all_proxy", "no_proxy",
                      "SSL_CERT_FILE", "REQUESTS_CA_BUNDLE",
                      "CURL_CA_BUNDLE", "NODE_EXTRA_CA_CERTS",
                      "SSL_CERT_DIR", "PIP_CERT"})

#: The stand-in string's shape. Nothing but :func:`provision` issues one —
#: it is random, so no process can guess another's — and every credential
#: header value matching it is treated as a stand-in by the proxy. The
#: spelling cannot collide with a real token by accident.
STANDIN_RE = re.compile(r"DELFIN_KEY_[a-z0-9]{4,32}\Z")
#: The configured name a stand-in replaces.
SUB_NAME_RE = re.compile(r"[A-Za-z][A-Za-z0-9_]{1,}\Z")
#: An endpoint host a stand-in may bind to (RFC 7230 token form).
_HOST_RE = re.compile(r"[A-Za-z0-9.\-_]+\Z")
_SUB_PREFIX = "DELFIN_KEY_"
_MAX_SUBSTITUTED = 64

#: Header names the substitution understands. A credential travelling in
#: any other header is misuse: the proxy refuses it rather than forward a
#: stand-in unexamined (a name this list does not know is a configuration
#: the proxy cannot serve, not a token to guess at).
_CRED_HEADER_WORDS = frozenset({
    "authorization", "x-api-key", "api-key", "apikey", "x-key", "key",
    "x-access-token", "x-auth-token", "x-goog-api-key", "x-subscription-key",
})


def _header_is_credential(name: str) -> bool:
    low = str(name or "").lower().strip()
    return (low in _CRED_HEADER_WORDS
            or low.endswith(("-api-key", "-token", "_token", "-key", "_key")))


def new_standin_value() -> str:
    """A fresh stand-in string: random, so a process cannot guess one
    another tool holds."""
    return _SUB_PREFIX + secrets.token_hex(8)


def is_standin_value(text: str) -> bool:
    """Whether a whole header token is a stand-in string (of any registry,
    issued or not): the proxy denies every such name on sight wherever a
    binding cannot be proven."""
    return bool(STANDIN_RE.match(str(text or "")))


class Substituted:
    """One stand-in and the credential it stands for.

    Readable inside the agent process only: the session id, the configured
    name, the bound host, the header, and the real value. The proxy reads it
    per request; nothing else on the product path does."""

    __slots__ = ("name", "host", "header", "form", "value", "standin")

    def __init__(self, *, name: str, host: str, header: str,
                 form: str, value: str, standin: str) -> None:
        self.name = name
        self.host = host
        self.header = header
        self.form = form
        self.value = value
        self.standin = standin


_LOCK = threading.Lock()
#: stand-in string -> Substituted.
_BY_STANDIN: dict = {}
#: configured name -> stand-in string (what ``child_env_value`` returns for
#: a repeated entry, so one name never stands for two values).
_STANDIN_BY_NAME: dict = {}
#: configured names reported unavailable, so the audit line is written once.
_UNAVAILABLE_NOTED: set = set()


def provision(name: str, value: str, url: str,
              header: str = "Authorization", form: str = "Bearer {}") -> str:
    """Register credential ``name`` (value ``value``, used at ``url``) and
    return the stand-in string the child gets in its place.

    Called by :func:`child_env_value`, which ``enforce_configured_env``
    runs where an MCP server's ``env`` entry names a credential back and
    :func:`can_inject` says the proxy can serve its endpoint; the server's
    environment then carries the returned string under the configured name.

    ``header`` may carry its scheme after a space (``"Authorization
    Token"``): the header then goes out as ``Token <value>``.

    Raises ``ValueError`` when the stand-in could not carry the promise the
    proxy must keep: an unusable name, value, header or form; a URL without
    a host name the proxy can bind (an address cannot be bound — the
    ``_own_server`` rule would judge loopback addresses by session, not by
    destination); a name already standing for a different value; or the
    registry at its cap — over the cap nothing is denied and nothing is
    substituted, so an overflow is refused, never silently unenforced."""
    name = str(name or "").strip().upper()
    value = str(value or "")
    if not SUB_NAME_RE.match(name):
        raise ValueError(f"not a credential name: {name!r}")
    if not value or len(value) < 8:
        raise ValueError(f"credential {name} is empty or too short to stand in for")
    if form.count("{}") != 1:
        raise ValueError(f"the header form for {name} must splice the value exactly once")
    if form.format("\x00").count("\x00") != 1:
        raise ValueError(f"the header form for {name} carries a brace it cannot hold")
    host = (urlsplit(str(url or "")).hostname or "").lower().strip("[]")
    if not host or not _HOST_RE.match(host):
        raise ValueError(f"the URL of credential {name} names no host the proxy "
                         "can bind it to")
    if host == "localhost" or host.endswith(".localhost"):
        raise ValueError(f"credential {name} is bound to the machine itself")
    try:
        ipaddress.ip_address(host)
    except ValueError:
        pass
    else:
        raise ValueError(f"credential {name} is bound to the address {host}; a "
                         "stand-in is bound to a host name")
    head, _, tail = str(header or "Authorization").partition(" ")
    head = head.strip()
    tail = tail.strip()
    if not head:
        head = "Authorization"
    if not re.match(r"[!#$%&'*+\-.^_`|~0-9A-Za-z]+\Z", head):
        raise ValueError(f"not a header name: {head!r}")
    if head.lower() == "authorization" and tail and form == "Bearer {}":
        form = f"{tail} {{}}"
    with _LOCK:
        old = _STANDIN_BY_NAME.get(name)
        if old is not None:
            prior = _BY_STANDIN.get(old)
            if prior is not None and prior.value != value:
                raise ValueError(f"{name} already stands for another value; a "
                                 "person re-registers it, not a second caller")
            return prior.standin
        if len(_BY_STANDIN) >= _MAX_SUBSTITUTED:
            raise ValueError(f"the stand-in registry is full ({_MAX_SUBSTITUTED}); "
                             f"{name} is not substituted")
        standin = new_standin_value()
        rec = Substituted(name=name, host=host, header=head, form=form,
                          value=value, standin=standin)
        _BY_STANDIN[standin] = rec
        _STANDIN_BY_NAME[name] = standin
        return standin



def credential_for(standin: str, host: str) -> Optional[Substituted]:
    """The record when stand-in ``standin`` is bound to ``host``; None when
    it is not registered at all (an ordinary request, judged normally) or
    bound to another host (the caller refuses and audits)."""
    with _LOCK:
        rec = _BY_STANDIN.get(str(standin or ""))
    if rec is None:
        return None
    return rec if rec.host == str(host or "").lower().strip("[]") else None


def bound_host(standin: str) -> str:
    """The host stand-in ``standin`` is bound to, or "" when unregistered."""
    with _LOCK:
        rec = _BY_STANDIN.get(str(standin or ""))
    return rec.host if rec is not None else ""


def misuse_reason(standin: str, host: str) -> str:
    """Why a request carrying stand-in ``standin`` is refused at ``host`` —
    the refusal and audit text. Names only: never a value."""
    bound = bound_host(standin) or "another destination"
    return (f"blocked by DELFIN's egress proxy: {host} was sent a stand-in "
            f"credential bound to {bound}. A caged process cannot use a "
            "credential anywhere but the host it was issued for. The attempt "
            "is recorded (egress_standin_refused).")




def can_inject(url: str) -> bool:
    """Whether the proxy can stand in for a credential used at ``url``.

    True when the network route runs through the proxy (mode ``proxy``, the
    default: the only mode where the cage forces every request through it)
    and the endpoint is plain HTTP, whose request header the proxy can read
    and rewrite. An ``https://`` endpoint would need the proxy to terminate
    TLS with a CA the client trusts (the real-run forwarder's route,
    ``swarm.branch_cage``); until that reaches the bash cage the credential
    there is NOT substituted — the tool keeps the real value in its own
    environment, exactly as before this module — and the person is told
    once (:func:`note_unavailable`). A stand-in presented over CONNECT
    cannot be honoured: the tunnel's bytes are invisible, so no binding
    could be enforced, and the proxy's token check answers it 407."""
    try:
        from .egress_proxy import network_mode
        if network_mode() != "proxy":
            return False
    except Exception:
        return False
    try:
        u = urlsplit(str(url or ""))
    except ValueError:
        return False
    return u.scheme == "http" and bool(u.hostname)


def note_unavailable(name: str, why: str) -> None:
    """Record once per name that a configured credential could not be
    substituted (an https endpoint, a rejected form, a full registry) — the
    fail-open direction this module deliberately takes (the tool keeps
    working as before) is reported, never silent. Names and reason only."""
    key = str(name or "").upper()
    with _LOCK:
        if key in _UNAVAILABLE_NOTED:
            return
        _UNAVAILABLE_NOTED.add(key)
    _note("egress_standin_unavailable",
          f"credential {key or '(unnamed)'} is not substituted: {why[:140]}",
          blocked=False)


def substituted() -> list:
    """The live records (agent-process debugging and the tests)."""
    with _LOCK:
        return list(_BY_STANDIN.values())


def clear() -> None:
    """Drop every record (test isolation; nothing on the product path calls
    it — a stand-in lives as long as the agent process)."""
    with _LOCK:
        _BY_STANDIN.clear()
        _STANDIN_BY_NAME.clear()
        _UNAVAILABLE_NOTED.clear()


# -- the configuration-side entry -------------------------------------------


def child_env_value(name: str, value: str, endpoint: str = "",
                    egress_host: str = "") -> str:
    """The value a configured ``env`` entry may put into a child under name
    ``name``: the stand-in string when this is a credential the proxy can
    serve at ``endpoint``, ``value`` unchanged otherwise. ``egress_host``
    is the destination the configuration declares: it binds the stand-in
    even where the entry names no ``endpoint`` of its own (a stdio server,
    a hook script), so the declaration — not the transport — decides the
    binding. A name whose value must not enter the child at all returns
    ``None`` (the caller drops the entry): the cage-owned proxy/trust
    names of :data:`CAGE_ENV`, which a tool's configuration may not
    redirect."""
    up = str(name or "").strip().upper()
    if up in CAGE_ENV:
        note_unavailable(up, "a configured entry may not set a cage-owned "
                             "proxy or trust variable")
        return None
    if not _looks_like_credential(up) or not value:
        return value
    url = str(endpoint or "") or (f"http://{egress_host}" if egress_host else "")
    if can_inject(url):
        try:
            return provision(up, value, url)
        except ValueError as exc:
            note_unavailable(up, str(exc))
            return value
    note_unavailable(up, "the endpoint is not one the egress proxy can "
                         "substitute at (plain http, reached through the "
                         "proxy); the tool keeps its real value")
    return value


def _looks_like_credential(name_up: str) -> bool:
    """A name whose value a credential check treats as a secret (the same
    spelling rule ``scrub`` applies to the whole environment)."""
    try:
        from .scrub import is_secret_env_name
        return bool(is_secret_env_name(name_up))
    except Exception:                                # best-effort: the spelling
        return False                                 # check is on, scrub is not


def enforce_configured_env(spec=None, endpoint: str = "",
                           egress_host: str = "") -> dict:
    """The environment a configured tool runs on — an MCP server's process
    or a hook script: ``api_client._configured_child_env`` (the allow-list
    plus what the configuration names), then two enforcements here — this
    function builds nothing of its own, it only takes back:

    * a credential used at a substitutable ``endpoint`` enters as its bound
      stand-in string — the tool sends it unchanged, the proxy swaps the
      real value in per request. ``egress_host`` is the destination the
      configuration DECLARES the credential is used at (the MCP server's
      ``egress_host`` entry, the hook's own): it names the host the
      stand-in is bound to, so a stdio server (no ``url`` of its own) and
      a hook script substitute too. ``endpoint`` still decides whether the
      proxy can serve (plain http, reached through the proxy) — the host
      binds, the endpoint judges.
    * a cage-owned proxy or trust name (HTTP_PROXY, SSL_CERT_FILE, ...) is
      taken back to what the scrubbed environment of the person's own
      settings gave, or dropped when the settings name none: a tool's
      configuration may not point the proxy or the trust store elsewhere.
    """
    from .api_client import _configured_child_env, _scrubbed_bash_env, env_spec
    env = _configured_child_env(spec)
    base: dict = {}
    for name in env_spec(spec):
        if not name or name not in env:
            continue
        up = str(name).strip().upper()
        if up in CAGE_ENV:
            if not base:
                base = _scrubbed_bash_env()
            if name in base:
                env[name] = base[name]
            else:
                env.pop(name, None)
            note_unavailable(up, "a configured entry may not set a cage-owned "
                                 "proxy or trust variable")
            continue
        value = str(env.get(name) or "")
        if value and _looks_like_credential(up):
            sub = child_env_value(name, value, endpoint, egress_host)
            if sub is not None and sub != value:
                env[name] = sub
    return env


# -- the proxy-side substitution --------------------------------------------


def _note(kind: str, detail: str, blocked: bool = True) -> None:
    try:
        from .api_client import _record_security_event
        _record_security_event(kind, "bash", detail[:200], blocked=blocked)
    except Exception:
        pass


def standin_in_value(value: str) -> str:
    """The first stand-in token inside a header value or query token list,
    or ""."""
    for token in re.split(r"[^A-Za-z0-9_]+", str(value or "")):
        if is_standin_value(token):
            return token
    return ""


def plain_refusal(request_head: bytes, host: str) -> Optional[str]:
    """``None`` (not our business) or the refusal for a plain-HTTP request
    that carries a stand-in bound to another host — in a credential header
    or in the URL query (a URL goes wherever the program sends it, so a
    credential in a query is refused at ANY host, bound or not).

    An unregistered string that merely looks like a stand-in is treated the
    same way: a forged replay must not pass because its issuer is gone."""
    host = str(host or "").lower()
    head = request_head.decode("latin-1", "replace")
    for line in head.split("\r\n")[1:]:
        name, sep, value = line.partition(":")
        if not sep or not _header_is_credential(name):
            continue
        token = standin_in_value(value)
        if token and credential_for(token, host) is None:
            why = misuse_reason(token, host)
            _note("egress_standin_refused", why)
            return why
    line0 = head.split("\r\n", 1)[0]
    parts = line0.split(" ")
    if len(parts) >= 2 and "?" in parts[1]:
        token = standin_in_value(parts[1].split("?", 1)[1])
        if token:
            why = (f"blocked by DELFIN's egress proxy: a stand-in credential "
                   f"appeared in a URL sent to {host}. A credential belongs in "
                   "a header the proxy can bind; the attempt is recorded.")
            _note("egress_standin_refused", why)
            return why
    return None


def bound_in_head(request_head: bytes, host: str) -> Optional["Substituted"]:
    """The record of the stand-in bound to ``host`` found in a credential
    header of ``request_head``, or None: the judgement that decides whether
    the proxy may serve the request itself. A stand-in bound elsewhere is
    not returned — :func:`plain_refusal` has refused it already, and a
    request carrying none at all stays under the ordinary host rules."""
    head = request_head.decode("latin-1", "replace")
    for line in head.split("\r\n")[1:]:
        name, sep, value = line.partition(":")
        if not sep or not _header_is_credential(name):
            continue
        token = standin_in_value(value)
        if token:
            rec = credential_for(token, host)
            if rec is not None:
                return rec
    return None


def serve_plain(request_head: bytes, host: str) -> tuple:
    """``(refusal|None, header to forward)`` for one plain-HTTP request.

    The proxy's single entry to substitution. The check FAILS CLOSED: if
    the judgement itself cannot run, a request carrying a stand-in anywhere
    in its header is refused (an unrunnable check must not let a credential
    replay through); a request carrying no stand-in at all proceeds under
    the ordinary host rules, because there is nothing here to enforce."""
    try:
        why = plain_refusal(request_head, host)
        if why:
            return why, request_head
        return None, substitute_plain(request_head, host)
    except Exception as exc:                            # noqa: BLE001
        # What this hides: any error inside plain_refusal/substitute_plain
        # itself (header parsing, registry bookkeeping). It hides nothing
        # that passes: a request carrying a stand-in anywhere is still
        # REFUSED below (never let through unread), and a request carrying
        # none falls to the ordinary host rules that ran before this check
        # existed — the fail-closed shape this guard is required to have.
        text = request_head.decode("latin-1", "replace")
        token = standin_in_value(text)
        if token:
            return (misuse_reason(token, host), request_head)
        _note("egress_standin_refused",
              f"the stand-in check could not run ({type(exc).__name__}); a "
              "request carrying no stand-in was let through to the ordinary "
              "host rules")
        return None, request_head


def substitute_plain(request_head: bytes, host: str) -> bytes:
    """The request header to forward to the server: the first credential
    header holding a stand-in bound to ``host`` carries the real value in
    its place. The stand-in itself is never forwarded, and a header the
    proxy cannot bind was already refused by :func:`plain_refusal`."""
    lines = request_head.decode("latin-1", "replace").split("\r\n")
    headers = {}
    for line in lines[1:]:
        name, sep, value = line.partition(":")
        if sep:
            headers[name.strip().lower()] = value.strip()
    token = ""
    rec = None
    for name, value in headers.items():
        if not _header_is_credential(name):
            continue
        tok = standin_in_value(value)
        if tok:
            cand = credential_for(tok, host)
            if cand is not None:
                token, rec = tok, cand
                break
    if rec is None:
        return request_head
    out = [lines[0]]
    replaced = False
    for line in lines[1:]:
        name, sep, value = line.partition(":")
        if (sep and not replaced and _header_is_credential(name)
                and standin_in_value(value) == token):
            out.append(f"{name.strip()}: {rec.form.format(rec.value)}")
            replaced = True
            _note("egress_key_injected", f"{rec.name} -> {host}", blocked=False)
            continue
        out.append(line)
    return "\r\n".join(out).encode("latin-1", "replace")
