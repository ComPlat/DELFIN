"""A client for the Chemotion ELN's REST API, and the answer it gives.

Input: a base URL, a collection of readings the caller asked for, and a
function that resolves the credential by NAME. Output: parsed JSON, or a
:class:`ClientError` that names what the server said and nothing about the
credential.

What this module is not. It holds no token, and it cannot mint one: the
credential is fetched through ``credential_fn(name)`` at the moment a
request needs it, so a URL, a log line, a refusal and a ``repr`` of any
object here carry no secret. ``display_url`` is the only way an address
leaves this module.

The server facts, read from the API's own source on 2026-11-24 (the
``@main`` of ComPlat/chemotion_ELN; the strings are cited in
:data:`SOURCES`):

* The API is Grape under ``/api`` + version ``v1`` (``app/api/api.rb``:
  ``prefix :api`` / ``version 'v1'``), and it mounts ``SampleAPI``,
  ``ReactionAPI``, ``ResearchPlanAPI``, ``CollectionAPI``,
  ``SearchAPI``, ``AttachmentAPI`` and ``AuthenticationAPI``.
* ``POST /api/v1/authentication/token`` with ``username`` and
  ``password`` answers ``{token: <chemtoken_...>}`` (unwrapped, no root
  key), and every other call authenticates with
  ``Authorization: Bearer <token>`` (``api.rb``,
  ``detect_current_user_from_api_token``).
* List endpoints are paginated by ``grape-kaminari``: the request carries
  ``page`` and ``per_page``, the answer is a bare JSON ARRAY, and the
  TOTAL and the page count arrive in the ``X-Total`` and
  ``X-Total-Pages`` response headers (``Grape::Kaminari``; the
  ``paginate per_page: 7, max_per_page: 100`` declarations in
  ``research_plan_api.rb`` and ``sample_api.rb``).
* Searches are POSTs: ``POST /api/v1/search/<plural>`` with the query in
  the body (``search_api.rb``). Their answer is
  ``{"<plural>": [...], "total_elements": N}``.
* A refusal is JSON ``{"error": "<text>"}`` with an HTTP status
  (``error!('403 Forbidden', 403)`` throughout; some endpoints answer
  ``{"error": ..., "code": ...}``), so the TEXT of the error is the
  server's own sentence and is quoted back -- never paraphrased into
  "request failed".

What was NOT verified from source, and is therefore not modelled: the exact
shape of a create body beyond the envelope (`name`/`body`/`collection_id`
plus, for reactions, the `materials` the source shows it reads), what a
materials entry must carry for the server to accept it, and the
`attachments` mapping request's body. :data:`UNVERIFIED` names them, and
two layers refuse instead of guessing: :func:`delfin.lab.eln_write.draft_body`
for a key it does not know, and
:func:`delfin.lab.eln_write.create_draft` for a shape no CAPTURE has
established (:mod:`delfin.lab.eln_probe`).
"""

from __future__ import annotations

import json
import re
import uuid
from dataclasses import dataclass, field
from typing import Any, Callable, Optional
from urllib.parse import urlencode, urlsplit, urlunsplit

#: Where each fact above was read. Recorded rather than re-fetched: a
#: checkout of that commit is what a completeness pass re-derives them
#: from.
SOURCES = {
    "api.root": "ComPlat/chemotion_ELN app/api/api.rb @main 2026-11-24 "
                "(prefix :api, version 'v1', the mount list)",
    "authentication": "app/api/chemotion/authentication_api.rb "
                      "(POST /authentication/token -> {token: ...})",
    "auth.header": "app/api/api.rb detect_current_user_from_api_token "
                   "(Bearer; the token must start with 'chemtoken')",
    "pagination": "Grape::Kaminari; paginate per_page/max_per_page in "
                  "sample_api.rb and research_plan_api.rb (bare array + "
                  "X-Total / X-Total-Pages headers)",
    "search": "app/api/chemotion/search_api.rb (POST /api/v1/search/<plural>, "
              "body = query, answer {<plural>: [...], total_elements: N})",
    "search.params": "app/api/chemotion/search_api.rb @3657b15, `params "
                     ":search_params`: `requires :selection, type: Hash` "
                     "(line 34) and `requires :collection_id, type: String` "
                     "(line 90), beside `optional :page` / `:per_page` / "
                     ":molecule_sort` / `:is_public`. Grape's presence "
                     "validator takes a key's PRESENCE (`params.key?`), and a "
                     "body without them is answered 400 \"selection is "
                     "missing, collection_id is missing\" -- measured on a "
                     "test instance 2026-12-09, which is why every search body "
                     "is built by :func:`search_body`",
    "samples": "app/api/chemotion/sample_api.rb and "
               "app/api/entities/sample_entity.rb",
    "reactions": "app/api/chemotion/reaction_api.rb and "
                 "app/api/entities/reaction_entity.rb",
    "research_plans": "app/api/chemotion/research_plan_api.rb and "
                      "app/api/entities/research_plan_entity.rb",
    "collections": "app/api/chemotion/collection_api.rb "
                   "(GET /collections -> {own: [...], shared_with_me: [...]})",
    "errors": "error!('...', status) throughout; body {error: text}",
}

#: The shapes NOT established from source. A caller that would depend on
#: one of these is refused with this text rather than served a guess.
UNVERIFIED = {
    "reaction.create": "the full set of attributes POST /reactions requires "
                       "besides the material lists; no draft is written "
                       "without them",
    "sample.create": "the container/analyses nesting a fresh sample needs; "
                     "a draft is written with name + collection only",
    "attachment.attach": "a new analysis with an uploaded file under an "
                         "element's container (PUT /containers/container)",
    "sample.update": "PUT /samples/:id, which resets some fields the body "
                     "leaves out",
    "reaction.update": "PUT /reactions/:id, which deletes the materials the "
                       "body leaves out",
    "research_plan.create": "POST /research_plans with body blocks",
    "research_plan.update": "PUT /research_plans/:id, which replaces the body",
    "collection.create": "POST /collections with a label and a parent",
    "collection.add": "POST /collection_elements with the selected ids",
    "collection.remove": "DELETE /collection_elements/:collection_id with "
                         "the selected ids",
    "wellplate.create": "POST /wellplates with the whole grid of wells",
    "wellplate.update": "PUT /wellplates/:id, which deletes the samples the "
                        "wells leave out",
    "wellplate.resize": "PUT /wellplates/resize/:id with width and height",
    "screen.create": "POST /screens with wellplate and research plan ids",
    "screen.update": "PUT /screens/:id, which unlinks the wellplates left "
                     "out",
    "cell_line.create": "POST /cell_lines with the sample and its cell line "
                        "record",
    "cell_line.update": "PUT /cell_lines, which empties every field the "
                        "body leaves out",
    "device_description.create": "POST /device_descriptions",
    "device_description.update": "PUT /device_descriptions/:id, which "
                                 "replaces whole lists",
    "vessel.create": "POST /vessels/instances/create from a template",
    "vessel.update": "PUT /vessels/:id",
    "macromolecule_sample.create": "POST "
                                   "/sequence_based_macromolecule_samples "
                                   "for a UniProt protein",
    "macromolecule_sample.update": "PUT "
                                   "/sequence_based_macromolecule_samples/:id, "
                                   "which empties every field the body "
                                   "leaves out",
    "generic_element.create": "POST /generic_elements with the properties "
                              "of its class",
    "generic_element.update": "PUT /generic_elements/:id, which replaces "
                              "the properties",
    "reaction.variations": "PUT /reactions/:id with variations, which "
                           "replaces every row of the table",
    "literature.add": "POST /literatures with a reference for one element",
    "report.create": "POST /reports, which has the server make and keep a "
                     "report",
}

#: The default per-request timeout, seconds. The server has no rate limit
#: (eln_routes.SERVER_FACTS), so a hung request is bounded by this and by
#: the page cap in :meth:`Client._paged`.
DEFAULT_TIMEOUT_S = 30.0

#: The largest page the server will serve (``max_per_page: 100``).
MAX_PER_PAGE = 100

#: The most pages one listing reads, whatever the caller asks for. The
#: server has no rate limit; a model's ``max_pages`` is held to this.
MAX_PAGES = 40

#: The ``selection`` a search sends when the caller gave none: every element
#: of the type in the collection. The search route requires the key
#: (``search_api.rb``: ``requires :selection, type: Hash``); without it a
#: Chemotion test instance answered HTTP 400 "selection is missing" on
#: 2026-12-09, so a search for the samples of a collection never worked.
DEFAULT_SELECTION = {"elementType": "all", "name": "",
                     "search_by_method": "substring"}

#: The credential's NAME in DELFIN's credential store. The value is never
#: written here; this is the key a person stores under.
TOKEN_NAME = "CHEMOTION_API_TOKEN"

#: The name the username is stored under, for the token-minting call.
USER_NAME = "CHEMOTION_USER"

#: A SHA-256 hex digest, the shape an approval's digest has. Used to refuse
#: ``send_approved`` anything that is not one.
_DIGEST_RE = re.compile(r"^[0-9a-f]{64}$")

#: The purpose a PERSON'S own process signs a write ticket under. Its key is
#: EMPTY inside an agent session (``trust_store.mac`` returns "" there -- the
#: same property that keeps an agent's shell from approving a write), so a
#: process an agent started cannot mint one.
PERSON_PURPOSE = "eln_person_write"


def person_ticket(*, base_url: str, method: str, path: str,
                  body: Any = None) -> str:
    """The HMAC a person's own process produces for ONE exact write request.

    Input: the base URL, the verb, the path and the body as they would be
    sent. Output: a hex HMAC, or "" when this process holds no person key (an
    agent session, or an installation with no account key).

    It is not an approval and does not replace one: it says "a person's own
    process is the one sending". :meth:`Client.send_approved` still requires
    the consumed approval's digest, and the routes that cannot be undone
    (``eln_routes.Route.person_only``) require this ticket on top -- two
    separate conditions, both required.
    """
    from delfin.agent import trust_store

    return trust_store.mac(PERSON_PURPOSE, _ticket_payload(
        base_url=base_url, method=method, path=path, body=body))


def _ticket_payload(*, base_url: str, method: str, path: str,
                    body: Any = None) -> bytes:
    """The bytes a ticket covers: the address, the verb, the path, the body."""
    return json.dumps([display_url(base_url), str(method), str(path),
                       body if body is not None else None],
                      sort_keys=True, separators=(",", ":"),
                      default=str).encode("utf-8")


class ClientError(RuntimeError):
    """A call that did not produce an answer, or produced a refusal.

    ``status`` is the HTTP status when there was one, ``detail`` the
    server's own error text when it said anything, ``route`` the verb and
    path (never the URL with userinfo). The message never contains the
    credential: the transport strips it before raising, and
    ``display_url`` is the only address that reaches a message.
    """

    def __init__(self, message: str, *, status: Optional[int] = None,
                 detail: str = "", route: str = "") -> None:
        super().__init__(message)
        self.status = status
        self.detail = detail
        self.route = route


def display_url(url: str) -> str:
    """``url`` without userinfo or query, for a message a person reads.

    The same contract as ``delfin.agent.endpoint_gate.display_url``: a
    credential pasted into a URL must not reach a log, an error or a
    transcript. Reimplemented here rather than imported so this module
    keeps no dependency on the agent package (``delfin/lab`` is imported
    on machines with no agent).
    """
    try:
        parts = urlsplit(str(url or ""))
        host = parts.hostname or ""
        if parts.port:
            host = f"{host}:{parts.port}"
        return urlunsplit((parts.scheme, host, parts.path, "", ""))
    except Exception:                                   # noqa: BLE001
        return ""


@dataclass
class Page:
    """One page of a list endpoint, with what the server said about it."""

    rows: list
    total: Optional[int] = None
    total_pages: Optional[int] = None
    page: int = 1
    per_page: int = 0


@dataclass
class Answer:
    """One call's outcome: the parsed body plus the headers a caller needs.

    Only the headers :data:`KEPT_HEADERS` names are kept. Copying every
    response header into a return value is how a ``Set-Cookie`` or an
    ``Authorization`` echo ends up in a transcript.
    """

    route: str
    status: int
    body: Any = None
    headers: dict = field(default_factory=dict)

    @property
    def total(self) -> Optional[int]:
        return _as_int(self.headers.get("x-total"))

    @property
    def total_pages(self) -> Optional[int]:
        return _as_int(self.headers.get("x-total-pages"))


#: The response headers a caller may see. ``x-total``/``x-total-pages``
#: are Grape::Kaminari's; ``content-type`` decides JSON vs text; ``server``
#: is what a capture records as the instance's version, and a version string
#: is not a secret.
KEPT_HEADERS = ("x-total", "x-total-pages", "x-page", "x-per-page",
                "content-type", "server")


def _as_int(value: Any) -> Optional[int]:
    try:
        return int(str(value))
    except (TypeError, ValueError):
        return None


def _kept(headers: Any) -> dict:
    out: dict = {}
    try:
        items = headers.items()
    except AttributeError:
        return out
    for key, value in items:
        low = str(key).lower()
        if low in KEPT_HEADERS:
            out[low] = str(value)
    return out


# ---------------------------------------------------------------------------
# The transport: one seam, so a fake server can be the far end
# ---------------------------------------------------------------------------

#: Seconds one address of a server gets to accept a connection while another
#: address of it is still untried.
ADDRESS_WAIT_S = 2.0
#: (host, port) -> the address that accepted last; tried first next time.
_ACCEPTED: dict = {}


def _connect(address, timeout=None, source_address=None):
    """``socket.create_connection`` that does not wait out a dead address.

    A server with an IPv6 and an IPv4 address, seen from a network whose
    IPv6 leads nowhere, cost the whole request timeout on EVERY call: 30 s
    instead of 0.03 s (the ELN playground, 2026-12-22). Every address first
    gets ADDRESS_WAIT_S; only when none accepted do they get the full time.
    """
    import socket
    host, port = address
    found = socket.getaddrinfo(host, port, 0, socket.SOCK_STREAM)
    found.sort(key=lambda a: a[4] != _ACCEPTED.get((host, port)))
    limit = timeout if isinstance(timeout, (int, float)) else DEFAULT_TIMEOUT_S
    waits = [limit] if len(found) == 1 else [min(ADDRESS_WAIT_S, limit), limit]
    error: OSError = OSError(f"no address for {host}")
    for wait in waits:
        for family, kind, proto, _name, target in found:
            sock = None
            try:
                sock = socket.socket(family, kind, proto)
                sock.settimeout(wait)
                if source_address:
                    sock.bind(source_address)
                sock.connect(target)
                sock.settimeout(limit)
                _ACCEPTED[(host, port)] = target
                return sock
            except OSError as exc:
                error = exc
                if sock is not None:
                    sock.close()
    raise error


def _remote_handlers() -> tuple:
    """urllib's own http(s) handlers (certificate check included), their
    connections opened by :func:`_connect`."""
    import http.client
    import urllib.request

    def through(base):
        def make(*args, **kwargs):
            conn = base(*args, **kwargs)
            conn._create_connection = _connect
            return conn
        return make

    class Http(urllib.request.HTTPHandler):
        def http_open(self, req):
            return self.do_open(through(http.client.HTTPConnection), req)

    class Https(urllib.request.HTTPSHandler):
        def https_open(self, req):
            return self.do_open(through(http.client.HTTPSConnection), req)

    return Http, Https


def _stay_here() -> Any:
    """A redirect is an error. urllib would follow it to any host and send
    the ``Authorization`` header along; the ELN's API needs none."""
    import urllib.request

    class Stay(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            to = urlsplit(newurl)
            raise ClientError(
                f"{req.get_method()} {display_url(req.full_url)}: the server "
                f"redirects ({code}) to {to.scheme}://{to.hostname or ''}. "
                "It was not followed, because the token would go there too. "
                "If that is the notebook's address, a person sets it as "
                "lab.eln.base_url",
                route=f"{req.get_method()} {_path_of(req.full_url)}")

    return Stay()


def _urlopen_send(method: str, url: str, body: Optional[bytes],
                  headers: dict, timeout: float,
                  max_bytes: Optional[int] = None) -> tuple:
    """``(status, headers, body bytes)`` over urllib. The real transport.

    With ``max_bytes`` no more than that many bytes of the answer are read.

    A loopback target (the fake server in the tests, an instance in
    Docker on the same host) is sent WITHOUT the environment's HTTP
    proxy, which would otherwise intercept it; a remote ELN keeps the
    default handlers so an ``http_proxy`` is honoured. The same split
    ``delfin.lab.chemotion`` makes, for the same measured reason. Neither
    follows a redirect (:func:`_stay_here`).
    """
    import http.client
    import urllib.error
    import urllib.request

    req = urllib.request.Request(url, data=body, headers=headers or {},
                                 method=method)
    opener = urllib.request.build_opener(_stay_here(), *(
        [urllib.request.ProxyHandler({})] if is_loopback(url)
        else _remote_handlers()))
    try:
        with opener.open(req, timeout=timeout) as resp:
            return int(resp.status), _kept(resp.headers), \
                resp.read(max_bytes)
    except urllib.error.HTTPError as exc:
        # The server answered; its status and body are the answer.
        return int(exc.code), _kept(getattr(exc, "headers", None)), \
            (exc.read() or b"")
    except (OSError, ValueError, http.client.HTTPException) as exc:
        # A ValueError (a bad header or URL) quotes what it refused, which
        # can be the Authorization header: only its type is reported.
        raise ClientError(
            f"{method} {display_url(url)}: {type(exc).__name__}",
            route=f"{method} {_path_of(url)}") from None


def _token_shape_ok(value: str) -> bool:
    """A token is one printable word: no whitespace, no control character."""
    return all(ch.isprintable() and not ch.isspace() for ch in value)


def is_loopback(url: str) -> bool:
    """Is ``url`` this machine? Decides whether a proxy may be used.

    Only ``localhost`` or an IP literal in a loopback range counts; a DNS
    name that merely starts with ``127.`` is another machine.
    """
    import ipaddress

    host = (urlsplit(str(url or "")).hostname or "").lower().rstrip(".")
    if host == "localhost":
        return True
    try:
        return ipaddress.ip_address(host).is_loopback
    except ValueError:
        return False


def _path_of(url: str) -> str:
    return urlsplit(str(url or "")).path or "/"


# ---------------------------------------------------------------------------
# The client
# ---------------------------------------------------------------------------

class Client:
    """Calls the ELN's API. Sends nothing the route gate has not allowed.

    ``credential_fn(name) -> str`` is the ONLY way a secret enters. It is
    called lazily, once per client, and the result is held in
    ``self._token`` (``_secret`` in a ``repr``). ``transport`` is the
    seam the tests answer with a fake server; the default is
    :func:`_urlopen_send`.

    Every call is decided by :func:`delfin.lab.eln_routes.decide_route`
    BEFORE it is sent. The gate allows reads only, so a client built on it
    cannot write at all -- which is the point: :class:`DraftWriter` is the
    one writer, and it takes a person's approval per call.
    """

    def __init__(self, base_url: str, credential_fn: Callable[[str], str],
                 *, transport: Optional[Callable] = None,
                 timeout: float = DEFAULT_TIMEOUT_S) -> None:
        self.base_url = str(base_url or "").rstrip("/")
        self._credential_fn = credential_fn
        self._transport = transport or _urlopen_send
        self._timeout = float(timeout)
        self._token: Optional[str] = None
        #: path -> the answer of the last read, until the next write
        self._seen: dict = {}
        self._release: Any = None
        #: where the state before each approved change was saved
        self.saved: list = []

    def __repr__(self) -> str:                          # no secrets
        return (f"Client(base_url={display_url(self.base_url)!r}, "
                f"token={'set' if self._token else 'unset'})")

    # -- the credential ---------------------------------------------------

    def token(self) -> str:
        """The bearer token, read from the store on first use.

        Raised as a :class:`ClientError` naming the credential's NAME (not
        its value, and not the person) when the store has none: a caller
        that has to tell someone what to store is told the key, never the
        secret.
        """
        if self._token is None:
            value = ""
            try:
                value = str(self._credential_fn(TOKEN_NAME) or "").strip()
            except Exception:                           # noqa: BLE001
                value = ""
            if value and not _token_shape_ok(value):
                # A header value with a line end or a control character
                # makes http.client raise an error that quotes the whole
                # header; refused here by the credential's NAME.
                raise ClientError(
                    f"the stored {TOKEN_NAME} holds whitespace or control "
                    "characters; store it again as one line")
            if not value:
                raise ClientError(
                    f"no {TOKEN_NAME} in the credential store; store it with "
                    "`delfin-agent credentials set` or Settings > Diagnosis & API key "
                    "(the value never goes in a prompt)")
            self._token = value
        return self._token

    # -- one request ------------------------------------------------------

    def _send(self, method: str, path: str, *, query: dict | None = None,
              body: Any = None) -> Answer:
        """Gate, send, parse. The one READ path.

        The route gate allows reads only, so this raises for a write. That
        is the whole design: a caller holding this object cannot change
        anything on the server, and the one write DELFIN makes is made by
        :meth:`send_approved`, which requires a person's grant to exist
        first. Two methods rather than a flag, because a flag is a
        parameter a caller can set.
        """
        from . import eln_routes

        decision = eln_routes.decide_route(method, path, body if body else None)
        if not decision.allowed:
            raise ClientError(
                f"refused before sending: {decision.reason}",
                route=f"{method} {path}")
        answer = self._transfer(method, path, query=query, body=body)
        if method == "GET" and not query:
            self._seen[path] = answer.body
            if self._release is not None:
                self._release.read(path, answer.body)
        return answer

    def send_approved(self, method: str, path: str, *, digest: str,
                      release: Any = None, reads: str = "",
                      body: Any = None, form: Optional[dict] = None,
                      files: Any = ()) -> Answer:
        """Send one WRITE that a person has already approved.

        ``digest`` is the approval's digest, and it is required: a caller
        that has not consumed a grant for this exact request has no digest
        to pass, so this method cannot be reached from a fresh
        conversation, from a tool argument, or from a permission mode.
        Its callers (:func:`delfin.lab.eln_write.create_draft`,
        :func:`delfin.lab.eln_work.submit`, :mod:`delfin.lab.eln_upload`)
        pass the digest they just consumed. ``form`` and ``files`` send a
        multipart request, the one form the upload route takes.

        Neither is taken on trust. ``release`` (:mod:`eln_release`) holds the
        text behind the digest, and is asked here whether a person signed it,
        whether the grant was used just now, and whether this very request is
        part of it and not sent yet. Then the element is read and its present
        state saved; without that copy nothing is sent. ``reads`` names the
        element for a route whose path does not.

        A route the table marks ``person_only`` -- a delete -- is refused
        here whatever is passed: an approval answers "someone approved this
        request", never "a person's own process sends it". Those routes go
        through :meth:`send_as_person` with a :func:`person_ticket`, which is
        empty inside an agent session.

        The route gate is not consulted again for its read/write verdict,
        and that is deliberate rather than a hole. The gate answers "may
        this be sent WITHOUT a human decision", and its answer for every
        write is no; this is the case its docstring names as a later
        layer's work -- "a person confirms, then the transport sends" --
        with the confirmation made concrete in ``eln_write``. What this
        method DOES still require is that the table knows the route: a
        write to a path :data:`eln_routes.ELN_ROUTES` has never listed is
        refused here too, so the table stays the single list of what may be
        reached.
        """
        from . import eln_routes

        if not _DIGEST_RE.match(str(digest or "")):
            raise ClientError(
                "send_approved needs the digest of a consumed approval; an "
                "ELN write is sent only after a person approved it",
                route=f"{method} {path}")
        row = eln_routes.match_route(method, path)
        if row is None or not row.writes:
            raise ClientError(
                f"not a write the route table knows: {method} {path}",
                route=f"{method} {path}")
        if row.person_only:
            raise ClientError(
                f"{method} {path} is a route only a person's own process may "
                "send: an approval cannot authorise it (there is no undelete "
                "through the API), so it goes through "
                "`delfin-agent eln probe` in the person's own terminal",
                route=f"{method} {path}")
        from . import eln_release
        where = f"{method} {path}"
        if not isinstance(release, eln_release.Release) \
                or release.digest != digest:
            raise ClientError(f"{where}: no used approval was given for it. "
                              "Nothing was sent", route=where)
        why = release.refuse(self.base_url, method, path, body, form, files)
        if why:
            raise ClientError(f"{where}: {why}. Nothing was sent", route=where)
        saved = self._keep_before(release, method, path, body, reads) \
            if not (form or files) and not path.endswith(
                "/upload_chunk_complete") else ""
        self._seen.clear()
        self._release = release
        outcome = "no answer"
        try:
            answer = self._transfer(method, path, body=body, form=form,
                                    files=files)
            outcome = answer.status
        except ClientError as exc:
            outcome = exc.status or outcome
            raise
        finally:
            if saved:
                from . import audit
                audit.record("eln_sent", id=release.approval, route=where,
                             server=display_url(self.base_url),
                             saved=saved, status=outcome)
        release.answered(answer.body)
        return answer

    def _keep_before(self, release: Any, method: str, path: str, body: Any,
                     reads: str) -> str:
        """Read what is about to change and save it, or refuse the write."""
        from . import eln_release
        where = f"{method} {path}"
        read = eln_release.read_path(method, path, body, reads)
        before = None
        if read:
            old = self._seen.get(read)
            try:
                before = self._send("GET", read).body
            except ClientError as exc:
                raise ClientError(
                    f"{where}: the present state could not be read, so it "
                    f"could not be saved ({exc}). Nothing was sent",
                    route=where) from exc
            differ = eln_release.changed_since(old, before, body) \
                if old is not None else []
            if differ:
                raise ClientError(
                    f"{where}: {', '.join(differ)} changed in the notebook "
                    "while this was being sent. Nothing was sent; read it "
                    "again", route=where)
        try:
            out = str(eln_release.keep(
                release, server=display_url(self.base_url), method=method,
                path=path, body=body, read=read, before=before))
        except (OSError, ValueError) as exc:
            raise ClientError(
                f"{where}: the state before it could not be saved ({exc}). "
                "Nothing was sent", route=where) from exc
        if read:
            self.saved.append(out)
        return out

    def send_as_person(self, method: str, path: str, *, body: Any = None,
                       ticket: Any = None, form: Optional[dict] = None,
                       files: Any = ()) -> Answer:
        """Send one write a PERSON'S OWN PROCESS makes, with its ticket.

        This is the probe's path (:mod:`delfin.lab.eln_probe`): a person runs
        one command, and the collection it creates, the elements it makes in
        it and the deletes that take them away again are that person's own
        actions. There is no approval ledger entry for them -- an operator
        who had to approve their own probe one element at a time would not
        run it -- so what replaces the approval is a ticket minted in this
        process.

        The ticket is required and is checked against THIS request's
        address, verb, path and body: an agent session mints nothing
        (``trust_store.derived_key`` answers None there), and a ticket for
        one request does not cover another. The route must still be one the
        table lists as a write, so this method cannot reach a path the gate
        has never heard of.
        """
        from . import eln_routes

        row = eln_routes.match_route(method, path)
        if row is None or not row.writes:
            raise ClientError(
                f"not a write the route table knows: {method} {path}",
                route=f"{method} {path}")
        if ticket is None:
            ticket = person_ticket(base_url=self.base_url, method=method,
                                   path=path, body=body)
        self._demand_ticket(method, path, body=body, ticket=ticket)
        return self._transfer(method, path, body=body, form=form, files=files)

    def _demand_ticket(self, method: str, path: str, *, body: Any,
                       ticket: Any) -> None:
        """Refuse unless ``ticket`` is this person's, for this request."""
        from delfin.agent import trust_store

        given = str(ticket or "")
        verdict = trust_store.check_mac(
            PERSON_PURPOSE,
            _ticket_payload(base_url=self.base_url, method=method, path=path,
                            body=body),
            given) if given else None
        if verdict is not True:
            raise ClientError(
                f"{method} {path} is a route only a person's own process may "
                "send (it cannot be undone through the API)"
                + (" and this process holds no person key: it was started by "
                   "an agent session" if verdict is None
                   else ", and the ticket does not cover this exact "
                        "request"),
                route=f"{method} {path}")

    def _transfer(self, method: str, path: str, *, query: dict | None = None,
                  body: Any = None, form: Optional[dict] = None,
                  files: Any = ()) -> Answer:
        """Put one already-decided request on the wire and parse the answer."""
        url = self.base_url + path
        if query:
            url = f"{url}?{urlencode(query)}"
        headers = {"Accept": "application/json"}
        payload = None
        if body is not None:
            payload = json.dumps(body).encode("utf-8")
            headers["Content-Type"] = "application/json"
        if files:
            payload, headers["Content-Type"] = multipart(form or {}, files)
        # Every route the gate allows is an authenticated read: the table
        # carries no unauthenticated entry (even the token mint it refuses
        # is a write). So the bearer header goes on, or the call does not.
        headers["Authorization"] = f"Bearer {self.token()}"
        status, raw_headers, raw = self._transport(
            method, url, payload, headers, self._timeout)
        text = raw.decode("utf-8", "replace") if isinstance(raw, bytes) else \
            str(raw or "")
        parsed: Any = None
        if text.strip():
            try:
                parsed = json.loads(text)
            except ValueError:
                parsed = None
        if status >= 400:
            # The server's own sentence, quoted. `error!('403 Forbidden')`
            # and the `{error:, code:}` form both land here.
            detail = ""
            if isinstance(parsed, dict):
                detail = str(parsed.get("error") or parsed.get("message") or "")
            if not detail:
                detail = text.strip()[:300]
            raise ClientError(
                f"{method} {path}: HTTP {status}"
                + (f" - {detail}" if detail else ""),
                status=status, detail=detail, route=f"{method} {path}")
        return Answer(route=f"{method} {path}", status=status, body=parsed,
                      headers=raw_headers)

    # -- reads ------------------------------------------------------------

    def collections(self) -> dict:
        """``GET /api/v1/collections`` -> ``{"own": [...], "shared_with_me": []}``.

        The server's own envelope, passed through. Resolving a collection
        NAME to its id is :func:`resolve_collection`'s job.
        """
        out = self._send("GET", "/api/v1/collections").body
        return out if isinstance(out, dict) else {
            "own": [], "shared_with_me": []}

    def search(self, element: str, query: dict, *,
               per_page: int = MAX_PER_PAGE, page: int = 1) -> Page:
        """``POST /api/v1/search/<element>`` -- the read path the gate allows.

        ``element`` is the plural the route spells (``samples``,
        ``reactions``, ``research_plans``, ``wellplates``, ``screens``).
        The answer is ``{"<element>": [...], "total_elements": N}``;
        ``total_elements`` becomes :attr:`Page.total`.
        """
        element = _element_name(element)
        # One body builder for every search (the w277 rule both packages
        # merge): the body is built by `search_body`, which supplies
        # #1159/#1161's default selection to a caller that gave none and
        # keeps a selection the caller passed untouched (checked by
        # `test_a_selection_the_caller_gave_is_kept`). It leaves
        # `collection_id` OUT when there is none -- sending null would make
        # the body look considered -- so a search with no collection stays
        # the caller's question, answered at the tool layer with the
        # collection listing.
        body = search_body(query=query, page=page, per_page=per_page)
        answer = self._send("POST", f"/api/v1/search/{element}", body=body)
        data = answer.body if isinstance(answer.body, dict) else {}
        rows = data.get(element)
        total = _as_int(data.get("total_elements")) or answer.total
        total_pages = answer.total_pages
        if isinstance(rows, dict):
            # The current search API answers one block per element type,
            # ``{"samples": {"elements": [...], "totalElements": N,
            # "pages": P, ...}, "reactions": {...}, ...}`` (measured on a
            # test instance 2026-12-09). Taking the block itself as the rows
            # turned its six keys into six "samples" of an empty collection.
            block = rows
            rows = block.get("elements")
            if _as_int(block.get("totalElements")) is not None:
                total = _as_int(block.get("totalElements"))
            if _as_int(block.get("pages")) is not None:
                total_pages = _as_int(block.get("pages"))
        if rows is None:
            for value in data.values():
                if isinstance(value, list):
                    rows = value
                    break
        if not isinstance(rows, list):
            rows = []
        return Page(rows=list(rows), total=total,
                    total_pages=total_pages, page=page,
                    per_page=per_page)

    def search_all(self, element: str, query: dict, *, max_pages: int = 20,
                   per_page: int = MAX_PER_PAGE) -> list:
        """Follow the pages of one search, up to ``max_pages``.

        A paginated read that stops at page one is a wrong answer waiting
        to be quoted ("none of these has an analysis" when page two had
        one), so the loop is here rather than at each caller. It stops at
        the server's ``total_pages`` when it says, and at ``max_pages``
        regardless -- a broken header cannot spin forever.
        """
        rows: list = []
        page = 1
        while page <= max(1, min(int(max_pages), MAX_PAGES)):
            got = self.search(element, query, per_page=per_page, page=page)
            rows.extend(got.rows)
            if got.total_pages is not None and page >= got.total_pages:
                break
            if got.total is not None and len(rows) >= got.total:
                break
            if len(got.rows) < per_page:
                break
            page += 1
        return rows

    def element(self, element: str, element_id: Any) -> dict:
        """One element by id, in full: ``GET /api/v1/<element>/<id>``.

        Not the search: a search row is the LIST form, in which a reaction
        has no materials, no description and no container whatever it holds
        (``reaction_entity.rb``: ``displayed_in_list? ? [] : ...``). Read as
        an element it says "no reactants" of a reaction that has them.
        """
        element = _element_name(element)
        wanted = _as_int(element_id)
        if wanted is None:
            raise ClientError(f"element id must be an integer, not "
                              f"{element_id!r}", route=f"GET {element}")
        answer = self._send("GET", f"/api/v1/{element}/{wanted}")
        body = answer.body if isinstance(answer.body, dict) else {}
        row = body.get(_singular(element))
        if not isinstance(row, dict) or _as_int(row.get("id")) != wanted:
            raise ClientError(
                f"no {_singular(element)} with id {wanted} in the answer; it "
                "may not exist, or this account may not read it",
                status=404, route=answer.route)
        return row

    def research_plans(self, collection_id: Any, *,
                       max_pages: int = 20) -> list:
        """The research plans of one collection.

        ``search_api.rb`` has no route for them; this list is the one way.
        """
        rows: list = []
        for page in range(1, max(1, min(int(max_pages), MAX_PAGES)) + 1):
            answer = self._send("GET", "/api/v1/research_plans", query={
                "collection_id": collection_id, "page": page,
                "per_page": MAX_PER_PAGE})
            body = answer.body if isinstance(answer.body, dict) else {}
            got = [r for r in body.get("research_plans") or []
                   if isinstance(r, dict)]
            rows += got
            if (len(got) < MAX_PER_PAGE
                    or (answer.total is not None and len(rows) >= answer.total)):
                break
        return rows


def multipart(form: dict, files: Any) -> tuple:
    """``(body, content type)`` of a multipart form with files.

    ``files`` is ``[(field, filename, bytes)]``. A quote or a line break in
    a name would end its header early, so those characters are replaced.
    """
    def clean(text: Any) -> str:
        return re.sub(r'[\r\n"\\]', "_", str(text))

    boundary = "delfin" + uuid.uuid4().hex
    parts: list = []
    for key, value in form.items():
        parts.append((f'--{boundary}\r\nContent-Disposition: form-data; '
                      f'name="{clean(key)}"\r\n\r\n{value}\r\n').encode())
    for key, name, data in files:
        parts += [(f'--{boundary}\r\nContent-Disposition: form-data; '
                   f'name="{clean(key)}"; filename="{clean(name)}"\r\n'
                   "Content-Type: application/octet-stream\r\n\r\n").encode(),
                  bytes(data), b"\r\n"]
    parts.append(f"--{boundary}--\r\n".encode())
    return b"".join(parts), f"multipart/form-data; boundary={boundary}"


def search_body(*, collection_id: Any = None, query: Any = None,
                page: Optional[int] = None,
                per_page: Optional[int] = None) -> dict:
    """The ONE body a ``POST /api/v1/search/<plural>`` request may carry.

    ``search_api.rb``'s ``:search_params`` DECLARE two required top-level
    keys -- ``selection`` (a Hash) and ``collection_id`` (a String) -- and
    Grape's presence validator takes a key's presence, so a body carrying
    only ``{page, per_page}`` is answered 400 "selection is missing,
    collection_id is missing". That is what a probe measured against a test
    instance on 2026-12-09, and why the body is built here rather than at
    each of the four callers (the probe, ``eln_find``, ``Client.search``
    and ``Client.element``): one builder is one place to be right.

    ``collection_id`` is left OUT when it is None instead of sent as null:
    a search with no collection is a question the server has no answer to,
    and sending null would make it look like a body that was considered.
      What the caller passed in ``query`` is kept -- a key this function does
      not know is not dropped (the same rule ``eln_write.draft_body`` holds
      to) -- and ``selection`` falls back to ``DEFAULT_SELECTION`` when the
      caller had none: the server requires the KEY (``requires :selection``)
      and the test instance answered 400 without it, so the default carries
      the measured contents rather than an empty hash a broader search
      would answer with nothing.
    """
    body: dict = dict(query) if isinstance(query, dict) else {}
    if not isinstance(body.get("selection"), dict):
        body["selection"] = dict(DEFAULT_SELECTION)
    if collection_id is not None and body.get("collection_id") is None:
        body["collection_id"] = collection_id
    if page is not None:
        body.setdefault("page", int(page))
    if per_page is not None:
        body.setdefault("per_page", int(per_page))
    return body


def _element_name(element: str) -> str:
    """Normalise ``sample``/``samples``/``Sample`` to the route's plural."""
    text = str(element or "").strip().lower().replace("-", "_")
    aliases = {"sample": "samples", "reaction": "reactions",
               "researchplan": "research_plans",
               "research_plan": "research_plans",
               "wellplate": "wellplates", "screen": "screens"}
    if text in aliases:
        return aliases[text]
    if not text.endswith("s"):
        return aliases.get(text, text + "s")
    return text


def _singular(element: str) -> str:
    if element.endswith("ies"):
        return element[:-3] + "y"
    return element[:-1] if element.endswith("s") else element


def resolve_collection(client: Client, wanted: str) -> dict:
    """The collection called ``wanted``, from the server's own list.

    Matched on ``label`` (the name a person types) then ``id``. Refuses
    with the list of names it DID see rather than "not found": the
    difference between "you spelled it wrong" and "you cannot see it" is
    the difference between a fixable answer and a wrong one.
    """
    listing = client.collections()
    rows = list(listing.get("own") or []) + \
        list(listing.get("shared_with_me") or [])
    key = str(wanted or "").strip()
    for row in rows:
        if not isinstance(row, dict):
            continue
        if key and key in (str(row.get("label") or ""),
                           str(row.get("name") or ""),
                           str(row.get("id") or "")):
            return row
    names = sorted({str(r.get("label") or r.get("name") or r.get("id") or "")
                    for r in rows if isinstance(r, dict)})
    raise ClientError(
        f"no collection named {key!r}; the server lists: "
        + (", ".join(n for n in names if n) or "(none)")
        + " (a collection you cannot read is not listed either)")
