"""Where a web search goes: the engines a person can set up, in one place.

Done the way other agents do it: a chain of
search backends, and the first one that is set up and answers gives the
results. ``auto`` tries, in this order,

* **Tavily** -- a search API built for agents; a free key (1,000 searches a
  month, no card) at app.tavily.com. Rich passages per hit.
* **Brave** -- its own web index; a key with a monthly credit.
* **SearXNG** -- a metasearch engine one runs oneself; its address.
* **DDGS** -- the keyless metasearch DELFIN already has
  (``search_sources.metasearch``, the optional extra
  ``pip install "delfin-complat[web]"``): Bing, Brave, DuckDuckGo, Mojeek
  and Wikipedia, named one by one. Off until the person switches it on
  (``agent.web_metasearch``): an installed package is not consent.
* **Google** -- the Custom Search JSON API, for an engine set up before
  Google closed it; it ends on 2027-01-01 and is not offered after that.

Behind them ``web_tools.web_search`` keeps its own DuckDuckGo reader, the
program manuals and the scholarly indexes. Every backend is handed the
PUBLIC query (``search_sources.public_query``), never the question as
typed: what is private is removed before any of them is asked.

The options of one search (domains, depth) travel in :data:`OPTIONS`, a
context variable, so an engine keeps the ``(query, max_results,
timeout_s)`` call every engine of ``web_tools._KEYED_ENGINES`` has.
"""

from __future__ import annotations

import contextvars
import functools
import datetime as _dt
import json
import re
import urllib.parse
import urllib.request

#: The order ``auto`` tries the backends in.
ORDER = ("tavily", "google", "brave", "searxng", "ddgs")

LABELS = {
    "auto": "Automatic (first one set up)",
    "tavily": "Tavily (free key)",
    "brave": "Brave Search (key)",
    "searxng": "SearXNG (own instance)",
    "ddgs": "DDGS (no key, optional package)",
    "google": "Google Custom Search (ends 2027-01-01)",
    "builtin": "DELFIN's own reader only",
}

#: The credential each keyed engine reads, as the credential store names it.
KEY_NAMES = {"tavily": "TAVILY_API_KEY", "brave": "BRAVE_SEARCH_API_KEY",
             "google": "GOOGLE_CSE_API_KEY"}

#: The day Google switches its whole-web JSON API off.
GOOGLE_ENDS = _dt.date(2027, 1, 1)

#: One search's options: allowed / blocked domains and whether to go deep.
OPTIONS: contextvars.ContextVar = contextvars.ContextVar(
    "delfin_search_options", default=None)

#: How long a hit's passage may be: a backend that returns a paragraph
#: (Tavily, Brave's extra snippets) gives the model something to read.
SNIPPET_CHARS = 600


# ---------------------------------------------------------------------------
# settings
# ---------------------------------------------------------------------------

def _agent_settings() -> dict:
    try:
        from delfin import user_settings
        return (user_settings.load_settings() or {}).get("agent") or {}
    except Exception:
        return {}


def settings() -> dict:
    """The person's choice, from ``agent`` in the user settings:
    ``web_search_backend``, ``searxng_url``, ``web_metasearch`` (DDGS) and
    ``web_search_deep`` (deeper search, with Europe PMC and arXiv)."""
    agent = _agent_settings()
    backend = str(agent.get("web_search_backend") or "auto")
    return {"backend": backend if backend in LABELS else "auto",
            "searxng_url": str(agent.get("searxng_url") or "").strip(),
            "ddgs": bool(agent.get("web_metasearch", False)),
            "deep": bool(agent.get("web_search_deep", False))}


def save(*, backend: str | None = None, searxng_url: str | None = None,
         ddgs: bool | None = None, deep: bool | None = None) -> dict:
    """Store the choice; an unknown backend, or a SearXNG address that is not
    http(s) or that the outbound check refuses, is refused."""
    from delfin import user_settings
    current = user_settings.load_settings() or {}
    agent = dict(current.get("agent") or {})
    if backend is not None:
        if backend not in LABELS:
            raise ValueError(f"unknown search backend {backend!r}")
        agent["web_search_backend"] = backend
    if searxng_url is not None:
        url = searxng_url.strip().rstrip("/")
        if url and urllib.parse.urlparse(url).scheme not in ("http", "https"):
            raise ValueError("the SearXNG address must start with http:// or https://")
        if url:
            # Every search goes through the outbound address check, which
            # refuses this host's own and private network addresses; an
            # address it refuses would be stored and then never asked. A name
            # that does not resolve now (offline) is stored.
            from . import web_tools as _wt
            refused = _wt._check_url(url + "/search")
            if refused and not refused.startswith("DNS lookup failed"):
                raise ValueError(f"web_search cannot reach this address: {refused}")
        agent["searxng_url"] = url
    if ddgs is not None:
        agent["web_metasearch"] = bool(ddgs)
    if deep is not None:
        agent["web_search_deep"] = bool(deep)
    current["agent"] = agent
    user_settings.save_settings(current)
    return settings()


def _credential(engine: str) -> str:
    """The engine's key (or, by its own name, a value such as
    ``GOOGLE_CSE_CX``) from the credential store -- the one place this
    module reads one, through ``web_tools._credential``."""
    from . import web_tools as _wt
    return _wt._credential(KEY_NAMES.get(engine, engine))


#: The same, for the Settings section.
key = _credential


def ddgs_installed() -> bool:
    try:
        import importlib.util
        return importlib.util.find_spec("ddgs") is not None
    except Exception:
        return False


def is_set_up(name: str, today: _dt.date | None = None) -> bool:
    if name == "tavily":
        return bool(_credential("tavily"))
    if name == "brave":
        return bool(_credential("brave"))
    if name == "searxng":
        return bool(settings()["searxng_url"])
    if name == "ddgs":
        from . import search_sources as _sources
        return _sources.metasearch_enabled() and ddgs_installed()
    if name == "google":
        return ((today or _dt.date.today()) < GOOGLE_ENDS
                and bool(_credential("google"))
                and bool(_credential("GOOGLE_CSE_CX")))
    return False


def configured(choice: str | None = None) -> list[str]:
    """The backends a search will try, in order. ``auto``: every one set
    up; a named one: that one, if it is set up; ``builtin``: none."""
    choice = choice or settings()["backend"]
    if choice == "builtin":
        return []
    ready = [name for name in ORDER if is_set_up(name)]
    if choice == "auto":
        return ready
    return [choice] if choice in ready else []


# ---------------------------------------------------------------------------
# options of one search
# ---------------------------------------------------------------------------

#: Domains one search may name, allowed and blocked together.
MAX_DOMAINS = 20

#: An address inside a hit's URL, read the way a browser reads a redirect
#: target: ``http(s):`` followed by any number of ``/`` or ``\\`` (also
#: ``https:/host`` and ``https:host``), or scheme-relative ``//host`` after
#: ``=``, ``/``, ``?``, ``#`` or ``&`` (a redirector's ``?to=//evil.org``).
#: The URL's own ``https://`` is matched as well.
_URL_HOST = re.compile(r"(?i)(?:https?:[/\\]*|(?<=[=/?#&])[/\\]{2})([^/\\?#&\s]+)")

#: What a browser drops from a URL before reading it: ASCII whitespace and
#: control characters (``?to=%09//evil.org`` is ``?to=//evil.org``).
_DROPPED_IN_URLS = re.compile(r"[\x00-\x20\x7f]")

#: A domain as a list may name it: two or more labels of letters, digits,
#: ``-`` and ``_`` (after IDNA), nothing a filter would compare literally.
_DOMAIN = re.compile(r"[a-z0-9_-]+(?:\.[a-z0-9_-]+)+")


def _host(text) -> str:
    """The host a URL or a bare domain names, in the one form two hosts are
    compared in: lower case, IDNA, no trailing dot. Empty when it cannot be
    read, or when the text holds a backslash or a control character (a
    browser and ``urllib`` read different hosts from such a URL)."""
    text = str(text or "").strip()
    if "\\" in text or any(ord(c) < 33 or ord(c) == 127 for c in text):
        return ""
    try:
        host = urllib.parse.urlparse(text if "//" in text else "//" + text).hostname or ""
        return host.rstrip(".").lower().encode("idna").decode("ascii")
    except ValueError:  # an unreadable address, or a label IDNA refuses
        return ""


def _domain(raw) -> str:
    """The domain one entry of a domain list names, or ``""``. ``*.x.org``
    is ``x.org``: a domain's subdomains are on it anyway."""
    host = _host(raw)
    host = host[2:] if host.startswith("*.") else host
    host = host[4:] if host.startswith("www.") else host
    return host if _DOMAIN.fullmatch(host) else ""


def _entries(values) -> list[str]:
    if values is None:
        return []
    if isinstance(values, str):
        values = values.replace(",", " ").split()
    elif not isinstance(values, (list, tuple)):
        values = [values]
    return [str(v).strip() for v in values if str(v or "").strip()]


def clean_domains(values) -> tuple[str, ...]:
    """``example.org`` from ``https://www.Example.org./x``, without repeats."""
    return tuple(dict.fromkeys(d for d in map(_domain, _entries(values)) if d))


def unreadable_domains(values) -> list[str]:
    """The entries of a domain list that name no domain."""
    return [raw for raw in _entries(values) if not _domain(raw)]


def options() -> dict:
    found = OPTIONS.get() or {}
    return {"include": tuple(found.get("include") or ()),
            "exclude": tuple(found.get("exclude") or ()),
            "deep": bool(found.get("deep"))}


def named_hosts(url) -> list[str]:
    """Every host a hit's URL names: its own, and that of each address it
    carries in its path, query or fragment -- a redirector's or an archive's
    target, percent-encoded or not. ``""`` stands for one that cannot be read."""
    text = str(url or "")
    for _ in range(3):
        text = urllib.parse.unquote(text)
    text = _DROPPED_IN_URLS.sub("", text)
    return [_host(url)] + [_host("//" + netloc) for netloc in _URL_HOST.findall(text)]


def _on(host: str, domains) -> bool:
    return any(host == d or host.endswith("." + d) for d in domains)


def passes(url, include=(), exclude=()) -> bool:
    """Whether *url* may stay in a filtered result: every host it names can
    be read, is on an allowed domain (when any is named) and on no blocked
    one. A subdomain is on its domain."""
    hosts = named_hosts(url)
    return (all(hosts)
            and (not include or all(_on(h, include) for h in hosts))
            and not any(_on(h, exclude) for h in hosts))


def within(hits: list[dict], include=(), exclude=()) -> list[dict]:
    """The hits that pass the domain lists; all of them when none is named."""
    if not (include or exclude):
        return hits
    return [h for h in hits if passes(h.get("url", ""), include, exclude)]


def with_sites(query: str, include=(), exclude=()) -> str:
    """The query with ``site:`` operators, for an engine that reads them."""
    parts = [query]
    if include:
        sites = [f"site:{d}" for d in include]
        parts.append(sites[0] if len(sites) == 1 else "(" + " OR ".join(sites) + ")")
    parts.extend(f"-site:{d}" for d in exclude)
    return " ".join(parts)


def _hit(title, url, snippet, index, date=None) -> dict | None:
    url = str(url or "")
    title = " ".join(str(title or "").split())
    if not title or not url.startswith(("http://", "https://")):
        return None
    hit = {"title": title, "url": url,
           "snippet": " ".join(str(snippet or "").split())[:SNIPPET_CHARS],
           "index": index}
    if date:
        hit["date"] = str(date).strip()[:10]
    return hit


def _finish(hits, max_results: int) -> list[dict]:
    opts = options()
    found = [h for h in hits if h]
    return within(found, opts["include"], opts["exclude"])[:max_results]


# ---------------------------------------------------------------------------
# the backends: each (query, max_results, timeout_s) -> hits
# ---------------------------------------------------------------------------

def _post_json(url: str, payload: dict, timeout_s: float, headers: dict) -> dict:
    """A JSON POST through ``web_tools``' guarded opener (each redirect is
    checked against the deny-list, as a GET is)."""
    from . import web_tools as _wt
    err = _wt._check_url(url)
    if err:
        raise OSError(err)
    req = urllib.request.Request(
        url, data=json.dumps(payload).encode("utf-8"), method="POST",
        headers={"User-Agent": _wt._user_agent_for(url),
                 "Content-Type": "application/json", "Accept": "application/json",
                 **headers})
    with _wt._guarded_opener().open(req, timeout=timeout_s) as resp:
        body = resp.read(_wt._MAX_BYTES + 1)
    return json.loads(body.decode("utf-8", errors="replace"))


def _get_json(url: str, timeout_s: float, headers: dict | None = None) -> dict:
    """A keyed engine's JSON GET, through the public-API owner
    (``source_apis.fetch_json`` — the same guarded stack, deny-list, size
    cap and per-host spacing as every other fixed-host API call; this used
    to re-implement check + fetch + parse here). The engine keeps its own
    ``timeout_s``; a refused host still raises before any socket."""
    from . import source_apis
    return source_apis.fetch_json(url, timeout_s=timeout_s, headers=headers)


def tavily_search(query: str, max_results: int, timeout_s: float) -> list[dict]:
    token = _credential("tavily")
    if not token:
        return []
    opts = options()
    payload = {"query": query, "max_results": max(1, min(int(max_results), 20)),
               "search_depth": "advanced" if opts["deep"] else "basic",
               "topic": "general"}
    if opts["include"]:
        payload["include_domains"] = list(opts["include"])
    if opts["exclude"]:
        payload["exclude_domains"] = list(opts["exclude"])
    data = _post_json("https://api.tavily.com/search", payload, timeout_s,
                      {"Authorization": f"Bearer {token}"})
    return _finish([_hit(r.get("title"), r.get("url"), r.get("content"), "tavily",
                         r.get("published_date"))
                    for r in (data.get("results") or []) if isinstance(r, dict)],
                   max_results)


def brave_search(query: str, max_results: int, timeout_s: float) -> list[dict]:
    token = _credential("brave")
    if not token:
        return []
    opts = options()
    params = {"q": with_sites(query, opts["include"], opts["exclude"]),
              "count": max(1, min(int(max_results), 20))}
    if opts["deep"]:
        params["extra_snippets"] = "true"
    data = _get_json("https://api.search.brave.com/res/v1/web/search?"
                     + urllib.parse.urlencode(params), timeout_s,
                     {"Accept": "application/json", "X-Subscription-Token": token})
    hits = []
    for r in ((data.get("web") or {}).get("results") or []):
        if isinstance(r, dict):
            text = " ".join([str(r.get("description") or "")]
                            + [str(x) for x in (r.get("extra_snippets") or [])])
            hits.append(_hit(r.get("title"), r.get("url"), text, "brave",
                             r.get("page_age")))
    return _finish(hits, max_results)


def searxng_search(query: str, max_results: int, timeout_s: float) -> list[dict]:
    base = settings()["searxng_url"]
    if not base:
        return []
    opts = options()
    url = base.rstrip("/") + "/search?" + urllib.parse.urlencode(
        {"q": with_sites(query, opts["include"], opts["exclude"]), "format": "json"})
    data = _get_json(url, timeout_s, {"Accept": "application/json"})
    return _finish([_hit(r.get("title"), r.get("url"), r.get("content"), "searxng",
                         r.get("publishedDate"))
                    for r in (data.get("results") or []) if isinstance(r, dict)],
                   max_results)


def ddgs_search(query: str, max_results: int, timeout_s: float) -> list[dict]:
    """DELFIN's own metasearch (``search_sources.metasearch``): its engines,
    its consent rule, its library pin."""
    from . import search_sources as _sources
    opts = options()
    rows = _sources.metasearch(with_sites(query, opts["include"], opts["exclude"]),
                               timeout_s, max(1, min(int(max_results), 20)))
    return _finish([_hit(r.get("title"), r.get("url"), r.get("snippet"), "ddgs")
                    for r in rows], max_results)


def google_cse_search(query: str, max_results: int, timeout_s: float) -> list[dict]:
    token, cx = _credential("google"), _credential("GOOGLE_CSE_CX")
    if not token or not cx or _dt.date.today() >= GOOGLE_ENDS:
        return []
    opts = options()
    # The key rides in a header: a URL that carries a held credential is
    # refused by the outbound check, and a header is not logged as a URL is.
    data = _get_json("https://www.googleapis.com/customsearch/v1?" + urllib.parse.urlencode(
        {"cx": cx, "q": with_sites(query, opts["include"], opts["exclude"]),
         "num": max(1, min(int(max_results), 10))}), timeout_s,
        {"Accept": "application/json", "X-Goog-Api-Key": token})
    return _finish([_hit(r.get("title"), r.get("link"), r.get("snippet"), "google")
                    for r in (data.get("items") or []) if isinstance(r, dict)],
                   max_results)


# ---------------------------------------------------------------------------
# the scholarly indexes, for a deep search
# ---------------------------------------------------------------------------

#: Asked beside the web engine when a search goes deep: full text of open
#: papers (Europe PMC) and preprints (arXiv), through DELFIN's own readers.
SCHOLARLY = ("europe_pmc", "arxiv")


def scholarly_hits(query: str, max_results: int, timeout_s: float) -> list[dict]:
    """Papers for *query* from :data:`SCHOLARLY`, as search hits."""
    from . import scholarly_sources as _sch
    hits: list[dict] = []
    for key in SCHOLARLY:
        source = _sch.SOURCES.get(key)
        if source is None:
            continue
        try:
            records = source.search(query, max_results=max_results, timeout_s=timeout_s)
        except Exception:
            continue
        for rec in records or ():
            said = [str(x) for x in (rec.get("year"), rec.get("venue")) if x]
            authors = rec.get("authors") or []
            if authors:
                said.append(", ".join(authors[:3]) + (" et al." if len(authors) > 3 else ""))
            hits.append(_hit(rec.get("title"), rec.get("url") or rec.get("pdf_url"),
                             rec.get("abstract") or " · ".join(said), key,
                             rec.get("year")))
    return _finish(hits, max_results)


#: Every backend, by name: ``web_tools._KEYED_ENGINES`` is this table.
ENGINES = {"tavily": tavily_search, "google": google_cse_search,
           "brave": brave_search, "searxng": searxng_search, "ddgs": ddgs_search}


def options_key() -> tuple:
    """What separates one search's cache entry from another's options."""
    opts = options()
    return (opts["include"], opts["exclude"], opts["deep"])


def _merge_papers(hits: list[dict], papers: list[dict], max_results: int) -> list[dict]:
    """The web hits first, then up to half the list in papers not already there."""
    seen = {h.get("url") for h in hits}
    papers = [p for p in papers if p.get("url") not in seen]
    room = min(len(papers), max(1, max_results // 2))
    return hits[:max_results - room] + papers[:room]


def _public_words(query: str) -> str:
    """What the scholarly indexes may be asked: ``search_sources.public_query``
    of the question, the same decision every other source gets; ``""`` when
    nothing public is left or the redaction could not run."""
    from . import search_sources as _sources
    try:
        return _sources.public_query(query).strip()
    except _sources.RedactionFailed:
        return ""


def with_options(search):
    """``web_search`` with the options an agent passes the way other agents'
    search tools take them -- ``allowed_domains`` / ``blocked_domains`` (only /
    never these sites; a blocked domain stays blocked when it is also allowed,
    and a list with an unreadable entry is refused) -- and the person's
    "Deeper search" setting (``settings()["deep"]``: the engine's deeper
    search, and the open scholarly indexes beside it)."""
    @functools.wraps(search)
    def run(query, *, allowed_domains=None, blocked_domains=None, **kwargs):
        include, exclude = clean_domains(allowed_domains), clean_domains(blocked_domains)
        unreadable = unreadable_domains(allowed_domains) + unreadable_domains(blocked_domains)
        if unreadable or len(include) + len(exclude) > MAX_DOMAINS:
            # A list that is only partly understood would search more of the
            # web than was asked for; nothing is sent instead.
            return {"query": query, "results": [], "result_count": 0,
                    "error": ("the domain lists were not understood, so nothing was "
                              "searched: " + (f"not a domain: {unreadable[:5]}" if unreadable
                              else f"more than {MAX_DOMAINS} domains")
                              + ". Name bare domains such as example.org.")}
        deep = bool(settings().get("deep"))
        if not (include or exclude or deep):
            return search(query, **kwargs)
        token = OPTIONS.set({"include": include, "exclude": exclude, "deep": deep})
        try:
            out = search(query, **kwargs)
            if not isinstance(out, dict) or "results" not in out:
                return out
            max_results = int(kwargs.get("max_results") or 8)
            hits = within(list(out.get("results") or []), include, exclude)
            if deep:
                from . import web_tools as _wt
                left = _wt._request_timeout(kwargs.get("timeout_s", _wt._DEFAULT_TIMEOUT_S))
                public = "" if out.get("error") else _public_words(query)
                papers = scholarly_hits(public, max_results, left) if public and left else []
                hits = _merge_papers(hits, papers, max_results)
                out["deep"] = True
            out["results"], out["result_count"] = hits, len(hits)
            if include or exclude:
                out["domains"] = {"allowed": list(include), "blocked": list(exclude)}
            if not hits and include:
                out["note"] = (out.get("note", "") + " Nothing was found on the "
                               "allowed domains. Without a search engine set up in "
                               "Settings > Web search, the built-in reader cannot "
                               "search one site.").strip()
            return out
        finally:
            OPTIONS.reset(token)
    return run
