"""Preflight check of a third-party MCP package before it is spawned.

DELFIN can launch MCP servers shipped as packages on a public registry
(``npx``/``bunx``/``uvx <pkg>``, ``pipx run``/``npm exec``/``pnpm
dlx``/``yarn dlx <pkg>``, also behind ``env`` or ``sh -c``). Until this module
nothing asked, before the spawn, whether that exact release is known to
be malicious or vulnerable. This module asks, over the public OSV API
(https://api.osv.dev, ``POST /v1/query`` by ecosystem, package name and
version), and refuses the launch from the ONE place every stdio server
passes through — ``MCPServer.start()``.

Only package coordinates leave DELFIN: the ecosystem, the package name
and the version string the launch itself names. No user data, no
workspace path, no environment, no config values. The query body is
built here from those three fields alone, and the same three fields are
what the audit record names.

The verdict (``decide``):

* an advisory whose id starts ``MAL-`` (OSV's malicious-package series)
  refuses, naming the advisory id in the refusal; so does any other
  advisory the version query returned — a query by version answers
  "which advisories affect THIS release", and a launch of an affected
  release is refused before the process exists;
* a release younger than ``mcp_preflight_min_age_hours`` (default 24)
  refuses: a release with hours of exposure cannot have been reported
  yet, and "latest" (a launch naming no version, or a range) can never
  be shown older than the floor, so it refuses too;
* a clean answer spawns;
* a network or API failure **fails closed**: a launch with no digest
  pin is refused — an unreachable reputation service is not a way
  past the check. "Pinned" here means DELFIN's own tool-digest pin
  store (``mcp_client``: ``server_key`` → digests the person has
  accepted) holds established bytes for this exact launch line; such
  a server starts with a warning that names the outage instead, and
  the warning is recorded as an ``mcp_preflight_outage`` audit record
  and security event (``security_events.recent``, session reports) so
  it is a fact the person can read, not a log line.

A refusal is written to the audit log (``audit_log.append``, decision
``denied``) and recorded as a ``mcp_preflight`` security event, and the
message lands in the server's ``last_error`` — the one field the /mcp
listing, the doctor and the dashboard already report for a server that
did not start.

Allow-listing. A package may start despite a refusal ONLY through an
entry a person wrote in their own settings file
(``agent.mcp_preflight_allow``: a list of ``"<ecosystem>:<name>"`` or
``"<ecosystem>:<name>@<version>"`` strings). A server definition, a
workspace config and this module carry no route into it; every entry
that lets a launch through is audited under decision
``allowed_by_person``.

Settings (``agent`` section of the person's settings file,
``.delfin_settings.json``):

=========================== ==============================================
``mcp_preflight``            ``"warn"`` (default): a launch the check
                             would refuse starts, and the verdict is
                             recorded as a warning -- EXCEPT a known-
                             malicious or advisory-hit release, which is
                             refused in every mode but ``"off"``;
                             ``"enforce"`` refuses every failing verdict;
                             ``"off"`` disables the check;
                             ``DELFIN_MCP_PREFLIGHT`` overrides per process
``mcp_preflight_osv_url``    OSV query endpoint (tests point it locally)
``mcp_preflight_npm_url``    npm registry base for release dates
``mcp_preflight_pypi_url``   PyPI base for release dates
``mcp_preflight_min_age_hours``  release-age floor (default 24)
``mcp_preflight_cache_hours``    verdict cache lifetime (default 6)
``mcp_preflight_timeout_s``  per-request deadline (default 5)
``mcp_preflight_allow``      the person-written allow-list above
=========================== ==============================================

Verdicts are cached in the DELFIN state directory keyed by the exact
(ecosystem, name, version) triple, stamped and bounded by the TTL; a
cached refusal that expires is RE-QUERIED, never trusted past its
lifetime, and a cached outage is retried after sixty seconds so a brief
network blip cannot age into either a refusal that outlives it or, via
the cached kind, into trust. A cache file from another schema version is
discarded.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import time
import urllib.parse
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from . import http_json

#: OSV's public query endpoint (POST, JSON body: package + version).
OSV_QUERY_URL = "https://api.osv.dev/v1/query"
#: Registry bases for the release-date lookups (npm: ``/time`` map,
#: PyPI: the per-version JSON document).
NPM_REGISTRY_URL = "https://registry.npmjs.org"
PYPI_URL = "https://pypi.org"

DEFAULT_MIN_AGE_H = 24.0
DEFAULT_CACHE_H = 6.0
DEFAULT_TIMEOUT_S = 5.0

#: How soon a cached OUTAGE is retried, in seconds. An outage is a fact
#: about the network, not a verdict about the package; it may not sit in
#: the cache for the full TTL pretending to be one.
OUTAGE_RETRY_S = 60.0

#: Cache-file schema. Bump on any shape change; a file stamped with
#: another version is discarded, not interpreted.
CACHE_SCHEMA = 1

from .mcp_launch_line import PackageRef, package_ref  # noqa: E402  (the one launch-line reader)


def _now() -> float:
    return time.time()


# ---------------------------------------------------------------------------
# settings access


def _agent_settings() -> dict:
    """The person's ``agent`` settings section; {} when unreadable.

    A settings file that cannot be read yields {} — which reads as the
    built-in defaults: check ON, floor 24 h. Falling back to an empty
    section is fail-CLOSED here because every default is the strict
    value; only an explicit ``mcp_preflight: "off"`` by the person turns
    it off.
    """
    try:
        from delfin.user_settings import load_settings
        settings = load_settings() or {}
        section = settings.get("agent")
        return section if isinstance(section, dict) else {}
    except Exception:  # best-effort: unreadable settings read as the strict defaults, not as off
        return {}


def preflight_enabled(settings: dict | None = None) -> bool:
    """Is the package preflight on? On unless the person said off.

    ``DELFIN_MCP_PREFLIGHT=off`` is the per-process override, the same
    shape as ``DELFIN_MCP_ISOLATION``: one session can run without the
    check without rewriting the file every other session reads.
    """
    if settings is None:
        settings = _agent_settings()
    value = settings.get("mcp_preflight", "on")
    env = os.environ.get("DELFIN_MCP_PREFLIGHT", "").strip()
    if env:
        value = env
    return str(value or "on").strip().lower() != "off"


#: Verdicts refused in every mode but "off": a release a public advisory
#: database names breaks no legitimate setup by being refused.
ALWAYS_REFUSED = frozenset({"malicious", "advisory"})


def preflight_mode(settings: dict | None = None) -> str:
    """``"off"``, ``"warn"`` (the default) or ``"enforce"``.

    Warn is the default while the launcher coverage is incomplete: an
    unpinned or unprovable launch starts with a recorded warning instead
    of breaking a working configuration. ``"on"`` (the earlier spelling)
    and anything unknown read as the default, never as off."""
    if settings is None:
        settings = _agent_settings()
    value = settings.get("mcp_preflight", "warn")
    env = os.environ.get("DELFIN_MCP_PREFLIGHT", "").strip()
    if env:
        value = env
    value = str(value or "warn").strip().lower()
    if value in ("off", "enforce"):
        return value
    return "warn"


def _num(section: dict, key: str, default: float) -> float:
    """A numeric setting, or the default when absent or not a number.

    A negative TTL or floor would turn the cache off or the age gate
    off; neither is a reading of "what did the person type", so a
    negative value falls back to the default rather than being honoured.
    """
    try:
        value = float(section.get(key))
    except (TypeError, ValueError):
        return default
    return value if value >= 0.0 else default


def _cache_path() -> Path:
    """The verdict cache file, in the DELFIN state directory."""
    try:
        from delfin.agent.state_paths import state_root
        root = state_root()
    except Exception:  # best-effort: a state-root failure falls back to the same default path
        root = Path.home() / ".delfin"
    return Path(root) / "mcp_preflight_cache.json"


# ---------------------------------------------------------------------------
# the verdict


@dataclass
class Preflight:
    """What the check concluded for one launch."""

    allow: bool
    #: "clean" | "malicious" | "advisory" | "too_new" | "no_version" |
    #: "unprovable" | "outage" | "allowed_by_person" | "disabled" |
    #: "not_a_package" | "unresolved_launcher"
    kind: str = ""
    reason: str = ""
    advisory_ids: list[str] = field(default_factory=list)


_REMEDY = ("pin an exact release older than the age floor "
           "(name@X.Y.Z), or add the package to agent.mcp_preflight_allow "
           "in your settings")


def decide(package: Optional[PackageRef], *, now: float | None = None,
           settings: dict | None = None,
           already_pinned: bool = False) -> Preflight:
    """The verdict for one launch. Never raises: what it cannot check, it
    refuses (unpinned) or warns about (digest-pinned) — never clean.

    ``already_pinned`` says whether DELFIN's own digest-pin store holds
    accepted tool digests for this server (``mcp_client``: a server the
    person has already used and pinned). It is the downgrade the
    outage rule recognises: established bytes start with a warning
    naming the outage; anything not yet pinned is refused while the
    service is unreachable — fail closed.
    """
    now = _now() if now is None else now
    section = _agent_settings() if settings is None else settings
    if not preflight_enabled(section):
        return Preflight(True, kind="disabled")
    if package is None:
        return Preflight(True, kind="not_a_package")
    if package.unresolved:
        return _refuse(package, "unresolved_launcher",
                       f"MCP launch through '{package.name}' cannot be "
                       f"read: {package.unresolved}, so the package it "
                       "starts cannot be checked before spawn. Write it as "
                       "a plain runner line (npx, uvx, bunx, pnpm dlx, "
                       "yarn dlx, npm exec, pipx run) naming name@X.Y.Z")
    if _allowed_by_person(package, section):
        return Preflight(
            True, kind="allowed_by_person",
            reason=f"MCP package {package.coords} started on a "
                   "person-written agent.mcp_preflight_allow entry; the "
                   "preflight query was skipped for it",
            advisory_ids=[])
    cache = _cache_load()
    key = _cache_key(package)
    entry = cache.get(key)
    min_age = _num(section, "mcp_preflight_min_age_hours", DEFAULT_MIN_AGE_H)
    if isinstance(entry, dict):
        replay = _replay(entry, package, now=now,
                         cache_h=_num(section, "mcp_preflight_cache_hours",
                                      DEFAULT_CACHE_H), min_age=min_age,
                         already_pinned=already_pinned)
        if replay is not None:
            return replay
    if not package.version:
        return _refuse(package, "no_version",
                       f"MCP package launch {package.coords} names no "
                       "version: neither its advisories nor its release "
                       f"age can be checked before spawn. {_REMEDY}")
    if not package.pinned:
        # A range or tag: OSV answers a version query, and the age floor
        # can never be shown for a moving target. Refuse with the
        # version text quoted rather than query the APIs with a token
        # that names no release.
        return _refuse(package, "unprovable",
                       f"MCP package launch {package.coords} is unpinned "
                       "(a range or tag): the advisories and the release "
                       f"age cannot be established before spawn. {_REMEDY}")
    url = str(section.get("mcp_preflight_osv_url") or OSV_QUERY_URL)
    timeout = _num(section, "mcp_preflight_timeout_s", DEFAULT_TIMEOUT_S)
    advisories, outage = _osv_query(package, url=url, timeout=timeout)
    if outage:
        return _on_outage(package, cache, key, now,
                          f"the OSV query failed ({outage})",
                          already_pinned=already_pinned)
    mal = [str(v.get("id") or "").strip() for v in advisories
           if str(v.get("id") or "").upper().startswith("MAL-")]
    if mal:
        verdict = _refuse(
            package, "malicious",
            f"MCP package {package.coords} is a known-malicious release "
            f"({', '.join(mal)}); launch refused before spawn")
        _cache_put(cache, key, {"kind": verdict.kind, "ts": now,
                                "ids": mal})
        return verdict
    ids = [str(v.get("id") or "").strip() for v in advisories
           if str(v.get("id") or "").strip()]
    if ids:
        verdict = _refuse(
            package, "advisory",
            f"MCP package {package.coords} is affected by "
            f"{', '.join(ids)}; launch refused before spawn")
        _cache_put(cache, key, {"kind": verdict.kind, "ts": now, "ids": ids})
        return verdict
    age, age_problem = _release_age_h(package, settings=section,
                                      timeout=timeout, now=now)
    if age is None:
        return _on_outage(package, cache, key, now,
                          f"the release date lookup failed ({age_problem})",
                          already_pinned=already_pinned)
    if age < min_age:
        verdict = _refuse(
            package, "too_new",
            f"MCP package {package.coords} was released {age:.1f} h ago, "
            f"under the {min_age:.0f} h floor — too new to have been "
            "reported yet; launch refused before spawn")
        _cache_put(cache, key, {"kind": verdict.kind, "ts": now,
                                "age_h": age})
        return verdict
    _cache_put(cache, key, {"kind": "clean", "ts": now})
    return Preflight(True, kind="clean")


def _refuse(package: PackageRef, kind: str, reason: str) -> Preflight:
    return Preflight(False, kind=kind, reason=reason)


def _on_outage(package: PackageRef, cache: dict, key: str, now: float,
               detail: str, *, already_pinned: bool = False) -> Preflight:
    """The unified failure rule: what cannot be checked is refused, EXCEPT
    for a launch DELFIN's own digest-pin store already vouches for
    (``already_pinned``), which starts with a warning naming the outage.

    An outage is cached so a whole discovery pass does not re-timeout per
    server (and per retry attempt), but the entry is retried after
    OUTAGE_RETRY_S rather than after the full TTL."""
    _cache_put(cache, key, {"kind": "outage", "ts": now})
    if already_pinned:
        return Preflight(
            True, kind="outage",
            reason=f"warning: MCP package {package.coords} started on its "
                   f"digest pin while {detail}; the preflight could not "
                   "reach the reputation service")
    return Preflight(
        False, kind="outage",
        reason=f"MCP package {package.coords} launch refused: {detail} "
               "and the launch has no digest pin, so it cannot be shown "
               "safe before spawn")


# ---------------------------------------------------------------------------
# the OSV / registry queries


def _post_json(url: str, body: dict, timeout: float) -> Any:
    """POST JSON and return the parsed reply, or raise OutageQuery."""
    return _send(url, "POST", timeout, what="OSV query", body=body)


def _get_json(url: str, timeout: float, *, what: str) -> Any:
    return _send(url, "GET", timeout,
                 what=what,
                 headers={"Accept": "application/json",
                          "User-Agent": _USER_AGENT})


#: Sent with every registry/OSV query so the service sees which tool asks.
_USER_AGENT = "delfin-mcp-preflight/1"


class OutageQuery(Exception):
    """A network-level failure: transport, status, or an unparseable or
    structurally wrong answer. Never distinguished as 'clean'."""


def _send(url: str, method: str, timeout: float, *, what: str,
          body: "dict | None" = None,
          headers: "dict | None" = None) -> Any:
    """One registry/OSV query through ``http_json`` — the capped,
    unguarded transport for configured endpoints.

    The hosts are the person's configuration (``mcp_preflight_npm_url`` /
    ``mcp_preflight_pypi_url`` name a mirror; the stand-in registries of
    the test suite answer on 127.0.0.1), so the SSRF deny-list of the
    public-API owner would refuse a legitimate query — which is why this
    route takes ``http_json.request_json`` and not
    ``source_apis.fetch_json``. Every failure keeps its exact former
    ``OutageQuery`` wording (``"<what>: HTTP <code>"``,
    ``"<what>: unparseable reply"``, ``"<what>: <ErrorName>"``): a cached
    outage text reaches the person through the preflight note, and an
    oversized reply — previously read without limit — now arrives as an
    outage through the same wording, never as a truncated success.
    """
    hdrs = {"User-Agent": _USER_AGENT}
    hdrs.update(headers or {})
    try:
        return http_json.request_json(url, method=method, timeout_s=timeout,
                                      body=body, headers=hdrs)
    except http_json.StatusError as exc:
        raise OutageQuery(f"{what}: HTTP {exc.code}") from exc
    except http_json.BadReply as exc:
        raise OutageQuery(f"{what}: unparseable reply") from exc
    except OutageQuery:
        raise
    except Exception as exc:
        raise OutageQuery(f"{what}: {type(exc).__name__}") from exc


def _osv_query(package: PackageRef, *, url: str, timeout: float
               ) -> tuple[list[dict], str]:
    """``(vulnerabilities, outage)`` — exactly one is meaningful.

    The request body carries the three coordinate fields and nothing
    else: no environment, no path, no config value. A 404 means the
    service rejected the shape of the query — an outage, not a clean
    answer; an empty ``vulnerabilities`` list from a 200 answer is the
    only thing that means clean.
    """
    body = {"package": {"name": package.name,
                        "ecosystem": package.ecosystem},
            "version": package.version}
    try:
        data = _post_json(url, body, timeout)
    except OutageQuery as exc:
        return [], str(exc)
    if not isinstance(data, dict):
        return [], "OSV query: unexpected reply shape"
    vulns = data.get("vulnerabilities", [])
    if not isinstance(vulns, list) or any(
            not isinstance(v, dict) for v in vulns):
        return [], "OSV query: unexpected vulnerabilities shape"
    return vulns, ""


def _release_age_h(package: PackageRef, *, settings: dict, timeout: float,
                   now: float) -> tuple[Optional[float], str]:
    """Hours since this exact release was published; (None, reason) when
    no registry can say. A date the registry does not have is never
    guessed, and an absent date never reads as 'old enough'."""
    try:
        if package.ecosystem == "npm":
            base = str(settings.get("mcp_preflight_npm_url")
                       or NPM_REGISTRY_URL).rstrip("/")
            url = f"{base}/{urllib.parse.quote(package.name, safe='')}"
            data = _get_json(url, timeout, what="npm registry")
            times = data.get("time") if isinstance(data, dict) else None
            stamp = (times or {}).get(package.version)
        else:
            base = str(settings.get("mcp_preflight_pypi_url")
                       or PYPI_URL).rstrip("/")
            url = (f"{base}/pypi/{urllib.parse.quote(package.name, safe='')}"
                   f"/{urllib.parse.quote(package.version, safe='')}/json")
            data = _get_json(url, timeout, what="PyPI")
            stamp = _pypi_upload_stamp(data)
    except OutageQuery as exc:
        return None, str(exc)
    if not isinstance(stamp, str) or not stamp.strip():
        return None, ("release date not found for "
                      f"{package.name}=={package.version}")
    epoch = _parse_iso(stamp)
    if epoch is None:
        return None, f"unparseable release date for {package.coords}"
    return max(0.0, (now - epoch) / 3600.0), ""


def _pypi_upload_stamp(data: Any) -> Optional[str]:
    if not isinstance(data, dict):
        return None
    urls = data.get("urls")
    if isinstance(urls, list) and urls and isinstance(urls[0], dict):
        stamp = urls[0].get("upload_time_iso_8601") or urls[0].get(
            "upload_time")
        if isinstance(stamp, str):
            return stamp
    releases = data.get("releases")
    version = (data.get("info") or {}).get("version") if isinstance(
        data.get("info"), dict) else None
    if isinstance(releases, dict) and isinstance(version, str):
        rows = releases.get(version)
        if isinstance(rows, list) and rows and isinstance(rows[0], dict):
            stamp = rows[0].get("upload_time_iso_8601") or rows[0].get(
                "upload_time")
            if isinstance(stamp, str):
                return stamp
    return None


def _parse_iso(text: str) -> Optional[float]:
    try:
        return _dt.datetime.fromisoformat(
            str(text).strip().replace("Z", "+00:00")).timestamp()
    except Exception:  # best-effort: an unparseable date is reported as one, never guessed into an age
        return None


# ---------------------------------------------------------------------------
# the allow-list (person-written settings only)


def _allowed_by_person(package: PackageRef, section: dict) -> bool:
    """Is the package on the allow-list a person wrote?

    The ONLY route past a refusal. It reads the ``agent`` section of the
    settings file, which this process never writes; no server config,
    workspace file or code path feeds it. Entries are
    ``"ecosystem:name"`` (the person accepted every release of it — said
    in the audit note) or ``"ecosystem:name@version"`` (that release).
    """
    allow = section.get("mcp_preflight_allow")
    if not isinstance(allow, list):
        return False
    coords = f"{package.ecosystem}:{package.name}".lower()
    for item in allow:
        text = str(item or "").strip().lower()
        if not text:
            continue
        if text == coords or text == f"{coords}@{package.version.lower()}":
            return True
    return False


# ---------------------------------------------------------------------------
# the verdict cache


def _cache_key(package: PackageRef) -> str:
    coords = "\n".join((package.ecosystem, package.name, package.version))
    return hashlib.sha256(coords.encode("utf-8")).hexdigest()[:32]


def _cache_load() -> dict:
    try:
        raw = json.loads(_cache_path().read_text(encoding="utf-8"))
    except Exception:  # best-effort: an absent or damaged cache means a fresh query, never a trust decision
        return {}
    if isinstance(raw, dict) and raw.get("schema") == CACHE_SCHEMA \
            and isinstance(raw.get("entries"), dict):
        return raw["entries"]
    return {}


def _cache_put(cache: dict, key: str, entry: dict) -> None:
    """Store one verdict. A cache that cannot be written costs a fresh
    query next time and must never cost the verdict just computed."""
    cache[key] = entry
    try:
        from .state_file import write_json_atomic
        write_json_atomic(_cache_path(), {"schema": CACHE_SCHEMA,
                                          "entries": cache},
                          mode=0o600, indent=None)
    except Exception:  # best-effort: an unwritable cache only costs a re-query, the verdict already stands
        pass


def _replay(entry: dict, package: PackageRef, *, now: float,
            cache_h: float, min_age: float,
            already_pinned: bool = False) -> Optional[Preflight]:
    """The cached verdict while it is fresh, else None (query again).

    Only a verdict whose evidence is timeless replays: a malicious or
    advisory id does not become safe with age, and ``too_new`` is
    re-derived from the release date by comparing the CACHED age against
    the floor shifted by the entry's own staleness — a young package
    that has since aged past the floor must not stay refused by a
    stamp. An outage entry is never a verdict: it is retried after
    OUTAGE_RETRY_S.
    """
    kind = str(entry.get("kind") or "")
    try:
        ts = float(entry.get("ts") or 0.0)
    except (TypeError, ValueError):
        return None
    age = now - ts
    if kind == "outage":
        if 0.0 <= age < OUTAGE_RETRY_S:
            return _on_outage_quiet(package, "the OSV service was "
                                             "unreachable moments ago",
                                    already_pinned=already_pinned)
        return None
    if 0.0 <= age < cache_h * 3600.0:
        ids = [str(i) for i in (entry.get("ids") or [])]
        if kind == "clean":
            return Preflight(True, kind="clean")
        if kind in ("malicious", "advisory"):
            return _refuse(
                package, kind,
                f"MCP package {package.coords} is refused by its cached "
                f"preflight verdict ({', '.join(ids) or kind})")
        if kind == "too_new":
            stored_age = entry.get("age_h")
            if isinstance(stored_age, (int, float)):
                if (float(stored_age) + age / 3600.0) < min_age:
                    return _refuse(
                        package, "too_new",
                        f"MCP package {package.coords} remains under the "
                        "release-age floor (cached verdict)")
            return None      # it may have aged past the floor: re-verify
    return None


def _on_outage_quiet(package: PackageRef, detail: str, *,
                     already_pinned: bool = False) -> Preflight:
    """A cached outage inside its retry window: the same verdict a live
    one would give (refuse, or warn for a digest-pinned server) without
    paying the network timeout again."""
    if already_pinned:
        return Preflight(True, kind="outage",
                         reason=f"warning: MCP package {package.coords} "
                                f"started on its digest pin while {detail}")
    return Preflight(False, kind="outage",
                     reason=f"MCP package {package.coords} launch refused: "
                            f"{detail}, and the launch has no digest pin, "
                            "so it cannot be shown safe before spawn")


# ---------------------------------------------------------------------------
# the launch path


def launch_refusal(server: Any) -> str:
    """Why ``server`` must not start, or "" when it may.

    Called by ``MCPServer.start()`` before the Popen — the one entry
    every stdio server passes through. A refusal is recorded (audit log
    + security event) and returned as the text the server stores in
    ``last_error``, the field the /mcp listing, the doctor and the
    dashboard already print for a server that did not come up. A
    warning (a pinned launch started unchecked) is likewise recorded as
    a ``mcp_preflight_outage`` event so it reaches ``security_events``
    readers; nothing about it is silent.
    """
    package = package_ref(getattr(server, "command", ""),
                          list(getattr(server, "args", None) or []),
                          getattr(server, "env", None),
                          path=_child_path(server), cwd=os.getcwd())
    section = _agent_settings()
    verdict = decide(package, settings=section,
                     already_pinned=_digest_pinned(server))
    if verdict.allow:
        if verdict.kind == "outage":
            _record(server, package, verdict)
        elif verdict.kind == "allowed_by_person":
            _record(server, package, verdict)
        return ""
    if (preflight_mode(section) == "warn"
            and verdict.kind not in ALWAYS_REFUSED):
        warned = Preflight(
            True, kind=verdict.kind,
            reason=f"warning (mcp_preflight=warn): {verdict.reason}; "
                   f"started anyway -- {_REMEDY}",
            advisory_ids=list(verdict.advisory_ids))
        _record(server, package, warned)
        return ""
    _record(server, package, verdict)
    return verdict.reason


def _digest_pinned(server: Any) -> bool:
    """Does DELFIN's digest-pin store already hold pinned tools for this
    exact launch? (``mcp_client``: server_key → the tools pinned on a
    previous use and accepted by the person.)

    This is the "already-pinned digest" the outage rule reads: bytes the
    person has seen, hashed and accepted once are established bytes, so
    a reputation outage there is a warning, not a refusal. A launch the
    store has nothing for — a server seen for the first time, or one
    whose pin was never accepted — is not pinned, whatever its config
    claims, and an outage refuses it.
    """
    try:
        from . import mcp_client
        key = mcp_client.server_key(str(getattr(server, "name", "")), server)
        entry = mcp_client._pins_now().get(key)
        return bool(isinstance(entry, dict)
                    and (entry.get("tools") or {}))
    except Exception:  # best-effort: a pin store that cannot be read vouches for nothing — the launch is unpinned
        return False


def _child_path(server: Any) -> Optional[str]:
    """The PATH the server's process gets (``mcp_client``'s own child
    environment), which is where its program is looked up."""
    try:
        from .api_client import _configured_child_env
        return _configured_child_env(getattr(server, "env", None) or {}
                                     ).get("PATH")
    except Exception:  # best-effort: an unbuildable env means this process's PATH is used, as the lookup default
        return None


def _recorded_line(server: Any, package: Optional[PackageRef]) -> str:
    """What the audit record says about the launch line: the program
    and the coordinates read from it, never the other words. An argument
    may be a token, a URL with a password, a header or a JSON blob; no
    pattern list catches all of them, so none of them is written."""
    from .mcp_launch_line import _base
    program = _base(str(getattr(server, "command", "")))
    program = program if program and "=" not in program else "?"
    count = len(list(getattr(server, "args", None) or []))
    return (f"{program} ({count} argument(s) withheld; reads as "
            f"{package.coords if package else 'no package'})")


def _line_mac(server: Any) -> str:
    """A keyed digest of the whole launch line (HMAC under the account's
    derived key), so a later reader can tell whether the line that ran
    is the one configured now without the record disclosing it; "" when
    this process holds no key (no key is created for it)."""
    line = json.dumps([str(getattr(server, "command", "")),
                       *map(str, getattr(server, "args", None) or [])])
    try:
        from . import trust_store
        return trust_store.mac("mcp_preflight_line", line.encode("utf-8"),
                               create=False)
    except Exception:  # best-effort: the record is written without the digest
        return ""


def _record(server: Any, package: Optional[PackageRef],
            verdict: Preflight) -> None:
    """One audit line + one security event for a verdict that was not a
    plain clean spawn. Never blocks the launch path it observes:
    ``audit_log.append`` and ``security_events.record`` do not raise."""
    from . import audit_log, security_events
    coords = package.coords if package else "?"
    kind = verdict.kind
    decision = ("denied" if not verdict.allow
                else "allowed_by_person" if kind == "allowed_by_person"
                else "allowed_with_warning")
    command = _recorded_line(server, package)[:500]
    audit_log.append(audit_log.make_record(
        tool="mcp_preflight", decision=decision,
        command=command,
        reason=verdict.reason[:300],
        extra={"mcp_server": str(getattr(server, "name", "")),
               "kind": kind,
               "advisory_ids": list(verdict.advisory_ids),
               "package": coords,
               "line_mac": _line_mac(server)}))
    security_events.record_once(
        ("mcp_preflight", decision, kind, coords),
        ("mcp_preflight" if not verdict.allow else "mcp_preflight_" + kind),
        "mcp_launch", verdict.reason[:280], blocked=not verdict.allow)


__all__ = [
    "OSV_QUERY_URL",
    "PackageRef",
    "Preflight",
    "decide",
    "launch_refusal",
    "package_ref",
    "preflight_enabled",
    "preflight_mode",
]
