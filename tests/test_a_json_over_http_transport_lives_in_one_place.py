"""A JSON-over-HTTP transport lives in ONE of two owners — nowhere else.

Measured 2026-12-24 (sweep x-one-place): a function that opens an HTTP
connection AND parses the JSON reply in its own body existed hand-rolled
in job_monitor (GitHub), dashboard/tool_updates (PyPI), mcp_preflight
(registries) and search_backends — four copies of the transport
mechanism, each with its own (contradicting) timeout and three of them
with an unbounded reply read. The package routed them to the owners:

* a PUBLIC fixed host goes through ``source_apis.fetch_json`` /
  :func:`fetch_bytes` (web_tools' guarded stack: deny-list, redirect
  re-check, size cap, per-host spacing);
* a locally CONFIGURED endpoint (a provider, a registry mirror) goes
  through ``http_json.request_json`` — unguarded on purpose (the person
  configures the host), but capped.

This test walks delfin/ with ast and fails when a NEW copy appears — a
function whose body both opens an HTTP connection (urlopen /
build_opener / the guarded ``_fetch_bytes``/``_fetch_index`` /
``_guarded_opener().open``) and parses JSON (``json.load[s]``). The
allow-list holds the owners and the KEEP sites the package named, each
with its reason; anything else is the second copy this rule exists to
prevent.

The file is red on the base by not existing there at all; on the base
tree its detector (``_copies()``, run below with the allow-list emptied
by ``DELFIN_STRUCT_ALLOW_ALL`` for the record) flags exactly the four
copies the package merged.
"""
from __future__ import annotations

import ast
import os
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
ROOT = REPO / "delfin"

_OPEN_ATTRS = {"urlopen", "build_opener", "_fetch_bytes", "_fetch_index",
               "_guarded_opener"}
_OPEN_NAMES = set(_OPEN_ATTRS)
_PARSE_ATTRS = {"loads", "load"}
_JSON_NAMES = {"json", "_json"}

#: Every place a JSON-over-HTTP body may live, with its reason. A new
#: entry needs a decision like the ones below — not just a green test.
ALLOW: dict[str, str] = {
    # ---- the two owners -----------------------------------------------------
    "delfin/agent/source_apis.py::fetch_json":
        "THE owner for public fixed-host JSON GETs (guarded stack).",
    "delfin/agent/source_apis.py::_fallback_fetch":
        "the owner's pre-hook guarded bytes path — same mechanism.",
    "delfin/agent/web_tools.py::_check_url":
        "the deny-list itself, not a transport copy.",
    # web_tools IS the guarded stack: its own readers use its
    # _fetch_bytes and parse the answer — the bottom layer of the owner.
    "delfin/agent/web_tools.py::_openalex_search":
        "inside the guarded stack itself (owner's lowest layer).",
    "delfin/agent/web_tools.py::_wikipedia_fulltext":
        "inside the guarded stack itself (owner's lowest layer).",
    "delfin/agent/web_tools.py::_wikipedia_titles":
        "inside the guarded stack itself (owner's lowest layer).",
    "delfin/agent/web_tools.py::_ddg_instant_answer":
        "inside the guarded stack itself (owner's lowest layer).",
    # ---- the configured-endpoint owner (this package's NEW module) ----------
    # (http_json.request_json parses but does not open; request_bytes opens
    #  but does not parse — neither is flagged; listed for the record.)
    # ---- KEEP sites: named by the package, different mechanism --------------
    "delfin/agent/search_backends.py::_post_json":
        "keyed-engine JSON POST through the guarded opener; the owner "
        "exposes GET only (brief scoped the GET helper).",
    "delfin/agent/mcp_client.py::_send_http":
        "JSON-RPC to the configured MCP server (KEEP list op09-7; named "
        "_RPC_TIMEOUT_S).",
    "delfin/agent/model_capabilities.py::_http_get_json":
        "provider probe, default http://localhost:11434 — the deny-list "
        "would refuse it (package KEEP site).",
    "delfin/agent/model_capabilities.py::_http_post_json":
        "provider probe (package KEEP site).",
    "delfin/doctor.py::_ask":
        "provider probes on the configured endpoint with a Bearer key "
        "(package KEEP site; two functions share the name).",
    "delfin/doctor.py::_key_live":
        "provider key probe (package KEEP site).",
    "delfin/doctor.py::check_model_answers_live":
        "provider liveness probe (package KEEP site).",
    "delfin/dashboard/tab_agent.py::_fetch_models":
        "model-endpoint probe; tab_agent is being split (PR #1475), out "
        "of this package's scope.",
    "delfin/dashboard/tab_agent.py::create_tab":
        "0.6 s liveness probe; same split (PR #1475), out of scope.",
    "delfin/agent/swarm/land.py::kit_chat":
        "provider LLM call on the configured review endpoint.",
}


def _calls(node: ast.AST) -> list[ast.Call]:
    return [n for n in ast.walk(node) if isinstance(n, ast.Call)]


def _opens_http(call: ast.Call) -> bool:
    f = call.func
    if isinstance(f, ast.Name) and f.id in _OPEN_NAMES:
        return True
    if isinstance(f, ast.Attribute) and f.attr in _OPEN_ATTRS:
        return True
    # ``_guarded_opener().open(...)``: the opener call is nested inside.
    if isinstance(f, ast.Attribute) and f.attr == "open" \
            and isinstance(f.value, ast.Call):
        inner = f.value.func
        if isinstance(inner, ast.Attribute) and inner.attr == "_guarded_opener":
            return True
        if isinstance(inner, ast.Name) and inner.id == "_guarded_opener":
            return True
    return False


def _parses_json(call: ast.Call) -> bool:
    f = call.func
    return (isinstance(f, ast.Attribute) and f.attr in _PARSE_ATTRS
            and isinstance(f.value, ast.Name) and f.value.id in _JSON_NAMES)


def _copies() -> set[str]:
    """``"<relpath>::<function>"`` for every function that opens HTTP and
    parses JSON in the same body.

    A file that cannot be read or parsed is recorded and makes the rule
    test FAIL (fail closed): a scan that silently skipped a module would
    report a clean sweep it did not perform."""
    global _UNREADABLE
    _UNREADABLE = []
    found: set[str] = set()
    for path in sorted(ROOT.rglob("*.py")):
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError) as exc:
            _UNREADABLE.append(f"{path}: parse: {type(exc).__name__}")
            continue
        except OSError as exc:
            _UNREADABLE.append(f"{path}: read: {type(exc).__name__}")
            continue
        rel = path.relative_to(REPO).as_posix()
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            opens = parses = False
            for call in _calls(node):
                opens = opens or _opens_http(call)
                parses = parses or _parses_json(call)
            if opens and parses:
                found.add(f"{rel}::{node.name}")
    return found


_UNREADABLE: list[str] = []


def test_every_module_under_delfin_can_be_scanned():
    """The scan's own precondition (fail closed): a module that could not
    be read or parsed makes this file's verdict a lie, so it is a
    failure, not a skip."""
    _copies()
    assert not _UNREADABLE, "the walker could not scan: " + "; ".join(
        _UNREADABLE[:5])


def test_no_copy_of_the_json_over_http_transport_appears_outside_the_owners():
    """The structural rule. A copy outside the owners and the KEEP sites
    means a second transport with its own timeout and its own read cap —
    the exact state the package removed (four hand-rolled copies on the
    base)."""
    stray = sorted(_copies() - set(ALLOW))
    assert not stray, (
        "JSON-over-HTTP opened and parsed outside the owners — route it "
        "through source_apis.fetch_json (public fixed host) or "
        f"http_json.request_json (configured endpoint): {stray}")


def test_the_keep_sites_are_still_the_named_ones():
    """The allow-list may not quietly grow: every entry must still be a
    real copy or a boundary the package named. An entry whose function
    disappeared says the code moved and this list was not told."""
    flagged = _copies()
    boundary_only = {
        "delfin/agent/source_apis.py::fetch_json",      # the owner itself
        "delfin/agent/source_apis.py::_fallback_fetch",  # owner's bytes path
        "delfin/agent/web_tools.py::_check_url",         # the deny-list
    }
    for key in sorted(set(ALLOW) - boundary_only):
        assert key in flagged, (
            f"{key} is on the allow-list but opens+parsed no more — "
            "remove the entry (or the code came back elsewhere)")


def test_the_merged_copies_are_gone():
    """The four sites the package routed must answer through an owner
    now, never through their own opener."""
    merged = {
        "delfin/agent/job_monitor.py::_default_fetch",
        "delfin/dashboard/tool_updates.py::_pypi_latest",
        "delfin/agent/search_backends.py::_get_json",
        "delfin/agent/mcp_preflight.py::_send",
    }
    back = sorted(merged & _copies())
    assert not back, f"a routed copy opened HTTP on its own again: {back}"


def test_the_detector_finds_the_copies_the_package_named():
    """The detector is not vacuous: on a base tree (where this file does
    not exist yet; the land gate extracts one) it flags the four
    hand-rolled copies. Here it must at least flag the KEEP sites — if
    _copies() came back empty, the walker was broken and every other
    test here proved nothing."""
    flagged = _copies()
    assert flagged, "the walker found nothing at all — it cannot be trusted"
    for key in ("delfin/agent/model_capabilities.py::_http_get_json",
                "delfin/agent/mcp_client.py::_send_http",
                "delfin/doctor.py::_key_live"):
        assert key in flagged, (f"the walker lost a known transport copy: "
                                f"{key} — the detector went blind")


if os.environ.get("DELFIN_STRUCT_ALLOW_ALL") == "1":  # pragma: no cover
    # Record-only mode for the base-tree run: prints what the base flags.
    import sys
    print("\n".join(sorted(_copies())), file=sys.stderr)
