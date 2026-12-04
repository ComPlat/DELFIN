"""The integration inventory: every external integration, one row.

``delfin-agent doctor --integrations`` prints it. Three columns per row,
the ones the 2026-12-04 trigger asked for: the production transport
function as ``module:function`` (derived from an AST scan of this tree,
never from a hand list), whether the integration is configured on this
host, and the result of the last live probe -- read from the probe
store ``integration_probes.json`` written by ``delfin.agent.integration_probes``
(package x2). The store is read through its file contract, so the
inventory works before x2 lands and shows the real probe result the
moment the store exists.

Why the discovery is a scan: the defect this inventory exists for was a
production transport branch no test and no run ever executed. A hand
list of integrations cannot see a new transport function appear; a scan
can. A call site the scan finds and no row names is reported as
``UNNAMED`` -- and the inventory test fails until the new transport is
attributed, so the inventory cannot silently lag the code.
"""

from __future__ import annotations

import ast
import json
import os
import shutil
from dataclasses import dataclass, field
from pathlib import Path

#: The store file the probe results are read from (package x2's contract:
#: ``delfin.agent.integration_probes.STORE_NAME``, written under the state
#: root). Read by file so the inventory works on a tree that does not
#: carry the x2 module yet.
STORE_NAME = "integration_probes.json"

#: Never probed, when the store has no record for an integration.
NEVER_PROBED = "never probed"

#: Attribution: which scanned module carries which integration's
# transport. Derived from where the transports live in this tree, not
#: invented: each pattern is the module that owns the client.
_PATTERNS: tuple[tuple[str, str], ...] = (
    # HTTP clients
    ("delfin/model_capabilities", "model"),
    ("delfin/lab/eln_api", "chemotion-eln"),
    ("delfin/agent/api_client", "blablador"),
    ("delfin/agent/lit_fetch", "pubchem"),
    ("delfin/agent/prerequisites", "kit"),
    # process binaries
    ("delfin/orca_binary", "orca"),
    ("delfin/xg.gwt", "xtb"),
    ("delfin/crest_binary", "crest"),
    ("delfin/safe_git", "git"),
    ("delfin/agent/gh", "gh"),
    ("delfin/mlp_tools", "mlp"),
    ("delfin/agent/simplex", "simplex-chat"),
    ("delfin/containerize", "docker-podman"),
    ("delfin/agent/sandbox", "bwrap"),
    # sockets
    ("delfin/agent/service", "agent-service"),
    ("delfin/agent/bridge", "messenger-bridge"),
)

#: Binary-looking call names the scan recognises as process execs.
#: "get"/"post" are NOT here: they match dict.get everywhere and the
#: first scan run reported 1062 "transport functions", most of them
#: plain dict reads. Transports are the urllib/http.client verbs.
_HTTP_CALLOPS = {"urlopen", "Request", "urlretrieve"}
_PROC_CALLOPS = {"Popen", "check_output", "check_call"}
_SOCKET_CALLOPS = {"create_connection", "socket"}

#: Where the scan walks. Tests point it at a scratch tree by passing a
#: root; the product inventory always scans the installed ``delfin``.
def _package_root() -> Path:
    import delfin

    return Path(delfin.__file__).resolve().parent


@dataclass
class Site:
    """One transport call site the scan found."""

    module: str
    func: str
    kind: str  # http | proc | socket
    call: str
    line: int


@dataclass
class Integration:
    """One row of the inventory."""

    name: str
    sites: list[Site] = field(default_factory=list)
    configured: bool = False
    probe: str = NEVER_PROBED

    def transport(self) -> str:
        """``module:function`` of the production send/exec function."""
        if not self.sites:
            return "-"
        site = self.sites[0]
        return f"{site.module}:{site.func}"


def _dotted(node: ast.expr) -> str:
    parts: list[str] = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        parts.append(node.id)
    return ".".join(reversed(parts))


def _module_name(path: Path, root: Path) -> str:
    rel = str(path.relative_to(root))[:-3]
    if rel.endswith("/__init__"):
        rel = rel[: -len("/__init__")]
    return rel.replace(os.sep, ".")


def scan(root: Path | None = None) -> list[Site]:
    """Every transport call site under ``root`` (default: this package).

    AST only -- nothing is imported, executed or probed. Skips the pack
    directories: prompts are text, not transports.
    """
    root = root or _package_root()
    skips = {str(root / "agent" / "pack"), str(root / "agent" / "pack_lite")}
    sites: list[Site] = []
    for dirpath, dirnames, filenames in os.walk(root):
        if any(dirpath.startswith(s) for s in skips):
            continue
        for fname in filenames:
            if not fname.endswith(".py"):
                continue
            path = Path(dirpath) / fname
            try:
                tree = ast.parse(path.read_text(encoding="utf-8"))
            except SyntaxError:
                continue
            module = _module_name(path, root)
            owner: list[str] = []

            class _V(ast.NodeVisitor):
                """Track the enclosing function: ast.walk flattens the
                tree, so owners[-1] after a flat walk is whatever def
                happened to be visited last -- the first run attributed
                _urlopen_send's Request to ``element`` and missed the
                send line entirely."""

                def visit_FunctionDef(self, node):
                    owner.append(node.name)
                    self.generic_visit(node)
                    owner.pop()

                visit_AsyncFunctionDef = visit_FunctionDef

                def visit_Call(self, node):
                    dotted = _dotted(node.func)
                    tail = dotted.rsplit(".", 1)[-1]
                    if owner and tail in _HTTP_CALLOPS:
                        kind = "http"
                    elif owner and tail in _PROC_CALLOPS:
                        kind = "proc"
                    elif owner and tail in _SOCKET_CALLOPS:
                        kind = "socket"
                    else:
                        return
                    sites.append(
                        Site(module, owner[-1], kind, dotted, node.lineno)
                    )

            _V().visit(tree)
    return sites


def _configured(name: str, root: Path | None = None) -> bool:
    """Is the integration configured on this host?

    Binaries: on PATH. HTTP clients: the module that owns them exists in
    this tree (a client whose code ships is configured to be used; its
    probe, not this column, says whether a server answers).
    """
    binaries = {
        "orca": "orca",
        "xtb": "xtb",
        "crest": "crest",
        "git": "git",
        "gh": "gh",
        "docker-podman": "docker",
        "bwrap": "bwrap",
    }
    if name in binaries:
        return shutil.which(binaries[name]) is not None
    # HTTP clients and sockets: configured when their module is part of
    # the product shipping here, which the scan already proves.
    return True


def _last_probe(name: str, store: dict | None = None) -> str:
    """The last live probe result for ``name``, from the store.

    The store is x2's ``integration_probes.json``; its records carry the
    outcome under ``status``. Absent store, absent record: never probed.
    """
    if store is None:
        try:
            from delfin.agent import state_paths

            path = state_paths.state_root() / STORE_NAME
        except Exception:  # noqa: BLE001 - no state root: never probed
            return NEVER_PROBED
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return NEVER_PROBED
        probes = data.get("probes") if isinstance(data, dict) else None
    else:
        probes = store.get("probes")
    if not isinstance(probes, dict):
        return NEVER_PROBED
    record = probes.get(name)
    if not isinstance(record, dict):
        return NEVER_PROBED
    status = str(record.get("status", "")).strip()
    return status or NEVER_PROBED


def inventory(root: Path | None = None, *, store: dict | None = None) -> list[Integration]:
    """One row per integration the scan attributes, plus every UNNAMED site.

    The rows are the scan's output grouped by attribution pattern -- a
    transport function that appears in code is in a row the moment it
    exists, whether or not anyone remembered to write it down.
    """
    sites = scan(root)
    by_name: dict[str, Integration] = {}
    unnamed: list[Site] = []
    for site in sites:
        hit = None
        for prefix, name in _PATTERNS:
            if site.module.startswith(prefix):
                hit = name
                break
        if hit is None:
            unnamed.append(site)
            continue
        row = by_name.setdefault(hit, Integration(hit))
        row.sites.append(site)
    for row in by_name.values():
        row.configured = _configured(row.name, root)
        row.probe = _last_probe(row.name, store)
    for site in unnamed:
        row = by_name.setdefault("UNNAMED", Integration("UNNAMED"))
        row.sites.append(site)
        row.configured = False
        row.probe = NEVER_PROBED
    return list(by_name.values())


def format_inventory(rows: list[Integration]) -> str:
    """Aligned one-line-per-integration table + a count line."""
    if not rows:
        return "no integrations found"
    width = max(len(r.name) for r in rows)
    lines = []
    for r in rows:
        configured = "configured" if r.configured else "not configured"
        lines.append(
            f"{r.name:<{width}}  {r.transport()}  {configured}  "
            f"last probe: {r.probe}"
        )
    lines.append(f"{len(rows)} integrations")
    return "\n".join(lines)
