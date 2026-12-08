"""Import-time module graph of the package, and the ratchet over its cycles.

Behind ``delfin-dev imports``; :mod:`delfin.agent.dev_map` is the parser this
reads, and it is read rather than copied. The split of the agent core
(docs/ARCHITECTURE_CORE.md) turns on one property: a re-export must not
import back. The new module imports nothing from ``api_client``; the old one
imports from the new. The reverse is an import-time cycle, and an
import-time cycle is what actually breaks an import -- a *deferred* one
(``def f(): from .other import thing``) is the standard tool for breaking a
cycle, not evidence of one. So the graph is built twice, exactly as
``dev_map`` builds it, and this module adds only what the map did not answer:

* the graph over the **whole package** rather than five target files,
* **fan-in and fan-out per module** from that one graph,
* the **set of import-time cycles** across the package, in a form stable
  enough to ratchet against (``tests/fixtures/import_time_cycles.txt``).

Why this is a module of its own and not another subcommand body: the ratchet
test has to reach the same measurement the command prints, and a test can
import ``delfin.agent.import_map`` but not a file under ``scripts/`` -- the
reason ``dev_map`` gives for living in ``delfin/`` at all. There is one
parser (``dev_map.ModuleMap``), one tree walk (``dev_map._scan_tree``), one
import resolver (``dev_map._resolve_imports``) and one SCC implementation
(``dev_map._tarjan_sccs``); this module owns none of them.

**It fails closed.** A file that does not parse makes the graph incomplete,
and an incomplete graph reports fewer cycles than exist -- the one error a
cycle ratchet must never make. So an unparsed file under the scanned tree is
an exception, never a silently skipped module. The same holds for a scan
that finds no modules at all: an empty graph is a broken instrument, not a
clean package.

What this measure is NOT: an import that the interpreter would actually
execute can still be unreachable or guarded by an environment check that
``ast`` sees as a module-level ``if``. The graph says what a module *states*
it imports at import time. That is the property the split is bound by.
"""
from __future__ import annotations

import os
from collections import defaultdict

from delfin.agent import dev_map

#: The tree whose import-time graph the ratchet covers: the product only.
#: A cycle inside ``tests/`` breaks a test run, not an import of DELFIN, and
#: folding the suite in would let a test helper force the fixture to grow.
PACKAGE = "delfin"

#: Packages under ``PACKAGE`` the ratchet does not gate: ``delfin.manta`` is
#: frozen paper code another session owns; a cycle there is reported by that
#: session's own checks, not held here.
EXCLUDED = ("delfin.manta",)

#: Repo-relative path of the ratchet fixture.
FIXTURE_REL = "tests/fixtures/import_time_cycles.txt"

#: The module the split is bound by: what the extracted modules must not
#: import back at import time (docs/ARCHITECTURE_CORE.md, rule 2).
API_CLIENT = "delfin.agent.api_client"


def _parse_tree(repo: str, package: str) -> dict:
    """Parse every module under ``package``; refuse if any file fails.

    ``_scan_tree`` yields the error instead of raising, which is right for a
    map that reports what it could not read and wrong for a ratchet: a
    skipped file is a cycle the ratchet does not see.
    """
    scanned: dict[str, dev_map.ModuleMap] = {}
    errors: list[str] = []
    for rel, mm, err in dev_map._scan_tree(repo, [package]):
        if rel.replace("/", ".").startswith(tuple(e + "." for e in EXCLUDED)):
            continue
        if err is not None:
            errors.append(f"{rel}: {err}")
        else:
            scanned[rel] = mm
    if errors:
        raise ImportGraphError(
            "the import graph would be incomplete: "
            + "; ".join(sorted(errors)[:10])
            + (f" (+{len(errors) - 10} more)" if len(errors) > 10 else ""))
    if not scanned:
        raise ImportGraphError(
            f"no Python module found under {package!r} in {repo!r}; an empty "
            "graph is a broken instrument, not a package without cycles")
    return scanned


class ImportGraphError(RuntimeError):
    """The graph could not be measured completely. Never swallowed."""


def _without_parent_links(edges: dict[str, set[str]]) -> dict[str, set[str]]:
    """Drop ``child -> ancestor`` edges, keeping everything else.

    Only a *strict* ancestor is dropped: ``delfin.agent.foo -> delfin.agent``
    is the package ``__init__`` executing first, not a consumer. A cycle
    among siblings is untouched, and an edge from a package to its own
    submodule (a real import) is untouched.
    """
    return {
        m: {t for t in ts if not m.startswith(t + ".")}
        for m, ts in edges.items()
    }


class ImportGraph:
    """The import-time and all-edge graphs of one package tree.

    ``edges_import_time`` holds only the statements that run when a module is
    first imported; ``edges_all`` adds the deferred ones. Both are keyed by
    module name, the way ``_resolve_imports`` emits them.

    Two artifacts of the resolver are handled here, and they are named
    because each one changes a number a reader will quote:

    * **Self-edges.** ``from delfin.agent import x`` written inside
      ``delfin/agent/__init__.py`` resolves to the module itself. Four such
      edges exist in this tree. A self-loop is not a cycle (it breaks no
      import) and is not fan-out, so it is dropped.
    * **Parent links.** ``from .bar import X`` inside ``delfin.agent.foo``
      resolves to *both* ``delfin.agent.bar`` and ``delfin.agent`` -- the
      package ``__init__``, because importing a submodule does execute the
      parent package first. That effect is real, but it is not a consumer:
      counting it gives ``delfin.agent`` a fan-in of 94, which describes
      ``__init__.py``'s parent role rather than anyone importing it. Measured
      on this tree (2026-12-07): about 230 of 1,826 raw import-time edges
      are parent links, 1,596 remain, and dropping them changes **zero**
      cycle (0 import-time cycles either way; 6 all-edge cycles) -- so the filter
      de-noises fan-in without hiding a cycle, which is the only way it is
      allowed to exist here. ``raw_edges_import_time`` keeps the unfiltered
      graph so that claim stays checkable instead of being taken on trust.
    """

    def __init__(self, repo: str, package: str = PACKAGE):
        self.repo = repo
        self.package = package
        scanned = _parse_tree(repo, package)
        module_to_file = {}
        for mm in scanned.values():
            module_to_file.setdefault(mm.name, mm.rel)
        # No target files: this asks for the graph, not for fan-in of five
        # named modules, and passing an empty set is how the resolver is
        # told so.
        resolved = dev_map._resolve_imports(scanned, module_to_file, set())
        self.module_to_file: dict[str, str] = module_to_file
        self.raw_edges_import_time: dict[str, set[str]] = {
            m: {t for t in ts if t != m}
            for m, ts in resolved["edges_import_time"].items()}
        raw_all = {m: {t for t in ts if t != m}
                   for m, ts in resolved["edges_all"].items()}
        self.edges_import_time = _without_parent_links(
            self.raw_edges_import_time)
        self.edges_all = _without_parent_links(raw_all)
        # A module that imports nothing still exists: fan-in and fan-out are
        # defined for every module in the package, not only for importers.
        for name in module_to_file:
            self.edges_import_time.setdefault(name, set())
            self.edges_all.setdefault(name, set())

    # -- edges -------------------------------------------------------------
    def deferred_edges(self) -> dict[str, set[str]]:
        """Edges that only run when the importing function is called."""
        return {m: self.edges_all[m] - self.edges_import_time[m]
                for m in self.edges_all
                if self.edges_all[m] - self.edges_import_time[m]}

    def fan_out(self, module: str) -> int:
        return len(self.edges_import_time.get(module, ()))

    def fan_in(self, module: str) -> int:
        return self._fan_in.get(module, 0)

    def importers_of(self, module: str) -> list[str]:
        """Modules that import ``module`` at import time, sorted."""
        return sorted(self._fan_in_index.get(module, ()))

    # -- cycles ------------------------------------------------------------
    def cycles(self, edges=None) -> list[tuple[str, ...]]:
        """Every strongly connected component of size > 1, canonicalised.

        Size > 1 is the definition of a cycle that can break an import: a
        module importing itself is a no-op for the interpreter, not a cycle.
        The members are sorted so the set is comparable across runs, and the
        list of cycles is sorted so a diff reads as an added or removed line.
        """
        graph = self.edges_import_time if edges is None else edges
        sccs = dev_map._tarjan_sccs(graph)
        out = [tuple(sorted(c)) for c in sccs if len(c) > 1]
        out.sort()
        return out

    def cycles_involving(self, module: str, edges=None) -> list[tuple[str, ...]]:
        return [c for c in self.cycles(edges) if module in c]

    # -- table -------------------------------------------------------------
    def rows(self) -> list[dict]:
        """One row per module: fan-in, fan-out, and whether it is in a cycle."""
        in_cycle: dict[str, int] = defaultdict(int)
        for c in self.cycles():
            for m in c:
                in_cycle[m] += 1
        deferred = self.deferred_edges()
        fan_in = self._fan_in
        out = []
        for module in sorted(self.module_to_file):
            out.append({
                "module": module,
                "file": self.module_to_file[module],
                "fan_in": fan_in.get(module, 0),
                "fan_out": len(self.edges_import_time.get(module, ())),
                "deferred_out": len(deferred.get(module, ())),
                "cycles": in_cycle.get(module, 0),
            })
        return out

    @property
    def _fan_in_index(self) -> dict[str, set[str]]:
        if not hasattr(self, "_fan_in_cache"):
            index: dict[str, set[str]] = defaultdict(set)
            for importer, targets in self.edges_import_time.items():
                for t in targets:
                    index[t].add(importer)
            self._fan_in_cache = index
        return self._fan_in_cache

    @property
    def _fan_in(self) -> dict[str, int]:
        return {m: len(v) for m, v in self._fan_in_index.items()}


# --------------------------------------------------------------------------
# the ratchet
# --------------------------------------------------------------------------

def format_cycles(cycles) -> list[str]:
    """Canonical text lines for a set of cycles, sorted."""
    return sorted(" ".join(c) for c in cycles)


def parse_fixture(text: str) -> set[tuple[str, ...]]:
    """Read the ratchet fixture: one cycle per line, members space-separated.

    Blank lines and ``#`` comments are ignored. A line with a single member
    is refused rather than read as a one-module cycle, because that is not a
    cycle and the mistake would sit in the file looking valid.
    """
    out: set[tuple[str, ...]] = set()
    for lineno, raw in enumerate(text.splitlines(), start=1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        members = tuple(sorted(line.split()))
        if len(members) < 2:
            raise ValueError(
                f"{FIXTURE_REL}:{lineno}: {line!r} names one module, which "
                "cannot be a cycle")
        out.add(members)
    return out


def read_fixture(repo: str) -> set[tuple[str, ...]]:
    path = os.path.join(repo, FIXTURE_REL)
    with open(path, "r", encoding="utf-8") as fh:
        return parse_fixture(fh.read())


def ratchet_report(graph: ImportGraph, allowed: set[tuple[str, ...]]) -> dict:
    """Compare the measured cycles with the fixture, in both directions.

    ``new`` is the failure that matters: a cycle the fixture does not allow,
    which is a split step that imported back. ``stale`` is the maintenance
    half -- a fixture entry that no longer exists has to be removed, or the
    file stops describing the tree and starts granting permission for a cycle
    that nobody re-measured.

    ``allowed`` is canonicalised before comparing rather than trusted: a
    caller that builds a tuple in another order would otherwise be told that
    the same cycle is both stale and new, which reads as two findings where
    there is one. ``parse_fixture`` already sorts, and the corpus of this
    function is wider than that one caller.
    """
    measured = set(graph.cycles())
    allowed = {tuple(sorted(c)) for c in allowed}
    return {
        "measured": measured,
        "allowed": allowed,
        "new": sorted(measured - allowed),
        "stale": sorted(allowed - measured),
        "touching_api_client": sorted(
            c for c in measured if API_CLIENT in c),
    }
