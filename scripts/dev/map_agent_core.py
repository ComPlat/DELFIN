#!/usr/bin/env python3
"""map_agent_core.py — read-only structural map of the DELFIN agent core.

Part of the core-decomposition effort (user decision 2026-12-03): before
anything is extracted out of the giant agent-core modules, measure what is
actually in them. This script MEASURES ONLY; it never edits, imports, or
executes the code it maps (it parses the files with ``ast`` and reads git
history with read-only ``git log`` / ``git show`` invocations).

For each target module (default: the five agent-core files) it reports:

* every top-level symbol (class / function / async function / module-level
  assignment) with its size, decorators, and - for classes - a method
  summary;
* functions longer than a threshold (default 300 lines), wherever they are
  (top level or inside a class);
* module-level mutable state (dict/list/set literals or factory calls) plus
  every name mutated through a ``global`` statement;
* the import graph among all parsed repository modules (module-level and
  function-level edges tracked separately) with strongly connected
  components (cycles) that contain a target;
* fan-in: which repository modules import each target (and which names),
  plus an approximate per-symbol use count (token occurrences);
* fan-out: what each target imports;
* git co-change: commits touching two or more targets, and - per file -
  which symbol regions changed in the same commits (hunk-range overlap in
  historical revision space, so the mapping to current line numbers is
  approximate; it is a hotspot ranking, not an exact ledger).

Output: a JSON report (complete, machine-readable) and/or a markdown
report. The markdown symbol/function/mutable tables are NOT truncated -
every entry in the JSON gets a row; a test asserts this equality. The
importer-name column and the same-file co-change pair list ARE capped
(names per importer row: 20; pairs per file: 30) and say so in the JSON.

Usage (at least one of --json/--markdown; '-' means stdout):
    python scripts/dev/map_agent_core.py --json scratch/map.json
    python scripts/dev/map_agent_core.py --files delfin/agent/engine.py \
        --json - --markdown -
    python scripts/dev/map_agent_core.py --no-git              # skip git stage

Exit codes: 0 ok, 2 bad usage / missing target file.
"""

from __future__ import annotations

import argparse
import ast
import io
import json
import os
import re
import subprocess
import sys
from collections import defaultdict

# The five agent-core modules named by the decomposition brief.
DEFAULT_FILES = [
    "delfin/agent/api_client.py",
    "delfin/agent/engine.py",
    "delfin/agent/cli.py",
    "delfin/agent/repl.py",
    "delfin/agent/subagents.py",
]

# Directories scanned (recursively) for importer analysis and the import
# graph. scripts/ is scanned too so development tooling shows as a caller.
SCAN_DIRS = ["delfin", "tests", "scripts"]

MUTABLE_CALLS = {
    "dict", "list", "set", "defaultdict", "OrderedDict", "Counter",
    "deque", "ChainMap", "WeakKeyDictionary", "WeakValueDictionary",
    "list", "collections.defaultdict", "collections.OrderedDict",
    "collections.Counter", "collections.deque", "dict.fromkeys",
}


def repo_root() -> str:
    """Repository root inferred from this script's location."""
    return os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def module_name(rel_path: str) -> str:
    """delfin/agent/engine.py -> delfin.agent.engine (packages included)."""
    no_ext = rel_path[:-3] if rel_path.endswith(".py") else rel_path
    parts = no_ext.split("/")
    if parts[-1] == "__init__":
        parts = parts[:-1]
    return ".".join(parts)


class ModuleMap:
    """AST facts for one repository file."""

    def __init__(self, rel_path: str, source: str):
        self.rel = rel_path
        self.name = module_name(rel_path)
        self.source_lines = source.splitlines()
        self.tree = ast.parse(source, filename=rel_path)
        self.symbols = []          # top-level symbol records
        self.big_functions = []    # >threshold anywhere (set later)
        self.mutable_state = []    # module-level mutables + global names
        self.globals_used = set()  # names appearing in any `global` stmt
        self.imports = []          # (target_module, level_str, [names])
        self._scan()

    # -- import edges -----------------------------------------------------
    def _scan(self):
        mod = self.tree.body
        for node in ast.walk(self.tree):
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                level = "module" if any(node is child for child in mod) else "nested"
                target, names = self._resolve_import(node)
                if target:
                    self.imports.append((target, level, names))
            elif isinstance(node, ast.Global):
                self.globals_used.update(node.names)

    def _resolve_import(self, node):
        if isinstance(node, ast.Import):
            return None, []  # plain `import x.y` handled by caller fallback
        if not isinstance(node, ast.ImportFrom):
            return None, []
        if node.level:  # relative import: resolve against this file's package
            pkg_parts = self.rel.split("/")[:-1]
            if node.level > 1:
                pkg_parts = pkg_parts[: len(pkg_parts) - (node.level - 1)]
            base = ".".join(pkg_parts)
            target = f"{base}.{node.module}" if node.module else base
        else:
            target = node.module or ""
        names = [a.asname or a.name for a in node.names]
        return target, names

    # -- top-level symbols -------------------------------------------------
    def collect_symbols(self):
        out = []
        for node in self.tree.body:
            for item in self._symbols_from(node):
                out.append(item)
        self.symbols = out
        return out

    def _symbols_from(self, node):
        """Top-level statements, unwrapping module-level if/try wrappers."""
        kind = type(node).__name__
        if isinstance(node, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            rec = self._symbol_record(node)
            if isinstance(node, ast.ClassDef):
                rec["methods"] = [
                    {"name": c.name, "lineno": c.lineno,
                     "lines": (c.end_lineno or c.lineno) - c.lineno + 1}
                    for c in node.body
                    if isinstance(c, (ast.FunctionDef, ast.AsyncFunctionDef))
                ]
            return [rec]
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            return [self._assign_record(node)]
        if isinstance(node, (ast.If, ast.Try)):
            # module-level conditionals (platform shims, optional deps) still
            # define module attributes; unwrap them so nothing is invisible.
            out = []
            for child in node.body + getattr(node, "orelse", []) + getattr(node, "handlers", []):
                if isinstance(child, (ast.Assign, ast.AnnAssign, ast.Import,
                                      ast.ImportFrom, ast.FunctionDef,
                                      ast.AsyncFunctionDef, ast.ClassDef)):
                    out.extend(self._symbols_from(child))
            return out
        del kind
        return []

    def _symbol_record(self, node):
        end = getattr(node, "end_lineno", None) or node.lineno
        rec = {
            "kind": ("class" if isinstance(node, ast.ClassDef)
                     else "async_function" if isinstance(node, ast.AsyncFunctionDef)
                     else "function"),
            "name": node.name,
            "lineno": node.lineno,
            "end_lineno": end,
            "lines": end - node.lineno + 1,
            "decorators": [_expr_name(d) for d in node.decorator_list],
        }
        return rec

    def _assign_record(self, node):
        targets = [node.target] if isinstance(node, ast.AnnAssign) else node.targets
        names = []
        for t in targets:
            if isinstance(t, ast.Name):
                names.append(t.id)
            elif isinstance(t, (ast.Tuple, ast.List)):
                names.extend(e.id for e in t.elts if isinstance(e, ast.Name))
        value = getattr(node, "value", None)
        rec = {
            "kind": "assignment",
            "name": ", ".join(names) if names else "<target>",
            "lineno": node.lineno,
            "end_lineno": node.end_lineno or node.lineno,
            "lines": (node.end_lineno or node.lineno) - node.lineno + 1,
            "decorators": [],
            "value_kind": _expr_name(value) if value is not None else None,
        }
        return rec

    # -- mutable module state ---------------------------------------------
    def collect_mutable_state(self):
        out = []
        for node in self.tree.body:
            assigns = []
            if isinstance(node, (ast.Assign, ast.AnnAssign)):
                assigns = [node]
            elif isinstance(node, (ast.If, ast.Try)):
                for child in node.body + getattr(node, "orelse", []):
                    if isinstance(child, (ast.Assign, ast.AnnAssign)):
                        assigns.append(child)
            for a in assigns:
                if not _is_mutable_value(getattr(a, "value", None)):
                    continue
                names = []
                targets = [a.target] if isinstance(a, ast.AnnAssign) else a.targets
                for t in targets:
                    if isinstance(t, ast.Name):
                        names.append(t.id)
                    elif isinstance(t, (ast.Tuple, ast.List)):
                        names.extend(e.id for e in t.elts if isinstance(e, ast.Name))
                for n in names:
                    out.append({
                        "name": n, "lineno": a.lineno,
                        "value_kind": _expr_name(a.value),
                        "UPPER_CASE": n.isupper(),
                    })
        for g in sorted(self.globals_used):
            out.append({"name": g, "lineno": None, "value_kind": "global-stmt",
                        "UPPER_CASE": g.isupper()})
        self.mutable_state = out
        return out


def _expr_name(node):
    if node is None:
        return None
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Attribute):
        return f"{_expr_name(node.value)}.{node.attr}"
    if isinstance(node, ast.Call):
        return f"{_expr_name(node.func)}()"
    if isinstance(node, ast.Constant):
        return repr(node.value)[:40]
    return type(node).__name__


def _is_mutable_value(value):
    if value is None:
        return False
    if isinstance(value, (ast.Dict, ast.List, ast.Set, ast.DictComp,
                          ast.ListComp, ast.SetComp)):
        return True
    if isinstance(value, ast.Call):
        return _expr_name(value) in {m + "()" for m in MUTABLE_CALLS}
    return False


# --------------------------------------------------------------------------
# git history stage (read-only)
# --------------------------------------------------------------------------

def _git(repo, args):
    return subprocess.run(["git", *args], cwd=repo, capture_output=True,
                          text=True, check=False)


def git_commits_touching(repo, rel_path, max_commits):
    res = _git(repo, ["log", "--format=%H", f"-n{max_commits}", "--", rel_path])
    if res.returncode != 0:
        return []
    return res.stdout.split()


def git_hunks(repo, rel_path, max_commits):
    """[(sha, [(start, end), ...])] newest-first, from --unified=0 hunks.

    Hunk ranges are in the file's line space at that revision, so mapping
    them onto current symbol spans is approximate (hotspot ranking).
    """
    res = _git(repo, ["log", f"-n{max_commits}", "--format=%x00%H",
                      "--unified=0", "--", rel_path])
    if res.returncode != 0:
        return []
    out = []
    for chunk in res.stdout.split("\0"):
        if not chunk.strip():
            continue
        lines = chunk.splitlines()
        sha = lines[0].strip()
        ranges = []
        for ln in lines:
            m = re.match(r"@@ -\d+(?:,(\d+))? \+\d+(?:,\d+)? @@", ln)
            if m:
                start_line = re.match(r"@@ -(\d+)", ln)
                start = int(start_line.group(1))
                count = int(m.group(1) or "1")
                ranges.append((start, start + max(count, 1) - 1))
        out.append((sha, ranges))
    return out


def git_dates(repo, shas):
    if not shas:
        return {}
    res = _git(repo, ["show", "-s", "--date=short", "--format=%H %ad",
                      *shas])
    dates = {}
    if res.returncode == 0:
        for ln in res.stdout.splitlines():
            parts = ln.split(" ", 1)
            if len(parts) == 2:
                dates[parts[0]] = parts[1]
    return dates


# --------------------------------------------------------------------------
# report assembly
# --------------------------------------------------------------------------

def build_report(files, repo, big_threshold, max_commits, use_git=True,
                 scan_dirs=SCAN_DIRS):
    """Measure the target files; returns the report dict (pure read-only)."""
    targets = []
    for rel in files:
        path = os.path.join(repo, rel)
        if not os.path.isfile(path):
            raise FileNotFoundError(rel)
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            src = fh.read()
        targets.append(ModuleMap(rel, src))

    # Parse every scanned module once for the import graph / fan-in.
    scanned = {}
    parse_errors = []
    target_modules = {t.name: t for t in targets}
    for d in scan_dirs:
        base = os.path.join(repo, d)
        for root, _dirs, names in os.walk(base):
            for n in names:
                if not n.endswith(".py"):
                    continue
                full = os.path.join(root, n)
                rel = os.path.relpath(full, repo).replace(os.sep, "/")
                try:
                    with open(full, "r", encoding="utf-8", errors="replace") as fh:
                        scanned[rel] = ModuleMap(rel, fh.read())
                except SyntaxError as exc:
                    parse_errors.append({"file": rel, "error": str(exc)})
    for i, t in enumerate(targets):  # reuse the scanned object so symbol
        t = scanned.setdefault(t.rel, t)  # collection lands on the target
        targets[i] = t

    # normalise plain `import x.y[.z]` edges (Import nodes carry dotted names)
    for mm in scanned.values():
        for node in ast.walk(mm.tree):
            if isinstance(node, ast.Import):
                level = "module" if any(node is c for c in mm.tree.body) else "nested"
                for a in node.names:
                    mm.imports.append((a.name, level, [a.asname or a.name.split(".")[0]]))

    module_to_file = {mm.name: mm.rel for mm in scanned.values()}

    def resolve(target_mod, names=(), as_package_child=True):
        """module dotted name -> scanned file(s) it names.

        `from pkg import thing` names pkg's __init__ (if any) plus the
        submodule pkg.thing (if one exists) - NOT every module under pkg.
        """
        hits = set()
        exact = module_to_file.get(target_mod)
        if exact:
            hits.add(exact)
        if as_package_child:
            for nm in names:
                child = module_to_file.get(f"{target_mod}.{nm}")
                if child:
                    hits.add(child)
        return hits

    # fan-in / fan-out between files
    fan_in = defaultdict(list)   # target rel -> [{importer, level, names}]
    edges = defaultdict(set)     # module -> set(module) for cycle graph
    target_rels = {t.rel for t in targets}
    for mm in scanned.values():
        if mm.rel in target_rels:
            mm.collect_symbols()
            mm.collect_mutable_state()
        for (tgt_mod, level, names) in mm.imports:
            for hit in resolve(tgt_mod, names):
                if hit == mm.rel:
                    continue
                edges[mm.name].add(module_name(hit))
                if hit in target_rels:
                    fan_in[hit].append({"importer": mm.rel, "level": level,
                                        "names": names})

    # per-symbol fan-in for target modules
    symbol_fan_in = {}
    for t in targets:
        per_symbol = {}
        importers = {}
        for entry in fan_in.get(t.rel, []):
            for nm in entry["names"]:
                importers.setdefault(nm, []).append(entry["importer"])
        for sym in t.symbols:
            first = sym["name"].split(", ")[0]
            imps = sorted(set(importers.get(first, [])))
            per_symbol[sym["name"]] = imps
        symbol_fan_in[t.rel] = per_symbol

    # approximate token-use counts (name appears in another file at all)
    use_counts = {}
    for t in targets:
        counts = {}
        syms = [s["name"].split(", ")[0] for s in t.symbols
                if not s["name"].startswith("_")]
        pat = re.compile(r"\b(%s)\b" % "|".join(map(re.escape, syms))) if syms else None
        if pat:
            counts = {s: 0 for s in syms}
            for rel, mm in scanned.items():
                if rel == t.rel:
                    continue
                found = set(pat.findall("\n".join(mm.source_lines)))
                for s in found:
                    counts[s] = counts.get(s, 0) + 1
        use_counts[t.rel] = counts

    # cycles (SCCs over every scanned module; report those containing a target)
    sccs = _tarjan_sccs(edges)
    target_names = {module_name(t.rel) for t in targets}
    cycles = [{"members": sorted(c),
               "contains_target": sorted(target_names & set(c))}
              for c in sccs if len(c) > 1 and target_names & set(c)]
    cycles.sort(key=lambda c: -len(c["members"]))

    # big functions anywhere
    for t in targets:
        t.big_functions = []
        for node in ast.walk(t.tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                end = getattr(node, "end_lineno", None) or node.lineno
                if end - node.lineno + 1 > big_threshold:
                    t.big_functions.append({"name": node.name,
                                            "lineno": node.lineno,
                                            "lines": end - node.lineno + 1})
        t.big_functions.sort(key=lambda r: -r["lines"])

    report = {
        "schema": "delfin-core-map/1",
        "repo": "delfin",
        "big_function_threshold": big_threshold,
        "files": [_file_record(t, fan_in, symbol_fan_in, use_counts,
                               scanned, edges, resolve) for t in targets],
        "cycles": cycles,
        "n_modules_scanned": len(scanned),
        "parse_errors": parse_errors,
    }

    if use_git:
        _add_git_stage(repo, targets, report, max_commits)
    else:
        report["git"] = {"enabled": False}
    return report


def _file_record(t, fan_in, symbol_fan_in, use_counts, scanned, edges, resolve):
    fan_in_entries = {}
    for e in fan_in.get(t.rel, []):
        fan_in_entries.setdefault(e["importer"], {"level": e["level"],
                                                  "names": []})
        fan_in_entries[e["importer"]]["names"].extend(e["names"])
    deps = sorted({module_name(h) for (m, lvl, ns) in t.imports
                   for h in resolve(m, ns)})
    # module-level (top-level import statement) edges, resolved the same
    # way as deps; an import naming no scanned file keeps its dotted name
    # so third-party and out-of-scan edges stay visible.
    top_level_edges = sorted({module_name(h) if h else m
                              for (m, lvl, ns) in t.imports if lvl == "module"
                              for h in (resolve(m, ns) or {None})})
    return {
        "path": t.rel,
        "module": t.name,
        "n_lines": len(t.source_lines),
        "n_symbols": len(t.symbols),
        "n_classes": sum(1 for s in t.symbols if s["kind"] == "class"),
        "n_functions": sum(1 for s in t.symbols
                           if s["kind"] in ("function", "async_function")),
        "n_assignments": sum(1 for s in t.symbols if s["kind"] == "assignment"),
        "symbols": t.symbols,
        "big_functions": t.big_functions,
        "mutable_state": t.mutable_state,
        "fan_in": fan_in_entries,
        "n_fan_in": len(fan_in_entries),
        "symbol_fan_in": symbol_fan_in.get(t.rel, {}),
        "symbol_use_files": use_counts.get(t.rel, {}),
        "imports_targets_module_level": top_level_edges,
        "imports_all": deps,
    }


def _tarjan_sccs(graph):
    index_counter = [0]
    stack, lowlink, index, on_stack = [], {}, {}, set()
    out = []

    def strongconnect(v):
        work = [(v, iter(graph.get(v, ())))]
        index[v] = lowlink[v] = index_counter[0]
        index_counter[0] += 1
        stack.append(v)
        on_stack.add(v)
        while work:
            node, it = work[-1]
            advanced = False
            for w in it:
                if w not in index:
                    index[w] = lowlink[w] = index_counter[0]
                    index_counter[0] += 1
                    stack.append(w)
                    on_stack.add(w)
                    work.append((w, iter(graph.get(w, ()))))
                    advanced = True
                    break
                elif w in on_stack:
                    lowlink[node] = min(lowlink[node], index[w])
            if advanced:
                continue
            work.pop()
            if work:
                parent = work[-1][0]
                lowlink[parent] = min(lowlink[parent], lowlink[node])
            if lowlink[node] == index[node]:
                comp = []
                while True:
                    w = stack.pop()
                    on_stack.discard(w)
                    comp.append(w)
                    if w == node:
                        break
                out.append(comp)

    for v in list(graph):
        if v not in index:
            strongconnect(v)
    return out


def _add_git_stage(repo, targets, report, max_commits):
    commit_sets = {}
    hunk_map = {}
    for t in targets:
        shas = git_commits_touching(repo, t.rel, max_commits)
        commit_sets[t.rel] = set(shas)
        hunk_map[t.rel] = git_hunks(repo, t.rel, max_commits)

    # pairwise commit-level co-change
    pairs = []
    paths = [t.rel for t in targets]
    for i, a in enumerate(paths):
        for b in paths[i + 1:]:
            both = commit_sets[a] & commit_sets[b]
            pairs.append({
                "a": a, "b": b,
                "commits_a": len(commit_sets[a]),
                "commits_b": len(commit_sets[b]),
                "commits_both": len(both),
                "pct_of_a": round(100.0 * len(both) / len(commit_sets[a]), 1)
                             if commit_sets[a] else 0.0,
                "pct_of_b": round(100.0 * len(both) / len(commit_sets[b]), 1)
                             if commit_sets[b] else 0.0,
            })
    pairs.sort(key=lambda p: -p["commits_both"])

    # per-symbol region touch counts + same-file co-change symbol pairs
    per_file = {}
    for t in targets:
        hunks = hunk_map[t.rel]
        shas = [s for s, _ in hunks]
        dates = git_dates(repo, shas[:400])
        spans = []
        for s in t.symbols:
            if s["kind"] == "assignment":
                continue
            spans.append((s["name"], s["lineno"], s["end_lineno"]))
        touches = defaultdict(set)
        for sha, ranges in hunks:
            for (name, lo, hi) in spans:
                for (hs, he) in ranges:
                    if hs <= hi and he >= lo:
                        touches[name].add(sha)
                        break
        sym_recs = {}
        for (name, lo, hi) in spans:
            cset = touches.get(name, set())
            last = next((dates[s] for s in shas
                         if s in cset and s in dates), None)
            sym_recs[name] = {"commits": len(cset), "last": last}
        # same-file symbol pairs changed together (top 30)
        co = defaultdict(int)
        for sha, ranges in hunks:
            hit = [name for (name, lo, hi) in spans
                   if any(hs <= hi and he >= lo for (hs, he) in ranges)]
            for i2 in range(len(hit)):
                for j2 in range(i2 + 1, len(hit)):
                    co[(hit[i2], hit[j2])] += 1
        top_pairs = [{"a": a, "b": b, "commits": n}
                     for (a, b), n in sorted(co.items(), key=lambda kv: -kv[1])[:30]]
        per_file[t.rel] = {
            "commits_total": len(hunks),
            "symbol_commits": sym_recs,
            "top_same_file_cochange_pairs": top_pairs,
        }
    report["git"] = {
        "enabled": True,
        "max_commits_per_file": max_commits,
        "note": "hunk ranges are historical-revision line spaces; region "
                "mapping is approximate (hotspot ranking, not a ledger)",
        "pairwise_commit_cochange": pairs,
        "per_file": per_file,
    }


# --------------------------------------------------------------------------
# markdown rendering (NO truncation: one row per JSON entry)
# --------------------------------------------------------------------------

def render_markdown(rep):
    buf = io.StringIO()
    w = buf.write
    w("# Agent core map (generated by scripts/dev/map_agent_core.py)\n\n")
    w("Big-function threshold: %d lines. Modules scanned for callers: %d.\n\n"
      % (rep["big_function_threshold"], rep["n_modules_scanned"]))
    w("## File overview\n\n")
    w("| file | lines | symbols | classes | functions | assign | big>thr | mutable | fan-in |\n")
    w("|---|---|---|---|---|---|---|---|---|\n")
    for f in rep["files"]:
        w("| %s | %d | %d | %d | %d | %d | %d | %d | %d |\n" % (
            f["path"], f["n_lines"], f["n_symbols"], f["n_classes"],
            f["n_functions"], f["n_assignments"], len(f["big_functions"]),
            len(f["mutable_state"]), f["n_fan_in"]))

    for f in rep["files"]:
        w("\n## %s\n\n" % f["path"])
        w("### Top-level symbols (%d)\n\n" % f["n_symbols"])
        w("| symbol | kind | lines | at | fan-in files | uses outside |\n")
        w("|---|---|---|---|---|---|\n")
        for s in f["symbols"]:
            name = s["name"].split(", ")[0]
            fan = f["symbol_fan_in"].get(s["name"], [])
            uses = f["symbol_use_files"].get(name, 0)
            w("| %s | %s | %d | %d-%d | %d | %d |\n" % (
                s["name"], s["kind"], s["lines"], s["lineno"],
                s["end_lineno"], len(fan), uses))
        w("\n### Functions over %d lines (%d)\n\n" % (
            rep["big_function_threshold"], len(f["big_functions"])))
        w("| function | lines | at |\n|---|---|---|\n")
        for b in f["big_functions"]:
            w("| %s | %d | %d |\n" % (b["name"], b["lines"], b["lineno"]))
        w("\n### Module-level mutable state (%d)\n\n" % len(f["mutable_state"]))
        w("| name | value | line |\n|---|---|---|\n")
        for m in f["mutable_state"]:
            w("| %s | %s | %s |\n" % (m["name"], m["value_kind"],
                                      m["lineno"] if m["lineno"] else "global-stmt"))
        w("\n### Imported by (%d importers)\n\n" % f["n_fan_in"])
        w("| importer | level | names |\n|---|---|---|\n")
        for imp in sorted(f["fan_in"]):
            info = f["fan_in"][imp]
            w("| %s | %s | %s |\n" % (imp, info["level"],
                                      ", ".join(sorted(set(info["names"]))[:20])))

    w("\n## Import cycles (SCCs containing a target)\n\n")
    if not rep["cycles"]:
        w("none found among the parsed modules.\n")
    for c in rep["cycles"]:
        w("- %d modules (targets: %s): %s\n" % (
            len(c["members"]), ", ".join(c["contains_target"]),
            ", ".join(c["members"])))

    w("\n## Git co-change\n\n")
    if rep["git"].get("enabled"):
        g = rep["git"]
        w("Commit-level, up to %d commits per file.\n\n" % g["max_commits_per_file"])
        w("| file a | file b | both | % of a | % of b |\n|---|---|---|---|---|\n")
        for p in g["pairwise_commit_cochange"]:
            w("| %s | %s | %d | %.1f%% | %.1f%% |\n" % (
                p["a"], p["b"], p["commits_both"], p["pct_of_a"], p["pct_of_b"]))
        w("\nPer-file region detail and same-file co-change pairs are in the "
          "JSON report (`git.per_file`).\n")
    else:
        w("git stage disabled (--no-git).\n")
    if rep["parse_errors"]:
        w("\n## Parse errors (%d)\n\n" % len(rep["parse_errors"]))
        for e in rep["parse_errors"]:
            w("- %s: %s\n" % (e["file"], e["error"]))
    return buf.getvalue()


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--files", nargs="*", default=DEFAULT_FILES,
                    help="target files, repo-relative (default: agent core)")
    ap.add_argument("--repo", default=None, help="repository root (default: derived)")
    ap.add_argument("--json", default=None, metavar="PATH",
                    help="write JSON report to PATH ('-' = stdout)")
    ap.add_argument("--markdown", default=None, metavar="PATH",
                    help="write markdown report to PATH ('-' = stdout)")
    ap.add_argument("--big-threshold", type=int, default=300)
    ap.add_argument("--max-commits", type=int, default=1500)
    ap.add_argument("--no-git", action="store_true", help="skip git stage")
    ap.add_argument("--scan-dirs", nargs="*", default=SCAN_DIRS)
    args = ap.parse_args(argv)

    repo = os.path.abspath(args.repo or repo_root())
    try:
        rep = build_report(args.files, repo, args.big_threshold,
                           args.max_commits, use_git=not args.no_git,
                           scan_dirs=args.scan_dirs)
    except FileNotFoundError as exc:
        print("error: target file not found: %s" % exc, file=sys.stderr)
        return 2
    text = json.dumps(rep, indent=1, sort_keys=True)
    if args.json == "-":
        print(text)
    elif args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            fh.write(text)
    md = render_markdown(rep)
    if args.markdown == "-":
        print(md)
    elif args.markdown:
        with open(args.markdown, "w", encoding="utf-8") as fh:
            fh.write(md)
    if not (args.json or args.markdown):
        print("wrote nothing: pass --json and/or --markdown (use '-' for stdout)")
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
