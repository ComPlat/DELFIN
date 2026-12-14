"""Rewrite the generated parts of ``docs/ARCHITECTURE_CORE.md``.

The document names symbols and counts; both come from one
:mod:`delfin.agent.dev_map` run, and this module is what puts them there.
It exists so the numbers cannot drift from the measurement: the document
used to carry hand-copied line ranges, and eleven of them had gone stale
while a test that appeared to pin them checked only 18 of 41 citations.

A symbol is cited by NAME and spent as ````name`` in its module`` -- never
by line number and never with a line count. A line number is wrong the
moment anyone inserts a line above it. Measured on this tree, 376 of the
3,154 commits in the month to 2026-12-04 touched one of these five files,
and one blank line at the top of `api_client.py` invalidates 17 of the 18
citations the old span pin could parse. The module-named citation survives
every edit that does not delete the symbol, which is exactly the guarantee
the plan needs.

``delfin-dev map --write-docs`` calls :func:`rewrite_document`. The text
between the markers is replaced; everything outside them is prose a person
wrote and is never touched.
"""
from __future__ import annotations

import os

BEGIN = "<!-- generated: delfin-dev map --write-docs; do not edit by hand -->"
END = "<!-- /generated -->"

DOC_PATH = "docs/ARCHITECTURE_CORE.md"

#: Extraction candidates, in the order the plan proposes them. The mapper
#: measures each one; the plan paragraph is written from the measurement.
#: Step 1 (scrub.py, secret scrubbing) landed on 2026-12-06 and left the
#: list: ``_redact_tool_result`` now lives in delfin/agent/scrub.py, which
#: the mapper does not measure, and ``_scrubbed_bash_env`` stays in
#: api_client only as the call that hands the scrubber the scratch dir.
#: ``_ShellDirWalk`` left the list on 2026-12-12 for shell_walk.py.
CANDIDATES = [
    ("shell_sandbox.py", "bash analysis", [
        "_bash_isolation_argv", "_bash_outside_reads", "_bash_write_targets",
        "_SedBody"]),
    ("permissions.py", "the permission decision", [
        "KitToolPermissions", "_LocalProjectConsent", "_GateRound"]),
    ("messages.py", "message normalisation", [
        "StreamEvent", "_BaseClient", "_content_parts", "_merge_user_rows",
        "_added_lines", "_ends_announcing", "is_continue_request"]),
    ("tool_docs.py", "the doc executor and its gate", [
        "_DocToolExecutor", "_doc_executor"]),
    ("context.py", "assembly and compaction", [
        "_compact_history", "_compaction_status_line", "compact_for_next_role",
        "_capped_context_window"]),
]

#: The gate methods. They are named here because the first version of the
#: plan put the permission decision in step 3 and left these -- about two
#: thousand lines of it -- behind in the executor for step 5.
GATE_METHODS = [
    "_run_permission_gate", "_gate_write_path", "_classifier_second_opinion",
]

#: Chosen so a count is never shown rounded away; see the render below.
MAX_ROWS = 20


def _cell(text: str) -> str:
    return text.replace("|", "\\|")


def _symbol_index(rep: dict) -> dict:
    """``symbol -> (file record, symbol record)`` across the measured files."""
    index = {}
    for f in rep["files"]:
        for sym in f["symbols"]:
            for name in sym["name"].split(", "):
                index.setdefault(name, (f, sym))
        # methods are not top-level symbols; the class record carries them
        for sym in f["symbols"]:
            for m in sym.get("methods", ()):
                index.setdefault(m["name"], (f, m))
    return index


def _count(rec: dict, key: str) -> str:
    role = rec["n_by_role" if key == "all" else key]
    return "%d / %d / %d" % (role["product"], role["tests"], role["scripts"])


def render_blocks(rep: dict) -> str:
    """The generated text: the measured tables, and nothing hand-typed."""
    files = {f["path"]: f for f in rep["files"]}
    index = _symbol_index(rep)
    out: list[str] = [BEGIN, ""]

    # -- 1. the five modules ---------------------------------------------
    out.append("### The five core modules, measured\n")
    out.append("*One run of `delfin-dev map` on this tree. Fan-in is files "
               "that import the module under any spelling (module level, "
               "deferred, alias, relative), split product / tests / scripts.*\n")
    out.append("| module | lines | top-level symbols | functions > 300 L "
               "| fan-in (product / tests / scripts) |")
    out.append("|---|---|---|---|---|")
    for f in rep["files"]:
        fi = f["fan_in"]
        out.append("| `%s` | %d | %d | %d | %d (%d / %d / %d) |"
                   % (f["path"], f["n_lines"], f["n_symbols"],
                      len(f["big_functions"]), fi["n_files"],
                      fi["n_by_role"]["product"], fi["n_by_role"]["tests"],
                      fi["n_by_role"]["scripts"]))
    out.append("")

    # -- 2. the import graph ---------------------------------------------
    edges = rep["graph_edges"]
    it_cycles, all_cycles = rep["cycles"], rep["cycles_all_edges"]
    out.append("### Import graph\n")
    out.append(
        "Edges that run when a module is first imported: **%d**. All edges, "
        "deferred ones (inside a function, a method, a class body or an "
        "`if TYPE_CHECKING:` block) included: **%d**.\n"
        % (edges["import_time"], edges["all"]))
    out.append(
        "Cycles containing one of the five, computed from **import-time "
        "edges only**: **%d**. From all edges: **%d** "
        "(%s).\n"
        % (len(it_cycles), len(all_cycles),
           ", ".join("%d modules" % len(c["members"]) for c in all_cycles)
           or "none"))
    out.append(
        "A deferred import is not a cycle: it is the standard way a cycle is "
        "*broken* (`def f(): from .other import thing`). Counting those "
        "together with the import-time ones produced the earlier claim of a "
        "370-module cycle shared by all five modules, which was an artefact "
        "of the measurement and not a property of the tree. The risk that is "
        "real, and that the extraction must avoid: a NEW module that imports "
        "`api_client` at top level while `api_client` re-exports from it "
        "creates an import-time cycle, because a compatibility re-export IS "
        "an import-time import. Every step below therefore adds the "
        "re-export only after the new module imports nothing from "
        "`api_client`.\n")

    # -- 3. module-level state -------------------------------------------
    out.append("### Module-level state, classified\n")
    out.append(
        "*Not every module-level name is a cache. A `ContextVar` carries "
        "per-thread state, a lock serialises, a singleton is reached into, "
        "and a container literal is only runtime state when something "
        "mutates it -- a lookup table that is never written costs a move "
        "nothing. The `mutated` column is measured by searching the whole "
        "tree for a write to that name (`x[k] = v`, `x = v`, `x.append(..)`, "
        "`global x`, `del x`).*\n")
    out.append("| module | ContextVar | thread-local | lock | singleton "
               "| mutated container | rebound global | constant table "
               "| never-mutated others |")
    out.append("|---|---|---|---|---|---|---|---|---|")
    for f in rep["files"]:
        c = f["state"]["counts"]
        others = sum(v for k, v in c.items() if k in (
            "constant", "instance-constant", "export-list", "annotation-only"))
        out.append("| `%s` | %d | %d | %d | %d | %d | %d | %d | %d |"
                   % (f["path"], c.get("contextvar", 0), c.get("thread-local", 0),
                      c.get("lock", 0), c.get("singleton", 0),
                      c.get("mutable-container", 0), c.get("rebound-global", 0),
                      c.get("constant-table", 0), others))
    out.append("")
    named: list[tuple[str, dict]] = []
    for f in rep["files"]:
        for e in f["state"]["entries"]:
            if e["kind"] in ("contextvar", "thread-local", "lock", "singleton",
                             "mutable-container", "rebound-global"):
                named.append((f["path"], e))
    if named:
        out.append("The names that make a module stateful, with the write "
                   "that proves it (first one the tree holds):\n")
        out.append("| name | kind | module | mutated at |")
        out.append("|---|---|---|---|")
        for path, e in named[:MAX_ROWS]:
            out.append("| `%s` | %s | `%s` | %s |"
                       % (e["name"], e["kind"], path,
                          ", ".join("`%s`" % m for m in (
                              [x for x in e["mutated_at"]
                               if x.rsplit(":", 1)[0] == path]
                              or e["mutated_at"])[:1])
                          or "-"))
        if len(named) > MAX_ROWS:
            out.append("")
            out.append("(%d further stateful names are in the JSON report.)"
                       % (len(named) - MAX_ROWS))
        out.append("")

    # -- 4. biggest symbols ----------------------------------------------
    out.append("### The biggest symbols\n")
    out.append("*Cited by name and list position; the mapper reports the "
               "span, this document deliberately does not print one.*\n")
    for f in rep["files"]:
        big = f["big_functions"][:5]
        if not big:
            continue
        out.append("- `%s`: %s" % (f["path"], ", ".join(
            "`%s` (%d L)" % (b["name"], b["lines"]) for b in big)))
    out.append("")

    # -- 5. extraction candidates, with the numbers a move needs ---------
    out.append("### Extraction candidates, with what a move would cost\n")
    out.append(
        "*Fan-in per symbol: files that name it in an import, files that "
        "reach it as an attribute of an imported module (`ac.X`). Patch "
        "count is how many test files "
        "patch the symbol on its module path; see the monkeypatch rule "
        "below.\n")
    patchers = {}
    for f in rep["files"]:
        files = set()
        for sf in f["symbol_fan_in"].values():
            files.update(sf.get("patched_by_tests") or [])
        patchers[f["path"]] = len(files)
    out.append(
        "Test files that patch ANY private attribute on each module, which "
        "is the population the monkeypatch rule below applies to: %s.\n"
        % ", ".join("`%s` %d" % (k.rsplit("/", 1)[-1], v)
                    for k, v in patchers.items()))
    out.append("| module | symbol | import (P/T/S) | attribute (P/T/S) "
               "| patched by (test files) |")
    out.append("|---|---|---|---|---|")
    for _mod, _label, names in CANDIDATES:
        for name in names:
            hit = index.get(name)
            if not hit:
                out.append("| - | `%s` | **not found** | | |" % name)
                continue
            f, _sym = hit
            sf = f["symbol_fan_in"].get(name) or {}
            patched = len(set(sf.get("patched_by_tests") or []))
            out.append("| `%s` | `%s` | %s | %s | %d |"
                       % (f["path"], name,
                          _role_cell(sf.get("n_named_by_role")),
                          _role_cell(sf.get("n_attribute_by_role")),
                          patched))
    out.append("")

    # -- 6. the gate -----------------------------------------------------
    out.append("### The permission gate lives in the executor, not in "
               "`KitToolPermissions`\n")
    guard = [index.get(m) for m in GATE_METHODS]
    found = [(m, h) for m, h in zip(GATE_METHODS, guard) if h]
    if found:
        total = 0
        out.append("| gate method | held by | lines |")
        out.append("|---|---|---|")
        for name, (f, sym) in found:
            owner = _owner_of(f, name)
            total += sym.get("lines", 0)
            out.append("| `%s` | `%s` (%s) | %d |"
                       % (name, owner, f["path"], sym.get("lines", 0)))
        out.append("")
        out.append(
            "Those %d lines are the decision itself, and they sit in "
            "`_DocToolExecutor`, not in `KitToolPermissions` (%d L). A step "
            "that moves only `KitToolPermissions` moves the tables and leaves "
            "the gate behind. The permission step must move these methods "
            "too, or it is not the permission step.\n"
            % (total, _span_lines(index, "KitToolPermissions")))
    else:
        out.append("The gate methods named here were not found; the plan is "
                   "stale and must be re-derived.\n")

    # -- 7. the rule a move must obey ------------------------------------
    out.append("### The rule every move obeys\n")
    out.append(
        "1. **A compatibility re-export is not enough for a patch.** A "
        "`from new import X` in the old module keeps *callers* working, but a "
        "test that patches the old module's attribute stops taking effect "
        "silently: the function now resolves `X` in its own module globals, "
        "and the patched value in `api_client` is never read. So a step "
        "moves the patches with the code -- `patch(\"new.module.X\")` -- and "
        "carries a test asserting the patch still bites (patch the new "
        "location, call through the old public entry, assert the patched "
        "value was used). On this tree `_bash_isolation_argv` is patched "
        "from %d test files and `_landlock_functional` from %d, so this is "
        "not a corner case.\n"
        % (_patched(index, "_bash_isolation_argv"),
           _patched(index, "_landlock_functional")))
    out.append(
        "2. **A re-export must not import back.** The new module imports "
        "nothing from `api_client`; the old one imports from the new. The "
        "reverse is an import-time cycle (measured: import-time cycles "
        "containing these five are %d today).\n" % len(it_cycles))
    out.append(
        "3. **Patch where it is looked up.** State moved with a function "
        "(a `ContextVar`, a lock, a singleton) moves too, and the test that "
        "patched the old module is rewritten with it.\n")
    out.append(END)
    return "\n".join(out) + "\n"


def _patched(index: dict, name: str) -> int:
    """How many test files patch ``name`` on its module path (0: not found)."""
    hit = index.get(name)
    if not hit:
        return 0
    sf = hit[0]["symbol_fan_in"].get(name) or {}
    return len(set(sf.get("patched_by_tests") or []))


def _span_lines(index: dict, name: str) -> int:
    hit = index.get(name)
    return hit[1].get("lines", 0) if hit else 0


def _owner_of(f: dict, method: str) -> str:
    for sym in f["symbols"]:
        for m in sym.get("methods", ()):
            if m["name"] == method:
                return sym["name"]
    return "?"


def _role_cell(rec: dict | None) -> str:
    if not rec:
        return "-"
    return "%d / %d / %d" % (rec["product"], rec["tests"], rec["scripts"])


def rewrite_document(repo: str, rep: dict, path: str = DOC_PATH):
    """Replace the generated block of *path*. Returns ``(changed, path)``."""
    full = os.path.join(repo, path)
    with open(full, "r", encoding="utf-8") as fh:
        text = fh.read()
    block = render_blocks(rep)
    if BEGIN in text and END in text:
        head, rest = text.split(BEGIN, 1)
        _old, tail = rest.split(END, 1)
        new_text = head + block + tail.lstrip("\n")
    else:
        new_text = text.rstrip("\n") + "\n\n" + block
    if new_text == text:
        return False, path
    with open(full, "w", encoding="utf-8") as fh:
        fh.write(new_text)
    return True, path
