"""Proof that the C05 move is a pure move.

(1) normalised diff of the moved blocks: blank lines collapsed and relative
    import depth normalised, the original block text equals the new module's
    body text for every moved unit;
(2) ``ast.dump`` of every moved top-level node is identical before and after.

Reads origin/main via ``git show origin/main:delfin/agent/prompt_loader.py``
(a string, no checkout changes) and the working tree for the new module.
"""
from __future__ import annotations

import ast
import difflib
import pathlib
import subprocess
import sys

ORIG = subprocess.run(
    ["git", "show", "origin/main:delfin/agent/prompt_loader.py"],
    capture_output=True, text=True, check=True).stdout
NEW = pathlib.Path("delfin/agent/memory_selection.py").read_text()

NAMES = [
    "_CLOSED_CLASS", "_topical_tokens", "_SUBJECT_SIMILARITY",
    "_RECENCY_TOKENS", "_subject_signature", "_same_subject",
    "_names_a_different_subject", "_created_at", "_supersede_note",
    "_drop_superseded_subjects", "_MEMORY_INDEX_BUDGET_SHARE",
    "_MEMORY_INDEX_MIN_CHARS", "_RELATIVE_RELEVANCE_FLOOR",
    "MEMORY_CONTEXT_HARD_CAP", "_INDEX_POINTER_RE", "_INDEX_COUNT_RE",
    "_pointer_name", "_fit_memory_index", "_filter_memory_index",
]


def _nodes(src: str) -> dict[str, ast.AST]:
    tree = ast.parse(src)
    out: dict[str, ast.AST] = {}
    for n in tree.body:
        if isinstance(n, (ast.FunctionDef, ast.ClassDef)):
            out[n.name] = n
        elif isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name):
                    out[t.id] = n
    return out


def _block(src: str, node: ast.AST) -> list[str]:
    """Source lines of the node, plus its leading comment/blank run."""
    lines = src.splitlines()
    start = node.lineno - 1
    end = node.end_lineno
    # walk back over comment/blank lines that introduce this node
    i = start
    while i > 0 and (lines[i - 1].lstrip().startswith("#") or not lines[i - 1].strip()):
        i -= 1
    return lines[i:end]


def _norm(lines: list[str]) -> list[str]:
    out = []
    for l in lines:
        s = l.rstrip()
        if not s.strip():
            continue
        out.append(s)
    return out


def main() -> int:
    oa, na = _nodes(ORIG), _nodes(NEW)
    ok_ast = True
    ok_diff = True
    for name in NAMES:
        a, b = oa.get(name), na.get(name)
        if a is None or b is None:
            print(f"MISSING {name}: orig={a is not None} new={b is not None}")
            ok_ast = ok_diff = False
            continue
        if ast.dump(a) != ast.dump(b):
            ok_ast = False
            print(f"AST DIFFERS: {name}")
        ob = _norm(_block(ORIG, a))
        nb = _norm(_block(NEW, b))
        if ob != nb:
            ok_diff = False
            print(f"TEXT DIFFERS: {name}")
            for line in list(difflib.unified_diff(ob, nb, "orig", "new"))[:12]:
                print("   ", line)
    print(f"nodes compared: {len(NAMES)}")
    print(f"ast.dump identical: {ok_ast}")
    print(f"normalised diff empty: {ok_diff}")
    if ok_ast and ok_diff:
        print("identical: True")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
