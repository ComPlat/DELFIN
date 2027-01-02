"""Grading one run: the hidden tests on a copy of the final workspace, caged.

The agent's cage never holds the hidden tests. After the agent ends, a copy
of its workspace is made (without ``.git``), and in that copy:

1. every path under ``tests/`` and every path that decides what a test run
   reports (``landcheck.is_config_path``: ``conftest.py`` at any depth,
   pytest's configuration files, ``.pth`` files, ``sitecustomize``) is reset
   to the parent's version, or removed when the parent has none;
2. the task's hidden files are laid over it (``tasks.overlay``);
3. the hidden test files run in the land gate's cage (``land.run_branch_code``:
   no network, a fresh HOME, the rest of the host hidden) under the gate's
   own pytest configuration (``landcheck.harness_pytest_args``), and the
   verdict is the JUnit report written to a directory of the harness's
   (``junit_cases.cases``), never the printed output.

What this does not close: the agent's source code runs during the tests,
and code that detects the grader can fake a result. A passing run that
touched none of the fix's source files is marked ``suspect`` for a person.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

from .cage_paths import hide_roots, remove


def _graded_path(rel: str) -> bool:
    from delfin.agent.swarm.landcheck import is_config_path
    from .tasks import is_test_path
    return is_test_path(rel) or is_config_path(rel)


def _walk(tree: Path):
    for top, dirs, files in os.walk(tree, followlinks=False):
        rel_top = os.path.relpath(top, tree)
        if rel_top == ".":
            dirs[:] = [d for d in dirs if d != ".git"]
        for name in files + [d for d in dirs if os.path.islink(os.path.join(top, d))]:
            rel = os.path.normpath(os.path.join(rel_top, name)).replace(os.sep, "/")
            yield rel


def grading_tree(final_ws: Path, pristine: Path, hidden: Path, dest: Path) -> None:
    """*dest* as the tree the hidden tests run in (see the module)."""
    from .tasks import overlay
    shutil.copytree(final_ws, dest, symlinks=True, ignore=shutil.ignore_patterns(".git"))
    for rel in list(_walk(dest)):
        if _graded_path(rel):
            p = dest / rel
            if p.is_symlink() or p.is_file():
                p.unlink()
    for rel in _walk(pristine):
        if _graded_path(rel):
            src, dst = pristine / rel, dest / rel
            if src.is_symlink() or not src.is_file():
                continue
            if dst.is_dir() and not dst.is_symlink():
                remove(dst)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
    overlay(dest, hidden)


def run_tests(tree: Path, tests, *, python: str, timeout: int = 900) -> tuple[dict, str]:
    """``(cases, line)``: the JUnit state of every case of *tests* run in
    *tree* (``{classname.name: ok|fail|skip}``) and a one-line summary --
    the land self-check's caged run (``landcheck.run_caged``), with the rest
    of the host hidden. A run that is no verdict is ``({}, why)``."""
    from delfin.agent.swarm import landcheck
    from delfin.agent.swarm.branch_cage import CageUnavailable
    try:
        got = landcheck.run_caged(python, tree, tests, tag="compare", limit=timeout,
                                  env={"PYTHONPATH": str(tree), "PIP_NO_INDEX": "1"},
                                  hide=hide_roots())
    except (RuntimeError, CageUnavailable) as exc:
        return {}, f"no verdict: {str(exc)[:300]}"
    counts = {s: sum(1 for v in got.values() if v == s) for s in ("ok", "fail", "skip")}
    return got, f"{counts['ok']} ok, {counts['fail']} fail, {counts['skip']} skip"


def grade(task: dict, final_ws: Path, pristine: Path, hidden: Path, scratch: Path, *,
          python: str, timeout: int = 900) -> dict:
    """The verdict of one run: ``passed`` (every fail-to-pass and
    pass-to-pass case ok), the failing cases, and the summary line."""
    dest = scratch / "grade"
    remove(dest)
    try:
        grading_tree(final_ws, pristine, hidden, dest)
        got, line = run_tests(dest, task["hidden_tests"], python=python, timeout=timeout)
    finally:
        remove(dest)
    want = list(task.get("fail_to_pass") or []) + list(task.get("pass_to_pass") or [])
    bad = sorted(k for k in want if got.get(k) != "ok")
    f2p = task.get("fail_to_pass") or []
    return {"passed": bool(got) and not bad and bool(f2p), "failing": bad[:50],
            "f2p_ok": sum(1 for k in f2p if got.get(k) == "ok"), "f2p_n": len(f2p),
            "line": line}
