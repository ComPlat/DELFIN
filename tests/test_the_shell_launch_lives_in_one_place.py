"""A shell=True launch has exactly one place in delfin/: contained_run.run_shell.

The rule: every command line interpreted by a shell goes through
``delfin.agent.contained_run.run_shell`` -- which starts the command in its
own session (no controlling terminal), gives it ``/dev/null`` stdin unless
input is given, and ends its whole process group on return, timeout or stop.
A bare ``subprocess.run(..., shell=True)`` or ``subprocess.Popen(...,
shell=True)`` elsewhere gives up all three at once: on the baseline
``repair._apply_command`` blocked a doctor turn with no timeout, and
``status_line.render_status_line``'s timeout ended only ``/bin/sh`` so every
refresh orphaned the command's background children.

This test walks ``delfin/`` with the shared AST cache and reports every call
that passes ``shell=True`` (a literal or a constant) or uses the implicit
shell helpers ``os.system`` / ``os.popen`` / ``subprocess.getoutput`` /
``subprocess.getstatusoutput``. The allow-list holds only the owner, with
its reason. RED on the baseline: the scan reports repair.py and
status_line.py; GREEN on the branch: only the owner remains.

The scanner is fed a planted file in ``tmp_path`` in a control test that is
green on both sides -- a scanner that never finds anything would otherwise
look like a passing guard.
"""

from __future__ import annotations

import ast
import warnings
from pathlib import Path

import _package_ast

REPO = Path(__file__).resolve().parent.parent
PACKAGE = REPO / "delfin"

#: The one place a shell command line is launched, and why it is allowed.
OWNER = "delfin/agent/contained_run.py::run_shell"

#: Sites where a shell launch is kept on purpose. Empty on this branch: both
#: bypasses are fixed by routing them through the owner. A later keeper goes
#: here with its file::function and the reason in one line.
KEEP: dict[str, str] = {}

_IMPLICIT = {
    ("os", "system"), ("os", "popen"),
    ("subprocess", "getoutput"), ("subprocess", "getstatusoutput"),
}

#: Any attribute call that is a shell launch by name, whatever module it is
#: reached through (``asyncio.create_subprocess_shell``).
_SHELL_BY_NAME = frozenset({"create_subprocess_shell"})


def _enclosing_name(tree: ast.Module, lineno: int) -> str:
    """The innermost function/class chain around a line."""
    best = ""

    def walk(node: ast.AST, prefix: str) -> None:
        nonlocal best
        for child in ast.iter_child_nodes(node):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                name = f"{prefix}{child.name}"
                end = getattr(child, "end_lineno", lineno)
                if child.lineno <= lineno <= (end or lineno):
                    best = name
                walk(child, name + ".")
            elif isinstance(child, ast.ClassDef):
                walk(child, f"{prefix}{child.name}.")
            else:
                walk(child, prefix)

    walk(tree, "")
    return best


def _shell_launches(tree: ast.Module, rel: str) -> list[tuple[str, int]]:
    """(qualified site, lineno) for every shell launch in one module tree."""
    found: list[tuple[str, int]] = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        hits = False
        for kw in node.keywords:
            if kw.arg == "shell":
                if isinstance(kw.value, ast.Constant) and kw.value.value:
                    hits = True
                elif not isinstance(kw.value, ast.Constant):
                    # A computed shell flag could be True: fail closed.
                    hits = True
        func = node.func
        if isinstance(func, ast.Attribute):
            base = func.value
            if isinstance(base, ast.Name) and (base.id, func.attr) in _IMPLICIT:
                hits = True
            if func.attr in _SHELL_BY_NAME:
                hits = True
        if not hits:
            continue
        name = _enclosing_name(tree, node.lineno) or "<module>"
        found.append((f"{rel}::{name}", node.lineno))
    return found


def _scan(paths) -> list[tuple[str, int]]:
    hits: list[tuple[str, int]] = []
    for path in paths:
        rel = path.relative_to(REPO).as_posix()
        try:
            tree = _package_ast.parse(path)
        except (SyntaxError, UnicodeDecodeError):
            continue
        hits.extend(_shell_launches(tree, rel))
    return hits


def test_only_the_owner_launches_a_shell():
    allowed = {OWNER, *KEEP}
    offenders = [
        f"{site}:{line}"
        for site, line in _scan(sorted(PACKAGE.rglob("*.py")))
        if site not in allowed
    ]
    assert offenders == [], (
        "a shell=True launch outside contained_run.run_shell "
        "(route it through delfin.agent.contained_run.run_shell):\n"
        + "\n".join(offenders))


def test_the_owner_is_reached_only_through_run_shell_in_contained_run():
    """Inside contained_run.py the one shell=True Popen is run_shell's own."""
    hits = _scan([PACKAGE / "agent" / "contained_run.py"])
    shell_true = [(site, line) for site, line in hits if site == OWNER]
    assert len(shell_true) == 1, hits


def test_the_scanner_finds_a_planted_shell_launch(tmp_path):
    """Control (green on both sides): the scanner sees shell=True, os.system,
    a computed shell flag and the by-name async shell launch."""
    planted = tmp_path / "planted.py"
    planted.write_text(
        "import os, subprocess, asyncio\n"
        "def a():\n"
        "    subprocess.run('x', shell=True)\n"
        "def b():\n"
        "    os.system('y')\n"
        "def c(flag):\n"
        "    subprocess.Popen('z', shell=flag)\n"
        "def d():\n"
        "    asyncio.create_subprocess_shell('w')\n",
        encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = ast.parse(planted.read_text(encoding="utf-8"))
    hits = _shell_launches(tree, "planted.py")
    sites = sorted(site for site, _ in hits)
    assert sites == ["planted.py::a", "planted.py::b", "planted.py::c",
                     "planted.py::d"], hits


def test_the_keeper_allow_list_rows_are_real_and_named():
    """Every KEEP row names a file that exists and carries a reason."""
    for site, reason in KEEP.items():
        path = REPO / site.split("::", 1)[0]
        assert path.exists(), site
        assert len(reason.strip()) >= 10, (site, reason)
