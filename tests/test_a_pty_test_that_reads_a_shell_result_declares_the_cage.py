"""A pty test that reads a shell result carries the sandbox precondition.

``tests/test_the_terminal_on_a_real_pty.py`` drives the real front door
through a real pty, and two of its tests read the *output of a command* off
the screen.  On a host where a caged command is refused -- measured
2026-12-08 on a workstation whose ``sandbox_is_functional()`` is False with
"seccomp filter: Device or resource busy" -- the screen holds the refusal
instead, and both failed: ``2 failed`` where this machine may only claim the
cage works when it does.

That is a machine binding, not a defect, so the file's own `conftest` guard
(``requires_a_working_sandbox``, the mechanism every other caged test uses)
is the fix.  This file pins the guard onto the two tests, so a later edit that
drops the decorator -- or adds a third test that reads a shell result without
it -- fails here on every machine, with or without a working sandbox.

The check is static on purpose.  Running the pty suite needs pexpect and 60
seconds and a model stand-in; what has to be true is that the precondition is
declared, and that is a property of the file, which reads the same everywhere.
"""

from __future__ import annotations

import ast
import pathlib

_TESTS = pathlib.Path(__file__).resolve().parent
_PTY = _TESTS / "test_the_terminal_on_a_real_pty.py"

#: The two tests that read a shell result off the screen, so need the cage to
#: have produced one.
_NEEDS_THE_CAGE = frozenset({
    "test_a_long_shell_result_shows_its_last_lines",
    "test_a_result_cut_for_display_says_so_and_shows_its_head",
})


def _functions() -> dict:
    tree = ast.parse(_PTY.read_text(encoding="utf-8"), filename=str(_PTY))
    return {node.name: node for node in tree.body
            if isinstance(node, ast.FunctionDef)}


def _guards(fn: ast.FunctionDef) -> bool:
    for decorator in fn.decorator_list:
        name = decorator
        if isinstance(name, ast.Call):
            name = name.func
        if isinstance(name, ast.Name) and name.id == "requires_a_working_sandbox":
            return True
    return False


def test_the_tests_that_read_a_shell_result_declare_the_cage():
    """Both are guarded -- and the guard is the one conftest already has.

    An unguarded one fails on every host without a working cage, which is a
    green CI run reported as red for whoever runs it next, and the only way to
    tell it from a real break is to reproduce it by hand.
    """
    functions = _functions()
    missing = sorted(name for name in _NEEDS_THE_CAGE
                     if name not in functions or not _guards(functions[name]))
    assert not missing, (
        "these pty tests read the output of a shell command but do not carry "
        f"the sandbox precondition: {missing}. Decorate them with "
        "requires_a_working_sandbox (tests/conftest.py), or assert the "
        "documented refusal instead of the output.")


def test_the_guard_is_the_shared_one_and_not_a_local_copy():
    """One mechanism, one place: the decorator comes from conftest.

    A local ``def requires_a_working_sandbox`` in this file would satisfy the
    check above and skip for its own reason, which is the second
    implementation of a mechanism the package forbids.
    """
    tree = ast.parse(_PTY.read_text(encoding="utf-8"), filename=str(_PTY))
    local = [node.name for node in tree.body
             if isinstance(node, ast.FunctionDef)
             and node.name == "requires_a_working_sandbox"]
    assert not local, (
        "the guard is defined in tests/conftest.py; a local copy would skip "
        "for its own reason and the two would drift")
    imported = set()
    for node in tree.body:
        if isinstance(node, ast.ImportFrom) and node.module == "conftest":
            imported.update(alias.name for alias in node.names)
    assert "requires_a_working_sandbox" in imported, (
        "the decorator is used but never imported from conftest")

    # And the check above can fail: a test named without the decorator is
    # reported.  Without this the pair of tests would pass on a file whose
    # decorations were removed, because they would be looking at nothing.
    fake = ast.parse(
        "def test_a_long_shell_result_shows_its_last_lines(chat):\n"
        "    pass\n")
    assert not _guards(fake.body[0])
