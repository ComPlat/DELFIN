"""A delegated child never receives a wider write scope than its parent.

Input: pairs of write globs (the child preset's ``write_globs``, the
parent's ``write_allow_globs``), judged by ``subagents._globs_inside``;
the reference is the executor's own matcher
(``api_client._write_glob_regex``, the regex ``_write_in_scope`` applies
to every write) run over a set of concrete relative paths -- not the
function under test.

Pinned:

* soundness: whenever some concrete path is writable under the child glob
  and under no parent glob, ``_globs_inside`` says False. ``a/**`` under
  ``a/*`` was accepted (the ``**`` run was read as two one-segment ``*``
  slots), although the executor lets ``a/**`` write ``a/b/c``;
* the scopes that are inside stay accepted (``a/**`` under ``a/**``,
  ``a/*.py`` under ``a/*``, ``a/b/**`` under ``a/**``);
* end to end through ``run_subagent``: a preset with ``a/**`` under a
  parent scoped to ``a/*`` is refused before the child exists, so no
  child holds a scope that writes ``a/b/c``;
* a matcher that cannot be loaded refuses (fails closed).
"""

from __future__ import annotations

import itertools

import pytest

from delfin.agent import api_client as A
from delfin.agent import subagents as SA

_SEGMENTS = ("a", "b", "x", "x.py", "c.py")
_PATHS = tuple(
    "/".join(p) for depth in range(1, 5)
    for p in itertools.product(_SEGMENTS, repeat=depth))

_CHILDREN = ("a/**", "a/*", "a/**/x.py", "a/x**", "a/*/b", "a/b/**",
             "a/**/*.py", "a/?", "a/*.py", "a/**/b/*", "a/b/*")
_PARENTS = ("a/*", "a/**", "a/*/x.py", "a/b/*", "a/*.py", "a/*/*")


def _escape(child: str, parents: tuple) -> "str | None":
    """A concrete path the executor writes under ``child`` and under no
    parent glob, or None."""
    crx = A._write_glob_regex(child)
    prx = [A._write_glob_regex(p) for p in parents]
    for path in _PATHS:
        if crx.fullmatch(path) and not any(r.fullmatch(path) for r in prx):
            return path
    return None


@pytest.mark.parametrize("parent", _PARENTS)
@pytest.mark.parametrize("child", _CHILDREN)
def test_a_child_glob_the_executor_lets_escape_is_never_inside(child,
                                                               parent):
    leak = _escape(child, (parent,))
    if leak is not None:
        assert not SA._globs_inside((child,), (parent,)), (
            f"{child!r} accepted under {parent!r}, but the executor "
            f"writes {leak!r} under the child and not under the parent")


def test_the_reported_case():
    assert _escape("a/**", ("a/*",)) is not None
    assert A._write_glob_regex("a/**").fullmatch("a/b/c")
    assert not A._write_glob_regex("a/*").fullmatch("a/b/c")
    assert not SA._globs_inside(("a/**",), ("a/*",))


@pytest.mark.parametrize("child, parent", [
    ("a/**", "a/**"),
    ("a/*.py", "a/*"),
    ("a/b/**", "a/**"),
    ("a/**/*.py", "a/**"),
    ("a/*/x.py", "a/*/*"),
    ("results/*.csv", "results/*"),
])
def test_a_scope_that_is_inside_stays_accepted(child, parent):
    assert _escape(child, (parent,)) is None
    assert SA._globs_inside((child,), (parent,))


def test_a_matcher_that_cannot_be_loaded_refuses(monkeypatch):
    def broken(glob):
        raise RuntimeError("matcher unavailable")

    monkeypatch.setattr(A, "_write_glob_regex", broken)
    assert not SA._globs_inside(("a/*",), ("a/*",))


def test_a_wider_preset_is_refused_through_the_delegation_path(
        tmp_path, monkeypatch):
    """``run_subagent`` -> ``_derive_perms``: the child is never built with
    ``a/**`` under a parent scoped to ``a/*``."""
    parent = A.KitToolPermissions(workspace=str(tmp_path), mode="default",
                                  write_allow_globs=("a/*",))
    deep = tmp_path / "a" / "b" / "c"
    assert not A._write_in_scope(deep, parent)

    built = []
    real = SA._derive_perms

    class _Stop(Exception):
        pass

    def spy(*args, **kwargs):
        child = real(*args, **kwargs)
        built.append(child)
        raise _Stop  # the scope is what is pinned, not the run

    monkeypatch.setattr(SA, "_derive_perms", spy)
    preset = SA.SubagentPreset(
        name="wide-writer", description="d", system_prompt="You write.",
        mode="default", tools=("read_file", "write_file"),
        write_globs=("a/**",))
    monkeypatch.setitem(SA.SUBAGENT_PRESETS, "wide-writer", preset)
    client = type("C", (), {"_permissions": parent, "model": "m"})()
    try:
        result = SA.run_subagent(
            subagent_type="wide-writer", description="d",
            prompt="Please write one file below a, at least this long.",
            parent_client=client, parent_perms=parent)
    except _Stop:
        result = None
    widened = [c for c in built if A._write_in_scope(deep, c)]
    assert not widened, "the child may write a/b/c; its parent may not"
    assert result is not None and str(result.error).startswith("refused:")
    assert "write_globs" in result.error
