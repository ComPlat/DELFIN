"""A swarm spec cannot reach a protected path, or a shared file, through a glob.

Input: delfin/agent/swarm/spec.py (_glob_conflicts, validate_spec), read
against the write gate's own glob reading (api_client._write_glob_regex).

Before:
- ``_glob_conflicts`` read every segment as exactly one path segment. The
  gate reads ``dir/**`` as ``dir`` itself plus everything under it, and
  ``a/**/b`` as ``a/b`` too. An owned glob ``delfin/api.py/**`` was
  therefore "disjoint" from the protected ``delfin/api.py``, the spec was
  accepted, and the member's write scope granted ``delfin/api.py``;
- the overlap check kept one glob per package (a dict keyed by package
  name), so a package's earlier globs were never compared with a later
  package: A=[delfin/a/**, delfin/b/**] and B=[delfin/a/x.py] passed.
"""
from __future__ import annotations

import pytest

from delfin.agent.api_client import _write_glob_regex
from delfin.agent.swarm.spec import (PROTECTED_GLOBS, SpecError,
                                     _glob_conflicts, validate_spec)


def _spec(*packages):
    return {"goal": "g", "packages": [
        {"name": n, "owned": list(owned)} for n, owned in packages]}


@pytest.mark.parametrize("owned", [
    "delfin/api.py/**",
    "delfin/agent/engine.py/**",
    "delfin/agent/sandbox.py/**",
    "delfin/**/api.py",
    "delfin/agent/**/sandbox.py",
    "delfin/agent/engine_parts",
])
def test_a_protected_path_claimed_through_a_glob_is_refused(owned):
    # The gate would grant it: the glob names a protected path.
    assert any(_write_glob_regex(owned).fullmatch(p.removesuffix("/**"))
               for p in PROTECTED_GLOBS), owned
    with pytest.raises(SpecError, match="protected"):
        validate_spec(_spec(("A", [owned])))


@pytest.mark.parametrize("a, b, expected", [
    ("delfin/**/x.py", "delfin/a/b/x.py", True),
    ("a/**/x.py", "a/b/y.py", False),
    ("delfin/dashboard/*.py", "delfin/dashboard/sw/spec.py", True),
    ("delfin/agent/swarm/**", "delfin/agent/sandbox.py", False),
    ("notes/**", "NOTES.md", False),
    ("docs/*", "delfin/x", False),
])
def test_the_overlap_follows_the_gate_reading(a, b, expected):
    assert _glob_conflicts(a, b) is expected
    assert _glob_conflicts(b, a) is expected


def test_a_disjoint_spec_is_still_accepted():
    validate_spec(_spec(("A", ["delfin/agent/swarm/**", "notes/**"]),
                        ("B", ["docs/**"])))


def test_every_glob_of_a_package_is_checked_for_overlap():
    with pytest.raises(SpecError, match="overlap"):
        validate_spec(_spec(("A", ["delfin/a/**", "delfin/b/**"]),
                            ("B", ["delfin/a/x.py"])))
    with pytest.raises(SpecError, match="overlap"):
        validate_spec(_spec(("A", ["delfin/a/**"]),
                            ("B", ["docs/**", "delfin/a/x.py"])))
