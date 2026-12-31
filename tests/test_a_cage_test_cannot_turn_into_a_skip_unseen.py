"""A test of the cage cannot turn into a skip without anyone seeing it.

The tests that drive a real command through a real cage skip on a host
without one. On CI that skip used to be silent: an image that dropped
bubblewrap or restricted user namespaces would have turned them into skips
under a green required check (external review S1, row 1; R-18).

Two holds, measured here:

* ``tests (py3.11)`` runs with ``DELFIN_EXPECT_ISOLATION=1``, so a test
  marked ``requires_a_working_sandbox`` fails there instead of skipping.
* Tests that gate on a cage with their own ``skipif`` / ``pytest.skip``
  do not honour that promise. Their number is a ratchet: it may fall, it
  may not grow. A new cage test uses ``requires_a_working_sandbox``.

Input: the test sources and .github/workflows/ci.yml. Output: the census of
cage skip sites against :data:`CEILING`.
"""

from __future__ import annotations

import ast
import re
import warnings
from pathlib import Path

import pytest
import yaml

import conftest

ROOT = Path(__file__).resolve().parents[1]

#: What a skip about a missing cage names: the probes of the product's
#: layers (bubblewrap, Landlock, seccomp, the socket and Seatbelt guards,
#: user namespaces) and the words their reasons use.
_CAGE = re.compile(
    r"bwrap|bubblewrap|landlock|seccomp|sandbox|cage|isolation|SG\.available"
    r"|SB\.available|unshare|user_namespace|userns", re.I)

#: Cage skip sites outside ``requires_a_working_sandbox`` on main as of
#: 2026-12-24 (61 at the first census on 2026-12-23; main then added two
#: layer-specific gates the decorator cannot express -- a Landlock-only claim
#: and a ``branch_cage.available()`` gate). Lower it when a site moves to the
#: decorator; never raise it.
CEILING = 63


def _text(src: str, node) -> str:
    return (ast.get_source_segment(src, node) or "") if node is not None else ""


def cage_skip_sites() -> list:
    """(file, line, condition) for each ``skipif`` whose condition or reason
    names a cage layer, and each ``pytest.skip(...)`` under such an ``if``
    or with such a message, in every test source but this one."""
    out = []
    for path in sorted((ROOT / "tests").rglob("*.py")):
        if path.name in ("conftest.py", Path(__file__).name):
            continue
        src = path.read_text(encoding="utf-8", errors="replace")
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")      # a test's own bad escapes
                tree = ast.parse(src)
        except SyntaxError:
            continue
        parent = {child: node for node in ast.walk(tree)
                  for child in ast.iter_child_nodes(node)}
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Attribute):
                continue
            rel = path.relative_to(ROOT).as_posix()
            if node.func.attr == "skipif":
                cond = node.args[0] if node.args else next(
                    (k.value for k in node.keywords if k.arg == "condition"), None)
                reason = next((k.value for k in node.keywords if k.arg == "reason"), None)
                said = _text(src, cond) + " " + _text(src, reason)
                if _CAGE.search(said):
                    out.append((rel, node.lineno, _text(src, cond)[:80]))
            elif node.func.attr == "skip" and getattr(node.func.value, "id", "") == "pytest":
                up = parent.get(node)
                while up is not None and not isinstance(
                        up, (ast.If, ast.FunctionDef, ast.AsyncFunctionDef, ast.Module)):
                    up = parent.get(up)
                cond = _text(src, up.test) if isinstance(up, ast.If) else ""
                said = cond + " " + _text(src, node.args[0] if node.args else None)
                if _CAGE.search(said):
                    out.append((rel, node.lineno, cond[:80]))
    return out


def test_cage_skip_sites_do_not_grow():
    sites = cage_skip_sites()
    listing = "\n  ".join(f"{f}:{n}  {c}" for f, n, c in sites)
    assert len(sites) <= CEILING, (
        f"{len(sites)} tests skip on a missing cage with their own skip, "
        f"ceiling {CEILING}. A new cage test uses "
        "conftest.requires_a_working_sandbox, which fails instead of skipping "
        f"where DELFIN_EXPECT_ISOLATION is set (CI):\n  {listing}")
    assert len(sites) >= CEILING, (
        f"{len(sites)} cage skip sites, ceiling {CEILING}: lower CEILING in "
        f"{Path(__file__).name} to {len(sites)} so the ratchet holds.")


def test_the_census_finds_a_new_cage_skip(tmp_path, monkeypatch):
    """The counter itself: one planted skipif on a cage probe is one more."""
    planted = ROOT / "tests" / "test_zz_planted_cage_skip_census_probe.py"
    monkeypatch.setattr(Path, "rglob", lambda self, pattern: iter(
        [planted] if self == ROOT / "tests" else []))
    original_read = Path.read_text
    monkeypatch.setattr(Path, "read_text", lambda self, *a, **k: (
        "import pytest\n"
        "@pytest.mark.skipif(not shell_sandbox._bwrap_functional(), reason='x')\n"
        "def test_x(): pass\n"
        "def test_y():\n"
        "    if not A._landlock_functional():\n"
        "        pytest.skip('no Landlock')\n"
        "@pytest.mark.skipif(SLOW, reason='a slow test')\n"
        "def test_z(): pass\n") if self == planted else original_read(self, *a, **k))
    assert [line for _, line, _ in cage_skip_sites()] == [2, 6]


def test_the_required_test_job_promises_a_cage():
    jobs = yaml.safe_load((ROOT / ".github" / "workflows" / "ci.yml")
                          .read_text(encoding="utf-8"))["jobs"]
    step = next(s for s in jobs["test-shard"]["steps"]
                if s.get("name", "").startswith("Run fast test suite"))
    assert str(step["env"].get("DELFIN_EXPECT_ISOLATION")) == "1", step["env"]


def test_under_the_promise_a_missing_cage_fails(monkeypatch):
    monkeypatch.setattr(conftest, "sandbox_is_functional", lambda: False)
    monkeypatch.setattr(conftest, "sandbox_refusal_reason", lambda: "no cage here")

    def caged():
        return "ran"

    monkeypatch.setenv("DELFIN_EXPECT_ISOLATION", "1")
    with pytest.raises(pytest.fail.Exception, match="no cage here"):
        conftest.requires_a_working_sandbox(caged)()

    monkeypatch.delenv("DELFIN_EXPECT_ISOLATION")
    marked = conftest.requires_a_working_sandbox(caged)
    assert [m.name for m in getattr(marked, "pytestmark", [])] == ["skip"]


def test_under_the_promise_a_missing_layer_fails(monkeypatch):
    """The one-layer form keeps the same promise: fail under it, skip without."""
    def caged():
        return "ran"

    assert conftest.requires_a_cage_layer(True, "Landlock")(caged) is caged
    monkeypatch.setenv("DELFIN_EXPECT_ISOLATION", "1")
    with pytest.raises(pytest.fail.Exception, match="Landlock is not functional"):
        conftest.requires_a_cage_layer(False, "Landlock")(caged)()

    monkeypatch.delenv("DELFIN_EXPECT_ISOLATION")
    marked = conftest.requires_a_cage_layer(False, "Landlock")(caged)
    assert [m.name for m in getattr(marked, "pytestmark", [])] == ["skip"]
