"""No xfail marker may stay silent about a pass.

An ``xfail`` without ``strict=True`` reports an unexpected pass as a green
line. The 2026-12-12 audit counted 14 of them (item 23) -- a wider
population than this file scans, since it also counted the imperative
``pytest.xfail()`` call, which has no ``strict`` parameter at all -- and
named the cost:
a test that starts working says nothing, so the marker outlives the defect
it described and the suite reads as covered when nothing covers it.

Measured with this file's own scanner on ``origin/main`` (``git archive
origin/main``): **13** markers without ``strict=True``. On the branch that
carries this file: **3**, each kept for a reason stated below and each
unable to be strict without turning a non-defect into a red suite.

This is a RATCHET, not a ban (the shape of
``tests/test_a_test_is_bound_to_delfin_not_to_a_machine.py``): the list
below is what is left, a new silent marker fails this file, and an entry
comes off as its site is fixed. Nothing here demands the three be fixed
today -- it demands that the next marker is written strict.

What it does NOT count, and why:

  ``pytest.xfail(reason)``   an imperative call inside a test body. It has
                             no ``strict`` parameter at all -- its whole
                             meaning is "stop this test here, as expected"
                             -- so requiring a keyword that cannot be
                             passed would be a rule nothing can satisfy.
                             ``tests/test_user_smiles_fesc_cyclam.py:101``
                             is the one site of that kind.
"""

from __future__ import annotations

import ast
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]

#: (relative path, enclosing function) -> why strict is impossible or wrong.
#: By name, not line: a marker that moves must not look like a new one.
STILL_NOT_STRICT = {
    ("tests/test_user_smiles_ir_ppy_acac.py",
     "test_topology_invariants_for_every_output"):
        "environment-dependent: red on the cluster, XPASS on the GitHub "
        "runner; strict would fail one of the two for a non-defect",
    ("tests/test_user_smiles_suite.py", "_params"):
        "the per-entry marker is chosen from an environment table; the "
        "same reason as the file it parametrises",
    ("tests/test_welle5l_t3b_daqiwaz_pyridine_coverage.py",
        "test_pyridine_orientation_snaps_to_edge_on"):
        "the slow runner builds D-AQIWAZ without the metal-bonded ring and "
        "the cluster builds it; the defect is environment-dependent",
}


def _enclosing_function(tree: ast.AST, node: ast.AST) -> str:
    """The innermost function (or parametriser) containing ``node``.

    The span starts at the first DECORATOR, not at ``def``: a marker is
    written above the function it marks, so a span that began at
    ``candidate.lineno`` would report every decorator as belonging to no
    function at all (measured -- it did).
    """
    best = ""
    best_depth = -1
    for candidate in ast.walk(tree):
        if not isinstance(
                candidate, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        start = min([candidate.lineno]
                    + [d.lineno for d in candidate.decorator_list])
        end = getattr(candidate, "end_lineno", candidate.lineno)
        if start <= node.lineno <= end:
            depth = node.lineno - start
            if best_depth < 0 or depth < best_depth:
                best, best_depth = candidate.name, depth
    return best


def _tree_of(path: pathlib.Path):
    """``path`` parsed as Python, or ``None`` when it cannot be read at all.

    The one parse the scan and its population control share, so a file the
    scan had to skip cannot also be quietly counted as read: ``except
    SyntaxError: continue`` is how a marker escapes a ratchet, and this is
    what makes that skip visible instead of silent.
    """
    try:
        return ast.parse(path.read_text(encoding="utf-8", errors="replace"))
    except (SyntaxError, OSError):
        return None


def _parses(path: pathlib.Path) -> bool:
    """Whether the scan can read ``path`` -- ``_tree_of`` answered."""
    return _tree_of(path) is not None


def _silent_markers(root: pathlib.Path):
    """Every ``pytest.mark.xfail(...)`` in ``root``/tests without strict=True."""
    found = []
    for path in sorted((root / "tests").rglob("*.py")):
        tree = _tree_of(path)
        if tree is None:
            # Not silent: ``test_the_population_is_the_whole_test_tree`` fails
            # on exactly the files this skips, so the marker cannot hide here.
            continue
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            func = node.func
            # pytest.mark.xfail(...) only -- not pytest.xfail(...), which
            # has no strict parameter and is described in the docstring.
            if not (isinstance(func, ast.Attribute) and func.attr == "xfail"):
                continue
            if not (isinstance(func.value, ast.Attribute)
                    and func.value.attr == "mark"):
                continue
            strict = None
            for kw in node.keywords:
                if kw.arg == "strict" and isinstance(kw.value, ast.Constant):
                    strict = kw.value.value
            if strict is True:
                continue
            rel = str(path.relative_to(root)).replace("\\", "/")
            found.append((rel, _enclosing_function(tree, node),
                          f"{rel}:{node.lineno}"))
    return found


def test_no_new_xfail_marker_is_silent_about_a_pass():
    """A marker without ``strict=True`` must be one this file already names."""
    silent = _silent_markers(ROOT)
    unnamed = [where for rel, func, where in silent
               if (rel, func) not in STILL_NOT_STRICT]
    assert not unnamed, (
        "these xfail markers report an unexpected pass as a green line:\n  "
        + "\n  ".join(unnamed)
        + "\n\nEither pass strict=True, or add the site to STILL_NOT_STRICT "
          "with the reason it cannot be strict.")


def test_the_named_exemptions_still_describe_a_real_marker():
    """The list must shrink when a site is fixed, not only grow.

    Without this the exemption table would keep a fixed site's name for
    ever, and the ratchet would silently allow a silent marker at a path
    that no longer has one.
    """
    present = {(rel, func) for rel, func, _ in _silent_markers(ROOT)}
    stale = sorted(set(STILL_NOT_STRICT) - present)
    assert not stale, (
        "these sites are exempted but carry no silent xfail marker any "
        "more -- remove them from STILL_NOT_STRICT:\n  " + "\n  ".join(
            f"{path}::{func}" for path, func in stale))


def test_the_population_is_the_whole_test_tree():
    """A scan that returned nothing would pass this file without reading it.

    ``tests/`` holds thousands of files; a glob that silently missed them
    (a wrong root, a suffix typo) would make both tests above vacuously
    green. This is the control the other two are read against.
    """
    files = list((ROOT / "tests").rglob("*.py"))
    assert len(files) > 500, f"only {len(files)} test files found under {ROOT}"
    assert (ROOT / "tests" / "conftest.py").is_file()
    # And the count must be a count of files the SCAN actually read: a file
    # the scan cannot parse is skipped by ``_silent_markers`` (``_tree_of``
    # answering None -> continue), so without this a broken file would inflate
    # the population and escape the ratchet at the same time.
    unreadable = [str(p.relative_to(ROOT)) for p in files
                  if not _parses(p)]
    assert not unreadable, (
        f"{len(unreadable)} test file(s) could not be parsed, so the xfail "
        "scan skipped them and the ratchet is blind to their markers:\n  "
        + "\n  ".join(unreadable[:20]))
