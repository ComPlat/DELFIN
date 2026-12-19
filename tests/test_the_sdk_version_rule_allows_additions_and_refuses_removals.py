"""The SDK version rule: additive within a minor, removal needs the next major.

``tests/test_sdk_surface_is_frozen.py`` guards the surface; this file tests
the RULE behind it, with synthetic release histories, so every branch of the
rule is exercised without waiting for a real SDK change:

- an ADDED public name or field, with a minor bump and a new ``releases``
  entry, passes — a program pinned to the old version sees nothing removed;
- a REMOVED name or field passes only when the major moved: under a minor
  bump it is refused, even when the fixture's top-level lists were already
  edited to hide it (the history remembers what the old release promised);
- drift with NO bump, a backwards version, and a missing history all fail
  closed.

It also runs the real guard test with a doctored fixture in place, so the
enforcement in ``test_the_surface_matches_the_fixture_or_the_version_moved``
is exercised, not just the helpers.
"""

from __future__ import annotations

import copy

import pytest

try:
    from test_sdk_surface_is_frozen import (SURFACE_KEYS, _surface, bump_kind,
                                            check_release_history,
                                            classify_surface, parse_version)
except ImportError:  # a tree without the rule: the file must still COLLECT,
    # so every use below fails its OWN test — a collection error would report
    # a usage problem and learn nothing about the change (same pattern as
    # test_sdk_surface_is_frozen.py on the base tree).

    class _Absent:
        def __init__(self, what: str) -> None:
            object.__setattr__(self, "_what", what)

        def _fail(self, *a, **k):
            raise AssertionError(
                "the SDK surface version rule is not on this tree: "
                f"{self._what}")

        __getattr__ = __call__ = __iter__ = __len__ = __contains__ = _fail

    SURFACE_KEYS = _Absent("SURFACE_KEYS")
    _surface = _Absent("_surface")
    bump_kind = _Absent("bump_kind")
    check_release_history = _Absent("check_release_history")
    classify_surface = _Absent("classify_surface")
    parse_version = _Absent("parse_version")

#: A name that is not on the surface, for synthetic additions/removals.
GHOST = "GhostApi"


def _fixture(version: str, releases: dict[str, dict]) -> dict:
    """A fixture document: live top-level surface plus the release history."""
    live = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    return {"version": version, **live, "releases": releases}


def _without(surface: dict, key: str, name: str) -> dict:
    out = copy.deepcopy(surface)
    out[key] = [n for n in surface[key] if n != name]
    return out


def _with(surface: dict, key: str, name: str) -> dict:
    out = copy.deepcopy(surface)
    out[key] = sorted(set(surface[key]) | {name})
    return out


# --------------------------------------------------------------------------
# the version arithmetic, failing closed
# --------------------------------------------------------------------------

def test_parse_version_reads_major_and_minor():
    assert parse_version("0.1") == (0, 1)
    assert parse_version("12.340") == (12, 340)


@pytest.mark.parametrize("bad", ["", "0", "0.1.2", "x.y", "0.x", None, " 1"])
def test_parse_version_refuses_anything_else(bad):
    """A version the rule cannot read stops the check — it is never guessed.

    A silently-defaulted major is the hole every other rule here closes.
    """
    with pytest.raises(ValueError):
        parse_version(bad)


def test_bump_kind_names_the_step():
    assert bump_kind("0.1", "0.1") == "none"
    assert bump_kind("0.1", "0.2") == "minor"
    assert bump_kind("0.9", "1.0") == "major"
    assert bump_kind("1.0", "0.9") == "backwards"
    assert bump_kind("0.2", "0.1") == "backwards"


# --------------------------------------------------------------------------
# the rule itself, on synthetic histories
# --------------------------------------------------------------------------

def test_an_addition_with_a_minor_bump_passes():
    """0.1 pinned the old set; 0.2 adds a name. Nothing a caller had is gone."""
    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    grown = _with(base, "public_names", GHOST)
    fixture = {"version": "0.2", **grown, "releases": {"0.1": base,
                                                       "0.2": grown}}
    now = {"version": "0.2", **grown}
    assert check_release_history(fixture, now) == []


def test_an_added_result_field_with_a_minor_bump_passes():
    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    grown = _with(base, "result_fields", "ghostField")
    fixture = {"version": "0.2", **grown, "releases": {"0.1": base,
                                                       "0.2": grown}}
    assert check_release_history(fixture, {"version": "0.2", **grown}) == []


def test_a_removed_name_with_only_a_minor_bump_is_refused():
    """The developer deleted a public name, bumped 0.1 -> 0.2, edited the
    fixture lists — and the 0.1 history still says what 0.1 promised."""
    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    shrunk = _without(base, "public_names", "tool_names")
    fixture = {"version": "0.2", **shrunk, "releases": {"0.1": base,
                                                        "0.2": shrunk}}
    problems = check_release_history(fixture, {"version": "0.2", **shrunk})
    assert problems, "the removal slipped through: the rule enforced nothing"
    assert any("without a major bump" in p for p in problems), problems
    assert any("tool_names" in p for p in problems), problems


def test_a_removed_name_with_a_major_bump_passes():
    """0 -> 1 says loudly that callers must re-check: removals are allowed."""
    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    shrunk = _without(base, "public_names", "tool_names")
    fixture = {"version": "1.0", **shrunk, "releases": {"0.1": base,
                                                        "1.0": shrunk}}
    assert check_release_history(fixture, {"version": "1.0", **shrunk}) == []


def test_a_removed_result_field_is_breaking_too():
    """Fields are part of the promise exactly like names."""
    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    shrunk = _without(base, "result_fields", "usage")
    fixture = {"version": "0.2", **shrunk, "releases": {"0.1": base,
                                                        "0.2": shrunk}}
    problems = check_release_history(fixture, {"version": "0.2", **shrunk})
    assert any("result_fields removed: usage" in p for p in problems), problems


def test_drift_without_any_bump_is_refused():
    """Same version, different surface: the pinned promise moved under itself.

    Even a purely ADDITIVE change is refused without a bump: a program that
    pinned 0.1 is entitled to the 0.1 release exactly as recorded, and the
    recorded 0.1 entry no longer describes the package.
    """
    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    grown = _with(base, "public_names", GHOST)
    fixture = {"version": "0.1", **grown, "releases": {"0.1": base}}
    problems = check_release_history(fixture, {"version": "0.1", **grown})
    assert any("does not match the live surface" in p
               for p in problems), problems


def test_a_backwards_version_is_refused():
    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    fixture = {"version": "0.1", **base, "releases": {"0.1": base,
                                                      "0.9": base}}
    problems = check_release_history(fixture, {"version": "0.1", **base})
    assert any("backwards" in p for p in problems), problems


def test_a_missing_history_fails_closed():
    """No 'releases' key is not 'nothing to check' — it is the hole itself."""
    live = _surface()
    for broken in ({}, {"releases": []}, {"releases": {}}):
        fixture = {**live, **broken}
        with pytest.raises(AssertionError, match="releases"):
            check_release_history(fixture, live)


def test_the_current_release_entry_must_be_the_live_surface():
    """The entry under the CURRENT version is its frozen promise: it may not
    quietly differ from what the package actually exposes."""
    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    wrong = _with(base, "public_names", GHOST)
    fixture = {"version": "0.1", **base, "releases": {"0.1": wrong}}
    problems = check_release_history(fixture, {"version": "0.1", **base})
    assert any("does not match the live surface" in p
               for p in problems), problems


# --------------------------------------------------------------------------
# the classifier, used directly by the rule
# --------------------------------------------------------------------------

def test_classify_surface_sees_both_directions():
    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    other = _without(_with(base, "public_names", GHOST),
                     "public_names", "connect")
    breaking, additive = classify_surface(base, other)
    assert any("public_names removed: connect" in b for b in breaking), breaking
    assert any("public_names added: GhostApi" in a for a in additive), additive
    assert classify_surface(base, copy.deepcopy(base)) == ([], [])


# --------------------------------------------------------------------------
# the real guard, wired: run its shipped test against doctored fixtures
# --------------------------------------------------------------------------

def test_the_guard_refuses_a_minor_bump_that_hid_a_removal(monkeypatch,
                                                           tmp_path):
    """The enforcement itself: the guard's own test, fixture swapped.

    The doctored fixture is the state a developer could commit under the old
    rule: the live surface is missing a name, the top-level lists were
    edited to match, and nothing but the history remembers 0.1.
    """
    import json

    import test_sdk_surface_is_frozen as guard

    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    shrunk = _without(base, "public_names", "tool_names")
    doctored = {"version": "0.2", **shrunk,
                "releases": {"0.1": base, "0.2": shrunk}}
    fake = tmp_path / "sdk_surface.json"
    fake.write_text(json.dumps(doctored), encoding="utf-8")
    monkeypatch.setattr(guard, "FIXTURE", fake)
    monkeypatch.setattr(guard, "SDK_VERSION", "0.2")
    live = copy.deepcopy(base)
    live["public_names"] = shrunk["public_names"]
    monkeypatch.setattr(guard, "_surface",
                        lambda: {"version": "0.2", **live})
    with pytest.raises(AssertionError, match="without a major bump"):
        guard.test_the_surface_matches_the_fixture_or_the_version_moved()


def test_the_guard_passes_a_clean_minor_bump(monkeypatch, tmp_path):
    """Control on the same mechanism: the identical flow WITHOUT a removal
    goes green, so the refusal above is about the removal, not the plumbing."""
    import json

    import test_sdk_surface_is_frozen as guard

    base = {k: v for k, v in _surface().items() if k in SURFACE_KEYS}
    grown = _with(base, "public_names", GHOST)
    doctored = {"version": "0.2", **grown,
                "releases": {"0.1": base, "0.2": grown}}
    fake = tmp_path / "sdk_surface.json"
    fake.write_text(json.dumps(doctored), encoding="utf-8")
    monkeypatch.setattr(guard, "FIXTURE", fake)
    monkeypatch.setattr(guard, "SDK_VERSION", "0.2")
    monkeypatch.setattr(guard, "_surface",
                        lambda: {"version": "0.2", **grown})
    guard.test_the_surface_matches_the_fixture_or_the_version_moved()


def test_the_shipped_fixture_honours_its_own_history():
    """The real fixture and the real SDK obey the rule right now."""
    import json
    from pathlib import Path

    fixture = json.loads((Path(__file__).parent / "fixtures"
                          / "sdk_surface.json").read_text(encoding="utf-8"))
    assert check_release_history(fixture, _surface()) == []
