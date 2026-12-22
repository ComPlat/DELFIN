"""The SDK's public surface is frozen, and says so when it changes.

An SDK a program pins to a version is only worth the promise if adding or
removing a name is visible. ``tests/fixtures/sdk_surface.json`` records the
public names and the ``Result`` fields; this test compares the package
against it and REFUSES the difference unless ``SDK_VERSION`` changed too.

That is the whole rule, and it is why the fixture holds the version as well:
a change to the surface without a version bump is exactly the thing a caller
cannot see, and a version bump without a surface change is a promise renewed
for nothing. Both are refused, so the two can only move together.

The version is ``major.minor`` and the fixture also keeps a ``releases``
history — the surface as it stood at each published version. The rule that
history enforces: additions are allowed within a minor bump; a removal or a
change to what a pinned caller could rely on needs the next MAJOR. Without
the history the rule is unenforceable: once the developer edits the fixture,
the old surface is forgotten and a removal under a minor bump looks clean.
"""

from __future__ import annotations

import dataclasses
import json
from pathlib import Path

import pytest

try:
    from delfin.agent.sdk import __all__ as SDK_ALL
    from delfin.agent.sdk import SDK_VERSION
    from delfin.agent.sdk import events as sdk_events
except ImportError:  # the package is the bundle's own: a base tree has none
    class _Absent:
        """Stands in for the package where it does not exist.

        This file has to COLLECT on a base, or the duty reports a usage error
        instead of a red test and learns nothing about the change. Every use
        below therefore fails its own test, which is the verdict.
        """

        def __init__(self, what: str) -> None:
            object.__setattr__(self, "_what", what)

        def _fail(self, *a, **k):
            raise AssertionError(
                f"delfin.agent.sdk is absent from this tree ({self._what})")

        __getattr__ = __call__ = __iter__ = __len__ = _fail

    SDK_ALL = SDK_VERSION = sdk_events = _Absent("delfin.agent.sdk")


FIXTURE = Path(__file__).parent / "fixtures" / "sdk_surface.json"

def _surface() -> dict:
    """What this build actually exposes, as the fixture records it."""
    return {
        "version": SDK_VERSION,
        "public_names": sorted(SDK_ALL),
        "result_fields": [f.name for f in dataclasses.fields(sdk_events.Result)],
        "event_fields": [f.name for f in dataclasses.fields(sdk_events.Event)],
        "event_names": sorted(sdk_events.EVENT_NAMES),
    }

def _recorded() -> dict:
    return json.loads(FIXTURE.read_text(encoding="utf-8"))


#: The parts of the surface a release pins, keyed like the fixture.
SURFACE_KEYS = ("public_names", "result_fields", "event_fields",
                "event_names")


def parse_version(text: str) -> tuple[int, int]:
    """``"0.1"`` -> ``(0, 1)``. Anything else raises: fail closed.

    A version the guard cannot read must stop the check, not be guessed at
    — a silently mis-parsed major is exactly the hole this closes.
    """
    parts = str(text).split(".")
    if len(parts) != 2 or not all(p.isdigit() for p in parts):
        raise ValueError(
            f"SDK_VERSION must be 'major.minor' digits, got {text!r}")
    return int(parts[0]), int(parts[1])


def bump_kind(old: str, new: str) -> str:
    """``none`` | ``minor`` | ``major`` | ``backwards`` from old to new."""
    o, n = parse_version(old), parse_version(new)
    if o == n:
        return "none"
    if n[0] > o[0]:
        return "major"
    if n[0] == o[0] and n[1] > o[1]:
        return "minor"
    return "backwards"


def classify_surface(old: dict, new: dict) -> tuple[list[str], list[str]]:
    """Diff two recorded surfaces: ``(breaking, additive)`` lines.

    A removed or changed entry is breaking — a program pinned to the old
    version loses something it could call. An added public name or dataclass
    field is additive: old callers keep working and simply ignore it.
    """
    breaking: list[str] = []
    additive: list[str] = []
    for key in SURFACE_KEYS:
        was, now = set(old.get(key, [])), set(new.get(key, []))
        for gone in sorted(was - now):
            breaking.append(f"{key} removed: {gone}")
        for extra in sorted(now - was):
            additive.append(f"{key} added: {extra}")
    return breaking, additive


def check_release_history(fixture: dict, now: dict) -> list[str]:
    """Problems (empty = fine) between every recorded release and ``now``.

    The current version's entry must match the live surface, and drift from
    every OLDER release must respect the rule: additive within a minor, a
    removal or change only with the next major. This is what makes the
    promise outlive the fixture edit: the release the caller pinned stays on
    the page.
    """
    releases = fixture.get("releases")
    if not isinstance(releases, dict) or not releases:
        raise AssertionError(
            "tests/fixtures/sdk_surface.json carries no 'releases' history: "
            "without it a name removed under a minor bump passes the frozen "
            "check, which is the hole the SDK version rule exists to close.")
    live_version = fixture["version"]
    problems: list[str] = []
    for ver, pinned in sorted(releases.items()):
        if ver == live_version:
            if pinned != {k: now[k] for k in SURFACE_KEYS}:
                problems.append(
                    f"releases[{ver!r}] does not match the live surface: the "
                    "entry for the CURRENT version is its frozen promise — "
                    "the surface may only move under a new version")
            continue
        breaking, _additive = classify_surface(pinned, now)
        kind = bump_kind(ver, live_version)
        if breaking:
            if kind != "major":
                problems.append(
                    f"breaking change since {ver} without a major bump "
                    f"(now {live_version!r}, a {kind} bump): "
                    + "; ".join(breaking)
                    + ". Removals and changes need the next MAJOR.")
        elif kind == "backwards":
            problems.append(
                f"SDK_VERSION went backwards from {ver} to {live_version!r}")
    return problems


def test_the_surface_matches_the_fixture_or_the_version_moved():
    """Compare every part; a difference is only allowed with a new version.

    Reported as one message per difference rather than a bare inequality:
    the point of the failure is to say WHAT changed for a caller who pinned
    the version, so the answer is readable without opening the JSON.
    """
    now, then = _surface(), _recorded()
    keys = set(SURFACE_KEYS) | {"version"}
    changed = [key for key in sorted(keys & (set(now) | set(then)))
               if now.get(key) != then.get(key)]
    if not changed:
        # Fixture and live surface agree; the releases still have to: a
        # removal hidden by editing the fixture under a minor bump is what
        # this second half refuses.
        problems = check_release_history(then, now)
        assert not problems, "\n".join(problems)
        return
    assert now["version"] != then["version"], (
        "the public surface changed but SDK_VERSION did not: "
        + ", ".join(changed)
        + f". Bump SDK_VERSION (now {now['version']!r}) and regenerate "
        + f"{FIXTURE.name}.")
    # A version bump is the caller's signal, so the fixture has to move with
    # it: an unchanged fixture under a new version means nobody checked what
    # else moved.
    pytest.fail(
        "SDK_VERSION changed to "
        f"{now['version']!r} but the recorded surface did not match it: "
        + ", ".join(changed)
        + f". Update {FIXTURE.name} with the new surface.")

def test_every_public_name_is_importable_and_called_by_the_docs():
    """A name in ``__all__`` must exist, and the guide must show the same set.

    A public name nobody can import is a promise with nothing behind it; a
    name absent from ``docs/SDK.md`` cannot be found by the person the
    promise is for.
    """
    import delfin.agent.sdk as sdk

    for name in SDK_ALL:
        assert hasattr(sdk, name), f"{name} is in __all__ but not importable"

    guide = (Path(__file__).resolve().parents[1] / "docs" / "SDK.md")
    text = guide.read_text(encoding="utf-8")
    for name in SDK_ALL:
        assert name in text, f"docs/SDK.md never mentions the public {name}"

def test_the_event_vocabulary_is_the_protocol_s_own():
    """No second vocabulary: the SDK's names are ``protocol.EVENTS``' keys."""
    from delfin.agent.service import protocol

    assert sdk_events.EVENT_NAMES == frozenset(protocol.EVENTS)
    assert len(sdk_events.EVENT_NAMES) == len(protocol.EVENTS)

def test_an_invented_event_name_is_refused():
    """The check above is not vacuous: a name outside the table raises."""
    from delfin.agent.sdk import Event, SDKError

    with pytest.raises(SDKError):
        Event(type="sdk.turn.finished")
    # And a real one does not, so the refusal is about the name, not about
    # constructing an Event at all.
    assert Event(type="turn.ended").type == "turn.ended"
