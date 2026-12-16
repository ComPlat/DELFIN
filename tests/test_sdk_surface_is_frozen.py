"""The SDK's public surface is frozen, and says so when it changes.

An SDK a program pins to a version is only worth the promise if adding or
removing a name is visible. ``tests/fixtures/sdk_surface.json`` records the
public names and the ``Result`` fields; this test compares the package
against it and REFUSES the difference unless ``SDK_VERSION`` changed too.

That is the whole rule, and it is why the fixture holds the version as well:
a change to the surface without a version bump is exactly the thing a caller
cannot see, and a version bump without a surface change is a promise renewed
for nothing. Both are refused, so the two can only move together.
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

def test_the_surface_matches_the_fixture_or_the_version_moved():
    """Compare every part; a difference is only allowed with a new version.

    Reported as one message per difference rather than a bare inequality:
    the point of the failure is to say WHAT changed for a caller who pinned
    the version, so the answer is readable without opening the JSON.
    """
    now, then = _surface(), _recorded()
    changed = [key for key in sorted(set(now) | set(then))
               if now.get(key) != then.get(key)]
    if not changed:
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
