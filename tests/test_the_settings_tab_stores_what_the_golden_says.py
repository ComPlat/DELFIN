"""What the Settings tab stores and shows is pinned, row by row.

The tab is being rebuilt in small steps (moves, honesty fixes, one save
model, a new layout). Each step must leave every stored key and value as it
was, except the rows the step sets out to change -- and those must show up
here as a change to the fixture that the step's description explains.

The record is made by driving the tab (``tests/support/settings_golden.py``):
it is built against a throw-away HOME on a fixed host profile from two seed
settings files, every control is set to a sentinel, and every button that
writes the settings file is pressed. The keys a press changed are compared
with ``tests/fixtures/settings_tab/golden.json``. A handler that writes a
different key, a different value, or drops a key fails here; so does a
control whose label, visibility or dirty tracking changed.

To re-record after an intended change: ``python -m
tests.support.settings_golden --write``, then read the fixture's diff.
"""

from __future__ import annotations

import json

import pytest

pytest.importorskip("ipywidgets")

from tests.support import settings_golden as golden  # noqa: E402


def _differences(want, got, path="", out=None, limit=40):
    """Readable paths where two records differ."""
    out = [] if out is None else out
    if len(out) >= limit:
        return out
    if isinstance(want, dict) and isinstance(got, dict):
        for key in sorted(set(want) | set(got)):
            if key not in got:
                out.append(f"{path}/{key}: missing now (was {json.dumps(want[key])[:160]})")
            elif key not in want:
                out.append(f"{path}/{key}: new ({json.dumps(got[key])[:160]})")
            else:
                _differences(want[key], got[key], f"{path}/{key}", out, limit)
    elif want != got:
        out.append(f"{path}: {json.dumps(want)[:160]} -> {json.dumps(got)[:160]}")
    return out


@pytest.fixture(scope="module")
def recorded(tmp_path_factory):
    return golden.record(lambda: tmp_path_factory.mktemp("settings"))


@pytest.fixture(scope="module")
def pinned():
    return json.loads(golden.FIXTURE.read_text(encoding="utf-8"))


@pytest.mark.parametrize("seed", sorted(golden.SEEDS))
@pytest.mark.parametrize("part", ["controls", "load", "dirty", "sentinels",
                                  "saves", "save_enabled_after_load"])
def test_the_tab_matches_the_golden(recorded, pinned, seed, part):
    want, got = pinned[seed].get(part), recorded[seed].get(part)
    diff = _differences(want, got)
    assert not diff, (
        f"The Settings tab's {part!r} for the {seed!r} seed differ from "
        f"{golden.FIXTURE.name}:\n  " + "\n  ".join(diff)
        + "\nIf the change is intended, re-record with "
        "`python -m tests.support.settings_golden --write` and explain each "
        "changed row.")


def test_the_record_does_not_depend_on_this_run(recorded):
    """The fixture is compared byte for byte only if the text is stable."""
    assert golden.dumps(recorded) == golden.dumps(json.loads(golden.dumps(recorded)))


def test_every_writer_was_pressed_and_wrote(recorded):
    """A recorder that pressed nothing would match any fixture it wrote."""
    for seed, entry in recorded.items():
        for button in golden.SAVE_BUTTONS + golden.EXTERNAL_WRITERS:
            changed = entry["saves"][f"{button}/sentinel"]["changed"]
            assert changed, f"{button} wrote nothing for the {seed} seed"
        assert len(entry["sentinels"]) >= 60, entry["sentinels"]
