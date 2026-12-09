"""A stored tool surface is expanded, and is filed under its own digest.

WHY THIS FILE EXISTS

The nine CLI snapshots sent the same 28-schema tool surface, so it is stored
once (``fixtures/core_parity_cli/tool_surfaces/<digest>.json``) and each
snapshot carries the digest. That saving is only honest if two things hold,
and neither is visible from a snapshot that merely passes:

1. ``load_fixture`` gives back the FULL surface, not the pointer. If expansion
   broke, every snapshot would still compare equal -- against a pointer -- and
   the deferred-tool join, the one fact the surface is recorded for, would be
   measured by nothing.
2. The file NAME is the digest of what the file HOLDS. A payload edited under
   a stale name would compare a surface the recorder never recorded, and the
   snapshot would stay green while the recorded tool list drifted.

WHAT WOULD MAKE EACH ASSERTION FAIL is named at the assertion. On the base
these fixtures did not exist in this form at all: the surface was inline, so
``load_fixture`` had no expansion and the files under ``tool_surfaces/`` were
absent -- the first test fails there for want of the directory, which is the
case it is named for.
"""

from __future__ import annotations

import json

import pytest

from tests._core_parity_support import (
    SURFACE_DIR,
    _SURFACE_ON_DISK,
    _canonical_digest,
    _expand_surfaces,
    fixture_path,
    load_fixture,
)

SCENARIO = "deferred_describe"


def test_a_recorded_surface_is_expanded_to_the_full_schema_block():
    """The fixture stores a pointer; the loaded document stores the schemas."""
    stored = json.loads(fixture_path(SCENARIO).read_text(encoding="utf-8"))
    # The on-disk form is a pointer, or there is nothing to expand and this
    # scenario does not exercise the saving at all.
    assert stored["tool_surfaces"], f"{SCENARIO} recorded no tool surface"
    assert all(v == _SURFACE_ON_DISK for v in stored["tool_surfaces"].values()), (
        "the snapshot still stores an inline surface, so the shared store is "
        "not what it is being read from")

    loaded = load_fixture(SCENARIO)
    for digest, surface in loaded["tool_surfaces"].items():
        assert isinstance(surface, list) and surface, (
            f"{digest} did not expand to a schema list; a pointer compared as "
            f"a pointer measures no tool surface")
        names = {((entry.get("function") or {}).get("name")) for entry in surface}
        assert names, f"{digest} expanded to entries that name no tool"
        # The block is the 28-schema surface the recorder writes, not a stub.
        assert len(surface) > 1, f"{digest} expanded to {len(surface)} entries"


def test_a_surface_file_is_named_by_the_digest_of_what_it_holds():
    """Every file in the shared store hashes to its own name."""
    files = sorted(SURFACE_DIR.glob("*.json"))
    assert files, (
        f"no stored tool surfaces under {SURFACE_DIR}; the fixtures fall back "
        f"to the pointer and nothing is expanded")
    for path in files:
        surface = json.loads(path.read_text(encoding="utf-8"))
        assert _canonical_digest(surface) == path.stem, (
            f"{path.name} holds a payload filed under a different digest, so a "
            f"snapshot naming that digest compares a surface nobody recorded")


def test_a_payload_under_the_wrong_digest_is_refused(monkeypatch, tmp_path):
    """The digest check refuses rather than silently comparing a wrong surface.

    A control for the check above: copy a real surface under a different name
    and show the expansion refuses it. Without this, the check could be a
    function that always returns its first argument and every file still
    "passes".
    """
    real = sorted(SURFACE_DIR.glob("*.json"))[0]
    wrong = tmp_path / ("0" * 64 + ".json")
    wrong.write_text(real.read_text(encoding="utf-8"), encoding="utf-8")

    monkeypatch.setattr(
        "tests._core_parity_support._surface_path", lambda digest: wrong)
    with pytest.raises(ValueError, match="edited without its name"):
        _expand_surfaces({"0" * 64: _SURFACE_ON_DISK})
