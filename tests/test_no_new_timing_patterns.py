"""The timing-pattern guard: a new timing-dependent wait in tests/ must be
listed in tests/fixtures/timing_dependent_tests.txt.

The pattern: a fixed duration standing in for a condition -- a sleep or a
bounded Event wait racing a thread, where the assertion then depends on
the machine, not the claim (#978 and ft1's two tests were both this).
A test with the pattern must carry a line in the fixture list with an
owner, a reproduction and an expiry date.

Red on origin/main for an unlisted pattern: the scan finds
Event().wait(<constant>) as a pure duration holder in
tests/test_a_session_end_stage_has_its_own_budget.py, which the empty
fixture list does not cover.
"""
import pathlib
import re

import pytest  # noqa: F401 -- keeper: guard tests conventionally carry pytest

TESTS = pathlib.Path(__file__).parent
FIXTURE = TESTS / "fixtures" / "timing_dependent_tests.txt"

# The defect shape: a constant-duration wait used as a stand-in for a
# condition (the thread acts after N seconds; the assert races it). A
# .wait(N) that waits ON an event is the correct shape and is not flagged.
_DURATION_WAIT = re.compile(
    r"\b(?:threading\.Event\(\)|[a-z_]+_ev\b|[a-z_]+_event\b)"
    r"\s*\.wait\(\s*\d+(?:\.\d+)?\s*\)")


def _listed_paths():
    rows = set()
    for line in FIXTURE.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        rows.add(line.split("|")[0].strip())
    return rows


def test_no_unlisted_timing_pattern():
    """A timing pattern in tests/ must be named in the fixture list."""
    listed = _listed_paths()
    offenders = []
    for path in sorted(TESTS.rglob("*.py")):
        rel = str(path.relative_to(TESTS))
        text = path.read_text(encoding="utf-8", errors="replace")
        if _DURATION_WAIT.search(text) and rel not in listed:
            offenders.append(rel)
    assert not offenders, (
        "a fixed-duration wait that is not in "
        f"{FIXTURE.name}: {offenders} -- list it with owner, "
        "reproduction and expiry, or wait on the real condition")


def test_fixture_rows_carry_owner_and_expiry():
    """A listed row without owner, reproduction and expiry is not a record."""
    for line in FIXTURE.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        fields = [f.strip() for f in stripped.split("|")]
        assert len(fields) >= 5, f"row lacks an expiry date: {stripped[:80]}"
        assert fields[2], f"row lacks an owner: {stripped[:80]}"
        assert fields[3], f"row lacks a reproduction: {stripped[:80]}"
