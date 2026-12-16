"""The timing-pattern guard: a new timing-dependent wait in tests/ must be
listed in tests/fixtures/timing_dependent_tests.txt.

The pattern: a fixed duration standing in for a condition -- a sleep or a
bounded Event wait racing a thread, where the assertion then depends on
the machine, not the claim (#978 and ft1's two tests were both this).
A test with the pattern must carry a line in the fixture list with an
owner, a reproduction and an expiry date.

The scan is deliberately narrower than "any .wait(<constant>)": it matches
a wait on a dynamically built event (``threading.Event()``) or on a name
ending ``_ev``/``_event``. A wait on an ordinary local (``release.wait(30)``
in tests/test_a_session_end_stage_has_its_own_budget.py) is a bounded
shutdown grace inside the test's own fixture, not the racing shape this
guard is about, and is NOT flagged -- verified: that file carries two such
waits and the scan reports neither. The assertion is not vacuous: a wait on
an unlisted ``_ev`` name with a constant duration in a new test file fails
it.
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

#: And the same mistake in its other spelling: an elapsed-time UPPER BOUND in
#: an assertion -- ``time.monotonic() - started < 1.0``.  The thing measured
#: is how fast the runner was, not whether the code hung.  Measured on
#: 2026-12-08: 53 such assertions in tests/, 14 of them under two seconds
#: and those are the ones a loaded runner crosses (the w247 audit found one at
#: 1.8 s against a 1.0 s budget).  A bound at two seconds or above is a
#: "did not hang" ceiling, which is the property and is left alone.
_ELAPSED_BOUND = re.compile(
    r"assert\s+[^\n]*?"
    r"(?:time\.)?(?:monotonic|perf_counter|time)\(\)\s*-\s*\w+\s*<\s*"
    r"(\d+(?:\.\d+)?)")

#: Below this many seconds, an elapsed bound is measuring the machine.  At or
#: above it, it is the "did not hang" ceiling the file wanted.
TIGHT_BOUND_S = 2.0


def _tight_elapsed_bounds(text: str) -> list:
    """The sub-:data:`TIGHT_BOUND_S` elapsed bounds in *text*."""
    return [float(m.group(1)) for m in _ELAPSED_BOUND.finditer(text)
            if float(m.group(1)) < TIGHT_BOUND_S]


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
        # The other spelling, same registry: a sub-two-second elapsed bound in
        # an assertion is the machine being measured.  This file is exempt
        # because its own sensitivity check builds the pattern at runtime (and
        # the exemption is named here rather than left to a clever regex).
        if rel != pathlib.Path(__file__).name:
            tight = _tight_elapsed_bounds(text)
            if tight and rel not in listed:
                offenders.append(f"{rel} (elapsed bound {min(tight)}s)")
    assert not offenders, (
        "a timing pattern that is not in "
        f"{FIXTURE.name}: {offenders} -- list it with owner, "
        "reproduction and expiry, or wait on the real condition")


def test_the_elapsed_bound_scan_is_not_vacuous():
    """The bound scan matches the shape and not its neighbours.

    Three inputs, because the rule's value is entirely in where it draws the
    line: a tight bound is flagged, the same bound above the ceiling is not
    (it is a "did not hang" ceiling, and the audit's own file keeps several),
    and a deadline LOOP -- ``deadline = time.monotonic() + 30`` -- is not a
    bound in an assertion at all and must not be flagged, or the 180 polling
    loops in tests/ would all become offenders.
    """
    tight = "    assert time.monotonic() - started < 1.0\n"
    assert _tight_elapsed_bounds(tight) == [1.0], tight

    generous = "    assert time.monotonic() - started < 30\n"
    assert _tight_elapsed_bounds(generous) == [], generous

    loop = "    deadline = time.monotonic() + 30\n    while time.monotonic() < deadline:\n"
    assert _tight_elapsed_bounds(loop) == [], loop

    # And the shape in the wild: the CI-red budget this package replaced.
    real = "    assert time.monotonic() - t0 < 1.0\n"
    assert _tight_elapsed_bounds(real) == [1.0], real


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


def test_the_scan_is_not_vacuous_and_its_named_exclusion_holds():
    """The docstring makes two claims; both are checked rather than asserted.

    1. The scan CAN fail: an unlisted racing wait is reported. Without this,
       a regex that matched nothing would pass every run and the guard would
       measure only that the file parses.
    2. The scan does NOT flag the bounded shutdown grace the docstring names
       as excluded. That sentence once claimed the opposite -- that the scan
       found a duration holder in that file -- while the regex in fact
       matched nothing in it. Checking the claim keeps the docstring from
       drifting away from the code again.
    """
    # Built at runtime so this file's own source does not carry the pattern
    # the scan looks for -- the guard scans every file under tests/, its own
    # included, and a literal here would make it flag itself.
    sample = "    my_ev" + ".wait(" + "3)\n"
    assert _DURATION_WAIT.search(sample), (
        "the guard regex no longer matches a racing event wait; every run "
        "would pass and protect nothing")

    named = TESTS / "test_a_session_end_stage_has_its_own_budget.py"
    text = named.read_text(encoding="utf-8", errors="replace")
    assert "release.wait(" in text, (
        f"{named.name} no longer carries the bounded wait the guard's "
        "docstring names as excluded; update that sentence")
    assert not _DURATION_WAIT.search(text), (
        f"{named.name} now carries the racing pattern, so the docstring's "
        "exclusion is wrong and the file must be listed in the fixture")
