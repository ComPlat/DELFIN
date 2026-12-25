"""The number of person_side tests is pinned, so a new one is visible.

Input: every test file (``tests/_person_side.census``) and the pinned
numbers in tests/fixtures/person_side_count.txt.

Output: the two counts, compared exactly.

Semantics: a person_side test is skipped where an agent's shell started
the suite, so marking a failing test person_side makes it disappear from an
agent's run (CI still runs it). Each such change has to change the pinned
file too, in the same diff, where the review sees it; ``pr_hygiene`` also
lists the markers a pull request adds.
"""
from __future__ import annotations

from pathlib import Path

import _person_side

TESTS = Path(__file__).resolve().parent
PINNED = TESTS / "fixtures" / "person_side_count.txt"


def _pinned() -> dict:
    out = {}
    for line in PINNED.read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            what, count = line.split("\t")
            out[what] = int(count)
    return out


def test_the_person_side_count_is_the_pinned_one():
    now = _person_side.census(TESTS)
    assert now == _pinned(), (
        f"person_side tests now {now}, pinned {_pinned()}: update "
        f"{PINNED.relative_to(TESTS.parent)} in the same change")


def test_the_census_sees_a_decorator_a_module_mark_and_a_service(tmp_path):
    (tmp_path / "test_a.py").write_text(
        "import pytest\n\n@pytest.mark.person_side\ndef test_x():\n    pass\n")
    (tmp_path / "test_b.py").write_text(
        "import pytest\npytestmark = [pytest.mark.person_side]\n")
    (tmp_path / "test_c.py").write_text("from tests.tui_service import X\n")
    (tmp_path / "test_d.py").write_text('"""mentions person_side only."""\n')
    assert _person_side.census(tmp_path) == {"markers": 2, "service_files": 1}
