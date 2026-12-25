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


FIVE_SPELLINGS = {
    "test_a.py": "from pytest import mark\n\n@mark.person_side\ndef test_x():\n    pass\n",
    "test_b.py": "import pytest\nps = pytest.mark.person_side\n\n@ps\ndef test_x():\n    pass\n",
    "test_c.py": "import _person_side\n\ndef test_x():\n"
                 "    _person_side.skip_if_an_agent_started_the_suite()\n",
    "test_d.py": "import pytest\n\n@pytest.mark.parametrize('v', [pytest.param("
                 "1, marks=pytest.mark.person_side)])\ndef test_x(v):\n    pass\n",
    "test_e.py": "import importlib\nS = importlib.import_module('tui_service')\n",
}


def test_the_census_sees_every_spelling(tmp_path):
    for name, text in FIVE_SPELLINGS.items():
        (tmp_path / name).write_text(text)
    (tmp_path / "test_f.py").write_text('"""mentions person_side only."""\n')
    assert _person_side.census(tmp_path) == {"lines": 6, "files": 5}


def test_pr_hygiene_names_the_same_lines():
    import importlib.util
    script = TESTS.parent / ".github" / "ci" / "pr_hygiene.py"
    spec = importlib.util.spec_from_file_location("pr_hygiene", script)
    hygiene = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(hygiene)
    assert hygiene.PERSON_SIDE_NAMES == _person_side.NAMES_RE
    diff = "+++ b/tests/test_x.py\n" + "".join(
        f"+{line}\n" for text in FIVE_SPELLINGS.values()
        for line in text.splitlines())
    assert len(hygiene.person_side_added(diff)) == 6
