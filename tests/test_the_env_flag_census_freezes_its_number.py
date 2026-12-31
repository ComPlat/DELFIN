"""The environment flags read in more than one module are frozen; the number may only go down.

``delfin.agent.env_flags`` counts every ``DELFIN_*``/``WEDDELL_*``/``LOOP_*``
read in ``delfin/``. A setting read in two modules is two readers that can
drift apart (two defaults, two parsers). The recorded list is
``tests/fixtures/env_flag_census.txt``, in the shape of the clone census
(``tests/test_the_duplication_census_freezes_its_number.py``):

* a flag that is read in a second module and has no row fails (a new
  second reader is a defect to merge, or a row to review);
* a recorded flag that gained a reader module fails until the row is
  re-recorded, so the growth is a reviewed diff;
* a row whose flag fell back to one module (or is gone) fails as stale --
  without that direction the fixture would outlive its findings.

Re-record with ``delfin-dev envflags --write``, which refuses when the number
of multi-module flags rises.
"""
from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

from delfin.agent import env_flags

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "env_flag_census.txt"


@pytest.fixture(scope="module")
def measured() -> dict[str, set[str]]:
    return env_flags.modules_of(env_flags.census(ROOT))


@pytest.fixture(scope="module")
def recorded() -> dict[str, set[str]]:
    return env_flags.load_fixture(FIXTURE)


def test_no_flag_gained_a_second_reader_module(measured, recorded):
    new = sorted(set(measured) - set(recorded))
    assert not new, (
        f"{len(new)} flag(s) are now read in more than one module: "
        + "; ".join(f"{f}: {sorted(measured[f])}" for f in new)
        + ". Merge the second reader into the first, or re-record with "
        "`delfin-dev envflags --write` and say why in the pull request.")


def test_no_recorded_flag_grew_a_reader(measured, recorded):
    grew = {f: sorted(measured[f] - recorded[f]) for f in recorded
            if f in measured and measured[f] - recorded[f]}
    assert not grew, f"recorded flags gained reader modules: {grew}"


def test_no_recorded_row_is_stale(measured, recorded):
    stale = sorted(f for f in recorded
                   if f not in measured or recorded[f] - measured[f])
    assert not stale, (
        f"rows that no longer hold (the flag left a module): {stale}; "
        "re-record with `delfin-dev envflags --write` -- the number went down")


def _tree(tmp_path: Path, files: dict[str, str]) -> Path:
    for rel, text in files.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(textwrap.dedent(text), encoding="utf-8")
    return tmp_path


_TWO_READERS = {
    "delfin/__init__.py": "",
    "delfin/a.py": 'import os\nX = os.environ.get("DELFIN_SHARED_KNOB")\n',
    "delfin/b.py": 'import os\nY = os.getenv("DELFIN_SHARED_KNOB")\n'
                   'Z = os.getenv("DELFIN_SHARED_KNOB")\n',
    "delfin/c.py": 'import os\nW = os.environ["DELFIN_ONLY_HERE"]\n'
                   'V = os.environ["DELFIN_ONLY_HERE"]\n',
}


def test_multi_module_counts_modules_not_reads(tmp_path):
    """Two reads in ONE module are one reader: ``DELFIN_ONLY_HERE`` is read
    twice in c.py and is not a row; ``DELFIN_SHARED_KNOB`` is read in a.py and
    b.py and is."""
    c = env_flags.census(_tree(tmp_path, _TWO_READERS))
    assert set(env_flags.multi_module(c)) == {"DELFIN_SHARED_KNOB"}


def test_write_refuses_a_rising_number_and_records_a_falling_one(tmp_path, capsys):
    """``--write`` is the person's door, and it only opens downward."""
    root = _tree(tmp_path, _TWO_READERS)
    fixture = root / "tests" / "fixtures" / "env_flag_census.txt"
    fixture.parent.mkdir(parents=True)
    fixture.write_text(env_flags.render({}), encoding="utf-8")
    assert env_flags.main(["--root", str(root), "--write"]) == 1
    assert "ROSE" in capsys.readouterr().err
    assert env_flags.load_fixture(fixture) == {}
    fixture.write_text(env_flags.render(env_flags.census(root)), encoding="utf-8")
    (root / "delfin" / "b.py").write_text("Y = 1\n", encoding="utf-8")
    assert env_flags.main(["--root", str(root), "--write"]) == 0
    assert env_flags.load_fixture(fixture) == {}


def test_a_malformed_row_is_refused_not_skipped():
    with pytest.raises(env_flags.CensusError):
        env_flags.parse("DELFIN_X\tdelfin/a.py\n")          # one module only
    with pytest.raises(env_flags.CensusError):
        env_flags.parse("NOT_A_FLAG\tdelfin/a.py|delfin/b.py\n")
