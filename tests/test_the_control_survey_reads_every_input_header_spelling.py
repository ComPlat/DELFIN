"""The survey reads the charge/multiplicity header however the .inp spells it.

ORCA accepts the coordinate header as ``* xyz c m`` and ``*xyz c m``, with
``xyzfile`` and a file name, with a trailing ``#`` comment, and in any letter
case ("The ORCA input is NOT case sensitive", manual 6.1.1 sec. 2.1). DELFIN
itself writes the unspaced forms: ``*xyz`` (delfin/tadf_xtb.py,
delfin/guppy_sampling.py) and ``*xyzfile`` (delfin/guppy_sampling.py).

The survey's own regex (control_survey._CHARGE_MULT_RE, origin/main) required
``*``, mandatory whitespace, the bare word ``xyz``, and nothing after the
multiplicity, so every one of those real spellings surveyed as
charge=None, multiplicity=None. These tests drive the survey's own entry
points (``system`` and the CLI ``main``) on synthetic run folders -- no
archive file is copied in -- and demand the numbers the input declares.

RED ON origin/main: every test except the control fails, each because the
survey's copy misses its spelling.
"""
from __future__ import annotations

import json

import pytest

from delfin.orca_knowledge import control_survey as cs

CONTROL_NO_CHARGE = (
    "# synthetic fixture, charge/multiplicity NOT in CONTROL\n"
    "NAME=Spellings\n"
    "method=classic\n"
    "functional=B3LYP\n"
)


def make_run(tmp_path, header: str, name: str = "run1"):
    """A minimal run folder whose input header carries the charge/mult."""
    d = tmp_path / name
    d.mkdir(parents=True)
    (d / "CONTROL.txt").write_text(CONTROL_NO_CHARGE)
    (d / "input.inp").write_text(
        "! B3LYP def2-SVP OPT\n"
        f"{header}\n"
        "Ni 0.0 0.0 0.0\n"
        "*\n"
    )
    (d / "output.out").write_text("ORCA TERMINATED NORMALLY\n")
    return d


# Each spelling, and the (charge, multiplicity) the input declares.
SPELLINGS = [
    pytest.param("* xyz 1 2", (1, 2), id="control-spaced-spelling-already-read"),
    pytest.param("*xyz 0 1", (0, 1), id="no-space-as-delfin-writes-it"),
    pytest.param("* xyzfile 0 2 geom.xyz", (0, 2), id="xyzfile-with-file-name"),
    pytest.param("* xyz 0 1 # note", (0, 1), id="trailing-comment-after-mult"),
    pytest.param("* XYZ 0 1", (0, 1), id="upper-case-keyword"),
    pytest.param("*XYZFile -1 4 geom.xyz", (-1, 4), id="mixed-case-no-space"),
]


@pytest.mark.parametrize("header,expected", SPELLINGS)
def test_system_reads_the_header_from_the_input(tmp_path, header, expected):
    d = make_run(tmp_path, header)
    sysd = cs.system(str(d))
    assert sysd["charge"] == expected[0], (
        f"input header {header!r} must survey as charge {expected[0]}"
    )
    assert sysd["multiplicity"] == expected[1]
    assert sysd["charge_source"] == "orca_input"
    assert sysd["multiplicity_source"] == "orca_input"


@pytest.mark.parametrize("header,expected", SPELLINGS)
def test_survey_cli_records_the_header(tmp_path, header, expected):
    """The CLI entry point itself, not just the helper, must carry the numbers."""
    root = tmp_path / "root"
    make_run(root, header)
    out = tmp_path / "survey.jsonl"
    assert cs.main([str(root), "--out", str(out)]) == 0
    records = [json.loads(line) for line in
               out.read_text(encoding="utf-8").splitlines()]
    assert len(records) == 1
    assert records[0]["system"]["charge"] == expected[0]
    assert records[0]["system"]["multiplicity"] == expected[1]


def test_initial_inp_answers_when_there_is_no_input_inp(tmp_path):
    """The survey asks initial.inp when the run has no input.inp."""
    d = tmp_path / "run1"
    d.mkdir()
    (d / "CONTROL.txt").write_text(CONTROL_NO_CHARGE)
    (d / "initial.inp").write_text("! B3LYP\n*xyzfile 1 3 geom.xyz\n"
                                   "Ni 0.0 0.0 0.0\n*\n")
    sysd = cs.system(str(d))
    assert sysd["charge"] == 1
    assert sysd["multiplicity"] == 3


def test_input_inp_is_asked_first(tmp_path):
    """With both files present, input.inp's header is the run's answer."""
    d = make_run(tmp_path, "* xyz 2 1")
    (d / "initial.inp").write_text("! B3LYP\n* xyz -3 5\nNi 0.0 0.0 0.0\n*\n")
    sysd = cs.system(str(d))
    assert (sysd["charge"], sysd["multiplicity"]) == (2, 1)


def test_an_oversized_input_file_is_not_read(tmp_path, monkeypatch):
    """The survey's size bound holds: a header in an oversized input.inp
    is skipped, and initial.inp (small) still answers."""
    monkeypatch.setattr(cs, "MAX_FILE_SIZE", 40)  # input.inp is 51 B,
    # initial.inp below is 35 B: the bound must skip the first, read the second
    d = tmp_path / "run1"
    d.mkdir()
    (d / "CONTROL.txt").write_text(CONTROL_NO_CHARGE)
    (d / "input.inp").write_bytes(
        (b"! B3LYP\n* xyz 9 9\n" + b"x" * (cs.MAX_FILE_SIZE + 1)))
    (d / "initial.inp").write_text("! B3LYP\n* xyz 0 1\nNi 0.0 0.0 0.0\n*\n")
    sysd = cs.system(str(d))
    assert (sysd["charge"], sysd["multiplicity"]) == (0, 1)
