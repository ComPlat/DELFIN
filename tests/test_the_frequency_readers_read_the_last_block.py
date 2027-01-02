"""Every frequency reader answers from the LAST ``VIBRATIONAL FREQUENCIES`` block.

An ORCA output with a repeated or compound frequency run prints one block per
pass. ``api.extract_imaginary_frequencies`` and the text reader behind
``imag.collect_imaginary_modes`` scanned the whole file, so a structure with
one imaginary mode per pass was reported with two (``is_ts`` False).
``api.extract_vibrational_modes`` read the FIRST block and the first IR table.
All of them now take the block from
:func:`delfin.agent.energy_profile.last_frequency_block`.

Fixture: ``tests/fixtures/orca_two_freq_blocks/nh3_two_freq.out`` is a
synthetic fixture in the layout ORCA 6.1.1 prints for ``nh3_two_freq.inp``
beside it: planar NH3, job 1 HF/STO-3G Freq, then a ``$new_job`` HF/3-21G
Freq on the same geometry. It carries the numbers of that run and only the
lines the readers use (a real output cannot ship: the licence guard refuses
it). Each job prints one block with one imaginary mode (the umbrella
inversion): -1117.82 cm-1 in job 1 and -520.08 cm-1 in job 2. The
single-block control is job 1 alone (the output cut before the
``JOB NUMBER 2`` banner), which every reader read the same way before the
change.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from delfin import api, imag

FIXTURE = (Path(__file__).resolve().parent / "fixtures" / "orca_two_freq_blocks"
           / "nh3_two_freq.out")
JOB2_BANNER = "JOB NUMBER  2"


def _line_of(needle: str) -> int:
    """1-based line of the one fixture line holding ``needle``."""
    hits = [n for n, ln in enumerate(
        FIXTURE.read_text(encoding="utf-8").splitlines(), 1) if needle in ln]
    assert len(hits) == 1, (needle, hits)
    return hits[0]


#: the imaginary mode of each job, as the readers must locate it
JOB1_IMAG_LINE = _line_of("-1117.82 cm**-1  ***imaginary mode***")
JOB2_IMAG_LINE = _line_of("-520.08 cm**-1  ***imaginary mode***")


@pytest.fixture()
def two_pass(tmp_path: Path) -> Path:
    folder = tmp_path / "two_pass"
    folder.mkdir()
    shutil.copy(FIXTURE, folder / "nh3_two_freq.out")
    return folder


@pytest.fixture()
def one_pass(tmp_path: Path) -> Path:
    folder = tmp_path / "one_pass"
    folder.mkdir()
    text = FIXTURE.read_text(encoding="utf-8")
    cut = text.index(JOB2_BANNER)
    (folder / "nh3_job1.out").write_text(
        text[:text.rfind("\n", 0, cut) + 1], encoding="utf-8")
    return folder


def test_the_fixture_is_a_synthetic_two_pass_output():
    text = FIXTURE.read_text(encoding="utf-8")
    assert text.startswith(
        "# SYNTHETIC test fixture written for DELFIN -- not ORCA output\n")
    assert text.count("JOB NUMBER") == 2
    assert text.count("VIBRATIONAL FREQUENCIES") == 2
    assert text.count("***imaginary mode***") == 2
    assert text.count("****ORCA TERMINATED NORMALLY****") == 1


def test_imaginary_frequencies_count_the_last_pass_only(two_pass):
    res = api.extract_imaginary_frequencies(str(two_pass))
    assert res.error is None
    assert res.n_imag == 1
    assert [(m.mode_index, m.frequency_cm) for m in res.modes] == [(6, -520.08)]
    assert res.most_negative == -520.08
    assert res.is_ts is True
    assert res.is_minimum is False
    # the line is still counted from the start of the whole output
    assert res.most_negative_line == JOB2_IMAG_LINE
    line = FIXTURE.read_text(encoding="utf-8").splitlines()[JOB2_IMAG_LINE - 1]
    assert "-520.08 cm**-1  ***imaginary mode***" in line


def test_vibrational_modes_come_from_the_last_pass(two_pass):
    res = api.extract_vibrational_modes(str(two_pass))
    assert res.error is None
    assert res.n_modes == 12
    assert res.n_imag == 1
    by_index = {m.mode_index: m for m in res.modes}
    assert by_index[6].frequency_cm == -520.08
    assert by_index[6].is_imaginary is True
    assert by_index[7].frequency_cm == 1782.91
    assert by_index[11].frequency_cm == 3857.37
    # the IR intensities are those of the same pass (job 1 printed 9.98 and
    # 7.14 km/mol for modes 7 and 11)
    assert by_index[7].ir_intensity == 39.15
    assert by_index[11].ir_intensity == 20.58


def test_the_text_reader_counts_the_last_pass_only(two_pass):
    out = two_pass / "nh3_two_freq.out"
    assert imag._collect_imaginary_modes_text(str(out)) == [(6, -520.08)]
    assert imag.collect_imaginary_modes(str(out)) == [(6, -520.08)]


def test_a_single_pass_output_reads_as_before(one_pass):
    """Control: job 1 alone gives the one-block answer on both codes."""
    out = next(one_pass.glob("*.out"))
    assert out.read_text(encoding="utf-8").count("VIBRATIONAL FREQUENCIES") == 1
    res = api.extract_imaginary_frequencies(str(one_pass))
    assert (res.n_imag, res.most_negative, res.most_negative_line, res.is_ts) \
        == (1, -1117.82, JOB1_IMAG_LINE, True)
    vib = api.extract_vibrational_modes(str(one_pass))
    by_index = {m.mode_index: m for m in vib.modes}
    assert (vib.n_modes, by_index[6].frequency_cm, by_index[7].ir_intensity) \
        == (12, -1117.82, 9.98)
    assert imag._collect_imaginary_modes_text(str(out)) == [(6, -1117.82)]


def test_an_output_without_a_frequency_block_is_named(tmp_path):
    """Control: no block keeps the 'no Freq section' answer."""
    (tmp_path / "sp.out").write_text(
        "FINAL SINGLE POINT ENERGY      -56.0\n", encoding="utf-8")
    assert api.extract_imaginary_frequencies(str(tmp_path)).error \
        == "no Freq section (run with !Freq or !Opt Freq)"
    assert api.extract_vibrational_modes(str(tmp_path)).error \
        == "no Freq section in output"
    assert imag._collect_imaginary_modes_text(str(tmp_path / "sp.out")) == []
