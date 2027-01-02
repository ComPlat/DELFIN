"""A frequency block that was cut off answers "unknown", never "0 imaginary".

ORCA 6.1.1 prints a frequency block as (the fixture's second block, from
its header at line ``H2``)::

    -----------------------
    VIBRATIONAL FREQUENCIES
    -----------------------

    Scaling factor for frequencies =  1.000000000  (already applied!)

         0:       0.00 cm**-1
         ...
        11:    3857.37 cm**-1
    <blank>
    <blank>
    ------------
    NORMAL MODES

A job killed during the print leaves the mode list without the blank line
that ends it. Reading that tail counts only the modes printed so far: cut
before mode 6 (the imaginary one), a saddle read as a minimum, which is the
answer IMAG and ``is_ts`` act on. The block is complete when its mode list
is closed by a whole line that is not a mode line AND, where the pass states
its ``Number of atoms`` N, its last index is 3N-1 (ORCA numbers every mode,
the zero modes included); the ``NORMAL MODES`` table is not required (a cut
between the list and that table loses no frequency).

When the LAST block is cut off the answer is unknown, even when an earlier
pass printed a complete block: in the fixture the earlier block is job 1 at
HF/STO-3G (-1117.82 cm-1) and the cut one job 2 at HF/3-21G (-520.08 cm-1).
An earlier block belongs to another pass (another level, or in a compound
run another geometry); reporting it as the answer of the output would put
job 1's mode on job 2's structure.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from delfin import api, imag
from delfin.agent import energy_profile as ep
from delfin.gibbs_profile import discover

FIXTURE = (Path(__file__).resolve().parent / "fixtures" / "orca_two_freq_blocks"
           / "nh3_two_freq.out")
TEXT = FIXTURE.read_text(encoding="utf-8")
LINES = TEXT.splitlines(keepends=True)


#: 1-based line numbers of the two ``VIBRATIONAL FREQUENCIES`` headers. In
#: the layout ORCA prints, the header is followed by a rule, a blank, the
#: scaling line (H+3), a blank, modes 0..11 (H+5 .. H+16), two blanks and
#: the ``NORMAL MODES`` title (H+20).
H1, H2 = [i + 1 for i, ln in enumerate(LINES)
          if ln.strip() == "VIBRATIONAL FREQUENCIES"]


def _upto(line_no: int, extra: str = "") -> str:
    """The fixture up to and including 1-based ``line_no``, plus ``extra``."""
    return "".join(LINES[:line_no]) + extra


#: second block cut in the middle of its frequency list, before mode 6 (the
#: imaginary one): the PR head read this tail as 0 imaginary, a minimum
CUT_MID_SECOND = _upto(H2 + 10)
#: second block cut in the middle of its list, after mode 6 (mode 8 printed)
CUT_MID_SECOND_AFTER_IMAG = _upto(H2 + 13)
#: first (only) block cut before its imaginary mode 6 is printed
CUT_BEFORE_IMAG = _upto(H1 + 10)
#: second block: last mode line printed, the closing blank line not yet
CUT_AT_LAST_MODE = _upto(H2 + 16)
#: second block: cut in the middle of the last mode line
CUT_MID_LINE = _upto(H2 + 15, "    11:    3857")
#: second block: header and preamble printed, no mode yet
CUT_IN_PREAMBLE = _upto(H2 + 3)
#: second block: cut in the leading spaces of mode 6's line -- a blank-looking
#: fragment without its newline, not the blank line that closes the list
CUT_IN_INDENT = _upto(H2 + 10, "     ")
#: second block: cut mid-line (before ``cm**-1``), then a message a wrapper
#: appended after the kill: a broken mode line does not close the list
CUT_THEN_MESSAGE = _upto(H2 + 10, "     6:    -520.08 cm\n\n"
                         "ORCA finished by error termination in Freq\n\n")
#: second block: a killed run cut at a line boundary before mode 6, with the
#: restart's banner appended after it. The blank line closes the list as
#: ORCA's own would; only the count does not fit: the last index is 5, and
#: the pass states 4 atoms (modes 0..11). The previous head read 0
#: imaginary here, a minimum.
RESTART_BANNER = ("\n                                 *****************\n"
                  "                                 * O   R   C   A *\n"
                  "                                 *****************\n\n")
CUT_THEN_RESTART = _upto(H2 + 10) + RESTART_BANNER
#: second block: list closed, cut before the NORMAL MODES table
CUT_BEFORE_NORMAL_MODES = _upto(H2 + 17)


def test_the_cut_points_are_where_the_names_say():
    assert LINES[H2 + 9].strip() == "5:       0.00 cm**-1"
    assert "***imaginary mode***" in LINES[H2 + 10]
    assert LINES[H2 + 12].strip() == "8:    1783.11 cm**-1"
    assert LINES[H1 + 9].strip() == "5:       0.00 cm**-1"
    assert "***imaginary mode***" in LINES[H1 + 10]
    assert LINES[H2 + 15].strip() == "11:    3857.37 cm**-1"
    assert LINES[H2 + 16].strip() == ""
    assert LINES[H2 + 2].startswith("Scaling factor")
    assert LINES[H2 + 19].strip() == "NORMAL MODES"


CUTS = {
    "mid_second_list": CUT_MID_SECOND,
    "mid_second_after_imag": CUT_MID_SECOND_AFTER_IMAG,
    "before_imag": CUT_BEFORE_IMAG,
    "at_last_mode": CUT_AT_LAST_MODE,
    "mid_line": CUT_MID_LINE,
    "in_preamble": CUT_IN_PREAMBLE,
    "in_indent": CUT_IN_INDENT,
    "then_message": CUT_THEN_MESSAGE,
    "then_restart": CUT_THEN_RESTART,
}


@pytest.mark.parametrize("name", sorted(CUTS))
def test_the_owner_answers_unknown(name):
    text = CUTS[name]
    assert ep.last_frequency_block(text) is None
    assert ep.imaginary_modes(text) is None
    assert ep.frequency_block_cut_off(text) is True


def test_a_list_closed_before_normal_modes_is_complete():
    text = CUT_BEFORE_NORMAL_MODES
    assert ep.frequency_block_cut_off(text) is False
    assert ep.imaginary_modes(text) == 1
    block = ep.last_frequency_block(text)
    assert "-520.08 cm**-1" in block and "-1117.82" not in block


def test_the_whole_output_still_reads_the_last_block():
    assert ep.frequency_block_cut_off(TEXT) is False
    assert ep.imaginary_modes(TEXT) == 1
    assert "-520.08" in ep.last_frequency_block(TEXT)


def test_no_header_is_not_a_cut_off_block():
    text = "FINAL SINGLE POINT ENERGY      -56.0\n"
    assert ep.frequency_block_cut_off(text) is False
    assert ep.last_frequency_block(text) is None


def _folder(tmp_path: Path, text: str) -> Path:
    (tmp_path / "cut.out").write_text(text, encoding="utf-8")
    return tmp_path


@pytest.mark.parametrize("name", ["mid_second_list", "mid_second_after_imag", "before_imag", "then_restart"])
def test_imaginary_frequencies_are_unknown_not_zero(tmp_path, name):
    res = api.extract_imaginary_frequencies(str(_folder(tmp_path, CUTS[name])))
    assert res.error is not None and "cut off" in res.error
    assert res.is_ts is None and res.is_minimum is None
    assert res.modes == []


@pytest.mark.parametrize("name", ["mid_second_list", "mid_second_after_imag", "before_imag", "then_restart"])
def test_vibrational_modes_are_unknown(tmp_path, name):
    res = api.extract_vibrational_modes(str(_folder(tmp_path, CUTS[name])))
    assert res.error is not None and "cut off" in res.error
    assert res.modes == []


@pytest.mark.parametrize("name", ["mid_second_list", "mid_second_after_imag", "before_imag", "then_restart"])
def test_the_text_reader_answers_none(tmp_path, name):
    out = _folder(tmp_path, CUTS[name]) / "cut.out"
    assert imag._collect_imaginary_modes_text(str(out)) is None


@pytest.mark.parametrize("name", ["mid_second_list", "mid_second_after_imag", "before_imag", "then_restart"])
def test_discover_keeps_the_kind_unknown(tmp_path, name):
    out = _folder(tmp_path, CUTS[name]) / "cut.out"
    assert discover.imaginary_frequencies(CUTS[name]) is None
    rec = discover.read_record(out, tmp_path)
    assert rec.kind == discover.Kind.UNKNOWN
    assert any("cut off" in w for w in rec.warnings)


def test_discover_reads_a_complete_block_as_before(tmp_path):
    assert discover.imaginary_frequencies(CUT_BEFORE_NORMAL_MODES) == (-520.08,)
    assert discover.imaginary_frequencies(TEXT) == (-520.08,)


# --------------------------------------------------------------------------
# the callers: each reads the unknown as unknown, none as 0 imaginary


@pytest.fixture()
def cut_out(tmp_path: Path) -> Path:
    return _folder(tmp_path, CUT_MID_SECOND) / "cut.out"


def test_collect_imaginary_modes_answers_none(cut_out):
    assert imag.collect_imaginary_modes(str(cut_out)) is None


def test_the_energy_mark_names_the_unknown(cut_out):
    mark = imag.imaginary_mode_mark(cut_out, {})
    assert "cut off" in mark and "unknown" in mark


def test_the_result_critic_does_not_call_it_a_minimum(cut_out):
    from delfin.agent import result_critic
    found = result_critic._check_frequencies(cut_out, {"freq"})
    assert [f.rule for f in found] == ["freq-cut-off"]
    assert found[0].severity == "warning"


def test_the_result_check_fails_closed(cut_out):
    from delfin.tools import result_checks
    assert result_checks._imag_count_and_modes(cut_out) == (None, None)


def test_the_thermochemistry_adapter_refuses(cut_out):
    from delfin.tools import _registry
    res = _registry.get("orca_th_opi").execute(
        cut_out.parent, output_file=str(cut_out))
    assert res.status.value == "failed"
    assert "cut off" in res.error and res.data["Nimag"] is None


def test_the_butane_verifier_counts_it_nowhere(cut_out):
    from delfin.agent.pack.benchmark.accept import w28_bt1_verify
    assert w28_bt1_verify._n_imag(cut_out) is None


def test_the_ts_verifier_skips_it(cut_out):
    from delfin.agent.pack.benchmark.accept import w20_or1_common
    ok, why = w20_or1_common.one_imaginary_mode(cut_out.parent)
    assert ok is False
    assert "no imaginary-mode lines parsed" in why


def test_the_restart_cut_is_a_count_and_not_a_line_question():
    """Without the pass's atom count the same text closes: the count is what
    makes it unknown, and an output that states no N keeps the line rule."""
    no_n = CUT_THEN_RESTART.replace("Number of atoms", "Atom count")
    assert ep.last_frequency_block(no_n) is not None
    assert ep.imaginary_modes(no_n) == 0
    assert ep._atoms_of_the_pass(TEXT, TEXT.rfind("VIBRATIONAL FREQUENCIES")) == 4


def test_the_atom_count_is_the_one_of_the_same_pass():
    """A pass states its own N: a later pass's count is not read back."""
    at = TEXT.find("VIBRATIONAL FREQUENCIES")
    changed = TEXT[:at] + re.sub(r"(Number of atoms\s*\.+\s*)4",
                                 r"\g<1>9", TEXT[at:])
    # job 1's block still closes with its own N = 4 (modes 0..11)
    assert ep._atoms_of_the_pass(changed, at) == 4
    # job 2 now states 9 atoms; its 12-mode list does not fit 3N-1 = 26
    assert ep.last_frequency_block(changed) is None


@pytest.mark.parametrize("name", ["in_indent", "then_message", "mid_line",
                                  "at_last_mode", "in_preamble"])
def test_the_line_rule_holds_without_an_atom_count(name):
    """An output that states no N keeps the line rule: each of these cuts is
    unknown on the closing line alone, not only on the 3N-1 count."""
    no_n = CUTS[name].replace("Number of atoms", "Atom count")
    assert "Number of atoms" not in no_n
    assert ep.last_frequency_block(no_n) is None


def test_a_list_past_3n_minus_1_is_read_and_named_by_the_count_critic(tmp_path):
    """Only a list that stops SHORT of 3N-1 is a cut. One that runs past it
    is read, so result_critic's freq-count-mismatch still names it as an
    error instead of a cut-off warning."""
    from delfin.agent import result_critic as rc
    at = TEXT.rfind("VIBRATIONAL FREQUENCIES")
    last = "    11:    3857.37 cm**-1\n"
    assert TEXT[at:].count(last) == 1
    long_ = TEXT[:at] + TEXT[at:].replace(last, last + "    12:    3900.00 cm**-1\n")
    assert ep.last_frequency_block(long_) is not None
    assert ep.imaginary_modes(long_) == 1
    out = tmp_path / "long.out"
    out.write_text(long_, encoding="utf-8")
    rules = {c.rule: rc.finding_level(c) for c in rc.critique_output(out)}
    assert rules.get("freq-count-mismatch") == "error"
    assert "freq-cut-off" not in rules
