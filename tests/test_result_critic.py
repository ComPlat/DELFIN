"""Tests for the scientific-correctness critic.

The critic must catch results that are numerically "done" but wrong:
imaginary frequencies on a minimum, wrong imaginary count for a TS,
spin contamination, non-converged SCF, non-terminated runs, positive
electronic energy. It only reports — never edits, never loosens
convergence — and never raises.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.agent import result_critic as rc


_TERM = "ORCA TERMINATED NORMALLY\n"
_ENERGY = "FINAL SINGLE POINT ENERGY     -1234.567890\n"
_OPT = "GEOMETRY OPTIMIZATION CYCLE   12\nTHE OPTIMIZATION HAS CONVERGED\n"
_FREQ = "VIBRATIONAL FREQUENCIES\n"
#: a closed frequency list with real modes only: a minimum
_FREQ_MIN = _FREQ + "   6:   250.00 cm**-1\n\n"


def _spin_block(dev: float) -> str:
    return (
        "UHF SPIN CONTAMINATION\n"
        " Expectation value of <S**2>     :     0.7600\n"
        " Ideal value S*(S+1) for S=1/2   :     0.7500\n"
        f" Deviation                       :     {dev:.4f}\n"
    )


def _imag(*freqs) -> str:
    lines = [_FREQ]
    for i, f in enumerate(freqs, start=6):
        lines.append(f"   {i}:   {f:.2f} cm**-1   ***imaginary mode***\n")
    lines.append("\n")          # ORCA closes the mode list with a blank line
    return "".join(lines)


def _write(tmp_path, name, content) -> Path:
    p = tmp_path / name
    p.write_text(content)
    return p


def _codes(crits):
    return {c.rule for c in crits}


def test_clean_minimum_is_all_ok(tmp_path):
    out = _write(tmp_path, "ok.out",
                 _TERM + _ENERGY + _OPT + _FREQ_MIN + _spin_block(0.01))
    crits = rc.critique_output(out)
    assert rc.worst_level(crits) == "ok"
    assert "no-imag" in _codes(crits)
    assert "geom-converged" in _codes(crits)


def test_minimum_with_imaginary_is_error(tmp_path):
    out = _write(tmp_path, "saddle.out",
                 _TERM + _ENERGY + _OPT + _imag(-250.31))
    crits = rc.critique_output(out)
    assert rc.worst_level(crits) == "error"
    flag = next(c for c in crits if c.rule == "min-has-imag")
    assert "saddle point" in flag.reason


def test_small_imaginary_is_warn_not_error(tmp_path):
    out = _write(tmp_path, "soft.out", _TERM + _ENERGY + _OPT + _imag(-12.0))
    crits = rc.critique_output(out)
    flag = next(c for c in crits if c.rule == "min-has-imag")
    assert rc.finding_level(flag) == "warn"
    assert "numerical" in flag.reason


def _echo(*lines) -> str:
    """An ORCA 6 input echo section carrying *lines* as the input."""
    body = "".join(f"| {i:2d}> {line}\n" for i, line in enumerate(lines, 1))
    return ("=" * 80 + "\n" + " " * 39 + "INPUT FILE\n" + "=" * 80 + "\n"
            "NAME = job.inp\n" + body
            + f"| {len(lines) + 1:2d}> " + " " * 26 + "****END OF INPUT****\n"
            + "=" * 80 + "\n\n")


#: A contributors' line of the kind ORCA 6 prints in the header of every
#: output, before the input echo (synthetic wording).
_CREDITS = ("   A. Contributor  : VdW corrections, initial TS optimization, "
            "DFT functionals\n")
_OPTTS = _echo("! HF STO-3G OptTS Freq", "* xyz 0 1", "H 0 0 0", "H 0 0 0.74",
               "*")


def test_ts_needs_exactly_one_imaginary(tmp_path):
    one = _write(tmp_path, "ts1.out",
                 _OPTTS + _TERM + _ENERGY + _imag(-450.0))
    assert "ts-one-imag" in _codes(rc.critique_output(one))

    none = _write(tmp_path, "ts0.out", _OPTTS + _TERM + _ENERGY + _FREQ_MIN)
    c0 = rc.critique_output(none)
    assert "ts-no-imag" in _codes(c0) and rc.worst_level(c0) == "warn"

    many = _write(tmp_path, "ts2.out",
                  _OPTTS + _TERM + _ENERGY + _imag(-450.0, -120.0))
    c2 = rc.critique_output(many)
    assert "ts-many-imag" in _codes(c2) and rc.worst_level(c2) == "error"


def test_the_credits_header_does_not_make_a_freq_run_a_ts_search(tmp_path):
    """Named input that makes it fail: the contributors' header line
    "initial TS optimization" ahead of a plain ``! HF Freq`` echo. Red on
    12b8eb66f, whose job-kind reader searched the whole text for "ts
    optimization" and passed the imaginary mode as ts-one-imag/ok."""
    out = _write(tmp_path, "freq.out",
                 _CREDITS + _echo("! HF STO-3G Freq", "* xyz 0 1", "H 0 0 0",
                                  "H 0 0 0.74", "*")
                 + _TERM + _ENERGY + _imag(-450.0))
    crits = rc.critique_output(out)
    flag = next(c for c in crits if c.rule.endswith("imag"))
    assert (flag.rule, rc.finding_level(flag)) == ("min-has-imag", "error")


def test_free_text_outside_the_echo_never_names_a_ts(tmp_path):
    """"transition state" / "OptTS" in program text, with no echo at all
    (a cut file): the kind is unknown, judged as a minimum, never as TS."""
    text = (_CREDITS + "OptTS\nsearching for a transition state\n"
            + _TERM + _ENERGY + _imag(-450.0))
    assert "ts" not in rc._job_kind(text)
    crits = rc.critique_output(_write(tmp_path, "cut.out", text))
    assert "min-has-imag" in _codes(crits)


@pytest.mark.parametrize("lines", [
    ("! B3LYP def2-SVP OptTS Freq",),
    ("! optts freq",),
    ("! XTB ScanTS", "%geom Scan B 0 1 = 1.0, 2.0, 10 end end"),
    ("! XTB NEB-TS Freq", '%neb NEB_End_XYZFile "p.xyz" end'),
    ("! XTB FAST-NEB-TS",),
    ("! XTB NEB-CI",),
    ("! B3LYP def2-SVP Opt Freq", "%geom", "  TS_Mode {B 0 1} end", "end"),
    ("! B3LYP def2-SVP Opt Freq", "%geom TS_Search EF end"),
])
def test_a_ts_search_is_read_from_the_input_echo(lines, tmp_path):
    text = _CREDITS + _echo(*lines, "* xyz 0 1", "H 0 0 0", "H 0 0 0.74", "*")
    assert "ts" in rc._job_kind(text)
    out = _write(tmp_path, "ts.out", text + _TERM + _ENERGY + _imag(-450.0))
    assert "ts-one-imag" in _codes(rc.critique_output(out))


@pytest.mark.parametrize("lines", [
    ("! B3LYP def2-SVP Opt Freq",),
    ("! B3LYP def2-SVP Opt Freq  # OptTS later",),
    ("! XTB NEB Freq",),
    # TS_Mode outside %geom is no keyword ORCA reads as a TS search.
    ("! B3LYP def2-SVP Freq", "%output TS_Mode end"),
])
def test_a_minimum_echo_is_not_a_ts_search(lines):
    text = _CREDITS + _echo(*lines, "* xyz 0 1", "H 0 0 0", "*")
    assert "ts" not in rc._job_kind(text)


def test_spin_contamination_thresholds(tmp_path):
    warn = _write(tmp_path, "w.out", _TERM + _ENERGY + _spin_block(0.30))
    assert rc.finding_level(next(c for c in rc.critique_output(warn)
                                 if c.rule == "spin-contamination")) == "warn"
    err = _write(tmp_path, "e.out", _TERM + _ENERGY + _spin_block(1.50))
    assert rc.finding_level(next(c for c in rc.critique_output(err)
                                 if c.rule == "spin-contamination")) == "error"


def test_scf_not_converged_is_error(tmp_path):
    out = _write(tmp_path, "scf.out", "SCF NOT CONVERGED\n" + _ENERGY)
    crits = rc.critique_output(out)
    assert "scf-not-converged" in _codes(crits)
    assert rc.worst_level(crits) == "error"


def test_no_termination_is_error(tmp_path):
    out = _write(tmp_path, "dead.out", _ENERGY + "some partial output\n")
    crits = rc.critique_output(out)
    assert "no-termination" in _codes(crits)
    assert rc.worst_level(crits) == "error"


def test_positive_energy_is_warn(tmp_path):
    out = _write(tmp_path, "pos.out",
                 _TERM + "FINAL SINGLE POINT ENERGY     12.34\n")
    assert "energy-nonneg" in _codes(rc.critique_output(out))


def test_folder_report_and_never_raises(tmp_path):
    _write(tmp_path, "a.out", _TERM + _ENERGY + _OPT + _FREQ_MIN)
    _write(tmp_path, "b.out", _imag(-300.0) + _TERM + _ENERGY)
    by_file = rc.critique_folder(tmp_path)
    assert set(by_file) == {"a.out", "b.out"}
    report = rc.format_report(by_file)
    assert "a.out" in report and "b.out" in report
    assert "never edits" in report
    # garbage input never raises
    assert rc.critique_output(tmp_path / "does-not-exist.out")
    assert rc.critique_folder("/no/such/dir") == {}


# ---------------------------------------------------------------------------
# Wave-10/s1 coverage gaps: opt without frequencies, soft SCF warnings.
# Both fixtures are abridged real-shape ORCA output (TNR, SCF cycles,
# geometry-convergence banner) -- the runs are numerically "done" yet
# the critic used to score them a clean ok.
# ---------------------------------------------------------------------------

_SCF_OK = (
    "SCF ITERATIONS\n"
    "ITER Energy        Delta-E\n"
    "1   -76.32643500\n"
    "2   -76.32643401\n"
    "Convergence achieved.\n")


def test_converged_opt_without_freq_is_a_warning(tmp_path):
    out = _write(tmp_path, "nofreq.out", _TERM + _ENERGY + _SCF_OK + _OPT)
    crits = rc.critique_output(out)
    flag = next(c for c in crits if c.rule == "opt-no-freq")
    assert rc.finding_level(flag) == "warn"
    assert "minimum" in flag.reason.lower()
    # Caution, not a hard failure: the run itself is complete.
    assert rc.worst_level(crits) == "warn"


def test_opt_with_freq_scores_clean_again(tmp_path):
    out = _write(tmp_path, "withfreq.out", _TERM + _ENERGY + _OPT + _FREQ_MIN)
    crits = rc.critique_output(out)
    assert "opt-no-freq" not in _codes(crits)


def test_soft_scf_warning_is_flagged_even_when_run_ends_green(tmp_path):
    out = _write(
        tmp_path, "soft.out",
        _TERM + _ENERGY + _SCF_OK
        + "Warning: SCF was not fully converged.\n"
        + "The SCF procedure does not converge.\n"
        + _OPT)
    crits = rc.critique_output(out)
    flag = next(c for c in crits if c.rule == "scf-not-fully-converged")
    assert rc.finding_level(flag) == "warn"
    assert rc.worst_level(crits) == "warn"


def test_soft_scf_warning_in_early_cycle_stays_a_warning(tmp_path):
    # ORCA prints the soft warning inside a running opt cycle and a
    # later cycle converges: caution, not a hard failure signal. The
    # hard failure must NOT be reported for this output.
    out = _write(
        tmp_path, "early.out",
        "GEOMETRY OPTIMIZATION CYCLE 1\n"
        "Warning: SCF was not fully converged.\n"
        "The SCF procedure does not converge.\n"
        "SCF CONVERGED AFTER 25 ITERATIONS\n"
        "GEOMETRY OPTIMIZATION CYCLE 4\n"
        "HURRAY! THE OPTIMIZATION HAS CONVERGED.\n"
        + _TERM)
    crits = rc.critique_output(out)
    codes = _codes(crits)
    assert "scf-not-fully-converged" in codes
    assert "scf-not-converged" not in codes
    assert rc.worst_level(crits) == "warn"


def test_hard_scf_failure_stays_an_error_alongside_the_soft_check(tmp_path):
    out = _write(tmp_path, "hard.out", "SCF NOT CONVERGED\n" + _TERM)
    crits = rc.critique_output(out)
    assert "scf-not-converged" in _codes(crits)
    assert rc.worst_level(crits) == "error"


def test_a_finding_without_evidence_is_refused():
    # Fail-closed: a finding must carry the values its verdict was made from.
    with pytest.raises(ValueError, match="no evidence"):
        rc._finding("warn", "demo", "a verdict nobody can check")


def test_a_finding_with_an_unknown_verdict_word_is_refused():
    with pytest.raises(ValueError, match="unknown verdict level"):
        rc._finding("fatal", "demo", "an unknown verdict word",
                    (("value", 1),))
