"""Seeded bad results must be caught by ``delfin.tools.result_checks.check_run``.

Every case here is a SYNTHETIC run written into ``tmp_path``: hand-authored
text in the ORCA output format, no private fixture store, no licensed-program
data, no host state. Nothing skips.

Red control (2026-12-12 audit, base b3b2c9e76): each "bad" case below is one
of the seeded defects the audit found ``check_run`` waving through. On
``origin/main`` these tests FAIL for the reason their name states; on this
branch they pass. The "good" / control cases at the end of the file pass on
BOTH trees — a control that is red on the base would mean the test measures
the environment, not the change.

Bad cases and what they exploit on the base:

1. ``crashed_sp``            -- no termination marker at all; the base never
                                enforced ``terminated_normally``, so a
                                crashed single point with job_type="sp"
                                came out ok=True.
2. ``scf_failed_late``       -- early geometry steps converged, the final SCF
                                failed; the base's membership test
                                (``"SCF CONVERGED" in text``) said converged.
3. ``no_freq_block_minimum`` -- an output with no VIBRATIONAL FREQUENCIES
                                block claimed as a minimum; the base read
                                "0 imaginary modes" as a verified minimum.
4. ``missing_inp_spin``      -- a contaminated unrestricted run whose .inp is
                                absent; the base assumed a closed shell and
                                PASSED the spin check.
5. ``fabricated_source``     -- a reported value citing a source path that
                                does not exist; the base only checked that
                                a source string was present.
6. ``fabricated_value``      -- a reported value citing a real file that does
                                not contain the number; the base accepted it
                                as "computed".
7. ``traceability_verifier`` -- the same, through the ops-server wrapper
                                (delfin.api.result_checks), proving the
                                product entry point reaches the change
                                rather than only the helper.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.tools.result_checks import check_run


# ---------------------------------------------------------------------------
# builders -- all synthetic
# ---------------------------------------------------------------------------

_TERM = "****ORCA TERMINATED NORMALLY****\n"

_UHF = ("----------------------\n UHF SPIN CONTAMINATION\n"
        "----------------------\n\n"
        "Expectation value of <S**2>     :     {s2:.6f}\n"
        "Ideal value S*(S+1) for S=1.0   :     2.000000\n"
        "Deviation                       :     {dev:.6f}\n\n")

_FREQ_BLOCK = ("                           --------------------\n"
               "                           VIBRATIONAL FREQUENCIES\n"
               "                           --------------------\n"
               "{rows}\n")


def _write_run(tmp_path: Path, name: str, out_body: str,
               inp_text: str | None = None) -> Path:
    """Write a synthetic ORCA-like run directory and return it."""
    d = tmp_path / name
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{name}.out").write_text(out_body, encoding="utf-8")
    if inp_text is not None:
        (d / f"{name}.inp").write_text(inp_text, encoding="utf-8")
    return d


def _checks(report: dict, name: str) -> list[dict]:
    return [c for c in report["checks"] if c["check"] == name]


def _outcome_line(report: dict) -> str:
    failed = [c for c in report["checks"]
              if c["passed"] is False and not c.get("untested")]
    return "; ".join(f"{c['check']}: {c['detail']}" for c in failed)


# ---------------------------------------------------------------------------
# 1. termination is a hard gate
# ---------------------------------------------------------------------------

def test_a_crashed_single_point_is_not_ok(tmp_path):
    out = ("SCF CONVERGED AFTER  8 ITERATIONS\n"
           "FINAL SINGLE POINT ENERGY       -76.321269021507\n"
           # no termination marker: the job was killed here
           )
    d = _write_run(tmp_path, "crashed_sp", out, inp_text="#\n")
    report = check_run(d, "crashed_sp", job_type="sp")
    assert report["ok"] is False, _outcome_line(report)
    term = _checks(report, "terminated_normally")
    assert term and term[0]["passed"] is False, report["checks"]
    assert "did not terminate normally" in term[0]["detail"]


def test_a_truncated_output_names_the_missing_marker(tmp_path):
    d = _write_run(tmp_path, "trunc", "SCF CONVERGED AFTER  8 ITERATIONS\n",
                   inp_text="#\n")
    report = check_run(d, "trunc", job_type="sp")
    assert report["convergence"]["terminated_normally"] is not True
    assert report["ok"] is False


def test_an_error_terminated_run_is_not_ok(tmp_path):
    out = ("SCF NOT CONVERGED AFTER 125 CYCLES\n"
           "ORCA finished by error termination in SCF\n")
    d = _write_run(tmp_path, "err_term", out, inp_text="#\n")
    report = check_run(d, "err_term", job_type="sp")
    assert report["ok"] is False
    assert report["convergence"]["scf_converged"] is False


# Every wording ORCA uses for a failed SCF that the rest of DELFIN already
# treats as a failure (`delfin.orca_knowledge.experience._ERROR_SIGNATURES`,
# `delfin.orca_recovery`, `delfin.api`), each preceded by the *converged*
# banner of an earlier geometry step. The LeanSCF line is the one the
# repository's own fixture carries
# (tests/fixtures/orca_experience/scf_failure/run2.out:12).
_LEANSCF_FAILURES = [
    ("unfortunately, the SCF has not converged. There may be a way out but "
     "we have to stop here"),
    "SCF convergence could not be reached",
    "SCF iterations did not converge",
    "SCF failed",
]


@pytest.mark.parametrize("failure", _LEANSCF_FAILURES)
def test_a_leanscf_failure_after_a_converged_step_is_not_converged(
        tmp_path, failure):
    """A converged geometry step must not outvote the SCF that then failed.

    The run below prints "SCF CONVERGED" once, for its first geometry step,
    and then ORCA's own wording for the failure that stopped it. Reading the
    first marker -- or any marker by substring presence -- answers
    "converged"; the run's final word is the failure.
    """
    from delfin.orca_read import _scf_converged_text

    out = ("SCF CONVERGED AFTER   5 CYCLES\n"      # the step that converged
           + failure + "\n"
           + _TERM)
    d = _write_run(tmp_path, "leanscf", out, inp_text="#\n")
    report = check_run(d, "leanscf", job_type="sp")
    assert report["convergence"]["scf_converged"] is False
    assert report["ok"] is False, _outcome_line(report)
    # The OPI gate, chain state and the adapters read this two-valued
    # function; it must not trust a run whose final SCF failed either.
    assert _scf_converged_text(out) is False


def test_a_leanscf_failure_without_an_earlier_convergence_is_not_converged(
        tmp_path):
    """Control-free case: the failure wording alone is a stated failure.

    The checker distinguishes "converged", "failed" and "not stated"; a file
    whose only SCF statement is the LeanSCF error must land in "failed", not
    in "not stated" -- the run did state an outcome.
    """
    out = ("[file orca_leanscf/orca_leanscf.cpp, line 306, Process 0]: Error "
           "(ORCA_LEANSCF): unfortunately, the SCF has not converged. There "
           "may be a way out but we have to stop here\n" + _TERM)
    d = _write_run(tmp_path, "leanscf_only", out, inp_text="#\n")
    report = check_run(d, "leanscf_only", job_type="sp")
    assert report["convergence"]["scf_converged"] is False
    assert report["ok"] is False, _outcome_line(report)


def test_no_output_at_all_is_not_a_pass(tmp_path):
    d = tmp_path / "ghost"
    d.mkdir()
    report = check_run(d, "ghost", job_type="sp")
    # Nothing can be verified; at minimum the run must not be reported ok
    # with a clean bill of health.
    assert report["ok"] is False
    assert any(c["passed"] is False for c in report["checks"])


# ---------------------------------------------------------------------------
# 2. SCF: the LAST stated outcome wins; any NOT CONVERGED wins
# ---------------------------------------------------------------------------

def test_a_late_scf_failure_is_not_hidden_by_early_success(tmp_path):
    out = ("SCF CONVERGED AFTER  8 ITERATIONS\n"     # geometry step 1
           "SCF CONVERGED AFTER  9 ITERATIONS\n"     # geometry step 2
           "SCF NOT CONVERGED AFTER 125 CYCLES\n"    # final step: failed
           + _TERM)
    d = _write_run(tmp_path, "scf_failed_late", out, inp_text="#\n")
    report = check_run(d, "scf_failed_late", job_type="sp")
    assert report["convergence"]["scf_converged"] is False
    assert report["ok"] is False, _outcome_line(report)


def test_a_recovered_scf_is_judged_by_its_last_statement(tmp_path):
    out = ("SCF NOT CONVERGED AFTER 125 CYCLES\n"   # restart attempt failed
           "SCF CONVERGED AFTER  3 ITERATIONS\n"    # restart succeeded
           + _TERM)
    d = _write_run(tmp_path, "scf_recovered", out, inp_text="#\n")
    report = check_run(d, "scf_recovered", job_type="sp")
    assert report["convergence"]["scf_converged"] is True
    assert report["ok"] is True, _outcome_line(report)


def test_the_shared_scf_reader_agrees_with_the_checker(tmp_path):
    from delfin.orca_read import _scf_converged_text, _scf_outcome_text

    assert _scf_outcome_text("SCF CONVERGED AFTER 8 ITERATIONS") is True
    assert _scf_outcome_text("SCF NOT CONVERGED AFTER 125 CYCLES") is False
    assert _scf_outcome_text("ORCA finished by error termination in SCF") is False
    assert _scf_outcome_text("no scf here at all") is None
    text = ("SCF CONVERGED AFTER 8 ITERATIONS\n"
            "SCF NOT CONVERGED AFTER 125 CYCLES\n")
    assert _scf_converged_text(text) is False, (
        "the OPI gate, chain state and adapters must not trust a run whose "
        "final SCF failed")


# ---------------------------------------------------------------------------
# 3. job-type claims need a Hessian
# ---------------------------------------------------------------------------

def test_a_minimum_claim_without_a_frequency_block_is_untested(tmp_path):
    out = ("SCF CONVERGED AFTER  8 ITERATIONS\n"
           "FINAL SINGLE POINT ENERGY       -76.321269021507\n"
           + _TERM)
    d = _write_run(tmp_path, "no_freq_block_minimum", out, inp_text="#\n")
    report = check_run(d, "no_freq_block_minimum", job_type="minimum")
    job = report["job_type"]
    assert job["frequencies_stated"] is False
    assert job["consistent"] is None, (
        "0 imaginary modes in a file with no Hessian is not a verified minimum")
    job_checks = _checks(report, "job_type")
    assert job_checks and job_checks[0].get("untested") is True
    assert "cannot be verified" in job_checks[0]["detail"]


def test_a_ts_claim_without_a_frequency_block_is_untested(tmp_path):
    out = "SCF CONVERGED AFTER  8 ITERATIONS\n" + _TERM
    d = _write_run(tmp_path, "no_freq_block_ts", out, inp_text="#\n")
    report = check_run(d, "no_freq_block_ts", job_type="ts")
    assert report["job_type"]["consistent"] is None
    assert _checks(report, "job_type")[0].get("untested") is True


def test_a_minimum_with_a_real_frequency_block_is_still_verified(tmp_path):
    out = ("SCF CONVERGED AFTER  8 ITERATIONS\n"
           "THE OPTIMIZATION HAS CONVERGED\n"
           + _FREQ_BLOCK.format(rows="   0:   3800.00 cm**-1\n")
           + _TERM)
    d = _write_run(tmp_path, "real_min", out,
                   inp_text="* xyz 0 1\nO 0 0 0\nH 0 0 1.0\nH 0 1.0 0\n*\n")
    report = check_run(d, "real_min", job_type="minimum")
    assert report["job_type"]["frequencies_stated"] is True
    assert report["job_type"]["consistent"] is True
    assert report["ok"] is True, _outcome_line(report)


def test_a_real_saddle_is_still_rejected(tmp_path):
    out = ("SCF CONVERGED AFTER  8 ITERATIONS\n"
           "THE OPTIMIZATION HAS CONVERGED\n"
           + _FREQ_BLOCK.format(rows="   4:   -123.45 cm**-1  ***imaginary mode***\n")
           + _TERM)
    d = _write_run(tmp_path, "real_saddle", out,
                   inp_text="* xyz 0 1\nO 0 0 0\nH 0 0 1.0\nH 0 1.0 0\n*\n")
    report = check_run(d, "real_saddle", job_type="minimum")
    assert report["job_type"]["consistent"] is False
    assert report["ok"] is False


# ---------------------------------------------------------------------------
# 4. multiplicity provenance
# ---------------------------------------------------------------------------

def test_spin_check_is_untested_when_the_inp_is_missing(tmp_path):
    out = ("SCF CONVERGED AFTER  8 ITERATIONS\n"
           + _UHF.format(s2=2.1870, dev=0.1870)
           + _TERM)
    d = _write_run(tmp_path, "missing_inp_spin", out, inp_text=None)
    report = check_run(d, "missing_inp_spin", job_type="sp")
    spin = report["spin"]
    # The base said "not an unrestricted run; no <S**2> bound needed"
    # (passed=True) for exactly this run, because a missing .inp made it
    # assume a closed shell. The contamination block must prevent that.
    assert spin["multiplicity"] is None
    assert spin["mult_provenance"] == "output"
    assert spin["s2_deviation"] == pytest.approx(0.1870, abs=1e-6)
    s2_checks = _checks(report, "s2_bound")
    assert s2_checks, report["checks"]
    assert not (s2_checks[0]["passed"] is True
                and "not an unrestricted run" in s2_checks[0]["detail"]), (
        "a contaminated run with a missing .inp must not be declared closed shell")
    # Without a caller-supplied bound the item is untested, and untested is
    # not a hard failure (the module's long-standing convention) -- but it
    # is no longer silently PASSED as a closed shell.
    assert s2_checks[0].get("untested") is True
    with_bound = check_run(d, "missing_inp_spin", job_type="sp", s2_bound=0.05)
    assert with_bound["spin"]["within_bound"] is False
    assert with_bound["ok"] is False


def test_spin_contamination_block_alone_proves_an_open_shell(tmp_path):
    out = ("SCF CONVERGED AFTER  8 ITERATIONS\n"
           + _UHF.format(s2=2.1870, dev=0.1870)
           + _TERM)
    d = _write_run(tmp_path, "uks_no_inp", out, inp_text=None)
    report = check_run(d, "uks_no_inp", job_type="sp", s2_bound=0.05)
    spin = report["spin"]
    assert spin["s2_deviation"] == pytest.approx(0.1870, abs=1e-6)
    assert spin["mult_provenance"] == "output"
    assert spin["within_bound"] is False
    assert report["ok"] is False


def test_a_mention_of_the_contamination_section_is_not_proof_of_an_open_shell(tmp_path):
    """A headline with no Deviation line proves nothing about the reference.

    ORCA prints the section heading before the ``Deviation`` line, so a run
    killed in between leaves the phrase in the output with no value behind
    it. The checker used to decide the provenance with a bare substring test
    (``"UHF SPIN CONTAMINATION" in text``), which read that leftover heading
    as proof and reported ``mult_provenance = "output"`` -- a reader was then
    told the reference was shown to be unrestricted by a line that shows
    nothing. The section is parsed by one established reader
    (``delfin.parser.extract_last_uhf_deviation``), and it answers "no
    deviation here", so the report must say the multiplicity is unverified
    and the bound untested rather than claim a proof it does not have.
    """
    out = ("SCF CONVERGED AFTER  8 ITERATIONS\n"
           "----------------------\n UHF SPIN CONTAMINATION\n"
           "----------------------\n"
           + _TERM)
    d = _write_run(tmp_path, "truncated_uhf", out, inp_text=None)
    report = check_run(d, "truncated_uhf", job_type="sp")
    spin = report["spin"]
    assert spin["mult_provenance"] == "unverified", spin
    assert "unknown" in spin["mult_reason"].lower(), spin["mult_reason"]
    s2_checks = _checks(report, "s2_bound")
    assert s2_checks and s2_checks[0].get("untested") is True


def test_mult_provenance_is_reported_from_the_inp(tmp_path):
    out = "SCF CONVERGED AFTER  8 ITERATIONS\n" + _TERM
    d = _write_run(tmp_path, "closed", out, inp_text="* xyz 0 1\nO 0 0 0\n*\n")
    report = check_run(d, "closed", job_type="sp")
    assert report["spin"]["multiplicity"] == 1
    assert report["spin"]["mult_provenance"] == "inp"


def test_mult_provenance_is_unverified_for_a_headerless_inp(tmp_path):
    out = "SCF CONVERGED AFTER  8 ITERATIONS\n" + _TERM
    d = _write_run(tmp_path, "hdrless", out, inp_text="# no coordinates here\n")
    report = check_run(d, "hdrless", job_type="sp")
    assert report["spin"]["multiplicity"] is None
    assert report["spin"]["mult_provenance"] == "unverified"
    s2_checks = _checks(report, "s2_bound")
    assert s2_checks and s2_checks[0].get("untested") is True


def test_a_missing_inp_does_not_claim_a_closed_shell_was_assumed(tmp_path):
    """A clean run whose .inp is gone must say the multiplicity is UNKNOWN.

    The field said ``unverified`` while the reason string beside it read
    "closed shell assumed", so a reader (and a real run's answer) was told
    the opposite of what the code had just decided. The string is part of
    the report the caller reads, so it is held to the same standard as the
    field. A run with no contamination block and no .inp is exactly the
    case where nothing in the output proves a closed shell.
    """
    out = "SCF CONVERGED AFTER  8 ITERATIONS\n" + _TERM
    d = _write_run(tmp_path, "no_inp", out, inp_text=None)
    report = check_run(d, "no_inp", job_type="sp")
    spin = report["spin"]
    assert spin["multiplicity"] is None
    assert spin["mult_provenance"] == "unverified"
    reason = spin["mult_reason"]
    assert "assumed" not in reason.lower(), (
        f"the report says the multiplicity is unverified but the reason "
        f"claims an assumption was made: {reason!r}")
    assert "unknown" in reason.lower(), reason
    s2_checks = _checks(report, "s2_bound")
    assert s2_checks and s2_checks[0].get("untested") is True
    assert "not an unrestricted run" not in s2_checks[0]["detail"]


# ---------------------------------------------------------------------------
# 5/6/7. traceability through claim_locator.verify_claim
# ---------------------------------------------------------------------------

def _good_energy_run(tmp_path: Path) -> Path:
    out = ("SCF CONVERGED AFTER  8 ITERATIONS\n"
           "FINAL SINGLE POINT ENERGY       -76.321269021507\n"
           + _TERM)
    return _write_run(tmp_path, "good_sp", out, inp_text="#\n")


def test_a_source_path_that_does_not_exist_is_refused(tmp_path):
    # The private-fixture store is not on every machine, so this claim lives
    # here against a hand-written run rather than in test_result_checks.py
    # where it would have skipped wherever no store is configured.
    _good_energy_run(tmp_path)
    d = tmp_path / "good_sp"
    report = check_run(d, "good_sp", job_type="sp",
                       reported={"e_tot": {"value": -76.321269021507,
                                           "source": str(tmp_path / "nope.out"),
                                           "unit": "Eh"}})
    trace = report["traceability"]["e_tot"]
    # The value WAS computed by the run; what is absent is the file it was
    # said to come from. A missing source is not the same verdict as a
    # number the run never produced.
    assert trace["not_computed"] is False
    assert trace["verified"] is False
    assert report["ok"] is False
    assert any("does not exist" in c["detail"] for c in report["checks"]), (
        _outcome_line(report))


def test_a_fabricated_number_with_a_real_source_is_a_mismatch(tmp_path):
    d = _good_energy_run(tmp_path)
    report = check_run(d, "good_sp", job_type="sp",
                       reported={"e_tot": {"value": -99.5,
                                           "source": str(d / "good_sp.out"),
                                           "unit": "Eh"}})
    trace = report["traceability"]["e_tot"]
    assert trace["verdict"] == "mismatch"
    assert trace["verified"] is False
    assert report["ok"] is False, _outcome_line(report)


def test_an_off_by_unit_number_is_a_mismatch(tmp_path):
    d = _good_energy_run(tmp_path)
    # -76.32 Eh reported as if it were eV: numerically plausible, physically wrong
    report = check_run(d, "good_sp", job_type="sp",
                       reported={"e_tot": {"value": -76.321269021507,
                                           "source": str(d / "good_sp.out"),
                                           "unit": "eV"}})
    assert report["traceability"]["e_tot"]["verdict"] == "mismatch"
    assert report["ok"] is False


def test_a_real_source_without_the_quantity_reports_no_source(tmp_path):
    """A real file that states no energy is not a verification.

    The cited file exists, so the source is real -- but it holds no quantity
    with that unit, and the verdict must say ``no-source`` rather than pass
    the number as computed. (The name: the file is real, the quantity in it
    is absent -- a different fact from a path that does not exist.)
    """
    d = _write_run(tmp_path, "no_energy",
                   "SCF CONVERGED AFTER  8 ITERATIONS\n" + _TERM,
                   inp_text="#\n")
    report = check_run(d, "no_energy", job_type="sp",
                       reported={"e_tot": {"value": -76.3,
                                           "source": str(d / "no_energy.out"),
                                           "unit": "Eh"}})
    trace = report["traceability"]["e_tot"]
    assert trace["verdict"] == "no-source"
    assert trace["verified"] is False
    assert report["ok"] is False, _outcome_line(report)
    assert any("does not report the quantity" in c["detail"]
               for c in report["checks"]), _outcome_line(report)


def test_a_correctly_reported_energy_is_verified(tmp_path):
    d = _good_energy_run(tmp_path)
    report = check_run(d, "good_sp", job_type="sp",
                       reported={"e_tot": {"value": -76.321269021507,
                                           "source": str(d / "good_sp.out"),
                                           "unit": "Eh"}})
    trace = report["traceability"]["e_tot"]
    assert trace["verdict"] == "verified"
    assert trace["verified"] is True
    assert trace["not_computed"] is False
    assert report["ok"] is True, _outcome_line(report)


def test_a_unitless_value_still_needs_a_real_source(tmp_path):
    d = _good_energy_run(tmp_path)
    report = check_run(d, "good_sp", job_type="sp",
                       reported={"cycles": {"value": 8,
                                            "source": str(d / "good_sp.out")}})
    # source exists; nothing numeric to verify -> unverified but not failed
    assert report["traceability"]["cycles"]["verdict"] == "unverified"
    assert report["ok"] is True, _outcome_line(report)
    assert any("located in a real source but not a computed quantity"
               in c["detail"] for c in report["checks"]), _outcome_line(report)
    # but a lying source path still fails
    report2 = check_run(d, "good_sp", job_type="sp",
                        reported={"cycles": {"value": 8,
                                             "source": str(d / "absent.out")}})
    assert report2["ok"] is False


def test_a_unitless_energy_is_still_verified_against_the_file(tmp_path):
    """Omitting the unit must not turn a real number into an unverified one.

    ``unit`` is optional in the ``reported`` schema, so an agent that leaves
    it out still reports a number the checker can hold to the file. The value
    is tried against every quantity the run computes; the run's energy is one
    of them, and this number is that energy.
    """
    d = _good_energy_run(tmp_path)
    report = check_run(d, "good_sp", job_type="sp",
                       reported={"e_tot": {
                           "value": -76.321269021507,
                           "source": str(d / "good_sp.out")}})
    trace = report["traceability"]["e_tot"]
    assert trace["verdict"] == "verified", trace
    assert trace["verified"] is True
    assert report["ok"] is True, _outcome_line(report)


def test_the_verifier_fails_closed(monkeypatch, tmp_path):
    d = _good_energy_run(tmp_path)
    import delfin.agent.claim_locator as cl

    def boom(value, unit, folder):
        raise RuntimeError("simulated verifier failure")

    monkeypatch.setattr(cl, "verify_claim", boom)
    report = check_run(d, "good_sp", job_type="sp",
                       reported={"e_tot": {"value": -76.321269021507,
                                           "source": str(d / "good_sp.out"),
                                           "unit": "Eh"}})
    assert report["traceability"]["e_tot"]["verdict"] == "verifier-error"
    assert report["ok"] is False, "a broken verifier must refuse, not pass"
    assert any("could not be verified (verifier failed)" in c["detail"]
               for c in report["checks"]), report["checks"]


def test_the_product_entry_point_reaches_the_new_traceability(tmp_path):
    """delfin.api.result_checks is the surface the ops MCP tool calls."""
    from delfin.api import result_checks

    d = _good_energy_run(tmp_path)
    report = result_checks(
        work_dir=str(d), base_name="good_sp", job_type="sp",
        reported={"e_tot": {"value": -42.0,
                            "source": str(d / "good_sp.out"),
                            "unit": "Eh"}})
    assert report["ok"] is False
    assert report["traceability"]["e_tot"]["verdict"] == "mismatch"


def test_the_ops_wrapper_reports_the_new_fields(tmp_path):
    """The MCP tool function (the agent-facing entry point) carries the
    new schema keys and the new verdicts, and its JSON round-trips."""
    from delfin.ops_server import server as ops

    d = _good_energy_run(tmp_path)
    raw = ops.tool_result_checks(
        work_dir=str(d), base_name="good_sp", job_type="minimum",
        reported=json.dumps({"e_tot": {"value": -42.0,
                                       "source": str(d / "good_sp.out"),
                                       "unit": "Eh"}}))
    report = json.loads(raw)
    assert report["ok"] is False
    assert report["traceability"]["e_tot"]["verdict"] == "mismatch"
    assert "frequencies_stated" in report["job_type"]
    assert report["job_type"]["frequencies_stated"] is False
    assert "mult_provenance" in report["spin"]
    assert "terminated_normally" in report["convergence"]


# ---------------------------------------------------------------------------
# CONTROLS: green on the base AND on the branch
# ---------------------------------------------------------------------------

def test_control_a_clean_terminated_single_point_is_ok(tmp_path):
    d = _good_energy_run(tmp_path)
    report = check_run(d, "good_sp", job_type="sp")
    assert report["convergence"]["scf_converged"] is True
    assert report["convergence"]["terminated_normally"] is True
    assert report["ok"] is True, _outcome_line(report)


def test_control_a_value_with_no_source_is_still_not_computed(tmp_path):
    d = _good_energy_run(tmp_path)
    report = check_run(d, "good_sp", job_type="sp",
                       reported={"e_tot": {"value": -76.32, "source": None}})
    assert report["traceability"]["e_tot"]["not_computed"] is True
    assert report["ok"] is False


def test_control_reference_plausibility_still_works(tmp_path):
    d = _good_energy_run(tmp_path)
    report = check_run(d, "good_sp", job_type="sp",
                       reported={"e_tot": {"value": -76.0,
                                           "source": str(d / "good_sp.out")}},
                       references={"e_tot": {"expected": -76.321269021507,
                                             "tolerance": 1e-3}})
    assert report["plausibility"]["e_tot"]["within_tolerance"] is False
    assert report["ok"] is False
