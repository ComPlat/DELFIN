"""The xTB oracle seam answers one of three things, and never raises.

This is the CONFORMANCE suite for the seam another team's swarm extends, so it
tests the CONTRACT rather than any chemistry: every case runs against a fake
runner, and no test asks this host whether xtb is installed.  A test that
skips when the binary is missing runs nowhere and stays green in CI, which is
the opposite of what a conformance suite is for.

The three outcomes the contract names (delfin/agent/chemdarwin/oracle.py):
    SUCCESS  a float in the property's unit
    FAILED   there was a measurement and it produced no value, with a reason
    SKIPPED  there was nothing to measure with -- not a bad candidate

Each test below names the input that would make it fail, if the assertion
were ever hollow.
"""

from __future__ import annotations

import pytest

from delfin.agent.chemdarwin import oracle as ora
from delfin.tools._types import StepResult, StepStatus


# ---------------------------------------------------------------------------
# fakes -- the runner, never the binary
# ---------------------------------------------------------------------------

def _fake_runner(*, status=StepStatus.SUCCESS, data=None, error=None):
    """A runner with the adapter's call shape that records how it was called."""
    calls: list[dict] = []

    def runner(work_dir, *, geometry=None, cores=1, **kwargs):
        calls.append(
            {"work_dir": work_dir, "geometry": geometry,
             "cores": cores, **kwargs}
        )
        return StepResult(
            step_name="xtb_sp", status=status, data=dict(data or {}),
            error=error, work_dir=work_dir,
        )

    runner.calls = calls  # type: ignore[attr-defined]
    return runner


def _geometry(tmp_path):
    geom = tmp_path / "candidate.xyz"
    geom.write_text("1\nH\nH 0 0 0\n", encoding="utf-8")
    return geom


# ---------------------------------------------------------------------------
# the answering outcomes
# ---------------------------------------------------------------------------

def test_a_measured_property_comes_back_as_a_number(tmp_path):
    """The happy path: the adapter's declared key becomes the value.

    Fails if the seam returned the raw StepResult, or looked up a different
    key than the one the adapter declares in its data_keys.
    """
    runner = _fake_runner(data={"homo_lumo_gap_eV": 4.25})
    result = ora.XtbOracle(runner=runner).measure(tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.SUCCESS
    assert result.ok is True
    assert result.skipped is False
    assert result.value == 4.25
    assert result.property_name == "homo_lumo_gap_eV"
    assert result.error is None


def test_the_runner_is_handed_the_candidate_and_the_charge(tmp_path):
    """A seam that does not pass the geometry through measures nothing.

    Fails if the arguments were dropped, or if mult were passed as-is instead
    of reaching the runner (the --uhf translation owns that downstream).
    """
    runner = _fake_runner(data={"homo_lumo_gap_eV": 1.0})
    geom = _geometry(tmp_path)
    ora.XtbOracle(runner=runner, charge=-1, mult=2, method="gfnff", cores=8).measure(
        tmp_path, geometry=geom)

    assert len(runner.calls) == 1
    call = runner.calls[0]
    assert call["geometry"] == geom
    assert call["charge"] == -1
    assert call["mult"] == 2
    assert call["method"] == "gfnff"
    assert call["cores"] == 8


# ---------------------------------------------------------------------------
# the two ways there is no number
# ---------------------------------------------------------------------------

def test_a_successful_run_without_the_property_is_a_failure_not_a_zero(tmp_path):
    """No value is FAILED with a reason -- never SUCCESS with value None.

    Fails if the seam handed back ``value=None`` under SUCCESS, which a search
    loop scoring with ``min()`` or a numeric compare would read as the best
    candidate in the population.
    """
    runner = _fake_runner(data={"energy_Eh": -13.7})
    result = ora.XtbOracle(runner=runner).measure(tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.FAILED
    assert result.ok is False
    assert result.value is None
    assert "homo_lumo_gap_eV" in result.error


def test_a_failed_measurement_carries_its_reason(tmp_path):
    """The adapter's own error text survives the seam.

    Fails if the seam replaced the reason with a generic string, which would
    lose the difference between a broken candidate and a broken installation.
    """
    runner = _fake_runner(status=StepStatus.FAILED, error="xtb run failed: timeout")
    result = ora.XtbOracle(runner=runner).measure(tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.FAILED
    assert result.error == "xtb run failed: timeout"
    assert result.value is None


def test_a_missing_geometry_is_reported_without_running_anything(tmp_path):
    """Nothing to measure is FAILED, with the path named, and no runner call.

    Fails if the seam handed a non-existent path to the runner (the adapter
    would then raise inside the subprocess layer) or if it invented a value.
    """
    runner = _fake_runner(data={"homo_lumo_gap_eV": 2.0})
    missing = tmp_path / "nope.xyz"
    result = ora.XtbOracle(runner=runner).measure(tmp_path, geometry=missing)

    assert result.status is StepStatus.FAILED
    assert "not found" in result.error
    assert runner.calls == []


# ---------------------------------------------------------------------------
# the skip: no binary must never look like a bad candidate
# ---------------------------------------------------------------------------

def test_an_absent_binary_is_skipped_and_never_a_failure(tmp_path):
    """The runner raising FileNotFoundError is SKIPPED, not FAILED.

    This is the case the whole three-outcome design exists for.  Fails if the
    seam folded the missing binary into FAILED, which is how a swarm on a node
    without the chemistry stack starts reporting every candidate as bad.
    """
    def absent_runner(work_dir, *, geometry=None, cores=1, **kwargs):
        raise FileNotFoundError("QM tool not found: xtb")

    result = ora.XtbOracle(runner=absent_runner).measure(
        tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.SKIPPED
    assert result.skipped is True
    assert result.ok is False
    assert result.value is None
    assert "xtb" in result.error.lower()


def test_a_runner_that_reports_skipped_is_passed_through_as_skipped(tmp_path):
    """The adapter's own SKIPPED stays SKIPPED through the seam.

    Fails if the seam collapsed every non-SUCCESS status into FAILED, which
    would silently reclassify the building block's deliberate skip.
    """
    runner = _fake_runner(status=StepStatus.SKIPPED, error="xtb binary not found on PATH")
    result = ora.XtbOracle(runner=runner).measure(tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.SKIPPED
    assert result.skipped is True


# ---------------------------------------------------------------------------
# the seam does not raise, whatever the runner does
# ---------------------------------------------------------------------------

def test_an_unexpected_exception_becomes_a_failure_with_its_type(tmp_path):
    """Any exception from the runner is FAILED, not propagated.

    Fails if the seam let an exception escape: a search loop calling
    ``measure()`` in a loop would lose the whole run to one candidate.
    """
    def exploding_runner(work_dir, *, geometry=None, cores=1, **kwargs):
        raise RuntimeError("subprocess wiring went wrong")

    result = ora.XtbOracle(runner=exploding_runner).measure(
        tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.FAILED
    assert "RuntimeError" in result.error
    assert "subprocess wiring went wrong" in result.error


# ---------------------------------------------------------------------------
# the property whitelist
# ---------------------------------------------------------------------------

def test_an_undeclared_property_is_refused_at_construction():
    """A property the adapter does not declare cannot be asked for.

    Fails if the seam accepted any key: the adapter's ``data`` is a dict, so an
    unknown key would answer SUCCESS with value None and no diagnostic.
    """
    with pytest.raises(ValueError) as excinfo:
        ora.XtbOracle(runner=_fake_runner(), property_name="dipole_debye")
    assert "homo_lumo_gap_eV" in str(excinfo.value)


def test_the_second_declared_property_is_answered_too(tmp_path):
    """``energy_Eh`` is a declared key, so it works with the same seam.

    Fails if the seam hardcoded the gap key despite advertising a property
    parameter -- a parameter that changes nothing is not an extension point.
    """
    runner = _fake_runner(data={"energy_Eh": -13.72})
    result = ora.XtbOracle(runner=runner, property_name="energy_Eh").measure(
        tmp_path, geometry=_geometry(tmp_path))

    assert result.status is StepStatus.SUCCESS
    assert result.value == pytest.approx(-13.72)
    assert result.property_name == "energy_Eh"


def test_the_result_is_plain_data_for_a_record(tmp_path):
    """``as_dict`` carries the status word, so a record is comparable.

    Fails if the record dropped the status: a stored value without it cannot
    tell a measurement from a skip when the record is read back later.
    """
    runner = _fake_runner(data={"homo_lumo_gap_eV": 3.5})
    result = ora.XtbOracle(runner=runner).measure(tmp_path, geometry=_geometry(tmp_path))
    record = result.as_dict()

    assert record["status"] == "success"
    assert record["property"] == "homo_lumo_gap_eV"
    assert record["value"] == 3.5
    assert set(record) == {"status", "property", "value", "error"}
