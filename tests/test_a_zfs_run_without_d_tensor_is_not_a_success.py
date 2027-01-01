"""A ZFS run whose property JSON has no D_Tensor must NOT report SUCCESS.

``read_zfs_result`` gates the run's outcome: ORCA terminated normally but the
property JSON carries no ``D_Tensor`` record means the step produced no D/E
value at all.  Before the fix that case returned ``ok=True`` (with
``meaningful=False``), and the adapter maps ``ok`` to ``StepStatus.SUCCESS``,
so a step with no zero-field-splitting result was reported as successful —
unlike its sibling ``read_soc_result``, which already fails closed when its
state table is missing ("Fail closed: a SOC-TDDFT step without its
SOC-corrected states has no result, however normally ORCA ended").

Every test is red on main for exactly that reason (ok=True / SUCCESS for a
result-less run); the already-failing abnormal-termination path is asserted
inside the same functions so a mutant that breaks it fails too.  Driven
through the public reader on a real terminated output file without a
property JSON, and through the registered tool's ``execute`` entry point.
"""
from delfin.tools.adapters.orca_relspin_opi import (
    OrcaRelSpinOpiAdapter,
    read_zfs_result,
)

TERM = "****ORCA TERMINATED NORMALLY****\n"
ABORT = "ORCA TERMINATED DUE TO AN ERROR\n"


def test_reader_fails_closed_without_d_tensor(tmp_path):
    # Real reader path: a terminated .out, no property JSON at all.
    # (RED on main: the reader returned ok=True.)
    (tmp_path / "z.out").write_text(TERM)
    res = read_zfs_result(tmp_path, "z")
    assert res.terminated_normally
    assert not res.meaningful
    assert not res.ok, (
        "a ZFS run without a D_Tensor record has no result; ok must be "
        "False so the step is not reported successful"
    )
    assert "D_Tensor" in (res.error or "")
    # The abnormal-end path must keep failing (kills a mutant that fails
    # every run or stops checking termination).
    (tmp_path / "z2.out").write_text(ABORT)
    res2 = read_zfs_result(tmp_path, "z2")
    assert not res2.ok
    assert not res2.terminated_normally


def test_execute_reports_failed_not_success_without_d_tensor(tmp_path,
                                                             monkeypatch):
    # Product entry point: the registered tool's execute() must turn a
    # no-D_Tensor reader result into FAILED, not SUCCESS.  (RED on main:
    # execute() mapped it to SUCCESS.)
    import delfin.tools.adapters.orca_relspin_opi as mod

    (tmp_path / "z.out").write_text(TERM)
    res = read_zfs_result(tmp_path, "z")
    monkeypatch.setattr(mod, "run_zfs", lambda w, **k: res)
    step = OrcaRelSpinOpiAdapter().execute(
        tmp_path, cores=1, job="zfs", functional="PBE0",
        basis="def2-TZVP", elements=["O"], coordinates=[[0.0, 0.0, 0.0]],
        charge=0, mult=3,
    )
    assert not step.ok, (
        "execute() mapped a result with no D/E value to SUCCESS: "
        f"data={step.data}"
    )
    assert step.data["zfs_D_cm1"] is None
