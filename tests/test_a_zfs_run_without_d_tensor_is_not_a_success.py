"""A ZFS run whose property JSON has no D_Tensor must NOT report SUCCESS.

``read_zfs_result`` gates the run's outcome: ORCA terminated normally but the
property JSON carries no ``D_Tensor`` record means the step produced no D/E
value at all.  Before the fix that case returned ``ok=True`` (with
``meaningful=False``), and the adapter maps ``ok`` to ``StepStatus.SUCCESS``,
so a step with no zero-field-splitting result was reported as successful —
unlike its sibling ``read_soc_result``, which already fails closed when its
state table is missing ("Fail closed: a SOC-TDDFT step without its
SOC-corrected states has no result, however normally ORCA ended").

Red on main for exactly that reason: the no-D_Tensor reader returns ok=True
and execute() returns SUCCESS.  Driven through the public reader on a real
terminated output file without a property JSON, and through the registered
tool's ``execute`` entry point.
"""
from delfin.tools.adapters.orca_relspin_opi import (
    OrcaRelSpinOpiAdapter,
    read_zfs_result,
)

TERM = "****ORCA TERMINATED NORMALLY****\n"


def _zfs_request(adapter, tmp_path, monkeypatch, result):
    import delfin.tools.adapters.orca_relspin_opi as mod

    monkeypatch.setattr(mod, "run_zfs", lambda w, **k: result)
    return adapter.execute(
        tmp_path, cores=1, job="zfs", functional="PBE0",
        basis="def2-TZVP", elements=["O"], coordinates=[[0.0, 0.0, 0.0]],
        charge=0, mult=3,
    )


def test_reader_refuses_a_terminated_run_without_d_tensor(tmp_path):
    # Real reader path: a terminated .out, no property JSON at all.
    (tmp_path / "z.out").write_text(TERM)
    res = read_zfs_result(tmp_path, "z")
    assert res.terminated_normally
    assert not res.meaningful
    assert not res.ok, (
        "a ZFS run without a D_Tensor record has no result; ok must be "
        "False so the step is not reported successful"
    )
    assert "D_Tensor" in (res.error or "")


def test_reader_still_refuses_a_run_that_did_not_terminate(tmp_path):
    # control, green before and after: abnormal end already fails.
    (tmp_path / "z.out").write_text("ORCA TERMINATED DUE TO AN ERROR\n")
    res = read_zfs_result(tmp_path, "z")
    assert not res.ok
    assert not res.terminated_normally


def test_execute_reports_failed_not_success_without_d_tensor(tmp_path,
                                                             monkeypatch):
    # Product entry point: the registered tool's execute() must turn a
    # no-D_Tensor reader result into FAILED, not SUCCESS.
    (tmp_path / "z.out").write_text(TERM)
    res = read_zfs_result(tmp_path, "z")
    step = _zfs_request(OrcaRelSpinOpiAdapter(), tmp_path, monkeypatch, res)
    assert not step.ok, (
        "execute() mapped a result with no D/E value to SUCCESS: "
        f"data={step.data}"
    )
    assert step.data["zfs_D_cm1"] is None
