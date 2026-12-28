"""A relspin reader that found no value does not report the step a success.

* ZFS: a run that terminated normally but whose property JSON holds no
  ``D_Tensor`` record yields ``ok=True`` with ``meaningful=False`` on main,
  and the adapter maps ``ok`` to ``StepStatus.SUCCESS``, so a ZFS step that
  produced no D/E is reported as successful.
* rel_sp (the same pattern): a run that terminated normally and converged
  but printed no final energy yields ``ok=True`` with ``energy_Eh=None``.

Both are driven through the product entry point ``run_step`` ->
``OrcaRelSpinOpiAdapter.execute``.  The OPI-dependent seams (input writing
and the ORCA launcher) are stubbed, so the run happens nowhere and the tests
do not depend on OPI or ORCA being installed; the readers and the adapter's
status mapping are the real ones.
"""
from __future__ import annotations

import delfin.tools.adapters.orca_relspin_opi as mod
from delfin.tools import run_step
from delfin.tools._registry import get

#: Synthetic output text, written for these tests -- not an ORCA run.
_TERMINATED_OUT = (
    "# SYNTHETIC test fixture written for DELFIN -- not ORCA output\n"
    "               SCF CONVERGED AFTER  8 CYCLES\n"
    "                             ****ORCA TERMINATED NORMALLY****\n"
)


def _run_zfs(tmp_path, monkeypatch):
    # Discovery re-executes the adapter modules once per process, overwriting
    # a patch made before it; ask for the adapter first.
    assert get("orca_relspin_opi") is not None
    # The reader under test gates on the .out text and the property JSON;
    # input writing (OPI) and launching (ORCA) are not what is measured.
    monkeypatch.setattr(mod, "build_zfs_input",
                        lambda *a, **k: tmp_path / "zfs.inp")
    monkeypatch.setattr(mod, "_launch", lambda wdir, base: None)
    (tmp_path / "zfs.out").write_text(_TERMINATED_OUT)
    return run_step(
        "orca_relspin_opi",
        job="zfs",
        functional="PBE",
        basis="def2-TZVP",
        elements=["H"],
        coordinates=[[0.0, 0.0, 0.0]],
        charge=0,
        mult=2,
        work_dir=tmp_path,
    )


def test_zfs_run_without_a_d_tensor_record_fails_the_step(tmp_path, monkeypatch):
    res = _run_zfs(tmp_path, monkeypatch)
    assert res.status.value == "failed", res.status
    assert "D_Tensor" in (res.error or ""), res.error
    assert res.data.get("meaningful") is False
    assert res.data.get("zfs_D_cm1") is None


def test_zfs_run_with_a_d_tensor_record_succeeds(tmp_path, monkeypatch):
    """Control: the same step with the record present (a synthetic property
    JSON in ORCA's shape) is a success on both the base and the branch."""
    (tmp_path / "zfs.property.json").write_text(
        '{"Geometries": [{"D_Tensor": [{"D": 2.0, "E": 0.2, "Mult": 3}]}]}')
    res = _run_zfs(tmp_path, monkeypatch)
    assert res.status.value == "success", res.status
    assert res.data.get("zfs_D_cm1") == 2.0


def test_rel_sp_run_without_a_final_energy_fails_the_step(tmp_path, monkeypatch):
    class _Out:
        def terminated_normally(self):
            return True

        def get_final_energy(self):
            return None

    assert get("orca_relspin_opi") is not None
    monkeypatch.setattr(mod, "build_rel_sp_input",
                        lambda *a, **k: tmp_path / "rel_sp.inp")
    monkeypatch.setattr(mod, "_launch", lambda wdir, base: None)
    monkeypatch.setattr(mod, "_read_output_with_reason",
                        lambda wdir, base: (_Out(), None))
    # The adapter's default base_name for the job is "rel_sp"; the reader
    # gates on <base>.out for SCF convergence.
    (tmp_path / "rel_sp.out").write_text(_TERMINATED_OUT)
    res = run_step(
        "orca_relspin_opi",
        job="rel_sp",
        functional="B3LYP",
        hamiltonian="ZORA",
        basis="ZORA-def2-TZVP",
        elements=["He"],
        coordinates=[[0.0, 0.0, 0.0]],
        charge=0,
        mult=1,
        work_dir=tmp_path,
    )
    assert res.status.value == "failed", res.status
    assert "no final single point energy" in (res.error or ""), res.error
    assert res.data.get("energy_Eh") is None
