"""MANTA_OPT_METHOD=gxtb routes the frame optimisation to the g-xTB build.

``method`` reaches ``_write_xtb_input`` and becomes ``!{method} OPT`` in an
ORCA input -- ``!gxtb OPT`` is not an ORCA keyword, so a CONTROL that asks
for g-xTB would either fail or be silently served by GFN2.  The optimiser
must instead drive the build through ``delfin.gxtb_optimise.optimise``.
"""

from pathlib import Path

from delfin import gxtb_optimise
from delfin.guppy_sampling import _execute_single_sampling_run


def test_gxtb_method_routes_to_the_build(tmp_path, monkeypatch):
    calls = {}

    def fake_optimise(xyz_path, **kwargs):
        relaxed = Path(xyz_path).parent / "xtbopt.xyz"
        relaxed.write_text("2\nrun_00 start\nH 0 0 0\nH 0 0 0.74\n",
                                encoding="utf-8")
        calls["xyz"] = xyz_path
        calls["kwargs"] = kwargs
        return {
            "ok": True,
            "energy": -9.8014,
            "constraints": "",
            "coords": str(relaxed),
        }

    monkeypatch.setattr("delfin.gxtb_optimise.optimise",
                        fake_optimise)
    ok, result, error = _execute_single_sampling_run(
        run_idx=0,
        start_coords=["H 0 0 0", "H 0 0 0.74"],
        start_label="run_00",
        start_source="builder",
        resolved_charge=0,
        multiplicity=1,
        pal=1,
        maxcore=1000,
        method="gxtb",
        workdir=tmp_path,
        smiles="",
        solvation="",
    )
    assert ok, error
    assert calls["kwargs"]["charge"] == 0
    assert result[0] == -9.8014


def test_xtb_method_still_runs_orca(tmp_path):
    ok, result, error = _execute_single_sampling_run(
        run_idx=0,
        start_coords=["H 0 0 0", "H 0 0 0.74"],
                                start_label="run_00",
        start_source="builder",
        resolved_charge=0,
        multiplicity=1,
        pal=1,
        maxcore=1000,
        method="XTB2",
        workdir=tmp_path,
        smiles="",
        solvation="",
    )
    # The ORCA route is untouched: whatever the outcome, no g-xTB build is
    # asked for and no xtbopt.xyz is written beside the frame.
    assert not (tmp_path / "run_00" / "xtbopt.xyz").exists()
