"""The g-xTB optimisation route answers to the same topology checks.

The ORCA route runs ``_topology_checks_pass`` after ``run_orca``; the
g-xTB branch used to return the relaxed geometry unchecked, so an
optimisation that changes the topology (a ligand dissociates, a ring
opens) was accepted on its energy alone.

N7 is the same gate from the other side: ``refine`` runs GOAT/CREST
through ORCA, whose input line is ``!{method} GOAT`` -- ``!gxtb GOAT``
is not a keyword, so a gxtb method must be refused with a message that
says so, not silently served by GFN2.
"""

from pathlib import Path

import pytest

from delfin import guppy_sampling
from delfin.guppy_sampling import _execute_single_sampling_run


STUB = """\
#!/bin/sh
case "$*" in
  *--grad*)  printf 'energy = -1.163058822224\\n$GRAD\\n2\\n1.0 0.0 0.0\\n0.0 1.0 0.0\\n0.0 0.0 1.0\\n-0.1 0.2 -0.3\\n-0.1 0.4 -0.5\\n$END\\n';;
  *)         echo "   TOTAL ENERGY  -1.163058822224";;
esac
"""


@pytest.fixture()
def stub_binary(tmp_path, monkeypatch):
    stub = tmp_path / "gxtb-stub.sh"
    stub.write_text(STUB, encoding="utf-8")
    stub.chmod(0o755)
    monkeypatch.setenv("DELFIN_GXTB_BINARY", str(stub))
    monkeypatch.setattr(
        "delfin.gxtb.verify_binary", lambda b, timeout=60.0: True)

    # The real build writes xtbopt.xyz beside the frame; the route reads
    # it back through _read_xyz_coordinates, so the fake writes it too.
    def fake_optimise(xyz_path, **kwargs):
        relaxed = Path(xyz_path).parent / "xtbopt.xyz"
        relaxed.write_text(
            "2\nrun_00 start\nH 0.0 0.0 0.0\nCl 0.0 0.0 1.2\n",
            encoding="utf-8")
        return {
                                "ok": True,
                "energy": -1.163058822224,
                "constraints": "",
                                "coords": str(relaxed),
                                }

    monkeypatch.setattr(
        "delfin.gxtb_optimise.optimise", fake_optimise)
    return stub


def test_topology_change_is_refused(tmp_path, stub_binary, monkeypatch):
    """A frame whose relaxed geometry breaks the topology is refused."""
    monkeypatch.setattr(
        guppy_sampling, "_fragment_topology_ok", lambda *a, **k: False)
    monkeypatch.setattr(
        guppy_sampling, "_fragment_topology_ok", lambda *a, **k: False)
    monkeypatch.setattr(
        guppy_sampling, "_fragment_topology_relaxed_fallback_ok", lambda *a, **k: False)
    monkeypatch.setattr(
        guppy_sampling, "_xyz_passes_final_geometry_checks", lambda *a, **k: False)
    monkeypatch.setattr(
        guppy_sampling, "_roundtrip_ring_count_ok", lambda *a, **k: False)
    monkeypatch.setattr(
        guppy_sampling, "_no_spurious_bonds", lambda *a, **k: False)
    monkeypatch.setattr(
        guppy_sampling, "_no_spurious_bonds", lambda *a, **k: False)
    ok, result, error = _execute_single_sampling_run(
        run_idx=0,
        start_coords=["H 0.0 0.0 0.0", "Cl 0.0 0.0 1.2"],
        start_label="run_00",
        start_source="builder",
        resolved_charge=0,
        multiplicity=1,
        pal=1,
        maxcore=1000,
        method="gxtb",
        workdir=tmp_path,
        smiles="[H-][Cl+]",
    )
    assert not ok
    assert error and "Topology changed" in error


def test_topology_intact_passes(tmp_path, stub_binary, monkeypatch):
    """A frame whose topology survives the optimisation is accepted."""
    monkeypatch.setattr(
        guppy_sampling, "_fragment_topology_ok", lambda *a, **k: True)
    monkeypatch.setattr(
        guppy_sampling, "_roundtrip_ring_count_ok", lambda *a, **k: True)
    monkeypatch.setattr(
        guppy_sampling, "_no_spurious_bonds", lambda *a, **k: True)
    ok, result, error = _execute_single_sampling_run(
        run_idx=0,
        start_coords=["H 0.0 0.0 0.0", "Cl 0.0 0.0 1.2"],
        start_label="run_00",
        start_source="builder",
        resolved_charge=0,
        multiplicity=1,
        pal=1,
        maxcore=1000,
        method="gxtb",
        workdir=tmp_path,
        smiles="[H-][Cl+]",
    )
    assert ok, error
