"""The bs and basis_solv adapters hand on their declared artifacts.

RED on origin/main 7b8740d58: neither adapter put artifacts on its
StepResult and no ``missing_artifacts`` key existed, so ``produces``
("gbw", "qc_output", "property_json") was a promise the result never
kept and a missing port was silently absent.  GREEN on the integration
branch through the shared ``collect_declared_artifacts`` collector.

Every run drives the product entry point ``OrcaBsOpiAdapter.execute`` /
``OrcaBasisSolvOpiAdapter.execute`` with a stand-in ``run_bs`` /
``run_orca`` -- no live ORCA, no network, no host state, the same shape
as tests/test_the_opi_adapters_deliver_what_their_contracts_declare.py.
All tests run on a host without OPI installed: the input builder is
stubbed at the module boundary (``_build_input_path``), so ``opi`` is
never imported.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin.tools._types import StepStatus
from delfin.tools.adapters.orca_basis_solv_opi import OrcaBasisSolvOpiAdapter
from delfin.tools.adapters.orca_bs_opi import OrcaBsOpiAdapter


def _write_run_leftovers(work_dir: Path, base: str, *,
                         with_property_json: bool = True) -> None:
    """The files a finished run leaves for *base* in its work dir."""
    (work_dir / f"{base}.gbw").write_text("fake gbw\n")
    (work_dir / f"{base}.out").write_text(
        "FINAL SINGLE POINT ENERGY       -76.0\n"
        "****ORCA TERMINATED NORMALLY****\n")
    if with_property_json:
        (work_dir / f"{base}.property.json").write_text('{"k": 1}\n')


class _FakeOrcaResult:
    """Every field OrcaBsOpiAdapter.execute reads off the BS result."""

    ok = True
    meaningful = True
    error = None
    scf_converged = True
    energy_Eh = -76.0
    hs_energy_Eh = -75.5
    bs_energy_Eh = -76.0
    hs_s2 = 1.0
    bs_s2 = 0.0
    delta_e_cm = 0.0
    s_max = 0.0
    j_noodleman_cm = 0.0
    j_bencini_cm = 0.0
    j_yamaguchi_cm = 0.0
    orca_j1_cm = None
    orca_j2_cm = None
    orca_j3_cm = None
    output_file = None
    failure_lines = ()
    findings = ()


def _fake_run_orca(inp, out, timeout=None, working_dir=None):
    """Stand-in for the ORCA binary: writes the run's leftover files."""
    _write_run_leftovers(Path(working_dir), Path(inp).stem)
    return True


class TestBsHandsOnDeclaredArtifacts:

    def test_bs_result_carries_gbw_and_property_json(self, tmp_path, monkeypatch):
        import delfin.tools.adapters.orca_bs_opi as bs

        monkeypatch.setattr(bs, "run_bs",
                            lambda *a, **k: _FakeOrcaResult())
        adapter = OrcaBsOpiAdapter()
        _write_run_leftovers(tmp_path, "calc")
        result = adapter.execute(
            tmp_path, spin_a=1, spin_b=1, charge=0, mult=3,
            functional="B3LYP", basis="def2-SVP",
            elements=["O", "H"], coordinates="O 0 0 0\nH 0 0 0.9\n",
            base_name="calc")
        assert result.status is StepStatus.SUCCESS
        assert result.artifacts["gbw"] == tmp_path / "calc.gbw"
        assert result.artifacts["property_json"] == tmp_path / "calc.property.json"
        assert result.data["missing_artifacts"] == ()

    def test_bs_missing_property_json_is_reported_not_absent(self, tmp_path, monkeypatch):
        import delfin.tools.adapters.orca_bs_opi as bs

        monkeypatch.setattr(bs, "run_bs",
                            lambda *a, **k: _FakeOrcaResult())
        adapter = OrcaBsOpiAdapter()
        _write_run_leftovers(tmp_path, "calc", with_property_json=False)
        result = adapter.execute(
            tmp_path, spin_a=1, spin_b=1, charge=0, mult=3,
            functional="B3LYP", basis="def2-SVP",
            elements=["O", "H"], coordinates="O 0 0 0\nH 0 0 0.9\n",
            base_name="calc")
        assert "property_json" not in result.artifacts
        assert result.data["missing_artifacts"] == ("property_json",)

    def test_bs_qc_output_is_the_pipelines_surface_not_an_adapter_file(
            self, tmp_path, monkeypatch):
        # qc_output is surfaced by the pipeline from output_file, never a
        # collected file (opi_chain._DECLARED_PORT_FILES) -- the adapter
        # neither collects it nor reports it missing.
        import delfin.tools.adapters.orca_bs_opi as bs

        fake = _FakeOrcaResult()
        fake.output_file = tmp_path / "calc.out"
        monkeypatch.setattr(bs, "run_bs", lambda *a, **k: fake)
        adapter = OrcaBsOpiAdapter()
        _write_run_leftovers(tmp_path, "calc")
        result = adapter.execute(
            tmp_path, spin_a=1, spin_b=1, charge=0, mult=3,
            functional="B3LYP", basis="def2-SVP",
            elements=["O", "H"], coordinates="O 0 0 0\nH 0 0 0.9\n",
            base_name="calc")
        assert "qc_output" not in result.artifacts
        assert "qc_output" not in result.data["missing_artifacts"]


class TestBasisSolvHandsOnDeclaredArtifacts:

    def test_basis_solv_result_carries_declared_ports(
            self, tmp_path, monkeypatch):
        import delfin.tools.adapters.orca_basis_solv_opi as bsolv
        import delfin.orca as orca_mod

        monkeypatch.setattr(bsolv, "_build_input_path",
                            lambda *a, **k: (tmp_path / "calc.inp", [], [], []))
        (tmp_path / "calc.inp").write_text("! HF\n* 0 1\nO 0 0 0\nH 0 0 0.9\n")
        monkeypatch.setattr(orca_mod, "run_orca", _fake_run_orca)
        adapter = OrcaBasisSolvOpiAdapter()
        result = adapter.execute(
            tmp_path, elements=["O", "H"],
            coordinates="O 0 0 0\nH 0 0 0.9\n",
            inp_path=str(tmp_path / "calc.inp"))
        assert result.artifacts["gbw"] == tmp_path / "calc.gbw"
        assert result.artifacts["property_json"] == tmp_path / "calc.property.json"
        assert result.data["missing_artifacts"] == ()

    def test_basis_solv_missing_property_json_is_reported(
            self, tmp_path, monkeypatch):
        import delfin.tools.adapters.orca_basis_solv_opi as bsolv
        import delfin.orca as orca_mod

        def _no_property_json(inp, out, timeout=None, working_dir=None):
            _write_run_leftovers(Path(working_dir), Path(inp).stem,
                                 with_property_json=False)
            return True

        monkeypatch.setattr(bsolv, "_build_input_path",
                            lambda *a, **k: (tmp_path / "calc.inp", [], [], []))
        (tmp_path / "calc.inp").write_text("! HF\n* 0 1\nO 0 0 0\nH 0 0 0.9\n")
        monkeypatch.setattr(orca_mod, "run_orca", _no_property_json)
        adapter = OrcaBasisSolvOpiAdapter()
        result = adapter.execute(
            tmp_path, elements=["O", "H"],
            coordinates="O 0 0 0\nH 0 0 0.9\n",
            inp_path=str(tmp_path / "calc.inp"))
        assert "property_json" not in result.artifacts
        assert "property_json" in result.data["missing_artifacts"]
