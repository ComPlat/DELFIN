"""The hyperpolarisability response runs single-threaded, and must.

MEASURED 2026-12-26 on 4-dimethylamino-4'-nitrostilbene, with an identical
input geometry and a byte-identical ``wfn.xtb`` in every run:

* ``OMP_NUM_THREADS=1`` -- four runs answered beta_HRS(1064 nm) =
  232.16e-30 esu, four times out of four;
* two threads -- the same four runs answered 207.21, 0.38, 1.33 and 0.64,
  and the depolarisation ratio fell from 5.2 (a dipolar chromophore, which
  that molecule is) to 1.07 (which it is not).

The sTDA stage is NOT affected: ``xtb4stda.out`` and ``wfn.xtb`` are identical
at both widths, and the two runs' response outputs agree line for line up to
the response section. So the response -- and only the response -- is pinned
to one thread, and the geometry and sTDA stages keep the caller's cores.

Why this matters beyond a number: ``delfin hyperpol_xtb`` defaults to
``--pal 4``. Before this, the default run of the product returned a
hyperpolarisability that changed from call to call on the same molecule,
and nothing said so.
"""
from __future__ import annotations

from pathlib import Path

import pytest


def _fake_run_tool(calls):
    """A run_tool that records its environment and writes what is expected."""
    def run_tool(tool, args, *, cwd, env=None, stdout=None, stderr=None,
                 check=False, track_process=False, **kwargs):
        calls.append({"tool": tool, "args": list(args), "env": dict(env or {}),
                      "cwd": Path(cwd)})
        work = Path(cwd)
        if tool in {"std2", "stda"}:
            (work / "beta_HRS").write_text("0.0 1.0\n", encoding="utf-8")
            (work / "beta_tensor").write_text("", encoding="utf-8")
        if tool == "xtb4stda":
            (work / "wfn.xtb").write_text("", encoding="utf-8")
        return None
    return run_tool


def test_the_response_is_given_one_thread_whatever_the_caller_asked_for(
        tmp_path, monkeypatch):
    from delfin import hyperpol

    calls: list[dict] = []
    monkeypatch.setattr(hyperpol, "run_tool", _fake_run_tool(calls))
    hyperpol._run_response(tmp_path, engine="std2", energy_window_ev=10.0,
                           wavelength_count=1, cores=8, use_bfw=False)
    assert len(calls) == 1
    assert calls[0]["tool"] == "std2"
    assert calls[0]["env"]["OMP_NUM_THREADS"] == "1", (
        "the response is nondeterministic above one thread (see the module "
        "docstring for the measurement)")


def test_the_stda_stage_still_gets_the_cores_it_was_given(tmp_path,
                                                          monkeypatch):
    """Only the response is pinned: the stage before it is deterministic and
    is the expensive one, so it keeps the width the caller asked for."""
    from delfin import hyperpol

    calls: list[dict] = []
    monkeypatch.setattr(hyperpol, "run_tool", _fake_run_tool(calls))
    geometry = tmp_path / "mol.xyz"
    geometry.write_text("1\n\nH 0.0 0.0 0.0\n", encoding="utf-8")
    hyperpol._run_xtb4stda(geometry, tmp_path, charge=0, multiplicity=1,
                           cores=8)
    assert calls[0]["tool"] == "xtb4stda"
    assert calls[0]["env"]["OMP_NUM_THREADS"] == "8"


@pytest.mark.real_qm_tools_root
def test_two_runs_of_one_molecule_agree(tmp_path):
    """The real measurement, where the binaries exist.

    Marked ``real_qm_tools_root``: the suite shadows the host's tool root for
    every other test, and this one is the exception that must see it -- it
    is the regression for a number the binaries produce.

    Skipped without them, because a test that asks the host what it
    installed measures the host. Where they are there, this is the
    regression: the same molecule twice, in two fresh directories, must
    give the same hyperpolarisability.
    """
    pytest.importorskip("rdkit", reason="the input comes from a SMILES")
    from delfin.hyperpol import run_single_hyperpol_workflow
    from delfin.qm_runtime import resolve_tool
    from delfin.tadf_xtb import WorkflowEntry

    for tool in ("xtb", "xtb4stda", "std2"):
        if resolve_tool(tool) is None:
            pytest.skip(f"{tool} is not installed on this machine")

    def beta(label: str) -> float:
        result = run_single_hyperpol_workflow(
            WorkflowEntry(label=label, smiles="Nc1ccc([N+](=O)[O-])cc1"),
            charge=0, multiplicity=1, engine="std2", preopt="xtb",
            wavelengths_nm=[1064.0], energy_window_ev=10.0, cores=2,
            workdir=tmp_path / label)
        point = next(p for p in result.response_points
                     if not p.get("is_static"))
        return float(point["beta_hrs_esu_30"])

    first, second = beta("first"), beta("second")
    assert first == pytest.approx(second, rel=1e-6), (
        f"the same molecule answered {first} and then {second}")
    assert first > 1.0, (
        "p-nitroaniline is a push-pull chromophore; a value near zero means "
        "the response did not run")
