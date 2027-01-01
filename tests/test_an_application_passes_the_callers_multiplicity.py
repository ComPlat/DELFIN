"""opt_freq_energy, redox_potential and multi_level_energy declared no
``mult`` and their templates bound none, so a caller's multiplicity was
dropped and every ORCA step ran at the adapter default of 1: a triplet
declared by the caller was computed as a singlet, and the neutral species
of a redox pair (the documented Fe(II) example passes mult=5) likewise.
"""
from __future__ import annotations

import pytest

from delfin.tools._application import Application
from delfin.tools.applications import multi_level_energy, opt_freq_energy, redox
from delfin.tools.templates import classic_opt_freq

_SPIN_STEPS = ("xtb_opt", "orca_opt", "orca_freq")


def _mults(pipe):
    return {s.label: s.kwargs.get("mult") for s in pipe._trunk
            if s.step_name in _SPIN_STEPS}


@pytest.mark.parametrize("app", [opt_freq_energy, multi_level_energy, redox],
                         ids=lambda a: a.name)
def test_the_callers_multiplicity_reaches_every_spin_step(app):
    m = _mults(app.build(smiles="CCO", charge=0, mult=3))
    assert m and set(m.values()) == {3}, m


@pytest.mark.parametrize("app", [opt_freq_energy, multi_level_energy, redox],
                         ids=lambda a: a.name)
def test_mult_is_a_declared_input(app):
    assert "mult" in {p.name for p in app.inputs}


def test_the_redox_branches_keep_their_own_multiplicities():
    pipe = redox.build(smiles="CCO", charge=2, mult=5, mult_ox=4, mult_red=6)
    assert set(_mults(pipe).values()) == {5}
    got = {b: {s.kwargs["mult"] for s in bp._trunk}
           for b, bp in pipe._branches.items()}
    assert got == {"oxidation": {4}, "reduction": {6}}


def test_a_caller_without_mult_still_gets_a_singlet():
    """The template itself, called without mult, resolves to 1 instead of
    passing the literal placeholder to ORCA."""
    pipe = classic_opt_freq.build(smiles="CCO", charge=0, method="B3LYP",
                                  basis="def2-SVP")
    assert set(_mults(pipe).values()) == {1}
    again = Application.from_dict(redox.to_dict()).build(smiles="CCO", charge=0)
    assert set(_mults(again).values()) == {1}


def test_the_spin_judge_now_checks_the_redox_multiplicity():
    """With {mult} bound, the application judge checks it against the
    molecule: neutral ethanol (26 electrons) cannot be a doublet."""
    from delfin.agent import calc_policy as cp
    pytest.importorskip("rdkit")
    bad = cp.judge_application_run("redox_potential", 1, inputs={
        "smiles": "CCO", "charge": 0, "mult": 2})
    ok = cp.judge_application_run("redox_potential", 1, inputs={
        "smiles": "CCO", "charge": 0, "mult": 1})
    assert bad is not None and not bad.admit, bad
    assert ok is not None and ok.admit, ok.reason
